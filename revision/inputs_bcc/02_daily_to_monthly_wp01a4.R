# =============================================================================
# WP01-A4 Part E - daily-to-monthly aggregation of the BCC-CSM2-MR historical r1i1p1f1 subsets
#
# Replicates the scientific conventions and the raster construction of the original production
# script scripts/final_6/02_convert_gcm_daily_to_monthly.R (recovered in WP01-A2):
#   * calendar-aware date parsing (parse_nc_time, noleap branch, verbatim algorithm)
#   * pr     : kg m-2 s-1 * 86400 -> mm/day; monthly SUM (na.rm = TRUE); negatives -> 0; units mm/month
#   * tasmax : K - 273.15; monthly MEAN of daily maximum (na.rm = TRUE); degC
#   * tasmin : K - 273.15; monthly MEAN of daily minimum (na.rm = TRUE); degC
#   * raster : lat x lon x time array -> terra::rast, extent from cell centres +/- half spacing,
#              EPSG:4326, vertical flip when latitude ascends; layer names <var>_YYYYMM;
#              time = first of month; terra::writeCDF(compression = 4)
# Deliberate difference from the original: the ensemble member is selected EXPLICITLY by its
# identifier (variant_label / member_id == "r1i1p1f1"); the original took the first stored slice.
# Outputs: <DATA_ROOT>/data/gcm_additional/monthly/<var>_mon_BCC-CSM2-MR_historical_r1i1p1f1_1980-2014.nc
# Never overwrites existing files.
# =============================================================================
suppressPackageStartupMessages({ library(terra); library(ncdf4) })
IN_DIR  <- "<DATA_ROOT>/data/gcm_additional/subset"
OUT_DIR <- "<DATA_ROOT>/data/gcm_additional/monthly"
MEMBER  <- "r1i1p1f1"
dir.create(OUT_DIR, showWarnings = FALSE)

parse_nc_time <- function(tt, tunits, calendar) {          # original L74-131 (noleap branch)
  tunits_low <- tolower(tunits)
  origin_part <- trimws(gsub("t", " ", trimws(sub("^.*since", "", tunits_low)), fixed = TRUE))
  origin_date <- as.Date(sub(" .*$", "", origin_part))
  stopifnot(trimws(sub("since.*$", "", tunits_low)) %in% c("days", "day"), tolower(calendar) %in% c("noleap", "365_day"))
  y0 <- as.integer(format(origin_date, "%Y")); m0 <- as.integer(format(origin_date, "%m")); d0 <- as.integer(format(origin_date, "%d"))
  mdays <- c(31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31)
  total <- tt + (sum(mdays[seq_len(m0 - 1)]) + d0 - 1)
  year <- y0 + floor(total / 365); doy <- (total %% 365) + 1; cum <- cumsum(mdays)
  month <- day <- integer(length(doy))
  for (i in seq_along(doy)) { month[i] <- which(doy[i] <= cum)[1]; day[i] <- doy[i] - c(0, cum)[month[i]] }
  as.Date(sprintf("%04d-%02d-%02d", year, month, day))
}

for (var in c("pr", "tasmax", "tasmin")) {
  f <- file.path(IN_DIR, sprintf("%s_day_BCC-CSM2-MR_historical_%s_gn_1980-2014.nc", var, MEMBER))
  out_file <- file.path(OUT_DIR, sprintf("%s_mon_BCC-CSM2-MR_historical_%s_1980-2014.nc", var, MEMBER))
  if (file.exists(out_file)) stop("refusing to overwrite ", out_file)
  nc <- nc_open(f)
  # ---- explicit member selection by identifier (never by storage position) ----
  dn <- vapply(nc$var[[var]]$dim, function(d) d$name, "")
  arr <- ncvar_get(nc, var, collapse_degen = FALSE)
  if ("member_id" %in% dn) {
    mem <- as.character(ncvar_get(nc, "member_id")); k <- which(mem == MEMBER); stopifnot(length(k) == 1)
    idx <- lapply(seq_along(dn), function(i) if (dn[i] == "member_id") k else seq_len(dim(arr)[i]))
    arr <- do.call(`[`, c(list(arr), idx, list(drop = FALSE))); dim(arr) <- dim(arr)[dn != "member_id"]; dn <- dn[dn != "member_id"]
  } else {
    stopifnot(ncatt_get(nc, 0, "variant_label")$value == MEMBER)
  }
  stopifnot(ncatt_get(nc, 0, "source_id")$value == "BCC-CSM2-MR", ncatt_get(nc, 0, "experiment_id")$value == "historical")
  fv <- ncatt_get(nc, var, "_FillValue")$value; arr[arr == fv] <- NA
  lon <- ncvar_get(nc, "lon"); lat <- ncvar_get(nc, "lat"); tt <- ncvar_get(nc, "time")
  units_in <- ncatt_get(nc, var, "units")$value
  dates <- parse_nc_time(tt, ncatt_get(nc, "time", "units")$value, ncatt_get(nc, "time", "calendar")$value)
  nc_close(nc)

  arr <- aperm(arr, match(c("lat", "lon", "time"), dn))       # lat x lon x time (as original)
  dx <- abs(lon[2] - lon[1]); dy <- abs(lat[2] - lat[1])
  r <- rast(arr)
  ext(r) <- c(min(lon) - dx / 2, max(lon) + dx / 2, min(lat) - dy / 2, max(lat) + dy / 2)
  crs(r) <- "EPSG:4326"
  if (lat[1] < lat[length(lat)]) r <- flip(r, direction = "vertical")
  stopifnot(length(dates) == nlyr(r)); time(r) <- dates

  ym <- format(dates, "%Y-%m")
  if (var == "pr") {
    stopifnot(units_in == "kg m-2 s-1")
    r <- r * 86400
    r_mon <- tapp(r, index = ym, fun = function(x) sum(x, na.rm = TRUE))
    r_mon[r_mon < 0] <- 0
  } else {
    stopifnot(units_in == "K")
    r <- r - 273.15
    r_mon <- tapp(r, index = ym, fun = function(x) mean(x, na.rm = TRUE))
  }
  mon_dates <- as.Date(paste0(sort(unique(ym)), "-01"))
  stopifnot(nlyr(r_mon) == 420, length(mon_dates) == 420)
  time(r_mon) <- mon_dates
  names(r_mon) <- paste0(var, "_", format(mon_dates, "%Y%m"))
  writeCDF(r_mon, filename = out_file, varname = var, overwrite = FALSE, compression = 4,
           unit = ifelse(var == "pr", "mm/month", "degC"),
           longname = sprintf("%s monthly %s, BCC-CSM2-MR historical %s (WP01-A4)", var, ifelse(var == "pr", "total", "mean"), MEMBER))
  cat("written", out_file, nlyr(r_mon), "layers\n")
}
cat("terra", as.character(packageVersion("terra")), "ncdf4", as.character(packageVersion("ncdf4")), R.version.string, "\n")
