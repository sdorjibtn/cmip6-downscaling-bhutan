# =============================================================================
# STEP 2. Prepare downloaded CMIP6 huss for delta_downscaling.R
#
# Reads the files saved by 01_download_huss_cmip6.py (Amon or day), crops them
# to the downscaling domain, aggregates daily data to monthly means (monthly
# files are used where they exist; daily files fill any missing months), keeps
# exactly
#   historical : 1980-01 to 2014-12
#   SSPs       : 2015-01 to 2100-12
# and writes one monthly NetCDF per model and experiment, named like the
# existing pr/tasmax/tasmin files:
#   huss_mon_<model>_<experiment>_<start>-<end>.nc
#
# Units stay kg kg-1: only the ratio huss(t) / huss_clim is used, which equals
# the vapour pressure change factor.
#
# Run:  Sys.setenv(CLIM_ROOT = "path/to/project"); source("vapour_pressure/02_prepare_huss_monthly.R")
# In  : CLIM_ROOT/data/huss_raw/huss/<table>/<model>/<experiment>/*.nc
# Out : CLIM_ROOT/data/gcm_monthly/huss_mon_*.nc, huss_prepare_log.csv,
#       sessionInfo_02_prepare_huss.txt
# =============================================================================

suppressPackageStartupMessages({
  library(terra)
  library(ncdf4)
})

# -----------------------------------------------------------------------------
# 1. SETTINGS
# -----------------------------------------------------------------------------

# root    <- Sys.getenv("CLIM_ROOT", unset = getwd())
# in_root <- file.path(root, "data", "huss_raw", "huss")   # from step 1
# out_dir <- file.path(root, "data", "gcm_monthly")        # same folder as pr/tas files

in_root <- "<HUSS_ROOT>/huss"
out_dir <- "<HUSS_ROOT>/data/gcm_monthly"

# Downscaling domain (paper: 24.96-29.78 N, 86.84-94.44 E). Cells whose area
# overlaps this box are kept, as for the other variables.
bbox <- c(lon_min = 86.84, lon_max = 94.44, lat_min = 24.96, lat_max = 29.78)

periods <- list(historical = c("1980-01", "2014-12"),
                future     = c("2015-01", "2100-12"))

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# -----------------------------------------------------------------------------
# 2. TIME PARSING (as in gcm_daily_to_monthly.R; also accepts hours)
# -----------------------------------------------------------------------------

parse_nc_time <- function(tt, tunits, calendar = "standard") {
  tl  <- tolower(tunits)
  cal <- tolower(ifelse(is.na(calendar), "standard", calendar))
  unit <- trimws(sub("since.*$", "", tl))
  origin <- as.Date(sub(" .*$", "", trimws(gsub("t", " ", trimws(sub("^.*since", "", tl)), fixed = TRUE))))
  if (unit %in% c("hours", "hour")) tt <- tt / 24 else if (!unit %in% c("days", "day")) stop("Unsupported time units: ", tunits)
  tt <- floor(tt)

  if (cal %in% c("standard", "gregorian", "proleptic_gregorian", "julian")) return(origin + tt)

  y0 <- as.integer(format(origin, "%Y")); m0 <- as.integer(format(origin, "%m")); d0 <- as.integer(format(origin, "%d"))
  if (cal %in% c("noleap", "365_day")) {
    md <- c(31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31); cum <- c(0, cumsum(md))
    total <- tt + cum[m0] + d0 - 1
    doy <- total %% 365 + 1
    mon <- findInterval(doy - 1, cum[1:12])
    return(as.Date(sprintf("%04d-%02d-%02d", y0 + total %/% 365, mon, doy - cum[mon])))
  }
  if (cal == "360_day") {
    total <- tt + (d0 - 1) + (m0 - 1) * 30
    rem <- total %% 360
    return(as.Date(sprintf("%04d-%02d-%02d", y0 + total %/% 360, rem %/% 30 + 1, pmin(rem %% 30 + 1, 28))))
  }
  stop("Unsupported calendar: ", calendar)
}

# -----------------------------------------------------------------------------
# 3. READ + CROP ONE FILE -> list(arr [lat, lon, time], lon, lat, dates)
# -----------------------------------------------------------------------------

read_crop <- function(f) {
  nc <- nc_open(f); on.exit(nc_close(nc))
  v  <- nc$var[["huss"]]
  dn <- tolower(vapply(v$dim, function(d) d$name, ""))
  ilon <- which(dn %in% c("lon", "longitude")); ilat <- which(dn %in% c("lat", "latitude")); it <- which(dn == "time")

  lon <- as.vector(ncvar_get(nc, v$dim[[ilon]]$name))
  lat <- as.vector(ncvar_get(nc, v$dim[[ilat]]$name))
  lon <- ifelse(lon > 180, lon - 360, lon)
  dx <- median(abs(diff(sort(lon)))); dy <- median(abs(diff(sort(lat))))

  ix <- which(lon + dx / 2 >= bbox["lon_min"] & lon - dx / 2 <= bbox["lon_max"])
  iy <- which(lat + dy / 2 >= bbox["lat_min"] & lat - dy / 2 <= bbox["lat_max"])
  if (!length(ix) || !length(iy)) stop("No cells in domain: ", basename(f))

  # read only the needed block (lon index range must be contiguous)
  rx <- range(ix); ry <- range(iy)
  start <- rep(1, length(dn)); count <- rep(1, length(dn))
  for (k in seq_along(dn)) count[k] <- v$dim[[k]]$len
  start[ilon] <- rx[1]; count[ilon] <- diff(rx) + 1
  start[ilat] <- ry[1]; count[ilat] <- diff(ry) + 1
  arr <- ncvar_get(nc, "huss", start = start, count = count, collapse_degen = FALSE)
  arr <- array(arr, dim = count)
  extra <- setdiff(seq_along(dn), c(ilon, ilat, it))
  if (length(extra)) arr <- array(arr, dim = count[-extra])
  keep_dn <- dn[setdiff(seq_along(dn), extra)]
  arr <- aperm(arr, c(which(keep_dn %in% c("lat", "latitude")),
                      which(keep_dn %in% c("lon", "longitude")),
                      which(keep_dn == "time")))

  lon_s <- lon[rx[1]:rx[2]]; lat_s <- lat[ry[1]:ry[2]]
  ox <- order(lon_s); arr <- arr[, ox, , drop = FALSE]; lon_s <- lon_s[ox]
  oy <- order(lat_s, decreasing = TRUE); arr <- arr[oy, , , drop = FALSE]; lat_s <- lat_s[oy]  # north at top

  cal <- ncatt_get(nc, "time", "calendar")
  dates <- parse_nc_time(ncvar_get(nc, "time"), ncatt_get(nc, "time", "units")$value,
                         if (isTRUE(cal$hasatt)) cal$value else "standard")
  list(arr = arr, lon = lon_s, lat = lat_s, dates = dates, dx = dx, dy = dy)
}

# join [lat, lon, time] arrays from several files along time
bind_time <- function(xs) {
  out <- array(NA_real_, c(dim(xs[[1]])[1:2], sum(vapply(xs, function(x) dim(x)[3], 0))))
  k <- 0
  for (x in xs) { n <- dim(x)[3]; out[, , k + seq_len(n)] <- x; k <- k + n }
  out
}

# -----------------------------------------------------------------------------
# 4. PROCESS EVERY MODEL / EXPERIMENT
# -----------------------------------------------------------------------------

# Monthly series from one folder (one table): list(arr [lat, lon, month], ym, p)
monthly_from_dir <- function(d) {
  pieces <- lapply(sort(list.files(d, "\\.nc$", full.names = TRUE)), read_crop)
  dims <- unique(lapply(pieces, function(x) dim(x$arr)[1:2]))
  if (length(dims) > 1) stop("files in ", d, " are on different grids")
  arr   <- bind_time(lapply(pieces, `[[`, "arr"))
  dates <- do.call(c, lapply(pieces, `[[`, "dates"))
  o <- order(dates); o <- o[!duplicated(dates[o])]
  arr <- arr[, , o, drop = FALSE]; dates <- dates[o]

  # daily -> monthly mean; monthly data pass through
  ym  <- format(dates, "%Y-%m")
  lev <- unique(ym)
  if (length(lev) < length(ym)) {
    cat("  aggregating daily to monthly\n")
    arr <- vapply(lev, function(m) apply(arr[, , ym == m, drop = FALSE], c(1, 2), mean, na.rm = TRUE),
                  matrix(0, dim(arr)[1], dim(arr)[2]))
    arr <- array(arr, c(dim(pieces[[1]]$arr)[1:2], length(lev)))
    ym <- lev
  }
  list(arr = arr, ym = ym, p = pieces[[1]])
}

dirs <- list.dirs(in_root, recursive = TRUE, full.names = TRUE)
dirs <- dirs[vapply(dirs, function(d) length(list.files(d, "\\.nc$")) > 0, TRUE)]
info <- do.call(rbind, lapply(dirs, function(d) {
  # folder layout: <table>/<model>/<experiment>. Backslashes (Windows) are
  # turned into "/" first so the folder names are read the same everywhere.
  dd <- gsub("\\\\", "/", d)
  data.frame(dir = d, experiment = basename(dd), model = basename(dirname(dd)),
             table = basename(dirname(dirname(dd))))
}))
# Monthly (Amon) first; daily fills months the monthly files lack
info$rank <- ifelse(info$table == "Amon", 1, 2)
info <- info[order(info$model, info$experiment, info$rank), ]
log <- list()

for (key in unique(paste(info$model, info$experiment, sep = "|"))) {
  g <- info[paste(info$model, info$experiment, sep = "|") == key, ]
  model <- g$model[1]; experiment <- g$experiment[1]
  cat("\n---", model, "|", experiment, "|", paste(g$table, collapse = " + "), "---\n")
  used <- ""

  res <- tryCatch({
    per  <- periods[[if (experiment == "historical") "historical" else "future"]]
    want <- format(seq(as.Date(paste0(per[1], "-01")), as.Date(paste0(per[2], "-01")), by = "month"), "%Y-%m")

    arr <- NULL; src <- rep(NA_character_, length(want)); p <- NULL
    for (i in seq_len(nrow(g))) {
      m <- monthly_from_dir(g$dir[i])
      if (is.null(arr)) {
        arr <- array(NA_real_, c(dim(m$arr)[1:2], length(want))); p <- m$p
      } else if (!identical(dim(arr)[1:2], dim(m$arr)[1:2])) {
        stop(g$table[i], " files are on a different grid from ", g$table[1])
      }
      fill <- which(is.na(src) & want %in% m$ym)       # only months still missing
      if (length(fill)) {
        arr[, , fill] <- m$arr[, , match(want[fill], m$ym), drop = FALSE]
        src[fill] <- g$table[i]
      }
    }
    used <- paste(sprintf("%s %d", names(table(src)), as.vector(table(src))), collapse = " + ")
    if (any(is.na(src))) {
      miss <- want[is.na(src)]
      stop(length(miss), " months missing, e.g. ", paste(head(miss, 3), collapse = ", "))
    }

    r <- rast(arr)
    ext(r) <- c(min(p$lon) - p$dx / 2, max(p$lon) + p$dx / 2, min(p$lat) - p$dy / 2, max(p$lat) + p$dy / 2)
    crs(r) <- "EPSG:4326"
    time(r) <- as.Date(paste0(want, "-01"))
    names(r) <- paste0("huss_", gsub("-", "", want))

    out <- file.path(out_dir, sprintf("huss_mon_%s_%s_%s-%s.nc", model, experiment,
                                      substr(per[1], 1, 4), substr(per[2], 1, 4)))
    writeCDF(r, out, varname = "huss", unit = "kg kg-1", overwrite = TRUE, compression = 4)
    cat("  wrote", basename(out), "|", nlyr(r), "months (", used, ") |", ncol(r), "x", nrow(r), "cells\n")
    "ok"
  }, error = function(e) { cat("  ERROR:", conditionMessage(e), "\n"); conditionMessage(e) })

  log[[length(log) + 1]] <- data.frame(model = model, experiment = experiment,
                                       months_by_table = used, status = res)
}

log <- do.call(rbind, log)
write.csv(log, file.path(out_dir, "huss_prepare_log.csv"), row.names = FALSE)
print(log, row.names = FALSE)

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo_02_prepare_huss.txt"))
