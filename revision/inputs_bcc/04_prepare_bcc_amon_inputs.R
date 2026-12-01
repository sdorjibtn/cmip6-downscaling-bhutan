# Prepare the preferred CANDIDATE BCC-CSM2-MR historical r1i1p1f1 monthly inputs from the acquired current Amon v20181126 subsets, in exactly the
# structure of the WP01-A4 monthly files (dims longitude/latitude/time, same coordinate order, same time axis and variable name, mm/month / degC),
# written to the isolated revision tree (never to the original production input directories). Verified by re-reading.
# Usage: Rscript 03_prepare_bcc_amon_candidate_inputs.R <results_dir> <revision_root>
suppressPackageStartupMessages({ library(ncdf4); library(data.table); library(digest) })
a <- commandArgs(trailingOnly = TRUE); RES <- a[1]; ROOT <- a[2]
OUTD <- file.path(ROOT, "inputs/gcm_monthly_candidate/BCC-CSM2-MR_historical_r1i1p1f1_Amon_v20181126"); dir.create(OUTD, recursive = TRUE, showWarnings = FALSE)
mdays <- c(31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31); rec <- list()
for (v in c("pr", "tasmax", "tasmin")) {
  fa <- list.files(file.path(RES, "data"), paste0("^", v, "_Amon_"), full.names = TRUE); na <- nc_open(fa)
  A <- ncvar_get(na, v); lon <- ncvar_get(na, "lon"); lat <- ncvar_get(na, "lat"); g <- ncatt_get(na, 0); nc_close(na)
  mon <- rep(1:12, 35); Ac <- if (v == "pr") sweep(A, 3, 86400 * mdays[mon], "*") else A - 273.15
  ft <- sprintf("<DATA_ROOT>/data/gcm_additional/monthly/%s_mon_BCC-CSM2-MR_historical_r1i1p1f1_1980-2014.nc", v)
  nt <- nc_open(ft); vn <- setdiff(names(nt$var), c("crs", "time_bnds"))[1]
  tl <- nt$dim$longitude$vals; ta <- nt$dim$latitude$vals; tt <- nt$dim$time$vals; tu <- ncatt_get(nt, "time", "units")$value
  vu <- ncatt_get(nt, vn, "units")$value; vl <- ncatt_get(nt, vn, "long_name"); fv <- ncatt_get(nt, vn, "_FillValue"); prec <- nt$var[[vn]]$prec
  X0 <- ncvar_get(nt, vn); nc_close(nt)
  il <- match(round(tl, 3), round(lon, 3)); ia <- match(round(ta, 3), round(lat, 3)); stopifnot(!anyNA(il), !anyNA(ia))
  X <- Ac[il, ia, ]                                   # template order [longitude, latitude, time]
  dest <- file.path(OUTD, sprintf("%s_mon_BCC-CSM2-MR_historical_r1i1p1f1_1980-2014.nc", v)); if (file.exists(dest)) stop("refusing to overwrite ", dest)
  dl <- ncdim_def("longitude", "degrees_east", tl); da <- ncdim_def("latitude", "degrees_north", ta); dt <- ncdim_def("time", tu, tt, unlim = TRUE)
  var <- ncvar_def(vn, vu, list(dl, da, dt), missval = if (isTRUE(fv$hasatt)) fv$value else -9999, longname = sprintf("%s monthly %s, BCC-CSM2-MR historical r1i1p1f1 (CMIP6 Amon v20181126; candidate)", v, if (v == "pr") "total" else "mean"), prec = "float")
  nc <- nc_create(dest, var); ncvar_put(nc, var, X)
  ncatt_put(nc, 0, "source", "CMIP6 BCC-CSM2-MR historical r1i1p1f1 Amon v20181126 (current, non-retracted at origin); OPeNDAP subset 1980-2014, 24 native cells")
  ncatt_put(nc, 0, "source_tracking_id", g$tracking_id); ncatt_put(nc, 0, "source_dataset", g$subset_dataset_id); ncatt_put(nc, 0, "source_opendap", g$subset_source_opendap)
  ncatt_put(nc, 0, "conversion", if (v == "pr") "pr monthly total (mm/month) = Amon pr (kg m-2 s-1) x 86400 x days in month (365_day calendar)" else "degC = K - 273.15 (Amon monthly mean of daily extrema)")
  ncatt_put(nc, 0, "status", "CANDIDATE input (accelerated revision 2026-11-29); not integrated into production input directories")
  nc_close(nc)
  nr <- nc_open(dest); Y <- ncvar_get(nr, vn); nc_close(nr)
  rec[[v]] <- data.table(variable = v, file = dest, bytes = file.size(dest), sha256 = digest(dest, algo = "sha256", file = TRUE), dims = paste(dim(Y), collapse = "x"),
                         same_dims_as_WP01A4 = identical(dim(Y), dim(X0)), reread_max_abs_vs_amon = max(abs(Y - X)), max_abs_vs_WP01A4_excl_dec2014 = max(abs(Y[, , -420] - X0[, , -420])),
                         max_abs_vs_WP01A4_dec2014 = max(abs(Y[, , 420] - X0[, , 420])), nonfinite = sum(!is.finite(Y)), units = vu)
}
R <- rbindlist(rec); fwrite(R, file.path(RES, "C5_candidate_input_files.csv")); print(R)
