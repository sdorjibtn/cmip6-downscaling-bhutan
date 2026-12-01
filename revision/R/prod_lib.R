# D-012 consolidated production library (v0.3 = v0.2 + staging cell-order FIX of 1 Dec 2026 + spatial-pattern guard; v0.2 = v0.1 + approved engineering changes: per-worker ledgers/logs/temp dirs for parallel
# production by model, cached reuse verification, persistent-process INT16 encoding with explicit WP08 metadata). v0.1: Reuses the approved, validated logic:
#   - modified delta change exactly as delta_downscaling.R (repository root) (compute_gcm_climatology,
#     compute_gcm_anomaly with pr floor 0.1 on numerator and denominator, bilinear terra::project to the 250 m EPSG:5266 normals,
#     reconstruction; pr negatives -> 0); reference 1986-2014 from the HISTORICAL monthly file of the same model and variable (D-013)
#   - daily -> monthly aggregation exactly as the production convention verified in WP01-A3 (pr: x86400 summed, negatives -> 0; tas: K-273.15 mean)
#   - D-015 C_min_0.2 once on float temperature pairs, before climatologies and encoding
#   - INT16 encoding of pr/tas exactly as the existing reduce_file_size.R (terra round(r*scale), INT2S, same GDAL options)
#   - vapour pressure: verified float reuse + the GDAL encoder of vp_production_candidate_v0.1 (D-003)
#   - climatologies: calendar-month mean over D-016 windows; BIO1-BIO19 via make_bioclim() loaded verbatim from the production bioclims.R (revision/R/bioclims_production.R)
# Writes ONLY under cfg$revision_root (guarded); every output is written to <file>.part then renamed; a ledger enables restart.
suppressPackageStartupMessages({ library(terra); library(data.table); library(jsonlite); library(digest); library(ncdf4) })
pfail <- function(...) stop(paste0("[d012-candidate] ", ...), call. = FALSE)
norm <- function(p) tolower(gsub("\\\\", "/", normalizePath(p, winslash = "/", mustWork = FALSE)))
sha <- function(f) digest(f, algo = "sha256", file = TRUE)
inside <- function(p, root) { p <- norm(p); r <- sub("/+$", "", norm(root)); p == r || startsWith(p, paste0(r, "/")) }   # path-component aware containment
nyears <- function(e) if (e == "historical") 1980:2014 else 2015:2100

# ---------------- configuration, manifest enforcement, output protection ----------------
load_config <- function(path, worker = NULL) {
  cfg <- fromJSON(path, simplifyVector = TRUE)
  if (sha(cfg$frozen_manifest) != cfg$frozen_manifest_sha256) pfail("frozen manifest checksum mismatch - refusing to run")
  cfg$manifest <- fread(cfg$frozen_manifest)
  if (nrow(cfg$manifest) != 240) pfail("manifest must have 240 rows")
  for (p in cfg$protected_roots) if (inside(cfg$revision_root, p)) pfail("revision_root lies inside a protected root: ", p)
  cfg$worker <- worker %||% "main"; if (!grepl("^[A-Za-z0-9_-]+$", cfg$worker)) pfail("invalid worker name")
  dir.create(cfg$revision_root, recursive = TRUE, showWarnings = FALSE); td <- file.path(cfg$terra_tempdir, cfg$worker); dir.create(td, recursive = TRUE, showWarnings = FALSE)
  terraOptions(tempdir = td, progress = 0, memfrac = cfg$terra_memfrac %||% 0.6)                        # own temporary directory per worker
  .LED$rows <- NULL; .LED$root <- NULL; .VC$tab <- NULL
  cfg
}
guard <- function(cfg, path) {
  for (r in cfg$protected_roots) if (inside(path, r)) pfail("REFUSED: output path inside protected root: ", path)
  if (!inside(path, cfg$revision_root)) pfail("REFUSED: output path outside revision_root: ", path)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE); invisible(path)
}
member_of <- function(cfg, model, var, exp) { M <- cfg$manifest; ii <- which(M$model == model & M$variable == var & M$experiment == exp); r <- M[ii]; if (nrow(r) != 1) pfail("manifest row missing"); r }

# ---------------- ledger (restart / recovery) ----------------
# v0.2: one ledger file per worker (state/ledger_<worker>.csv; no two processes ever append to the same file); all ledgers are read once per
# process and kept in memory (workers own disjoint models, so entries written by other workers after start-up are never needed by this one).
.LED <- new.env(); .VC <- new.env(); .BL <- new.env()
ledger_file <- function(cfg) file.path(cfg$revision_root, "state", sprintf("ledger_%s.csv", cfg$worker))
ledger_empty <- function() data.table(task = character(), output = character(), sha256 = character(), seconds = character(), time = character())
ledger_read <- function(cfg) {
  if (is.null(.LED$rows) || !identical(.LED$root, cfg$revision_root)) {
    fs <- list.files(file.path(cfg$revision_root, "state"), "^ledger(_[A-Za-z0-9_-]+)?[.]csv$", full.names = TRUE)
    .LED$rows <- rbindlist(c(list(ledger_empty()), lapply(fs, fread, colClasses = "character")), use.names = TRUE); .LED$root <- cfg$revision_root }
  .LED$rows }
task_done <- function(cfg, task, outputs) {
  L0 <- ledger_read(cfg); ii <- which(L0$task == task); L <- L0[ii]
  if (!nrow(L) || !all(file.exists(outputs))) return(FALSE)
  rec <- setNames(L$sha256, L$output)
  all(vapply(outputs, function(o) !is.na(rec[o]) && rec[o] == sha(o), TRUE))       # verified, not merely present
}
ledger_add <- function(cfg, task, outputs, seconds) {
  f <- guard(cfg, ledger_file(cfg))
  row <- data.table(task = task, output = outputs, sha256 = vapply(outputs, sha, ""), seconds = as.character(round(seconds, 2)), time = format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
  fwrite(row, f, append = file.exists(f)); ledger_read(cfg); .LED$rows <- rbind(.LED$rows, row)
}
write_atomic <- function(cfg, r, dest, ...) {
  guard(cfg, dest); part <- sub("\\.tif$", ".part.tif", dest)
  if (file.exists(part)) file.remove(part)                                          # stale partial file from an interrupted run
  writeRaster(r, part, overwrite = TRUE, ...); if (file.exists(dest)) file.remove(dest); file.rename(part, dest); dest
}
# v0.2 fix (30 Nov 2026, during production): with parallel workers, only partial files belonging to THIS worker's models are removed
# (model directory component, or "_<model>_" / "_<model>.part" in the file name); models = NULL keeps the single-process behaviour.
cleanup_partials <- function(cfg, models = NULL) { p <- list.files(cfg$revision_root, "\\.part(\\.tif|\\.csv)?$", recursive = TRUE, full.names = TRUE)
  if (!is.null(models)) p <- p[vapply(p, function(f) any(vapply(models, function(m) grepl(paste0("/", m, "/"), f, fixed = TRUE) || grepl(paste0("_", m, "_"), basename(f), fixed = TRUE) ||
                                                                   grepl(paste0("_", m, ".part"), basename(f), fixed = TRUE), TRUE)), TRUE)]
  p <- p[!grepl("/state/jobs/|/qc/|/logs/", p)]
  if (length(p)) file.remove(p); length(p) }

# ---------------- observed normals ----------------
obs_normals <- function(cfg, var) { o <- rast(cfg$observed_normals[[var]]); if (crs(o) == "") crs(o) <- cfg$observed_normals_crs
  if (nlyr(o) != 12) pfail("normals must have 12 layers"); names(o) <- month.abb; o }

# ---------------- input staging ----------------
staged_input_path <- function(cfg, model, var, exp) {
  m <- member_of(cfg, model, var, exp)
  if (!m$member_changed) return(sub(" \\(.*$", "", m$existing_monthly_file))          # retained verified production input (read-only)
  if (grepl("^REPLACE", m$monthly_action)) {                                          # BCC-CSM2-MR historical (condition C-1)
    src <- cfg$bcc_historical_sources[[cfg$bcc_historical_source]]
    return(file.path(src, sprintf("%s_mon_%s_historical_r1i1p1f1_1980-2014.nc", var, model))) }
  file.path(cfg$revision_root, "inputs", "gcm_monthly_staged", sprintf("%s_mon_%s_%s_%s_%s.tif", var, model, exp, m$selected_member, if (exp == "historical") "1980-2014" else "2015-2100"))
}
# regenerate a member-changed monthly input from the multi-member daily file (member selected by LABEL), on the geometry of the existing monthly file
stage_regenerated_input <- function(cfg, model, var, exp) {
  m <- member_of(cfg, model, var, exp); dest <- staged_input_path(cfg, model, var, exp); task <- paste("stage", model, var, exp)
  if (task_done(cfg, task, dest)) return(invisible(dest)); t0 <- Sys.time()
  nc <- nc_open(m$input_path_daily); on.exit(nc_close(nc))
  dn <- vapply(nc$var[[var]]$dim, function(d) d$name, ""); dl <- vapply(nc$var[[var]]$dim, function(d) d$len, 0)
  mems <- as.character(ncvar_get(nc, "member_id")); k <- which(mems == m$selected_member); if (length(k) != 1) pfail("member label not found once: ", m$selected_member)
  st <- rep(1, length(dn)); cn <- dl; st[dn == "member_id"] <- k; cn[dn == "member_id"] <- 1
  x <- ncvar_get(nc, var, start = st, count = cn, collapse_degen = FALSE); dim(x) <- cn
  fv <- ncatt_get(nc, var, "_FillValue"); if (isTRUE(fv$hasatt)) x[x == fv$value] <- NA; x[abs(x) > 1e19] <- NA
  keep <- dn %in% c("lon", "lat", "time"); x <- array(x, cn[keep]); x <- aperm(x, match(c("lon", "lat", "time"), dn[keep]))
  source(file.path(cfg$code_dir, "R", "parse_nc_time.R"), local = TRUE)   # verbatim parse_nc_time() of the production converter [release: path only]
  dates <- parse_nc_time(ncvar_get(nc, "time"), ncatt_get(nc, "time", "units")$value, ncatt_get(nc, "time", "calendar")$value)
  lon <- as.numeric(ncvar_get(nc, "lon")); lat <- as.numeric(ncvar_get(nc, "lat"))
  ym <- format(dates, "%Y-%m"); uym <- sort(unique(ym)); g <- match(ym, uym)
  exp_n <- if (exp == "historical") 420 else 1032; if (length(uym) != exp_n) pfail("incomplete months: ", length(uym))
  M <- array(NA_real_, c(length(lon), length(lat), length(uym)))
  for (j in seq_along(uym)) { sl <- x[, , g == j, drop = FALSE]
    if (var == "pr") { s <- apply(sl * 86400, 1:2, sum, na.rm = TRUE); s[s < 0] <- 0; M[, , j] <- s } else M[, , j] <- apply(sl - 273.15, 1:2, mean, na.rm = TRUE) }
  if (any(!is.finite(M))) pfail("non-finite monthly values")
  tmpl <- rast(sub(" \\(.*$", "", m$existing_monthly_file))[[1]]                   # identical production geometry
  R <- rast(tmpl, nlyrs = exp_n); xc <- xFromCol(tmpl, 1:ncol(tmpl)); yc <- yFromRow(tmpl, 1:nrow(tmpl))
  ix <- vapply(xc, function(v) { i <- which.min(abs(lon - v)); if (abs(lon[i] - v) > 0.01) pfail("lon mismatch"); i }, 1L)
  iy <- vapply(yc, function(v) { i <- which.min(abs(lat - v)); if (abs(lat[i] - v) > 0.01) pfail("lat mismatch"); i }, 1L)
  # v0.3 FIX (1 Dec 2026): terra cell order is row-major (row = latitude from the top, column = longitude). M[ix, iy, j] is a [lon, lat] matrix,
  # so as.vector() (longitude varying fastest within each latitude row) gives the correct order. v0.1/v0.2 used as.vector(t(...)), which transposed
  # the grid (cells written to the wrong positions); detected by final QC extremes and confirmed against the original-member inputs.
  V <- matrix(NA_real_, ncell(R), exp_n); for (j in seq_len(exp_n)) V[, j] <- as.vector(M[ix, iy, j])
  # independent guard: the climatological spatial pattern of the staged input must agree with the existing (original-member) monthly input
  ex <- rast(sub(" \\(.*$", "", m$existing_monthly_file)); if (nlyr(ex) == exp_n) {
    sp_r <- cor(rowMeans(V), rowMeans(values(ex)))
    if (!is.finite(sp_r) || sp_r < 0.9) pfail("staged input spatial pattern disagrees with the original-member input (r = ", round(sp_r, 3), "): ", model, " ", var, " ", exp) }
  values(R) <- V; names(R) <- paste0(var, "_", uym)
  write_atomic(cfg, R, dest, datatype = "FLT4S", gdal = c("COMPRESS=DEFLATE", "PREDICTOR=3"))
  ledger_add(cfg, task, dest, as.numeric(difftime(Sys.time(), t0, units = "secs"))); invisible(dest)
}

# ---------------- reference climatology (computed ONCE per model-variable) ----------------
reference_path <- function(cfg, model, var) file.path(cfg$revision_root, "reference", sprintf("%s_%s_gcm_reference_1986-2014.tif", var, model))
make_monthly_dates <- function(start_ym, n) seq.Date(as.Date(paste0(start_ym, "-01")), by = "month", length.out = n)
compute_gcm_climatology <- function(r_gcm, dates, y0, y1) {             # verbatim logic of delta_downscaling.R
  yrs <- as.integer(format(dates, "%Y")); idx <- which(yrs >= y0 & yrs <= y1); r_sub <- r_gcm[[idx]]; months <- format(dates[idx], "%m")
  clim <- rast(lapply(sprintf("%02d", 1:12), function(m) { mi <- which(months == m); if (!length(mi)) pfail("no layers for month ", m); mean(r_sub[[mi]], na.rm = TRUE) }))
  names(clim) <- month.abb; clim }
gcm_reference <- function(cfg, model, var) {
  dest <- reference_path(cfg, model, var); task <- paste("reference", model, var)
  if (task_done(cfg, task, dest)) return(rast(dest)); t0 <- Sys.time()
  r <- rast(staged_input_path(cfg, model, var, "historical")); if (nlyr(r) != 420) pfail("historical input must have 420 layers")
  clim <- compute_gcm_climatology(r, make_monthly_dates("1980-01", 420), cfg$periods$reference[1], cfg$periods$reference[2])
  write_atomic(cfg, clim, dest, datatype = "FLT8S"); ledger_add(cfg, task, dest, as.numeric(difftime(Sys.time(), t0, units = "secs"))); rast(dest)
}

# ---------------- downscaling of one model-variable-experiment-year (in memory) ----------------
downscale_year <- function(cfg, model, var, exp, year, ref = gcm_reference(cfg, model, var), obs = obs_normals(cfg, var)) {
  r <- rast(staged_input_path(cfg, model, var, exp)); if (crs(r) == "") crs(r) <- "EPSG:4326"
  dates <- make_monthly_dates(if (exp == "historical") "1980-01" else "2015-01", nlyr(r)); idx <- which(as.integer(format(dates, "%Y")) == year)
  if (length(idx) != 12) pfail("year not complete in input: ", year)
  out <- vector("list", 12)
  for (k in seq_along(idx)) { i <- idx[k]; m <- as.integer(format(dates[i], "%m")); cl <- ref[[m]]
    anom <- if (var == "pr") clamp(r[[i]], lower = cfg$pr_floor_mm, values = TRUE) / clamp(cl, lower = cfg$pr_floor_mm, values = TRUE) else r[[i]] - cl
    a_hr <- project(anom, obs[[m]], method = "bilinear")
    ds <- if (var == "pr") { d <- a_hr * obs[[m]]; ifel(d < 0, 0, d) } else a_hr + obs[[m]]
    out[[k]] <- ds }
  s <- rast(out); names(s) <- paste0(var, "_", year, "_", sprintf("%02d", 1:12)); s
}
float_name <- function(var, model, exp, year) sprintf("%s_%s_%s_%s_%d.tif", var, model, exp, if (exp == "historical") "1980-2014" else "2015-2100", year)
final_float_path <- function(cfg, var, model, exp, year) file.path(cfg$revision_root, "float", var, exp, model, float_name(var, model, exp, year))
existing_float_path <- function(cfg, var, model, exp, year) file.path(cfg$existing_float_root, var, exp, model, float_name(var, model, exp, year))
# v0.2 cached reuse verification (owner-approved engineering change). A reused file is hashed in full and compared with the pre-production
# baseline SHA-256 the first time a worker reads it; the result is cached (state/reuse_verified_<worker>.csv) against the file's identity
# (path, baseline SHA-256, size, modification time). Later reads by the same worker re-verify the identity (size + mtime + baseline entry)
# instead of re-hashing; any change of size or mtime forces a full re-hash. Files under protected roots are never written.
reuse_cache_file <- function(cfg) file.path(cfg$revision_root, "state", sprintf("reuse_verified_%s.csv", cfg$worker))
baseline_sha <- function(cfg, var, model, exp, file) {
  b <- cfg$reuse_checksum_baselines[[var]]; if (is.null(b) || !file.exists(b)) pfail("no reuse checksum baseline for ", var)
  if (is.null(.BL[[var]])) { B <- fread(b); .BL[[var]] <- setNames(B$sha256, paste(B$model, B$experiment, B$file)) }
  .BL[[var]][paste(model, exp, file)] }
reuse_verified <- function(cfg, var, model, exp, year) {                       # integrity check against the pre-production checksum baseline
  f <- existing_float_path(cfg, var, model, exp, year); h <- baseline_sha(cfg, var, model, exp, basename(f))
  if (length(h) != 1 || is.na(h)) pfail("REUSE INTEGRITY FAILURE (no baseline entry): ", f)
  if (is.null(.VC$tab)) { cf <- reuse_cache_file(cfg); .VC$tab <- if (file.exists(cf)) fread(cf, colClasses = "character") else data.table(path = character(), sha256 = character(), size = character(), mtime = character(), verified = character()) }
  fi <- file.info(f); sz <- as.character(fi$size); mt <- format(as.numeric(fi$mtime), digits = 15)
  k <- which(.VC$tab$path == f & .VC$tab$sha256 == h & .VC$tab$size == sz & .VC$tab$mtime == mt)
  if (length(k)) return(f)                                                      # identity unchanged since the full verification
  if (h != sha(f)) pfail("REUSE INTEGRITY FAILURE: ", f)
  row <- data.table(path = f, sha256 = h, size = sz, mtime = mt, verified = format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
  cf <- guard(cfg, reuse_cache_file(cfg)); fwrite(row, cf, append = file.exists(cf)); .VC$tab <- rbind(.VC$tab, row); f }
redownscale_required <- function(cfg, model, var, exp) { m <- member_of(cfg, model, var, exp); h <- member_of(cfg, model, var, "historical"); m$member_changed || h$member_changed }

# ---------------- precipitation stream-year ----------------
process_pr_year <- function(cfg, model, exp, year) {
  dest <- final_float_path(cfg, "pr", model, exp, year); task <- paste("pr", model, exp, year)
  if (!redownscale_required(cfg, model, "pr", exp)) return(list(path = reuse_verified(cfg, "pr", model, exp, year), action = "REUSE_VERIFIED"))
  if (task_done(cfg, task, dest)) return(list(path = dest, action = "REDOWNSCALE (restart: verified existing output)")); t0 <- Sys.time()
  s <- downscale_year(cfg, model, "pr", exp, year)
  if (min(global(s, "min", na.rm = TRUE)[[1]]) < 0) pfail("negative pr")
  write_atomic(cfg, s, dest, gdal = cfg$float_gdal_options); ledger_add(cfg, task, dest, as.numeric(difftime(Sys.time(), t0, units = "secs")))
  list(path = dest, action = "REDOWNSCALE")
}

# ---------------- temperature pair-year: (re-downscale | verified reuse) -> D-015 once -> final float ----------------
apply_d015 <- function(tx, tn, cfg) {                                         # C_min_0.2 (D-015 s.1); tx, tn: numeric vectors
  d <- tx - tn; i <- which(d < cfg$d015$threshold_degC); M <- (tx[i] + tn[i]) / 2
  tx[i] <- M + cfg$d015$half_separation_degC; tn[i] <- M - cfg$d015$half_separation_degC; list(tx = tx, tn = tn, n = length(i), idx = i)
}
process_temperature_year <- function(cfg, model, exp, year) {
  dx <- final_float_path(cfg, "tasmax", model, exp, year); dn <- final_float_path(cfg, "tasmin", model, exp, year); task <- paste("temperature", model, exp, year)
  if (task_done(cfg, task, c(dx, dn))) return(list(paths = c(dx, dn), action = "restart: verified existing outputs", n_corrected = NA)); t0 <- Sys.time()
  redo <- redownscale_required(cfg, model, "tasmax", exp)
  if (redo) { X <- downscale_year(cfg, model, "tasmax", exp, year); N <- downscale_year(cfg, model, "tasmin", exp, year); act <- "REDOWNSCALE_THEN_TEMPERATURE_CORRECTION" }
  else { X <- rast(reuse_verified(cfg, "tasmax", model, exp, year)); N <- rast(reuse_verified(cfg, "tasmin", model, exp, year)); act <- "REUSE_THEN_TEMPERATURE_CORRECTION" }
  vx <- values(X); vn <- values(N); ncorr <- 0L
  for (j in 1:12) { c <- apply_d015(vx[, j], vn[, j], cfg); vx[, j] <- c$tx; vn[, j] <- c$tn; ncorr <- ncorr + c$n }
  if (!identical(is.na(vx), is.na(values(X))) || !identical(is.na(vn), is.na(values(N)))) pfail("D-015 changed the NA mask")
  X2 <- rast(X); values(X2) <- vx; names(X2) <- names(X); N2 <- rast(N); values(N2) <- vn; names(N2) <- names(N)
  write_atomic(cfg, X2, dx, gdal = cfg$float_gdal_options); write_atomic(cfg, N2, dn, gdal = cfg$float_gdal_options)
  rx <- values(rast(dx)); rn <- values(rast(dn)); ok <- !is.na(rx)
  if (any(rx[ok] - rn[ok] < cfg$d015$threshold_degC - cfg$d015$verification_tolerance_degC)) pfail("D-015 verification failed after storage")
  ledger_add(cfg, task, c(dx, dn), as.numeric(difftime(Sys.time(), t0, units = "secs")))
  fwrite(data.table(model = model, experiment = exp, year = year, action = act, n_corrected_cell_months = ncorr), { fq <- guard(cfg, file.path(cfg$revision_root, "qc", sprintf("d015_counts_%s.csv", cfg$worker))); fq }, append = file.exists(file.path(cfg$revision_root, "qc", sprintf("d015_counts_%s.csv", cfg$worker))))
  list(paths = c(dx, dn), action = act, n_corrected = ncorr)
}

# ---------------- encoding ----------------
int16_path <- function(cfg, var, model, exp, year) file.path(cfg$revision_root, "int16", var, exp, model, float_name(var, model, exp, year))
# v0.2: persistent-process encoder (python/encode_int16_batch.py; WP08 metadata: scale/offset/unit/NoData). Stored integers for pr/tasmax/tasmin are
# identical to the existing reduce_file_size.R convention (terra round = half away from zero); vp as the D-003 encoder (identical rule, see script).
vp_float_source <- function(cfg, model, exp, year) {                          # D-003: verified existing vp float (reused)
  src <- file.path(cfg$existing_vp_float_root, exp, model, sprintf("vp_%s_%s_%s_%d.tif", model, exp, if (exp == "historical") "1980-2014" else "2015-2100", year))
  if (!file.exists(src)) { alt <- list.files(file.path(cfg$existing_vp_float_root, exp, model), paste0("_", year, "[.]tif$"), full.names = TRUE); if (length(alt) != 1) pfail("vp float not found: ", model, " ", exp, " ", year); src <- alt }
  src }
encoder_script <- function(cfg) file.path(cfg$code_dir, "python", "encode_int16_batch.py")   # [release: path only]
encode_batch <- function(cfg, J) {                                            # J: data.table(var, src, dst, task)
  if (!nrow(J)) return(0L)
  keep <- !vapply(seq_len(nrow(J)), function(i) task_done(cfg, J$task[i], J$dst[i]), TRUE); J <- J[keep]; if (!nrow(J)) return(0L)
  for (d in J$dst) { guard(cfg, d); if (file.exists(d)) file.remove(d) }      # not ledger-verified -> regenerate
  jf <- guard(cfg, file.path(cfg$revision_root, "state", "jobs", sprintf("jobs_%s_%s.csv", cfg$worker, format(Sys.time(), "%Y%m%d_%H%M%OS3"))))
  fwrite(J[, .(var, src, dst)], jf); t0 <- Sys.time()
  out <- suppressWarnings(system2(cfg$qgis_python, c(shQuote(encoder_script(cfg)), shQuote(jf)), stdout = TRUE, stderr = FALSE))
  sec <- as.numeric(difftime(Sys.time(), t0, units = "secs")) / nrow(J)
  R <- rbindlist(lapply(grep("^[{]", out, value = TRUE), function(l) as.data.table(jsonlite::fromJSON(l)[c("dst", "status")])), fill = TRUE)
  ok <- J$dst %in% R$dst[R$status == "PASS"]
  for (i in which(ok)) ledger_add(cfg, J$task[i], J$dst[i], sec)
  if (any(!ok)) pfail("encoder failures: ", sum(!ok), " of ", nrow(J), " | ", paste(head(grep('"FAIL"', out, value = TRUE), 3), collapse = " "))
  nrow(J) }
encode_pr_tas <- function(cfg, var, model, exp, year, src) {
  dest <- int16_path(cfg, var, model, exp, year); encode_batch(cfg, data.table(var = var, src = src, dst = dest, task = paste("encode", var, model, exp, year))); dest }
encode_vp <- function(cfg, model, exp, year) {
  dest <- int16_path(cfg, "vp", model, exp, year); encode_batch(cfg, data.table(var = "vp", src = vp_float_source(cfg, model, exp, year), dst = dest, task = paste("encode vp", model, exp, year))); dest }

# ---------------- climatologies and BIO1-BIO19 (D-016) ----------------
clim_name <- function(var, model, exp, w) if (exp == "historical") sprintf("%s_historical_climatology_%s.tif", var, model) else sprintf("%s_%s_%d_%d_climatology_%s.tif", var, exp, w[1], w[2], model)
final_float_source <- function(cfg, var, model, exp, year) {                  # final float after re-downscaling / D-015, or verified reused pr
  f <- final_float_path(cfg, var, model, exp, year); if (file.exists(f)) return(f)
  if (var == "pr" && !redownscale_required(cfg, model, "pr", exp)) return(reuse_verified(cfg, "pr", model, exp, year))
  pfail("final float missing (run the pr/temperature stage first): ", f) }
make_climatology <- function(cfg, var, model, exp, w) {
  dest <- file.path(cfg$revision_root, "climatology", clim_name(var, model, exp, w)); task <- paste("climatology", var, model, exp, paste(w, collapse = "-"))
  if (task_done(cfg, task, dest)) return(rast(dest)); t0 <- Sys.time()
  yrs <- w[1]:w[2]; acc <- NULL
  for (y in yrs) { v <- values(rast(final_float_source(cfg, var, model, exp, y))); acc <- if (is.null(acc)) v else acc + v }
  tmpl <- rast(final_float_source(cfg, var, model, exp, yrs[1])); cl <- rast(tmpl); values(cl) <- acc / length(yrs); names(cl) <- month.abb
  write_atomic(cfg, cl, dest, gdal = cfg$float_gdal_options); ledger_add(cfg, task, dest, as.numeric(difftime(Sys.time(), t0, units = "secs"))); rast(dest)
}
load_make_bioclim <- function(cfg) {                                          # verbatim function definitions from the production script
  ex <- parse(cfg$production_bioclim_script); env <- new.env()
  for (e in ex) if (is.call(e) && identical(e[[1]], as.name("<-")) && as.character(e[[2]]) %in% c("extract_quarter", "make_bioclim")) eval(e, env)
  if (!exists("make_bioclim", env)) pfail("make_bioclim not found"); env
}
make_bioclims <- function(cfg, model, exp, w, env = load_make_bioclim(cfg)) {
  out_dir <- if (exp == "historical") file.path(cfg$revision_root, "bioclim", "historical", model) else file.path(cfg$revision_root, "bioclim", "future", exp, sprintf("%d-%d", w[1], w[2]), model)
  dests <- file.path(out_dir, paste0("bio", 1:19, ".tif")); task <- paste("bioclim", model, exp, paste(w, collapse = "-"))
  if (task_done(cfg, task, dests)) return(dests); t0 <- Sys.time()
  bio <- env$make_bioclim(make_climatology(cfg, "pr", model, exp, w), make_climatology(cfg, "tasmax", model, exp, w), make_climatology(cfg, "tasmin", model, exp, w))
  for (i in 1:19) write_atomic(cfg, bio[[i]], dests[i], wopt = list(gdal = c("COMPRESS=LZW")))
  ledger_add(cfg, task, dests, as.numeric(difftime(Sys.time(), t0, units = "secs"))); dests
}

# ---------------- QC of one final float / INT16 file ----------------
qc_file <- function(cfg, path, var, kind, obs = obs_normals(cfg, if (var == "vp") "tasmax" else var)) {
  r <- rast(path); fp <- !is.na(values(obs[[1]], mat = FALSE)); v <- values(r)
  data.table(file = path, var = var, kind = kind, layers = nlyr(r), geometry_ok = compareGeom(r, obs, stopOnError = FALSE, crs = TRUE),
             crs_epsg5266 = isTRUE(crs(r, describe = TRUE)$code == "5266") || grepl("DRUKREF", crs(r)), footprint_cells = sum(fp),
             finite_in_footprint = all(is.finite(v[fp, ])), na_outside = all(is.na(v[!fp, ])), min = min(v, na.rm = TRUE), max = max(v, na.rm = TRUE),
             negative_values = if (var %in% c("pr", "vp")) sum(v < 0, na.rm = TRUE) else NA_integer_,
             datatype = datatype(r)[1], scale = scoff(r)[1, 1], offset = scoff(r)[1, 2],
             encoding_ok = if (kind == "int16") all(datatype(r) == "INT2S") && all(scoff(r)[, 1] == c(pr = 1, tasmax = 0.1, tasmin = 0.1, vp = 0.1)[[var]]) && all(scoff(r)[, 2] == 0) else NA)
}
`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || is.na(a[1])) b else a
