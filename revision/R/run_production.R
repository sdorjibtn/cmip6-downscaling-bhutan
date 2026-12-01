# D-012 consolidated production runner (v0.3; unchanged from v0.2 except version label). v0.2: --worker=<name> gives each parallel process its own ledger, log, timing, QC and temp files.
# Usage:
#   Rscript run_production.R --config=<json> --stage=<plan|stage_inputs|reference|pr|temperature|encode|vp|climatology|bioclim|qc|all>
#          [--models=A,B|all] [--experiments=historical,ssp126,...|all] [--years=2081:2100|all] [--windows=2081-2100|all]
#          [--root=<override revision_root, e.g. a pilot directory>] [--pilot] [--dry-run]
# Stage order for production: stage_inputs -> reference -> pr -> temperature -> encode -> vp -> climatology -> bioclim -> qc.
# Restart: re-running any command skips tasks whose outputs exist AND match their ledger SHA-256; stale *.part files are removed first.
args <- commandArgs(trailingOnly = TRUE)
opt <- list(config = NA, stage = "plan", models = "all", experiments = "all", years = "all", windows = "all", root = NA, pilot = FALSE, dry_run = FALSE, worker = "main")
for (a in args) { kv <- strsplit(sub("^--", "", a), "=", fixed = TRUE)[[1]]; k <- gsub("-", "_", kv[1]); opt[[k]] <- if (length(kv) > 1) kv[2] else TRUE }
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(here, "prod_lib.R"))
cfg <- load_config(opt$config, worker = opt$worker); if (!is.na(opt$root)) { cfg$revision_root <- opt$root; for (p in cfg$protected_roots) if (inside(cfg$revision_root, p)) pfail("root inside protected root") }
dir.create(cfg$revision_root, recursive = TRUE, showWarnings = FALSE)
ALLM <- sort(unique(cfg$manifest$model)); ALLX <- c("historical", "ssp126", "ssp245", "ssp370", "ssp585")
models <- if (opt$models == "all") ALLM else strsplit(opt$models, ",")[[1]]; exps <- if (opt$experiments == "all") ALLX else strsplit(opt$experiments, ",")[[1]]
stopifnot(all(models %in% ALLM), all(exps %in% ALLX))
if ("BCC-CSM2-MR" %in% models && !isTRUE(cfg$bcc_owner_confirmed) && !isTRUE(opt$pilot)) pfail("BCC-CSM2-MR is BLOCKED_PENDING_DECISION (condition C-1): set bcc_owner_confirmed after owner confirmation")
yrs_for <- function(e) { y <- nyears(e); if (opt$years == "all") y else { r <- eval(parse(text = opt$years)); intersect(y, r) } }
win_for <- function(e) { W <- if (e == "historical") list(c(1980, 2014)) else lapply(seq_len(nrow(cfg$climatology_windows$future)), function(i) cfg$climatology_windows$future[i, ])
  if (opt$windows != "all") { ww <- lapply(strsplit(strsplit(opt$windows, ",")[[1]], "-"), as.numeric); W <- Filter(function(w) any(vapply(ww, function(z) all(z == w), TRUE)), W) }; W }
LOG <- file.path(cfg$revision_root, "logs", sprintf("run_%s_%s_%s.log", opt$stage, cfg$worker, format(Sys.time(), "%Y%m%d_%H%M%S"))); guard(cfg, LOG)
lg <- function(...) { s <- paste0(format(Sys.time(), "%H:%M:%S "), ...); cat(s, "\n"); cat(s, "\n", file = LOG, append = TRUE) }
TF <- file.path(cfg$revision_root, "qc", sprintf("stage_timing_%s.csv", cfg$worker))
timing <- function(stage, n, t0) fwrite(data.table(worker = cfg$worker, models = paste(models, collapse = "+"), stage = stage, items = n, seconds = round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1), time = format(Sys.time())),
                                       guard(cfg, TF), append = file.exists(TF))
lg("candidate ", cfg$candidate_version, " | stage ", opt$stage, " | root ", cfg$revision_root, " | models ", paste(models, collapse = ","), " | exps ", paste(exps, collapse = ","), " | years ", opt$years,
   " | manifest ", substr(cfg$frozen_manifest_sha256, 1, 12), " verified | BCC source ", cfg$bcc_historical_source, if (isTRUE(opt$pilot)) " | PILOT" else "")
lg("stale partial files removed (this worker's models only): ", cleanup_partials(cfg, models))
stages <- if (opt$stage == "all") c("stage_inputs", "reference", "pr", "temperature", "encode", "vp", "climatology", "bioclim", "qc") else opt$stage
if (opt$stage == "plan" || isTRUE(opt$dry_run)) {
  P <- rbindlist(lapply(models, function(m) rbindlist(lapply(exps, function(e) rbindlist(lapply(c("pr", "tasmax", "tasmin"), function(v)
    data.table(model = m, experiment = e, variable = v, redownscale = redownscale_required(cfg, m, v, e), years = length(yrs_for(e)))))))))
  print(P[, .(streams = .N, annual_files = sum(years)), by = .(variable, redownscale)]); lg("plan only - nothing written"); quit(save = "no") }
for (st in stages) { t0 <- Sys.time(); n <- 0L
  if (st == "stage_inputs") for (m in models) for (e in exps) for (v in c("pr", "tasmax", "tasmin")) { r <- member_of(cfg, m, v, e)
    if (r$member_changed && !grepl("^REPLACE", r$monthly_action)) { stage_regenerated_input(cfg, m, v, e); n <- n + 1L; lg("staged ", v, " ", m, " ", e) } }
  if (st == "reference") for (m in models) for (v in c("pr", "tasmax", "tasmin")) if (any(vapply(exps, function(e) redownscale_required(cfg, m, v, e), TRUE))) { gcm_reference(cfg, m, v); n <- n + 1L; lg("reference ", v, " ", m) }
  if (st == "pr") for (m in models) for (e in exps) for (y in yrs_for(e)) { r <- process_pr_year(cfg, m, e, y); n <- n + 1L; if (y %% 10 == 0 || r$action != "REUSE_VERIFIED") lg("pr ", m, " ", e, " ", y, " ", r$action) }
  if (st == "temperature") for (m in models) for (e in exps) for (y in yrs_for(e)) { r <- process_temperature_year(cfg, m, e, y); n <- n + 1L; lg("temperature ", m, " ", e, " ", y, " ", r$action, " corrected ", r$n_corrected) }
  if (st == "encode") for (m in models) for (e in exps) { J <- rbindlist(lapply(yrs_for(e), function(y) rbindlist(lapply(c("pr", "tasmax", "tasmin"), function(v)
      data.table(var = v, src = final_float_source(cfg, v, m, e, y), dst = int16_path(cfg, v, m, e, y), task = paste("encode", v, m, e, y))))))
    k <- encode_batch(cfg, J); n <- n + nrow(J); lg("encode ", m, " ", e, ": ", nrow(J), " files (", k, " newly encoded)") }
  if (st == "vp") for (m in models) for (e in exps) { J <- rbindlist(lapply(yrs_for(e), function(y)
      data.table(var = "vp", src = vp_float_source(cfg, m, e, y), dst = int16_path(cfg, "vp", m, e, y), task = paste("encode vp", m, e, y))))
    k <- encode_batch(cfg, J); n <- n + nrow(J); lg("vp ", m, " ", e, ": ", nrow(J), " files (", k, " newly encoded)") }
  if (st %in% c("climatology", "bioclim")) { env <- load_make_bioclim(cfg); for (m in models) for (e in exps) for (w in win_for(e)) {
    if (st == "climatology") for (v in c("pr", "tasmax", "tasmin")) make_climatology(cfg, v, m, e, w) else make_bioclims(cfg, m, e, w, env); n <- n + 1L; lg(st, " ", m, " ", e, " ", paste(w, collapse = "-")) } }
  if (st == "qc") { obs <- list(pr = obs_normals(cfg, "pr"), tasmax = obs_normals(cfg, "tasmax"))
    fl <- list.files(file.path(cfg$revision_root, c("float", "int16")), "\\.tif$", recursive = TRUE, full.names = TRUE)
    fl <- fl[basename(dirname(fl)) %in% models & !grepl("[.]part[.]tif$", fl)]
    Q <-rbindlist(lapply(fl, function(f) { v <- basename(dirname(dirname(dirname(f)))); qc_file(cfg, f, v, basename(dirname(dirname(dirname(dirname(f))))), if (v == "pr") obs$pr else obs$tasmax) }))
    # decoded temperature pairs: no inversions / equalities after INT16
    tx <- grep("/int16/tasmax/", fl, value = TRUE); pair <- rbindlist(lapply(tx, function(f) { g <- sub("/tasmax/", "/tasmin/", sub("tasmax_", "tasmin_", f)); if (!file.exists(g)) return(NULL)
      a <- values(rast(f)); b <- values(rast(g)); ok <- !is.na(a) & !is.na(b); data.table(file = basename(f), decoded_inversions = sum(a[ok] < b[ok]), decoded_equalities = sum(a[ok] == b[ok])) }))
    fwrite(Q, guard(cfg, file.path(cfg$revision_root, "qc", sprintf("qc_files_%s.csv", cfg$worker)))); if (nrow(pair)) fwrite(pair, guard(cfg, file.path(cfg$revision_root, "qc", sprintf("qc_decoded_temperature_pairs_%s.csv", cfg$worker))))
    n <- nrow(Q); lg("qc files ", n, "; geometry fails ", sum(!Q$geometry_ok), "; footprint fails ", sum(!Q$finite_in_footprint), "; negatives ", sum(Q$negative_values, na.rm = TRUE),
                     "; decoded inversions ", sum(pair$decoded_inversions), "; equalities ", sum(pair$decoded_equalities)) }
  timing(st, n, t0); lg("stage ", st, " done: ", n, " items in ", round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1), " s") }
