# WP01 final hindcast runner (D-017). Single command for the eventual complete execution (requires explicit owner approval):
#   Rscript run_hindcast.R --config=<D-012 candidate config with staged frozen-member inputs> --out=<dir> --models=all --months=1:12 --sensitivities --approved-full
# Representative tests: --models=MIROC6 --months=1,7 (no approval flag needed for <= 2 models).
# Primary analysis: screened QC, coverage 0.5, >= 15 calibration years. --sensitivities adds: unscreened; coverage 0.25 and 0.75; whole-month exclusion.
args <- commandArgs(trailingOnly = TRUE)
opt <- list(config = NA, out = NA, models = "MIROC6", months = "1:12", sensitivities = FALSE, approved_full = FALSE, worker = "hindcast", variants = "all")
for (a in args) { kv <- strsplit(sub("^--", "", a), "=", fixed = TRUE)[[1]]; opt[[gsub("-", "_", kv[1])]] <- if (length(kv) > 1) kv[2] else TRUE }
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(here, "..", "R", "prod_lib.R"))   # [release: path only]; source(file.path(here, "hindcast_lib.R"))
cfg <- load_config(opt$config, worker = opt$worker); models <- if (opt$models == "all") sort(unique(cfg$manifest$model)) else strsplit(opt$models, ",")[[1]]
if (length(models) > 2 && !isTRUE(opt$approved_full)) stop("complete hindcast execution requires explicit owner approval (--approved-full)")
if ("BCC-CSM2-MR" %in% models && !isTRUE(cfg$bcc_owner_confirmed)) stop("BCC-CSM2-MR pending condition C-1")
months <- eval(parse(text = opt$months)); dir.create(opt$out, recursive = TRUE, showWarnings = FALSE)
for (p in cfg$protected_roots) if (inside(opt$out, p)) stop("output inside protected root")
variants <- list(primary = list(qc = "screened", coverage = 0.5, whole_month_exclusion = FALSE))
if (isTRUE(opt$sensitivities)) variants <- c(variants, list(S1_unscreened = list(qc = "unscreened", coverage = 0.5, whole_month_exclusion = FALSE),
  S2_coverage_0.25 = list(qc = "screened", coverage = 0.25, whole_month_exclusion = FALSE), S2_coverage_0.75 = list(qc = "screened", coverage = 0.75, whole_month_exclusion = FALSE),
  S3_whole_month_exclusion = list(qc = "screened", coverage = 0.5, whole_month_exclusion = TRUE)))
if (opt$variants != "all") { vv <- strsplit(opt$variants, ",")[[1]]; if (!all(vv %in% names(variants))) stop("unknown variant"); variants <- variants[vv] }   # e.g. sensitivities only, after the primary run
writeLines(c(paste("D-017 hindcast run", format(Sys.time())), paste("config", opt$config, "manifest", cfg$frozen_manifest_sha256), paste("models", paste(models, collapse = ",")),
             paste("months", paste(months, collapse = ",")), paste("calibration", paste(range(CALY), collapse = "-"), "evaluation", paste(range(EVALY), collapse = "-")),
             "assert: calibration and evaluation years disjoint", capture.output(sessionInfo())), file.path(opt$out, "run_record.txt"))
stopifnot(length(intersect(CALY, EVALY)) == 0)
for (vn in names(variants)) { vo <- variants[[vn]]; vo$months <- months; vo$min_cal_years <- 15; od <- file.path(opt$out, vn); dir.create(od, showWarnings = FALSE)
  t0 <- Sys.time(); R <- lapply(models, function(m) run_hindcast_model(cfg, m, vo, od))
  E <- rbindlist(lapply(R, `[[`, "err")); fwrite(E, file.path(od, "H_errors_by_model_variable_support_prediction_month_year.csv"))
  fwrite(rbindlist(lapply(R, `[[`, "qc")), file.path(od, "H_qc_counts.csv")); fwrite(rbindlist(lapply(R, `[[`, "change")), file.path(od, "H_change_diagnostic_250m.csv"))
  fwrite(rbindlist(lapply(R, `[[`, "cell")), file.path(od, "H_per_cell_errors_gcm_support.csv"))
  S <- summarise_hindcast(E); fwrite(S$overall, file.path(od, "H_metrics_overall.csv")); fwrite(S$seasonal, file.path(od, "H_metrics_seasonal.csv")); fwrite(S$relative, file.path(od, "H_relative_changes.csv"))
  cat(vn, "done in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n"); print(S$relative) }
