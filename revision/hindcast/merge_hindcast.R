# Merge per-model D-017 hindcast outputs (by_model/<model>/<variant>/) into ensemble tables, recomputing the summaries with the unchanged
# summarise_hindcast(). Multi-model summary = per-model metrics plus the across-model median and range (models weighted equally).
# Usage: Rscript merge_hindcast.R <hindcast_root> <out_dir> [variant=primary]
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(trailingOnly = TRUE); HR <- a[1]; OUT <- a[2]; VAR <- if (length(a) > 2) a[3] else "primary"; dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))); CALY <- 1986:2005; EVALY <- 2006:2014
src <- readLines(file.path(here, "hindcast_lib.R")); i <- grep("^summarise_hindcast <- ", src); eval(parse(text = src[i:length(src)]))
md <- list.dirs(file.path(HR, "by_model"), recursive = FALSE); md <- md[file.exists(file.path(md, "COMPLETE"))]
rd <- function(f) rbindlist(lapply(file.path(md, VAR, f), function(x) if (file.exists(x)) fread(x)), fill = TRUE)
E <- rd("H_errors_by_model_variable_support_prediction_month_year.csv"); S <- summarise_hindcast(E)
fwrite(E, file.path(OUT, "H_errors_all_models.csv")); fwrite(S$overall, file.path(OUT, "H_metrics_overall_all_models.csv")); fwrite(S$seasonal, file.path(OUT, "H_metrics_seasonal_all_models.csv"))
fwrite(S$relative, file.path(OUT, "H_relative_changes_all_models.csv")); fwrite(rd("H_qc_counts.csv"), file.path(OUT, "H_qc_counts_all_models.csv")); fwrite(rd("H_change_diagnostic_250m.csv"), file.path(OUT, "H_change_diagnostic_all_models.csv"))
ens <- S$relative[, .(models = .N, mae_change_vs_raw_pct_median = median(mae_change_adjusted_vs_raw_pct, na.rm = TRUE), mae_change_vs_raw_pct_min = min(mae_change_adjusted_vs_raw_pct, na.rm = TRUE),
  mae_change_vs_raw_pct_max = max(mae_change_adjusted_vs_raw_pct, na.rm = TRUE), skill_vs_benchmark_median = median(mae_skill_adjusted_vs_benchmark, na.rm = TRUE),
  skill_vs_benchmark_min = min(mae_skill_adjusted_vs_benchmark, na.rm = TRUE), skill_vs_benchmark_max = max(mae_skill_adjusted_vs_benchmark, na.rm = TRUE),
  models_with_positive_skill_vs_benchmark = sum(mae_skill_adjusted_vs_benchmark > 0, na.rm = TRUE)), by = .(variable, support)]
fwrite(ens, file.path(OUT, "H_ensemble_summary.csv"))
writeLines(c(sprintf("D-017 hindcast (%s): calibration %d-%d, evaluation %d-%d; models complete: %d (%s)", VAR, min(CALY), max(CALY), min(EVALY), max(EVALY), length(md), paste(basename(md), collapse = ", ")),
  "mae_change_vs_raw_pct < 0: adjustment reduces MAE relative to the raw GCM. skill_vs_benchmark = 1 - MAE(adjusted)/MAE(observed calibration climatology);",
  "negative skill means the adjusted series is LESS accurate than the observed 1986-2005 calibration climatology. Improvement over raw GCMs is not superiority over the benchmark.",
  paste("Generated", format(Sys.time()))), file.path(OUT, "H_README.txt")); print(ens)
