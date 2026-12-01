# WP01 final hindcast implementation (D-017; protocol WP02-A6 W1-W10) - H-250 and H-GCM. Candidate implementation; complete 16-model execution
# requires separate owner approval. Writes only to the configured output directory; inputs are read-only.
#   Calibration 1986-2005; evaluation 2006-2014; calibration-only references (GCM Gbar_cal; observed OBS-R20); strict year-month matching.
#   QC (E1): temperature pairs - both excluded wherever observed Tmin > Tmax (one shared mask); precipitation valid obs retained; >= 15 of 20
#   valid calibration years per cell and calendar month; >= 50 % valid coverage of the Bhutan-covered area of each coarse cell; QC via masks only.
#   H-250: production pathway (prod_lib downscaling functions; pr D-019 ratio with 0.1 floors; tas additive) with Gbar_cal and OBS-R20; D-015 on
#   monthly 250 m pairs; raw = native value bilinearly interpolated; benchmark = OBS-R20; identical (cell, month) masks for all predictions.
#   GCM-cell support: bilinear projection to the GCM CRS, unweighted mean of projected fine cells whose centres fall in the cell (approved
#   within-cell method), cells with >= 30 % Bhutan cover; raw = native cell value; domain statistics weighted by Bhutan-covered area.
#   H-GCM: native support with the original monthly_delta_correct formulation (calibration-only), D-015 not applied.
suppressPackageStartupMessages({ library(terra); library(data.table) })
CALY <- 1986:2005; EVALY <- 2006:2014
obs_files <- c(pr = "<DATA_ROOT>/data/observation/nc_files/precip_3ds_monthly_198505202008.nc",
               tasmax = "<DATA_ROOT>/data/observation/nc_files/tmax_3ds_m_monthly_198505202008.nc",
               tasmin = "<DATA_ROOT>/data/observation/nc_files/tmin_3ds_tm_monthly_198505202008.nc")
obs_monthly <- function(v) { r <- rast(obs_files[[v]]); crs(r) <- "EPSG:5266"; ym <- format(time(r), "%Y-%m")   # known metadata fault: longlat label on EPSG:5266 coords
  if (anyDuplicated(ym)) stop("duplicate obs months"); list(r = r, ym = ym) }
layers_for <- function(O, years, m) { k <- match(sprintf("%d-%02d", years, m), O$ym); if (anyNA(k)) stop("missing obs month(s) for ", m); k }
# original H-GCM correction (hindcast_validation.R monthly_delta_correct), verbatim logic
mdc <- function(sim_cal, obs_cal, sim_val, v) { out <- rep(NA_real_, length(sim_val)); okc <- is.finite(sim_cal) & is.finite(obs_cal); okv <- is.finite(sim_val)
  if (sum(okc) < 3 || sum(okv) == 0) return(out); sm <- mean(sim_cal[okc]); om <- mean(obs_cal[okc]); if (!is.finite(sm) || !is.finite(om)) return(out)
  if (v == "pr") { if (sm <= 0) return(out); co <- om * sim_val[okv] / sm; co[co < 0] <- 0 } else co <- om + (sim_val[okv] - sm); out[okv] <- co; out }
# coarse-cell geometry: GCM window over the footprint; fine-cell centre -> coarse cell; Bhutan cover; >= 30 % cell set
coarse_geometry <- function(gcm_r, obs_tmpl) {
  fp <- which(!is.na(values(obs_tmpl[[1]], mat = FALSE))); xy <- xyFromCell(obs_tmpl, fp)
  ll <- project(vect(xy, crs = crs(obs_tmpl)), crs(gcm_r)); cc <- cellFromXY(gcm_r[[1]], crds(ll))
  win <- crop(gcm_r[[1]], ext(ll), snap = "out"); cw <- cellFromXY(win, crds(ll))
  area <- values(cellSize(win, unit = "m"), mat = FALSE); nfp <- tabulate(cw, ncell(win)); cover <- nfp * 62500 / area
  list(fp = fp, fine_coarse = cw, win = win, polys = as.polygons(win, aggregate = FALSE, values = FALSE), cover = cover, n_fp = nfp,
       keep = which(cover >= 0.30), weight = nfp * 62500, native_cell = cellFromXY(gcm_r[[1]], xyFromCell(win, 1:ncell(win)))) }
# approved within-cell aggregation of a 250 m vector (NA outside the valid mask)
to_coarse <- function(vals, obs_tmpl, G) to_coarse_mat(matrix(vals, ncol = 1), obs_tmpl, G)[, 1]
# same operator applied to many layers in ONE projection/extraction (linear per layer; identical results, far fewer passes)
# Batched multi-layer projection is used ONLY when every layer has the same NA mask: GDAL's multi-band warp treats heterogeneous per-layer
# masks differently at mask edges (verified: identical results for pr; up to 0.008 degC MAE differences for QC-masked temperatures).
# Layers with differing masks are therefore projected one by one, which is the approved per-layer method.
to_coarse_mat <- function(M, obs_tmpl, G) {
  one <- function(X) { r <- rast(obs_tmpl[[1]], nlyrs = ncol(X)); V <- matrix(NA_real_, ncell(r), ncol(X)); V[G$fp, ] <- X; values(r) <- V
    p <- project(r, crs(G$win), method = "bilinear"); as.matrix(extract(p, G$polys, fun = mean, na.rm = TRUE)[, -1, drop = FALSE]) }
  na <- is.na(M); same <- ncol(M) == 1 || all(na == na[, 1])
  if (same) one(M) else do.call(cbind, lapply(seq_len(ncol(M)), function(j) one(M[, j, drop = FALSE]))) }
wstats <- function(e, w) { k <- is.finite(e) & is.finite(w) & w > 0; if (!any(k)) return(c(n = 0, bias = NA, mae = NA, rmse = NA)); e <- e[k]; w <- w[k] / sum(w[k])
  c(n = sum(k), bias = sum(w * e), mae = sum(w * abs(e)), rmse = sqrt(sum(w * e^2))) }

# ---------------- one model: H-250 (+ aggregated support) for pr and the temperature pair; H-GCM native ----------------
run_hindcast_model <- function(cfg, model, opts, out) {
  ow <- function(x, f) fwrite(x, file.path(out, f), append = file.exists(file.path(out, f)))
  obs <- list(pr = obs_monthly("pr"), tasmax = obs_monthly("tasmax"), tasmin = obs_monthly("tasmin")); tmpl <- obs$pr$r[[1]]
  gcm <- lapply(c(pr = "pr", tasmax = "tasmax", tasmin = "tasmin"), function(v) { r <- rast(staged_input_path(cfg, model, v, "historical")); if (crs(r) == "") crs(r) <- "EPSG:4326"
    d <- make_monthly_dates("1980-01", nlyr(r)); list(r = r, ym = format(d, "%Y-%m")) })
  G <- coarse_geometry(gcm$pr$r, tmpl); fp <- G$fp
  QCrows <- list(); ERR <- list(); TS <- list(); CH <- list(); CELL <- list()
  for (m in opts$months) {
    kc <- lapply(obs, function(O) layers_for(O, CALY, m)); ke <- lapply(obs, function(O) layers_for(O, EVALY, m))
    Oc <- lapply(names(obs), function(v) values(obs[[v]]$r[[kc[[v]]]])[fp, , drop = FALSE]); names(Oc) <- names(obs)
    Oe <- lapply(names(obs), function(v) values(obs[[v]]$r[[ke[[v]]]])[fp, , drop = FALSE]); names(Oe) <- names(obs)
    # E1 QC through masks only: temperature pairs share one mask (exclude both where Tmin > Tmax)
    invc <- Oc$tasmin > Oc$tasmax; inve <- Oe$tasmin > Oe$tasmax
    if (opts$qc == "screened") { for (v in c("tasmax", "tasmin")) { Oc[[v]][invc %in% TRUE] <- NA; Oe[[v]][inve %in% TRUE] <- NA } }
    if (isTRUE(opts$whole_month_exclusion)) { badc <- colSums(invc, na.rm = TRUE) >= 1000; bade <- colSums(inve, na.rm = TRUE) >= 1000
      for (v in c("tasmax", "tasmin")) { Oc[[v]][, badc] <- NA; Oe[[v]][, bade] <- NA } }
    QCrows[[length(QCrows) + 1]] <- data.table(model = model, month = m, cal_inverted_cell_months = sum(invc, na.rm = TRUE), eval_inverted_cell_months = sum(inve, na.rm = TRUE))
    for (grp in list("pr", c("tasmax", "tasmin"))) {
      # calibration completeness (>= 15 of 20 years); for temperatures the shared mask makes it common to both variables
      calok <- Reduce(`&`, lapply(grp, function(v) rowSums(is.finite(Oc[[v]])) >= opts$min_cal_years))
      R20 <- lapply(grp, function(v) { x <- rowMeans(Oc[[v]], na.rm = TRUE); x[!calok] <- NA; x }); names(R20) <- grp
      AD <- list(); RAW <- list(); ADc <- list()
      for (v in grp) { gr <- gcm[[v]]; ic <- match(sprintf("%d-%02d", CALY, m), gr$ym); ie <- match(sprintf("%d-%02d", EVALY, m), gr$ym)
        if (anyNA(c(ic, ie))) stop("GCM months missing"); gbar <- mean(gr$r[[ic]])                     # Gbar_cal: calibration years only (asserted)
        obsR <- rast(tmpl); vv <- rep(NA_real_, ncell(tmpl)); vv[fp] <- R20[[v]]; values(obsR) <- vv
        mk <- function(idx) sapply(idx, function(i) { g <- gr$r[[i]]
          an <- if (v == "pr") clamp(g, lower = 0.1, values = TRUE) / clamp(gbar, lower = 0.1, values = TRUE) else g - gbar
          a <- project(an, tmpl, method = "bilinear"); d <- if (v == "pr") { z <- a * obsR; ifel(z < 0, 0, z) } else a + obsR; values(d, mat = FALSE)[fp] })
        AD[[v]] <- mk(ie); ADc[[v]] <- mk(ic)
        RAW[[v]] <- sapply(ie, function(i) values(project(gr$r[[i]], tmpl, method = "bilinear"), mat = FALSE)[fp]) }
      if (length(grp) == 2) for (j in seq_len(ncol(AD$tasmax))) { cc <- apply_d015(AD$tasmax[, j], AD$tasmin[, j], cfg); AD$tasmax[, j] <- cc$tx; AD$tasmin[, j] <- cc$tn }   # D-015 at monthly 250 m
      if (length(grp) == 2) for (j in seq_len(ncol(ADc$tasmax))) { cc <- apply_d015(ADc$tasmax[, j], ADc$tasmin[, j], cfg); ADc$tasmax[, j] <- cc$tx; ADc$tasmin[, j] <- cc$tn }
      for (v in grp) {
        # common mask: QC-valid obs, calibration-complete cell, all predictions finite (identical for raw / adjusted / benchmark)
        MSK <- is.finite(Oe[[v]]) & calok & is.finite(AD[[v]]) & is.finite(RAW[[v]]) & is.finite(R20[[v]])
        if (length(grp) == 2) MSK <- MSK & is.finite(Oe$tasmax) & is.finite(Oe$tasmin)
        BEN <- matrix(R20[[v]], length(fp), length(EVALY))
        for (pred in c("raw", "adjusted", "benchmark")) { P <- switch(pred, raw = RAW[[v]], adjusted = AD[[v]], benchmark = BEN); e <- (P - Oe[[v]]); e[!MSK] <- NA
          for (j in seq_along(EVALY)) { s <- wstats(e[, j], rep(1, length(fp)))
            ERR[[length(ERR) + 1]] <- data.table(model = model, variable = v, support = "250m", prediction = pred, year = EVALY[j], month = m, n = s["n"], bias = s["bias"], mae = s["mae"], rmse = s["rmse"],
                                                  pred_mean = mean(P[MSK[, j], j]), obs_mean = mean(Oe[[v]][MSK[, j], j])) } }
        # calibration-to-evaluation change diagnostic (same mask logic on the calibration side)
        MSKc <- is.finite(Oc[[v]]) & calok & is.finite(ADc[[v]])
        CH[[length(CH) + 1]] <- data.table(model = model, variable = v, support = "250m", month = m, obs_cal = mean(Oc[[v]][MSKc]), obs_eval = mean(Oe[[v]][MSK]),
                                           adj_cal = mean(ADc[[v]][MSKc]), adj_eval = mean(AD[[v]][MSK]))
        # GCM-cell support: aggregated truth / adjusted / benchmark on the same valid fine-cell mask; raw = native cell value; coverage rule
        msk <- function(X) { X[!MSK] <- NA; X }; OA <- to_coarse_mat(msk(Oe[[v]]), tmpl, G); AA <- to_coarse_mat(msk(AD[[v]]), tmpl, G); BA <- to_coarse_mat(msk(BEN), tmpl, G)
        for (j in seq_along(EVALY)) { mk <- MSK[, j]; nv <- tabulate(G$fine_coarse[mk], length(G$cover)); cov <- ifelse(G$n_fp > 0, nv / G$n_fp, 0)
          okc <- intersect(G$keep, which(cov >= opts$coverage))
          oa <- OA[, j]; aa <- AA[, j]; ba <- BA[, j]; ie <- match(sprintf("%d-%02d", EVALY[j], m), gcm[[v]]$ym); ra <- values(gcm[[v]]$r[[ie]], mat = FALSE)[G$native_cell]
          for (pred in c("raw", "adjusted", "benchmark")) { P <- switch(pred, raw = ra, adjusted = aa, benchmark = ba); e <- rep(NA_real_, length(oa)); e[okc] <- (P - oa)[okc]
            s <- wstats(e, G$weight); ERR[[length(ERR) + 1]] <- data.table(model = model, variable = v, support = "gcm_cell_aggregated", prediction = pred, year = EVALY[j], month = m,
              n = s["n"], bias = s["bias"], mae = s["mae"], rmse = s["rmse"], pred_mean = weighted.mean(P[okc], G$weight[okc]), obs_mean = weighted.mean(oa[okc], G$weight[okc]))
            CELL[[length(CELL) + 1]] <- data.table(model = model, variable = v, prediction = pred, year = EVALY[j], month = m, cell = okc, cover = G$cover[okc], err = e[okc]) } }
      }
    }
    # ---- H-GCM (native support): screened obs aggregated with the approved within-cell method + coverage rule; original adjustment; D-015 NOT applied
    for (v in names(obs)) { gr <- gcm[[v]]
      agg_series <- function(O) { X <- to_coarse_mat(O, tmpl, G)
        for (j in seq_len(ncol(O))) { nv <- tabulate(G$fine_coarse[is.finite(O[, j])], length(G$cover)); X[!(seq_len(nrow(X)) %in% G$keep) | nv / pmax(G$n_fp, 1) < opts$coverage, j] <- NA }; X }
      oc <- agg_series(Oc[[v]]); oe <- agg_series(Oe[[v]])
      gc <- sapply(match(sprintf("%d-%02d", CALY, m), gr$ym), function(i) values(gr$r[[i]], mat = FALSE)[G$native_cell])
      ge <- sapply(match(sprintf("%d-%02d", EVALY, m), gr$ym), function(i) values(gr$r[[i]], mat = FALSE)[G$native_cell])
      okcal <- rowSums(is.finite(oc)) >= opts$min_cal_years
      adj <- t(sapply(seq_len(nrow(ge)), function(i) if (okcal[i]) mdc(gc[i, ], oc[i, ], ge[i, ], v) else rep(NA_real_, ncol(ge))))
      ben <- matrix(ifelse(okcal, rowMeans(oc, na.rm = TRUE), NA), nrow(ge), ncol(ge))
      MS <- is.finite(oe) & is.finite(adj) & is.finite(ge) & is.finite(ben)
      for (pred in c("raw", "adjusted", "benchmark")) { P <- switch(pred, raw = ge, adjusted = adj, benchmark = ben)
        for (j in seq_along(EVALY)) { e <- ifelse(MS[, j], P[, j] - oe[, j], NA); s <- wstats(e, G$weight)
          ERR[[length(ERR) + 1]] <- data.table(model = model, variable = v, support = "H-GCM_native", prediction = pred, year = EVALY[j], month = m, n = s["n"], bias = s["bias"], mae = s["mae"],
            rmse = s["rmse"], pred_mean = weighted.mean(P[MS[, j], j], G$weight[MS[, j]]), obs_mean = weighted.mean(oe[MS[, j], j], G$weight[MS[, j]])) } } }
    cat(format(Sys.time(), "%H:%M:%S"), model, "month", m, "done\n")
  }
  list(qc = rbindlist(QCrows), err = rbindlist(ERR), change = rbindlist(CH), cell = rbindlist(CELL))
}
# ---------------- summary metrics (H1) ----------------
summarise_hindcast <- function(E) {
  E[, season := fcase(month %in% c(12, 1, 2), "DJF", month %in% 3:5, "MAM", month %in% 6:9, "JJAS", default = "ON")]
  agg <- function(D, by) D[, .(n = sum(n), bias = sum(bias * n) / sum(n), mae = sum(mae * n) / sum(n), rmse = sqrt(sum(rmse^2 * n) / sum(n))), by = by]
  overall <- agg(E, c("model", "variable", "support", "prediction")); seasonal <- agg(E, c("model", "variable", "support", "prediction", "season"))
  # seasonal-cycle correlation and deseasonalised anomaly correlation of domain-mean series
  sc <- E[, .(pred = mean(pred_mean), obs = mean(obs_mean)), by = .(model, variable, support, prediction, month)][, .(seasonal_cycle_r = if (.N >= 3) cor(pred, obs) else NA_real_), by = .(model, variable, support, prediction)]
  an <- E[, `:=`(pa = pred_mean - mean(pred_mean), oa = obs_mean - mean(obs_mean)), by = .(model, variable, support, prediction, month)][, .(deseasonalised_anomaly_r = cor(pa, oa)), by = .(model, variable, support, prediction)]
  ov <- Reduce(function(a, b) merge(a, b, by = c("model", "variable", "support", "prediction")), list(overall, sc, an))
  rel <- dcast(ov, model + variable + support ~ prediction, value.var = "mae")[, `:=`(mae_change_adjusted_vs_raw_pct = 100 * (adjusted / raw - 1), mae_skill_adjusted_vs_benchmark = 1 - adjusted / benchmark)]
  list(overall = ov, seasonal = seasonal, relative = rel)
}
