# Beijing application: weekly ozone forecast from daily pollutant series. Resumable, one file per configuration.
# Usage: Rscript run_empirical_26_11_05.R <n_workers>
#
# Design fixed before any forecast was computed:
#   Response: log of the weekly mean of daily O3, weeks Monday to Sunday. m = 7.
#   Regressors: daily logs. Set own = O3 alone (N = 1). Set all = O3, NO2, PM2.5 (N = 3).
#   Lags: J = 55, that is the last eight weeks of daily values, counted back from the last day of the origin week.
#   Horizons: h = 1, 2, 4 weeks, by direct forecasts. Information ends on the Sunday of the origin week.
#   Window: rolling, 260 training rows. Everything, including the seasonal adjustment and the tuning, is redone at each origin
#   from data dated up to the origin only.
#   Seasonal adjustment: linear trend and two annual harmonics, fitted to each series on the window. All methods other than
#   the seasonal benchmark work on the anomalies, and the seasonal mean of the target week is added back to their forecasts.
#   Methods: Seasonal (zero anomaly), AR(1) on weekly anomalies, NL, NP, SI (own only), KRR, FNP, KN.
#   Filter: as in the simulation, training anomalies mean plus or minus five standard deviations.
#   Sensitivity: J = 27 at h = 1, and KN0, the same estimator without the one-standard-error rule, in every configuration.
suppressMessages(library(parallel))
args <- commandArgs(FALSE)
this <- dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
root <- dirname(dirname(this))
nw <- as.integer(commandArgs(TRUE)[1])
outdir <- file.path(dirname(this), "results", "raw_empirical_26_11_05"); dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
core <- file.path(root, "rebuild_26_11_04", "kn_midas_core_26_11_04.R"); multi <- file.path(this, "kn_midas_multi_26_11_05.R")
dataf <- file.path(this, "empirical_data_26_11_05.R"); csv <- file.path(root, "beijing-air-quality.csv")
source(dataf)
B <- load_beijing(csv)
PHI_GRID <- seq(-1.5, 1.5, by = 0.05)

emp_job <- function(o, h, sets, J, Ttrain, B, PHI_GRID) {
  m <- 7L; N <- length(sets)
  # row r has its lags ending on the Sunday of week r and its target in week r + h
  rows_tr <- (o - h - Ttrain + 1L):(o - h)
  if (min(rows_tr) < 1L || B$end_pos[min(rows_tr)] - J < 1L) return(NULL)
  rows <- c(rows_tr, o)
  first_pos <- B$end_pos[min(rows)] - J; last_pos <- B$end_pos[o]
  pos <- first_pos:last_pos
  dates <- B$date[pos]; d0 <- B$date[first_pos]
  Xd <- season_design(dates, d0)
  xs <- lapply(sets, function(s) { v <- B$lx[pos, s]; v - drop(Xd %*% qr.coef(qr(Xd), v)) })
  idx <- outer(B$end_pos[rows] - first_pos + 1L, 0:J, "-")
  idxs <- rep(list(idx), N)
  # weekly seasonal mean, fitted on the targets known at the origin
  wk_known <- (min(rows_tr) + h):o
  W_mid <- B$wk_end - 3L
  Yd <- season_design(W_mid[wk_known], d0)
  cf <- qr.coef(qr(Yd), B$y[wk_known])
  s_of <- function(w) drop(season_design(W_mid[w], d0) %*% cf)
  y_row_week <- B$y[rows] - s_of(rows)                 # anomaly of the origin-side week, for the AR(1)
  y_tr <- B$y[rows_tr + h] - s_of(rows_tr + h)          # anomaly of the target
  n <- length(y_tr); tr <- seq_len(n); te <- n + 1L
  target <- B$y[o + h]; s_target <- s_of(o + h)
  y_all <- c(y_tr, NA_real_)
  Xs <- lapply(xs, function(v) matrix(v[idx], n + 1L, J + 1L))
  Xs_tr <- lapply(Xs, function(X) X[tr, , drop = FALSE]); Xs_te <- lapply(Xs, function(X) X[te, , drop = FALSE])
  timed <- function(expr) { t0 <- proc.time()[["elapsed"]]; v <- tryCatch(expr, error = function(e) e); list(v = v, s = proc.time()[["elapsed"]] - t0) }
  fc <- list(); secs <- list()
  rec <- function(name, r, get) {
    secs[[name]] <<- r$s
    fc[[name]] <<- if (inherits(r$v, "error")) NA_real_ else get(r$v)
  }
  fc$seasonal <- mean(y_tr) * 0; secs$seasonal <- 0
  ar <- coef(lm(y_tr ~ y_row_week[tr])); fc$ar1 <- unname(ar[1L] + ar[2L] * y_row_week[te]); secs$ar1 <- 0
  rec("nl", timed(nl_multi_fit(y_tr, Xs_tr)), function(f) nl_multi_predict(f, Xs_te))
  rec("np", timed(np_multi_fit_cv(y_tr, do.call(cbind, Xs_tr), rep(J, N), m)), function(f) f$alpha + sum(do.call(cbind, Xs_te) * f$beta))
  if (N == 1L) rec("si", timed(si_fit(y_tr, Xs_tr[[1L]])), function(f) si_predict(f, Xs_te[[1L]]))
  Xk <- do.call(cbind, lapply(Xs, function(X) X / sd(as.vector(X[tr, ]))))
  rec("krr", timed(krr_fit_cv(c(y_tr, 0), Xk, tr, te, m)), function(f) f$pred)
  rec("fnp", timed(fnp_multi_run(y_tr, Xs_tr, m)), function(f) fnp_multi_predict(f, Xs_te))
  rk <- timed(kn_multi_fit_cv(y_all, xs, idxs, tr, m))
  rec("kn", rk, function(f) kn_multi_predict(f, lapply(idxs, function(z) z[te, , drop = FALSE])))
  # sensitivity fixed in advance: the same estimator with the best validation error in place of the one-standard-error rule
  rk0 <- timed(kn_multi_fit_cv(y_all, xs, idxs, tr, m, se_rule = FALSE))
  rec("kn0", rk0, function(f) kn_multi_predict(f, lapply(idxs, function(z) z[te, , drop = FALSE])))
  flagged <- vapply(fc, function(f) !is.finite(f) || abs(f - mean(y_tr)) > 5 * sd(y_tr), logical(1L))
  raw_fail <- vapply(fc, function(f) !is.finite(f), logical(1L))
  fc_f <- fc; fc_f[flagged] <- mean(y_tr)
  res <- data.frame(origin = o, target_week = o + h, target_date = B$wk_end[o + h], h = h, actual = target, seasonal_mean = s_target,
                    method = names(fc), forecast = s_target + unlist(fc_f), raw_forecast = s_target + unlist(fc), flagged = flagged, failed = raw_fail,
                    seconds = unlist(secs)[names(fc)], stringsAsFactors = FALSE)
  kn_info <- NULL
  if (!inherits(rk$v, "error")) {
    f <- rk$v
    kn_info <- list(origin = o, beta = f$beta, phi = lapply(seq_len(N), function(i) kn_multi_phi(f, i, PHI_GRID)), lam1 = f$lam1, lam2 = f$lam2, hm = f$hm, conv = f$conv,
                    iters = f$iters, sds = vapply(xs, sd, numeric(1L)))
  }
  kn0_info <- NULL
  if (!inherits(rk0$v, "error")) {
    f <- rk0$v
    kn0_info <- list(origin = o, beta = f$beta, phi = lapply(seq_len(N), function(i) kn_multi_phi(f, i, PHI_GRID)), lam1 = f$lam1, lam2 = f$lam2, hm = f$hm, conv = f$conv)
  }
  list(res = res, kn = kn_info, kn0 = kn0_info)
}

cfg <- rbind(expand.grid(set = c("own", "all"), h = c(1L, 2L, 4L), J = 55L, stringsAsFactors = FALSE),
             expand.grid(set = c("own", "all"), h = 1L, J = 27L, stringsAsFactors = FALSE))
sets_of <- list(own = "o3", all = c("o3", "no2", "pm25"))
Ttrain <- 260L
cl <- makeCluster(nw)
invisible(clusterExport(cl, c("core", "multi", "dataf", "emp_job")))
invisible(clusterEvalQ(cl, { source(core); source(multi); source(dataf); NULL }))
t_all <- Sys.time()
for (k in seq_len(nrow(cfg))) {
  cc <- cfg[k, ]
  f <- file.path(outdir, sprintf("emp_%s_h%d_J%d.rds", cc$set, cc$h, cc$J))
  if (file.exists(f)) next
  # all configurations share the target weeks of the shortest evaluation: first origin allows the longest lag and horizon
  first_target <- which(B$end_pos - 55L >= 1L)[1L] + 4L + Ttrain - 1L + 1L
  origins <- (first_target - cc$h):(length(B$y) - cc$h)
  t0 <- Sys.time()
  ans <- parLapplyLB(cl, origins, function(o, h, sets, J, Ttrain, B, PHI_GRID) {
    tryCatch(emp_job(o, h, sets, J, Ttrain, B, PHI_GRID), error = function(e) list(error = conditionMessage(e), origin = o))
  }, h = cc$h, sets = sets_of[[cc$set]], J = cc$J, Ttrain = Ttrain, B = B, PHI_GRID = PHI_GRID, chunk.size = 4L)
  saveRDS(list(cfg = cc, answers = ans), f)
  n_err <- sum(vapply(ans, function(z) !is.null(z$error), logical(1L)))
  cat(sprintf("%s %s h=%d J=%d: %d origins, %d errors, %.1f min\n", format(Sys.time(), "%H:%M:%S"), cc$set, cc$h, cc$J, length(origins), n_err,
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  flush.console()
}
stopCluster(cl)
cat("finished in", round(as.numeric(difftime(Sys.time(), t_all, units = "mins")), 1), "minutes\n")
