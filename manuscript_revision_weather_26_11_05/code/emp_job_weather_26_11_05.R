# One forecast origin of the Beijing application, for any regressor set and for h = 0, 1, 2, 4.
# This is emp_job of run_empirical_26_11_05.R with three additions: h = 0, the low-frequency benchmark LF, and fitted functions stored on a
# grid in units of the standard deviation of each regressor, because the regressors now have different scales.
# For h >= 1 the forecasts of all methods other than LF are those of emp_job, which the unit tests check.
#
# Two arguments were added after the first run. methods, if not NULL, limits the slow methods to those named. scale_np = TRUE gives NP and FNP each
# regressor scaled to unit standard deviation on the training rows. Their penalty acts on coefficients, so with one penalty across regressors, and
# with the value that FNP takes from NP, the fit depends on the units of the regressors unless they are scaled. All other methods are free of the units.
emp_job_weather <- function(o, h, sets, J, Ttrain, B, Z_GRID, methods = NULL, scale_np = FALSE) {
  want <- function(me) is.null(methods) || me %in% methods
  m <- 7L; N <- length(sets); h0 <- max(h, 1L); same_week <- h == 0L
  # row r has its lags ending on the Sunday of week r and its target in week r + h
  rows_tr <- (o - h0 - Ttrain + 1L):(o - h0)
  if (min(rows_tr) - same_week < 1L || B$end_pos[min(rows_tr)] - J < 1L) return(NULL)
  rows <- c(rows_tr, o)
  first_pos <- B$end_pos[min(rows)] - J; last_pos <- B$end_pos[o]
  pos <- first_pos:last_pos
  dates <- B$date[pos]; d0 <- B$date[first_pos]
  Xd <- season_design(dates, d0)
  xs <- lapply(sets, function(s) { v <- B$lx[pos, s]; v - drop(Xd %*% qr.coef(qr(Xd), v)) })
  idx <- outer(B$end_pos[rows] - first_pos + 1L, 0:J, "-")
  idxs <- rep(list(idx), N)
  # weekly seasonal mean, fitted on the targets known at the origin. With h = 0 the target week itself is not known.
  wk_known <- (min(rows_tr) + h):(o - same_week)
  W_mid <- B$wk_end - 3L
  Yd <- season_design(W_mid[wk_known], d0)
  cf <- qr.coef(qr(Yd), B$y[wk_known])
  s_of <- function(w) drop(season_design(W_mid[w], d0) %*% cf)
  ar_week <- rows - same_week                           # week whose anomaly enters the AR(1): the origin week, or the week before with h = 0
  y_row_week <- B$y[ar_week] - s_of(ar_week)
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
  Zl <- do.call(cbind, lapply(Xs, function(X) rowMeans(X[, 1:7, drop = FALSE])))
  bl <- qr.coef(qr(cbind(1, Zl[tr, , drop = FALSE])), y_tr); fc$lf <- sum(c(1, Zl[te, ]) * bl); secs$lf <- 0
  # regressors for the methods with a penalty on coefficients
  Xp <- if (scale_np) lapply(Xs, function(X) X / sd(as.vector(X[tr, ]))) else Xs
  Xp_tr <- lapply(Xp, function(X) X[tr, , drop = FALSE]); Xp_te <- lapply(Xp, function(X) X[te, , drop = FALSE])
  if (want("nl")) rec("nl", timed(nl_multi_fit(y_tr, Xs_tr)), function(f) nl_multi_predict(f, Xs_te))
  if (want("np")) rec("np", timed(np_multi_fit_cv(y_tr, do.call(cbind, Xp_tr), rep(J, N), m)), function(f) f$alpha + sum(do.call(cbind, Xp_te) * f$beta))
  if (N == 1L && want("si")) rec("si", timed(si_fit(y_tr, Xs_tr[[1L]])), function(f) si_predict(f, Xs_te[[1L]]))
  Xk <- do.call(cbind, lapply(Xs, function(X) X / sd(as.vector(X[tr, ]))))
  if (want("krr")) rec("krr", timed(krr_fit_cv(c(y_tr, 0), Xk, tr, te, m)), function(f) f$pred)
  if (want("fnp")) rec("fnp", timed(fnp_multi_run(y_tr, Xp_tr, m)), function(f) fnp_multi_predict(f, Xp_te))
  rk <- list(v = simpleError("not run")); rk0 <- rk
  if (want("kn")) { rk <- timed(kn_multi_fit_cv(y_all, xs, idxs, tr, m)); rec("kn", rk, function(f) kn_multi_predict(f, lapply(idxs, function(z) z[te, , drop = FALSE]))) }
  # sensitivity fixed in advance: the same estimator with the best validation error in place of the one-standard-error rule
  if (want("kn0")) { rk0 <- timed(kn_multi_fit_cv(y_all, xs, idxs, tr, m, se_rule = FALSE)); rec("kn0", rk0, function(f) kn_multi_predict(f, lapply(idxs, function(z) z[te, , drop = FALSE]))) }
  flagged <- vapply(fc, function(f) !is.finite(f) || abs(f - mean(y_tr)) > 5 * sd(y_tr), logical(1L))
  raw_fail <- vapply(fc, function(f) !is.finite(f), logical(1L))
  fc_f <- fc; fc_f[flagged] <- mean(y_tr)
  res <- data.frame(origin = o, target_week = o + h, target_date = B$wk_end[o + h], h = h, actual = target, seasonal_mean = s_target,
                    method = names(fc), forecast = s_target + unlist(fc_f), raw_forecast = s_target + unlist(fc), flagged = flagged, failed = raw_fail,
                    seconds = unlist(secs)[names(fc)], stringsAsFactors = FALSE)
  sds <- vapply(xs, sd, numeric(1L))
  info <- function(f) {
    if (inherits(f, "error")) return(NULL)
    list(origin = o, beta = f$beta, phi = lapply(seq_len(N), function(i) kn_multi_phi(f, i, Z_GRID * sds[i])), lam1 = f$lam1, lam2 = f$lam2, hm = f$hm, conv = f$conv, iters = f$iters, sds = sds, sy = sd(y_tr))
  }
  list(res = res, kn = info(rk$v), kn0 = info(rk0$v))
}
