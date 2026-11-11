## One forecast origin of the Beijing application for the penalised surface model (concern M9(iv) of the review of 2026-11-10).
## Written on 2026-11-11, after all other results of the application had been seen. The model and its basis were fixed before any of
## its forecasts was computed, and they are stated here and in the ledger of the revision.
##
## Model. With N regressors and lags j = 0, ..., J, the anomaly of the target is regressed on
##     a + sum_i (J + 1)^{-1} sum_j s_i(x_{i,t,j}, j),
## where each s_i is a tensor product of two cubic regression splines with a penalty on each margin, fitted by restricted maximum
## likelihood with mgcv::gam. This is the model of the held-out simulation design (gam_surface in sim_extension_26_11_10.R), with one
## surface for each regressor. Each margin is invariant to the units of its regressor, so no scaling step is needed.
##
## Basis. mgcv does not fit a model with more coefficients than rows, and the training window has 260 rows. The marginal dimension k is
## therefore the largest integer, at most 10, with N k^2 + 1 <= 260. This gives k = 10, 9, 8, 7, 6 for N = 1, 3, 4, 5, 7, so the single
## regressor keeps the basis of the simulation.
##
## Data. The preparation of the rows, of the anomalies and of the seasonal mean is copied line by line from emp_job_weather_26_11_05.R.
## The job also recomputes the AR(1) and the LF forecasts, and summarise_emp_surface_26_11_11.R requires them to equal the stored ones
## exactly, which checks that the surface model sees the same rows as every other method. The filter on the forecasts is the same.
surface_k <- function(N, n_rows = 260L) max(which(N * (1:10)^2 + 1L <= n_rows))

surface_multi <- function(y_tr, Xs_tr, Xs_te, k) {
  N <- length(Xs_tr); J1 <- ncol(Xs_tr[[1L]])
  mk <- function(Xl) {
    n <- nrow(Xl[[1L]])
    d <- list(L = matrix(0:(J1 - 1L), n, J1, byrow = TRUE), W = matrix(1 / J1, n, J1))
    for (i in seq_len(N)) d[[paste0("X", i)]] <- Xl[[i]]
    d
  }
  dtr <- mk(Xs_tr); dtr$y <- y_tr
  rhs <- paste(sprintf("te(X%d, L, by = W, k = c(%d, %d))", seq_len(N), k, k), collapse = " + ")
  warned <- FALSE
  fit <- withCallingHandlers(mgcv::gam(stats::as.formula(paste("y ~", rhs)), data = dtr, method = "REML"),
                             warning = function(w) { warned <<- TRUE; invokeRestart("muffleWarning") })
  list(pred = as.numeric(predict(fit, newdata = mk(Xs_te))), edf = sum(fit$edf), warned = warned,
       conv = isTRUE(fit$converged) && (is.null(fit$outer.info$conv) || grepl("converge", fit$outer.info$conv)))
}

emp_job_surface <- function(o, h, sets, J, Ttrain, B) {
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
  # weekly seasonal mean, fitted on the targets known at the origin. With h = 0 the target week itself is not known.
  wk_known <- (min(rows_tr) + h):(o - same_week)
  W_mid <- B$wk_end - 3L
  Yd <- season_design(W_mid[wk_known], d0)
  cf <- qr.coef(qr(Yd), B$y[wk_known])
  s_of <- function(w) drop(season_design(W_mid[w], d0) %*% cf)
  ar_week <- rows - same_week
  y_row_week <- B$y[ar_week] - s_of(ar_week)
  y_tr <- B$y[rows_tr + h] - s_of(rows_tr + h)
  n <- length(y_tr); tr <- seq_len(n); te <- n + 1L
  target <- B$y[o + h]; s_target <- s_of(o + h)
  Xs <- lapply(xs, function(v) matrix(v[idx], n + 1L, J + 1L))
  Xs_tr <- lapply(Xs, function(X) X[tr, , drop = FALSE]); Xs_te <- lapply(Xs, function(X) X[te, , drop = FALSE])
  fc <- list(); secs <- list()
  ar <- coef(lm(y_tr ~ y_row_week[tr])); fc$ar1 <- unname(ar[1L] + ar[2L] * y_row_week[te]); secs$ar1 <- 0
  Zl <- do.call(cbind, lapply(Xs, function(X) rowMeans(X[, 1:7, drop = FALSE])))
  bl <- qr.coef(qr(cbind(1, Zl[tr, , drop = FALSE])), y_tr); fc$lf <- sum(c(1, Zl[te, ]) * bl); secs$lf <- 0
  k <- surface_k(N, n)
  t0 <- proc.time()[["elapsed"]]
  r <- tryCatch(surface_multi(y_tr, Xs_tr, Xs_te, k), error = function(e) e)
  secs$surface <- proc.time()[["elapsed"]] - t0
  bad <- inherits(r, "error")
  fc$surface <- if (bad) NA_real_ else r$pred
  flagged <- vapply(fc, function(f) !is.finite(f) || abs(f - mean(y_tr)) > 5 * sd(y_tr), logical(1L))
  raw_fail <- vapply(fc, function(f) !is.finite(f), logical(1L))
  fc_f <- fc; fc_f[flagged] <- mean(y_tr)
  res <- data.frame(origin = o, target_week = o + h, target_date = B$wk_end[o + h], h = h, actual = target, seasonal_mean = s_target,
                    method = names(fc), forecast = s_target + unlist(fc_f), raw_forecast = s_target + unlist(fc), flagged = flagged, failed = raw_fail,
                    seconds = unlist(secs)[names(fc)], stringsAsFactors = FALSE)
  list(res = res, k = k, edf = if (bad) NA_real_ else r$edf, warned = if (bad) NA else r$warned, conv = if (bad) NA else r$conv,
       msg = if (bad) conditionMessage(r) else "")
}
