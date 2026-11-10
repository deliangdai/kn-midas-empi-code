# One replication of FNP-MIDAS with the regressor divided by its standard deviation on the training rows before NP-MIDAS chooses the penalty.
#
# Everything else follows fnp_run in run_one of rebuild_26_11_04/kn_midas_core_26_11_04.R: the same seed and data, the same hold-out for the smoothing degrees of freedom,
# the same scoring, and the same columns in the output row. fnp_fit standardises its input, so the scaling reaches FNP-MIDAS only through the value of the penalty that
# NP-MIDAS chooses. The NP-MIDAS fit on the scaled regressor is a by-product and is kept under the method name np_scaled. It is used only to report what the scaling would do to NP-MIDAS.
# scale = FALSE gives the main run, which the test script uses. x_mult multiplies the regressor, which the test script uses to check that the result does not depend on units.
run_fnp_scaled <- function(cell, rep_id, scale = TRUE, x_mult = 1, base_seed = 20261104L) {
  set.seed(base_seed + 100000L * cell$cell_id + rep_id)
  theta <- list(fast = c(0.0007, -0.05), slow = c(0.0007, -0.006), flat = c(0, -0.0005), signed = "signed")[[cell$theta]]
  d <- sim_data(cell$T, cell$H, cell$J, cell$m, cell$x, cell$phi, theta, cell$sigma)
  tr <- seq_len(d$T_train); te <- (d$T_train + 1L):(d$T_train + d$H)
  y_tr <- d$y[tr]; X_tr <- x_mult * d$X[tr, , drop = FALSE]; X_te <- x_mult * d$X[te, , drop = FALSE]; gx <- x_mult * d$grid_x
  s <- if (scale) sd(as.vector(X_tr)) else 1
  Xs <- X_tr / s; Xt <- X_te / s
  t0 <- proc.time()[["elapsed"]]
  npf <- np_fit_cv(y_tr, Xs, d$m)
  t_np <- proc.time()[["elapsed"]] - t0
  cut <- floor(0.8 * d$T_train); a <- seq_len(cut); v <- (cut + 1L):d$T_train
  sc <- vapply(c(3, 6), function(df) {
    ft <- fnp_fit(y_tr[a], Xs[a, , drop = FALSE], npf$lam, df = df, kmax0 = 20L)
    sum((y_tr[v] - fnp_predict(ft, Xs[v, , drop = FALSE]))^2)
  }, numeric(1L))
  fi <- fnp_fit(y_tr, Xs, npf$lam, df = c(3, 6)[which.min(sc)])
  secs <- proc.time()[["elapsed"]] - t0
  r_fnp <- score_row("fnp", fnp_predict(fi, Xt), d, y_tr, secs, beta = fi$beta, phi_hat = sum(fi$beta) * fnp_phi(fi, gx / s),
                     extra = list(lam1 = npf$lam, hm = fi$df, iters = fi$iters, conv = fi$conv))
  r_np <- score_row("np_scaled", npf$alpha + drop(Xt %*% npf$beta), d, y_tr, t_np, beta = npf$beta, phi_hat = sum(npf$beta) * gx / s, extra = list(lam1 = npf$lam))
  out <- rbind(r_fnp, r_np)
  out$rep <- rep_id; out$cell_id <- cell$cell_id; out$s <- s; out$msg <- ""
  rownames(out) <- NULL
  out
}

# The row for a replication that failed, with the columns of a good row.
fnp_scaled_error <- function(cell, rep_id, e) {
  data.frame(method = "ERROR", e1 = NA, e1_raw = NA, mae = NA, mse = NA, mae_raw = NA, mse_raw = NA, flagged = NA,
             beta_l1 = NA, phi_mae = NA, beta_mse = NA, phi_mse = NA, seconds = NA, lam1 = NA, lam2 = NA, hm = NA, iters = NA, conv = NA,
             failed = TRUE, rep = rep_id, cell_id = cell$cell_id, s = NA, msg = substr(conditionMessage(e), 1, 200))
}
