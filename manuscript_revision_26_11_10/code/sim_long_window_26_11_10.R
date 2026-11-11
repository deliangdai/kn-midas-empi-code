## Simulation with the sample size fixed and the lag window growing, revision of 2026-11-10 (concern M3).
##
## T = 200 estimation rows, frequency ratio m = 7, i.i.d. standard normal regressor, phi(x) = 1.5 exp(-x^2),
## intercept 0.5. The true weights are the slowly decaying profile on lags 0 to 50 and zero beyond, so the
## regression function is the same for every window. The estimator is given the window J in
## {50, 100, 200, 400, 800}, with the same data for all windows within a replication. The evaluation rows
## are separated from the estimation rows by more than the longest window, so their lag windows share no
## regressor value with the estimation sample.
##
## Recorded for KN-MIDAS (one-standard-error rule) and KN^0 (minimum of the cross-validation error):
## the in-sample error ||C(mu - g-hat)||^2 / T, the out-of-sample error against mu on 200 new rows, the
## error of the weights and the estimated weight beyond lag 50. Reference fits: the kernel ridge fit with
## the true weights known, tuned by the same block cross-validation, and the sample mean.
##
## Usage:  Rscript sim_long_window_26_11_10.R          full run (KN_WORKERS, KN_REPS)
##         Rscript sim_long_window_26_11_10.R time     one replication, sequential, with timings

args_all <- commandArgs(FALSE)
f_arg <- sub("^--file=", "", args_all[grep("^--file=", args_all)])
here <- if (length(f_arg)) dirname(normalizePath(f_arg)) else getwd()
core <- normalizePath(file.path(here, "..", "..", "rebuild_26_11_04", "kn_midas_core_26_11_04.R"))
out_dir <- file.path(here, "..", "results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
source(core)

BASE_SEED <- 20261110L + 5000000L
T_TRAIN <- 200L; H_NEW <- 200L; M_RATIO <- 7L
J_TRUE <- 50L
WINDOWS <- c(50L, 100L, 200L, 400L, 800L)
NOISE <- c(0.125, 0.01)

## kernel ridge fit of phi with the weights known, block cross-validation over the bandwidth and lambda_2
known_fit <- function(y, x, idx, train, new, m, w, q = 25L, K = 5L, grid = KN_GRID) {
  n <- length(train); J <- ncol(idx) - 1L
  ybar <- mean(y[train]); sy <- sd(y[train]); ys <- (y[train] - ybar) / sy
  xs <- x[unique(as.vector(idx[train, ]))]; sx <- sd(xs)
  z <- quantile(xs, probs = (seq_len(q) - 0.5) / q, names = FALSE)
  folds <- block_folds(n, K, cv_gap(J, m, n))
  index_features <- function(Psi, rows) {
    Z <- matrix(0, length(rows), ncol(Psi))
    for (j in which(w != 0)) Z <- Z + w[j] * Psi[idx[rows, j], , drop = FALSE]
    Z
  }
  ridge <- function(Z, yv, l2) {
    cm <- colMeans(Z); Zc <- Z - rep(cm, each = nrow(Z))
    list(a = solve(crossprod(Zc) + diag(l2, ncol(Z)), crossprod(Zc, yv - mean(yv))), cm = cm, ym = mean(yv))
  }
  best <- list(cv = Inf)
  for (ih in seq_along(grid$hm)) {
    b <- kn_basis(z, grid$hm[ih] * sx)
    Psi <- kn_features(b, x)
    Ztr <- index_features(Psi, train)
    for (l2 in grid$lam2) {
      fm <- vapply(folds, function(f) {
        ft <- ridge(Ztr[f$train, , drop = FALSE], ys[f$train], l2)
        pred <- ft$ym + drop((Ztr[f$val, , drop = FALSE] - rep(ft$cm, each = length(f$val))) %*% ft$a)
        mean((ys[f$val] - pred)^2)
      }, numeric(1L))
      if (mean(fm) < best$cv) best <- list(cv = mean(fm), ih = ih, l2 = l2, Psi = Psi, Ztr = Ztr)
    }
  }
  ft <- ridge(best$Ztr, ys, best$l2)
  Znew <- index_features(best$Psi, new)
  list(fit_c = sy * drop((best$Ztr - rep(ft$cm, each = n)) %*% ft$a),
       pred = ybar + sy * drop((Znew - rep(ft$cm, each = length(new))) %*% ft$a),
       lam2 = best$l2, hm = grid$hm[best$ih])
}

one_rep <- function(noise_id, rep_id) {
  set.seed(BASE_SEED + 100000L * noise_id + rep_id)
  sigma <- sqrt(NOISE[noise_id])
  Jmax <- max(WINDOWS); p0 <- ceiling(Jmax / M_RATIO)
  Tt <- T_TRAIN + p0 + H_NEW
  x <- gen_x(1L, (Tt + p0) * M_RATIO)
  idx_full <- outer(seq_len(Tt), 0:Jmax, function(t, j) (t + p0) * M_RATIO - j)
  w0 <- almon_weights(J_TRUE, c(0.0007, -0.006))
  X0 <- matrix(x[idx_full[, seq_len(J_TRUE + 1L)]], Tt, J_TRUE + 1L)
  mu <- 0.5 + 1.5 * drop(exp(-X0^2) %*% w0)
  y <- mu + rnorm(Tt, 0, sigma)
  tr <- seq_len(T_TRAIN); te <- (T_TRAIN + p0 + 1L):Tt
  Cmu <- mu[tr] - mean(mu[tr])
  rows <- list()
  add <- function(method, J, ins, oos, lam1 = NA, lam2 = NA, hm = NA, b_l1 = NA, tail_mass = NA, secs = NA) {
    rows[[length(rows) + 1L]] <<- data.frame(noise = NOISE[noise_id], rep = rep_id, method = method, J = J,
      ins = ins, oos = oos, lam1 = lam1, lam2 = lam2, hm = hm, beta_l1 = b_l1, tail_mass = tail_mass,
      secs = secs, sigvar = sum(Cmu^2) / T_TRAIN, stringsAsFactors = FALSE)
  }
  add("mean", NA, sum(Cmu^2) / T_TRAIN, mean((mean(y[tr]) - mu[te])^2))
  t0 <- proc.time()[["elapsed"]]
  kf <- known_fit(y, x, idx_full[, seq_len(J_TRUE + 1L)], tr, te, M_RATIO, w0)
  add("known", NA, sum((Cmu - kf$fit_c)^2) / T_TRAIN, mean((kf$pred - mu[te])^2), lam2 = kf$lam2, hm = kf$hm,
      secs = proc.time()[["elapsed"]] - t0)
  for (J in WINDOWS) {
    idx <- idx_full[, seq_len(J + 1L)]
    wJ <- c(w0, numeric(J - J_TRUE))
    for (se in c(TRUE, FALSE)) {
      t0 <- proc.time()[["elapsed"]]
      fit <- kn_fit_cv(y, x, idx, tr, M_RATIO, se_rule = se)
      secs <- proc.time()[["elapsed"]] - t0
      g <- drop(matrix(fit$pv[idx[tr, ]], T_TRAIN, J + 1L) %*% fit$beta)
      ghat <- fit$sy * (g - mean(g))
      pred <- kn_predict(fit, idx[te, , drop = FALSE])
      add(if (se) "kn" else "kn0", J, sum((Cmu - ghat)^2) / T_TRAIN, mean((pred - mu[te])^2), fit$lam1, fit$lam2,
          fit$hm, sum(abs(fit$beta - wJ)), if (J > J_TRUE) sum(fit$beta[(J_TRUE + 2L):(J + 1L)]) else 0, secs)
    }
  }
  do.call(rbind, rows)
}

mode <- commandArgs(TRUE)
if (length(mode) && mode[1L] == "time") {
  z <- one_rep(2L, 1L)
  print(z, digits = 3)
  quit(save = "no")
}

suppressPackageStartupMessages(library(parallel))
n_workers <- as.integer(Sys.getenv("KN_WORKERS", "7"))
n_reps <- as.integer(Sys.getenv("KN_REPS", "100"))
cl <- makeCluster(n_workers)
clusterExport(cl, c("core", "BASE_SEED", "T_TRAIN", "H_NEW", "M_RATIO", "J_TRUE", "WINDOWS", "NOISE", "known_fit", "one_rep"))
invisible(clusterEvalQ(cl, source(core)))
jobs <- expand.grid(rep = seq_len(n_reps), noise_id = seq_along(NOISE))
t0 <- proc.time()[["elapsed"]]
rr <- clusterApplyLB(cl, seq_len(nrow(jobs)), function(i, jobs) {
  tryCatch(one_rep(jobs$noise_id[i], jobs$rep[i]),
           error = function(e) data.frame(noise = NA, rep = jobs$rep[i], method = "error", error = conditionMessage(e)))
}, jobs = jobs)
stopCluster(cl)
ok <- vapply(rr, function(z) is.null(z$error), logical(1L))
cat(sprintf("%d of %d jobs succeeded, %.0f s\n", sum(ok), length(ok), proc.time()[["elapsed"]] - t0))
if (any(!ok)) print(do.call(rbind, rr[!ok]))
res <- do.call(rbind, rr[ok])
saveRDS(res, file.path(out_dir, "sim_long_window_26_11_10.rds"))
write.csv(res, file.path(out_dir, "sim_long_window_26_11_10.csv"), row.names = FALSE)
cat("finished\n")
