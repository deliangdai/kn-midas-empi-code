## Numerical check of the theory for the revision of 2026-11-10 (major concerns M1 and M2).
##
## For each replication the script fits KN-MIDAS with the settings of the paper and then, at the selected
## tuning values, records
##   (a) the final objective from the two starting values of Algorithm 1, from the true weights and from
##       ten starting values drawn uniformly on the simplex, with iteration counts and stopping flags,
##   (b) the objective profiled over the function at the true weights, min_a Q(beta*, a),
##   (c) the two sides of the bound for the output of Algorithm 1 (Corollary 1 of the revised paper),
##   (d) the realised value of max ||V_ij|| / (sigma T^(1/2)), which Proposition 3 bounds by rho.
##
## Usage:  Rscript check_theory_26_11_10.R            full run (set KN_WORKERS and KN_REPS to change the size)
##         Rscript check_theory_26_11_10.R time       one replication per cell, sequential, with timings
##
## Base R only. The estimator code is sourced from rebuild_26_11_04/kn_midas_core_26_11_04.R.

args_all <- commandArgs(FALSE)
f_arg <- sub("^--file=", "", args_all[grep("^--file=", args_all)])
here <- if (length(f_arg)) dirname(normalizePath(f_arg)) else getwd()
core <- normalizePath(file.path(here, "..", "..", "rebuild_26_11_04", "kn_midas_core_26_11_04.R"))
out_dir <- file.path(here, "..", "results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
source(core)

BASE_SEED <- 20261110L
H_TEST <- 100L
N_RANDOM <- 10L
DELTA <- 0.05
THETA <- list(fast = c(0.0007, -0.05), slow = c(0.0007, -0.006), flat = c(0, -0.0005))

cells <- data.frame(
  cell_id = 1:6,
  T = c(200L, 200L, 100L, 100L, 200L, 200L),
  J = c(100L, 100L, 100L, 200L, 100L, 100L),
  m = c(7L, 7L, 7L, 3L, 7L, 7L),
  profile = c("slow", "slow", "slow", "slow", "flat", "fast"),
  s2 = c(0.125, 0.01, 0.125, 0.125, 0.125, 0.125),
  stringsAsFactors = FALSE
)

one_rep <- function(cell, rep_id) {
  set.seed(BASE_SEED + 100000L * cell$cell_id + rep_id)
  sigma <- sqrt(cell$s2)
  d <- sim_data(cell$T, H_TEST, cell$J, cell$m, 1L, 2L, THETA[[cell$profile]], sigma)
  tr <- seq_len(d$T_train); te <- (d$T_train + 1L):(d$T_train + d$H)
  n <- length(tr); J <- d$J; J1 <- J + 1L
  t0 <- proc.time()[["elapsed"]]
  fit <- kn_fit_cv(d$y, d$x, d$idx, tr, d$m)
  secs <- proc.time()[["elapsed"]] - t0

  ## pieces at the selected tuning values, rebuilt as inside kn_fit_cv
  sy <- fit$sy
  ys <- (d$y[tr] - fit$ybar) / sy
  idx_tr <- d$idx[tr, , drop = FALSE]
  Psi <- kn_features(fit$basis, d$x)
  B <- kn_stack(Psi, idx_tr)
  r <- ncol(Psi)
  DtD <- d2_penalty(J)
  lam1 <- fit$lam1; lam2 <- fit$lam2; eps0 <- 1e-6
  P <- lam1 * DtD; diag(P) <- diag(P) + eps0
  pen <- function(b) sum(drop(P %*% b) * b)
  Zc_of <- function(b) { Z <- matrix(B %*% b, n, r); Z - rep(colMeans(Z), each = n) }
  prof <- function(b) {
    Zc <- Zc_of(b)
    a <- solve(crossprod(Zc) + diag(lam2, r), crossprod(Zc, ys))
    sum((ys - Zc %*% a)^2) + lam2 * sum(a^2) + pen(b)
  }
  run <- function(b0) kn_bcd(ys, B, Psi, idx_tr, DtD, lam1, lam2, iters = 50L, tol = 1e-5, eps = eps0,
                             beta0 = b0, keep_path = TRUE)

  starts <- list(decay = kn_start(J, "decay"), flat = kn_start(J, "flat"), truth = d$w)
  for (k in seq_len(N_RANDOM)) { e <- rexp(J1); starts[[paste0("r", k)]] <- e / sum(e) }
  runs <- lapply(starts, run)
  Qfin <- vapply(runs, function(z) prof(z$beta), numeric(1L))
  Qloop <- vapply(runs, function(z) tail(z$path, 1L), numeric(1L))
  Qfirst <- vapply(runs, function(z) z$path[1L], numeric(1L))
  mono <- max(vapply(runs, function(z) max(diff(c(z$path, prof(z$beta)))) / z$path[1L], numeric(1L)))
  kept <- which.min(Qloop[1:2])
  same_fit <- max(abs(runs[[kept]]$beta - fit$beta))
  Qhat <- Qfin[[kept]]
  Qtrue <- prof(d$w)
  r_s <- max(0, Qhat - Qtrue)

  ## the bound for the output of Algorithm 1, in the units of y
  rho <- 1 + sqrt(2 * log(3 * J1 / DELTA))
  Cmu <- d$mu[tr] - mean(d$mu[tr])
  ghat <- sy * drop(Zc_of(fit$beta) %*% fit$a)
  ins <- sum((Cmu - ghat)^2) / n
  lhs <- ins + sy^2 * pen(fit$beta) / n
  noise_term <- 2 * sigma^2 * rho^2 / lam2
  rhs_parts <- function(b0) {
    Zc <- Zc_of(b0)
    a0 <- solve(crossprod(Zc) + diag(2 * lam2, r), crossprod(Zc, Cmu))
    c(approx = sum((Cmu - Zc %*% a0)^2) / n, ridge = 2 * lam2 * sum(a0^2) / n, pen = sy^2 * pen(b0) / n)
  }
  pd <- rhs_parts(starts$decay); pf <- rhs_parts(starts$flat); pt <- rhs_parts(d$w)

  ## the event of Proposition 3: max over the three bandwidths and the lags of ||V_j|| against sigma T^(1/2) rho
  ce <- (d$y[tr] - d$mu[tr]); ce <- ce - mean(ce)
  sx <- fit$basis$h / fit$hm
  Xtr <- matrix(d$x[idx_tr], n, J1)
  W2 <- 0
  for (j in seq_len(J1)) {
    D2 <- outer(Xtr[, j], Xtr[, j], "-")^2
    for (cm in KN_GRID$hm) {
      K <- exp(-D2 / (2 * (cm * sx)^2))
      W2 <- max(W2, sum(ce * drop(K %*% ce)))
    }
  }

  pred <- kn_predict(fit, d$idx[te, , drop = FALSE])
  out <- data.frame(
    cell_id = cell$cell_id, rep = rep_id, T = n, J = J, m = cell$m, profile = cell$profile, s2 = cell$s2,
    lam1 = lam1, lam2 = lam2, hm = fit$hm, sy = sy, r_basis = r, secs = secs,
    Q_decay = Qfin[["decay"]], Q_flat = Qfin[["flat"]], Q_truth_start = Qfin[["truth"]],
    Qloop_decay = Qloop[["decay"]], Qloop_flat = Qloop[["flat"]],
    Q0_decay = Qfirst[["decay"]], Q0_flat = Qfirst[["flat"]],
    it_decay = runs$decay$iters, it_flat = runs$flat$iters, conv_decay = runs$decay$conv, conv_flat = runs$flat$conv,
    kept = c("decay", "flat")[kept], same_fit = same_fit, mono = mono,
    Q_hat = Qhat, Q_true = Qtrue, r_s = r_s,
    Q_rand_min = min(Qfin[-(1:3)]), Q_rand_max = max(Qfin[-(1:3)]), Q_best = min(Qfin),
    n_cap = sum(!vapply(runs, function(z) z$conv, logical(1L))),
    ins = ins, lhs = lhs, sigvar = sum(Cmu^2) / n, noise_term = noise_term, rho = rho,
    approx_decay = pd[["approx"]], ridge_decay = pd[["ridge"]], pen_decay = pd[["pen"]],
    approx_flat = pf[["approx"]], ridge_flat = pf[["ridge"]], pen_flat = pf[["pen"]],
    approx_true = pt[["approx"]], ridge_true = pt[["ridge"]], pen_true = pt[["pen"]],
    W_ratio = sqrt(W2) / (sigma * sqrt(n)),
    oos = mean((pred - d$mu[te])^2), beta_l1 = sum(abs(fit$beta - d$w)),
    stringsAsFactors = FALSE
  )
  qr <- as.data.frame(t(Qfin[-(1:3)])); names(qr) <- paste0("Q_r", seq_len(N_RANDOM))
  cbind(out, qr)
}

mode <- commandArgs(TRUE)
if (length(mode) && mode[1L] == "time") {
  for (i in seq_len(nrow(cells))) {
    t0 <- proc.time()[["elapsed"]]
    z <- one_rep(cells[i, ], 1L)
    cat(sprintf("cell %d: %.1f s in total, %.1f s for the fit, lam1 %g lam2 %g hm %g, Q_hat %.4f Q_true %.4f, lhs %.4f rhs_flat %.4f, W_ratio %.2f, same_fit %.1e, mono %.1e\n",
                i, proc.time()[["elapsed"]] - t0, z$secs, z$lam1, z$lam2, z$hm, z$Q_hat, z$Q_true, z$lhs,
                z$approx_flat + z$ridge_flat + z$pen_flat + z$noise_term, z$W_ratio, z$same_fit, z$mono))
  }
  quit(save = "no")
}

suppressPackageStartupMessages(library(parallel))
n_workers <- as.integer(Sys.getenv("KN_WORKERS", "7"))
n_reps <- as.integer(Sys.getenv("KN_REPS", "200"))
cl <- makeCluster(n_workers)
clusterExport(cl, c("core", "BASE_SEED", "H_TEST", "N_RANDOM", "DELTA", "THETA", "one_rep"))
invisible(clusterEvalQ(cl, source(core)))
res <- list()
for (i in seq_len(nrow(cells))) {
  t0 <- proc.time()[["elapsed"]]
  cell <- cells[i, ]
  rr <- clusterApplyLB(cl, seq_len(n_reps), function(rep_id, cell) {
    tryCatch(one_rep(cell, rep_id), error = function(e) data.frame(cell_id = cell$cell_id, rep = rep_id, error = conditionMessage(e)))
  }, cell = cell)
  ok <- vapply(rr, function(z) is.null(z$error), logical(1L))
  res[[i]] <- do.call(rbind, rr[ok])
  cat(sprintf("cell %d done: %d of %d replications, %.0f s\n", i, sum(ok), n_reps, proc.time()[["elapsed"]] - t0))
  if (any(!ok)) print(do.call(rbind, rr[!ok]))
  saveRDS(do.call(rbind, res), file.path(out_dir, "check_theory_26_11_10.rds"))
}
stopCluster(cl)
all_res <- do.call(rbind, res)
write.csv(all_res, file.path(out_dir, "check_theory_26_11_10.csv"), row.names = FALSE)
cat("finished\n")
