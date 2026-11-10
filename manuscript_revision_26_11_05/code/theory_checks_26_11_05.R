# Numerical checks of the theoretical results in the revised manuscript. Usage: Rscript theory_checks_26_11_05.R <n_workers>
#
# Check A, the prediction bound. T {100, 400}, J {10, 100, 1000}, m = 7, x i.i.d. or AR(1), sigma = sqrt(0.125), bandwidth 1.
#   Target phi*(x) = 2 k(x, 0) = 2 exp(-x^2 / 2), which lies in the RKHS with norm 2. Comparator: slow-decay weights and the
#   projection of phi* on the landmark span. lambda2 is the value that balances the bound, sigma rho sqrt(T) / R.
#   Reported: how often W is below its bound, W relative to sigma sqrt(T), how often the fit has an objective at or below the
#   comparator, and whether the bound holds, with the realised W and with its upper bound.
# Check B, the consistency result. T {100, 400, 1600, 6400}, J = 20, same target, lambda2 = T^(3/4), lambda1 = T^(1/2).
#   Reported: in-sample prediction error, beta L1 error, phi MSE on a fresh sample after centring, the norm of the fit.
suppressMessages(library(parallel))
args <- commandArgs(FALSE)
this <- dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
root <- dirname(dirname(this))
nw <- as.integer(commandArgs(TRUE)[1])
core <- file.path(root, "rebuild_26_11_04", "kn_midas_core_26_11_04.R")
out <- file.path(dirname(this), "results"); log_f <- file.path(dirname(this), "logs", "theory_checks_26_11_05.txt")

one_fit <- function(T_, J, x_type, sigma, lam1, lam2_fun, m = 7L, q = 25L, h = 1, need_w = TRUE, delta = 0.05, seed = 1L) {
  set.seed(seed)
  th <- c(0.0007, -0.006)
  p0 <- ceiling(J / m); L <- (T_ + p0) * m
  x <- gen_x(x_type, L)
  idx <- outer(seq_len(T_), 0:J, function(t, j) (t + p0) * m - j)
  w <- almon_weights(J, th)
  phis <- function(v) 2 * exp(-v^2 / 2)
  mu <- 0.5 + drop(matrix(phis(x[idx]), T_, J + 1L) %*% w)
  eps <- rnorm(T_, 0, sigma); y <- mu + eps
  hf <- unique(as.vector(idx))
  z <- quantile(x[hf], probs = (seq_len(q) - 0.5) / q, names = FALSE)
  b <- kn_basis(z, h)
  Psi <- kn_features(b, x)
  a0 <- 2 * drop(kn_features(b, 0))                        # projection of phi* on the landmark span, in whitened coordinates
  R0 <- sqrt(sum(a0^2))
  rho <- 1 + sqrt(2 * log((J + 1) / delta))
  lam2 <- lam2_fun(T_, sigma, rho, R0)
  yc <- y - mean(y)
  B <- kn_stack(Psi, idx); DtD <- d2_penalty(J)
  eps0 <- 1e-6
  cen <- function(v) v - mean(v)
  G <- function(beta, a) drop(matrix(drop(Psi %*% a)[idx], T_, J + 1L) %*% beta)
  pen <- function(beta) lam1 * sum(drop(DtD %*% beta) * beta) + eps0 * sum(beta^2)
  Qval <- function(beta, a) sum((yc - cen(G(beta, a)))^2) + lam2 * sum(a^2) + pen(beta)
  fits <- lapply(c("decay", "flat"), function(s) kn_bcd(yc, B, Psi, idx, DtD, lam1, lam2, iters = 200L, tol = 1e-7, beta0 = kn_start(J, s)))
  Qs <- vapply(fits, function(f) Qval(f$beta, f$a), numeric(1L))
  f <- fits[[which.min(Qs)]]; Qhat <- min(Qs); Qcomp <- Qval(w, a0)
  lhs <- sum(cen(mu - G(f$beta, f$a))^2) / T_
  appr <- sum(cen(mu - G(w, a0))^2) / T_
  fx <- gen_x(x_type, 400L)
  ph_hat <- drop(kn_features(b, fx) %*% f$a)
  res <- data.frame(T = T_, J = J, x = x_type, lam1 = lam1, lam2 = lam2, rho = rho, R0 = R0, Q_ok = Qhat <= Qcomp, lhs = lhs, appr = appr,
                    beta_l1 = sum(abs(f$beta - w)), phi_mse = mean((cen(ph_hat) - cen(phis(fx)))^2), norm_fit = sqrt(sum(f$a^2)),
                    conv = f$conv, iters = f$iters)
  if (need_w) {
    ec <- cen(eps)
    W <- 0
    for (j in seq_len(J + 1L)) {
      v <- x[idx[, j]]
      K <- exp(-outer(v, v, "-")^2 / (2 * h^2))
      W <- max(W, sqrt(sum(ec * drop(K %*% ec))))
    }
    bound_W <- sigma * sqrt(T_) * rho
    p2 <- 2 * lam2 * R0^2 / T_ + pen(w) / T_
    res$W <- W; res$W_rel <- W / (sigma * sqrt(T_)); res$W_ok <- W <= bound_W
    res$rhs_real <- appr + p2 + 2 * W^2 / (lam2 * T_)
    res$rhs_bound <- appr + p2 + 2 * bound_W^2 / (lam2 * T_)
    res$ineq_real <- lhs + pen(f$beta) / T_ <= res$rhs_real
    res$ineq_bound <- lhs + pen(f$beta) / T_ <= res$rhs_bound
    res$rate <- 4 * sigma * rho * R0 / sqrt(T_)
  }
  res
}

cl <- makeCluster(nw)
invisible(clusterExport(cl, c("core", "one_fit")))
invisible(clusterEvalQ(cl, { source(core); NULL }))
sink(log_f, split = TRUE)
sigma <- sqrt(0.125)
# Check A
gridA <- expand.grid(T = c(100L, 400L), J = c(10L, 100L, 1000L), x = c(1L, 3L))
A <- do.call(rbind, lapply(seq_len(nrow(gridA)), function(i) {
  g <- gridA[i, ]
  do.call(rbind, parLapplyLB(cl, 1:100, function(r, g, sigma) {
    one_fit(g$T, g$J, g$x, sigma, lam1 = 100, lam2_fun = function(T_, s, rho, R0) s * rho * sqrt(T_) / R0, seed = 7000000L + 1000L * g$T + 100L * g$J + 10L * g$x + r)
  }, g = g, sigma = sigma, chunk.size = 5L))
}))
sA <- aggregate(cbind(W_rel, W_ok, Q_ok, ineq_real, ineq_bound, lhs, rhs_real, rhs_bound, rate, rho, lam2, beta_l1, phi_mse, norm_fit, conv) ~ T + J + x, A, mean)
cat("Check A, means over 100 replications\n"); print(format(sA, digits = 3), row.names = FALSE)
write.csv(sA, file.path(out, "theory_check_A_26_11_05.csv"), row.names = FALSE)
# Check B
gridB <- expand.grid(T = c(100L, 400L, 1600L, 6400L), J = 20L, x = c(1L, 3L))
Bs <- do.call(rbind, lapply(seq_len(nrow(gridB)), function(i) {
  g <- gridB[i, ]
  do.call(rbind, parLapplyLB(cl, 1:100, function(r, g, sigma) {
    one_fit(g$T, g$J, g$x, sigma, lam1 = sqrt(g$T), lam2_fun = function(T_, s, rho, R0) T_^0.75, need_w = FALSE, seed = 8000000L + 100L * g$T + 10L * g$x + r)
  }, g = g, sigma = sigma, chunk.size = 5L))
}))
sB <- aggregate(cbind(Q_ok, lhs, beta_l1, phi_mse, norm_fit, conv, lam2) ~ T + J + x, Bs, mean)
cat("\nCheck B, means over 100 replications\n"); print(format(sB, digits = 3), row.names = FALSE)
write.csv(sB, file.path(out, "theory_check_B_26_11_05.csv"), row.names = FALSE)
sink()
stopCluster(cl)
