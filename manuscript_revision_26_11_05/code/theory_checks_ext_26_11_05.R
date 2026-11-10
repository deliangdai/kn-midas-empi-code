# Extension of check B of theory_checks_26_11_05.R. Usage: Rscript theory_checks_ext_26_11_05.R <n_workers>
#
# In check B the penalty lambda2 = T^(3/4) still dominates the fit at T = 6400, so that check says little about the limit in the
# consistency result. Here the same design runs at larger T, and on a second schedule lambda2 = T^(3/5), which also meets the
# conditions of that result. Replications: 100 up to T = 25600, 40 at T = 102400. Schedule T^(3/4) reuses the seeds of check B.
suppressMessages(library(parallel))
args <- commandArgs(FALSE)
this <- dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
root <- dirname(dirname(this))
nw <- as.integer(commandArgs(TRUE)[1])
core <- file.path(root, "rebuild_26_11_04", "kn_midas_core_26_11_04.R")
out <- file.path(dirname(this), "results"); log_f <- file.path(dirname(this), "logs", "theory_checks_ext_26_11_05.txt")

one_fit <- function(T_, J, x_type, sigma, lam1, lam2, m = 7L, q = 25L, h = 1, seed = 1L) {
  set.seed(seed)
  th <- c(0.0007, -0.006)
  p0 <- ceiling(J / m); L <- (T_ + p0) * m
  x <- gen_x(x_type, L)
  idx <- outer(seq_len(T_), 0:J, function(t, j) (t + p0) * m - j)
  w <- almon_weights(J, th)
  phis <- function(v) 2 * exp(-v^2 / 2)
  mu <- 0.5 + drop(matrix(phis(x[idx]), T_, J + 1L) %*% w)
  y <- mu + rnorm(T_, 0, sigma)
  hf <- unique(as.vector(idx))
  z <- quantile(x[hf], probs = (seq_len(q) - 0.5) / q, names = FALSE)
  b <- kn_basis(z, h)
  Psi <- kn_features(b, x)
  a0 <- 2 * drop(kn_features(b, 0))
  yc <- y - mean(y)
  B <- kn_stack(Psi, idx); DtD <- d2_penalty(J)
  eps0 <- 1e-6
  cen <- function(v) v - mean(v)
  G <- function(beta, a) drop(matrix(drop(Psi %*% a)[idx], T_, J + 1L) %*% beta)
  pen <- function(beta) lam1 * sum(drop(DtD %*% beta) * beta) + eps0 * sum(beta^2)
  Qval <- function(beta, a) sum((yc - cen(G(beta, a)))^2) + lam2 * sum(a^2) + pen(beta)
  fits <- lapply(c("decay", "flat"), function(s) kn_bcd(yc, B, Psi, idx, DtD, lam1, lam2, iters = 200L, tol = 1e-7, beta0 = kn_start(J, s)))
  Qs <- vapply(fits, function(f) Qval(f$beta, f$a), numeric(1L))
  f <- fits[[which.min(Qs)]]
  fx <- gen_x(x_type, 400L)
  ph_hat <- drop(kn_features(b, fx) %*% f$a)
  data.frame(T = T_, J = J, x = x_type, lam1 = lam1, lam2 = lam2, Q_ok = min(Qs) <= Qval(w, a0), lhs = sum(cen(mu - G(f$beta, f$a))^2) / T_,
             beta_l1 = sum(abs(f$beta - w)), phi_mse = mean((cen(ph_hat) - cen(phis(fx)))^2), norm_fit = sqrt(sum(f$a^2)), R0 = sqrt(sum(a0^2)), conv = f$conv, iters = f$iters)
}

cl <- makeCluster(nw)
invisible(clusterExport(cl, c("core", "one_fit")))
invisible(clusterEvalQ(cl, { source(core); NULL }))
sink(log_f, split = TRUE)
sigma <- sqrt(0.125)
G <- rbind(expand.grid(T = c(25600L, 102400L), x = c(1L, 3L), pow = 0.75),
           expand.grid(T = c(100L, 400L, 1600L, 6400L, 25600L, 102400L), x = c(1L, 3L), pow = 0.6))
res <- do.call(rbind, lapply(seq_len(nrow(G)), function(i) {
  g <- G[i, ]; t0 <- Sys.time()
  nrep <- if (g$T > 25600L) 40L else 100L
  base <- if (g$pow == 0.75) 8000000L else 9000000L
  ans <- parLapplyLB(cl, seq_len(nrep), function(r, g, sigma, base) {
    z <- one_fit(g$T, 20L, g$x, sigma, lam1 = sqrt(g$T), lam2 = g$T^g$pow, seed = base + 100L * g$T + 10L * g$x + r)
    z$pow <- g$pow; z
  }, g = g, sigma = sigma, base = base, chunk.size = 2L)
  cat(sprintf("%s T=%d x=%d pow=%.2f: %.1f min\n", format(Sys.time(), "%H:%M:%S"), g$T, g$x, g$pow, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  flush.console()
  do.call(rbind, ans)
}))
s <- aggregate(cbind(Q_ok, lhs, beta_l1, phi_mse, norm_fit, R0, conv, iters, lam2) ~ pow + T + J + x, res, mean)
s$n <- aggregate(lhs ~ pow + T + J + x, res, length)$lhs
print(format(s, digits = 3), row.names = FALSE)
write.csv(s, file.path(out, "theory_check_B_ext_26_11_05.csv"), row.names = FALSE)
sink()
stopCluster(cl)
cat("finished\n")
