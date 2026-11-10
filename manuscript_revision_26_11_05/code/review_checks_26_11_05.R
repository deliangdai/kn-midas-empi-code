# Independent numerical checks made during the review rounds, on the algebra of the theoretical results and on small claims in the text.
# None of this uses the estimation code, apart from the data generator and the weights. Usage: Rscript review_checks_26_11_05.R
args <- commandArgs(FALSE)
this <- dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
root <- dirname(dirname(this))
source(file.path(root, "rebuild_26_11_04", "kn_midas_core_26_11_04.R"))
n_bad <- 0L; n_ok <- 0L
ok <- function(desc, cond, detail = "") {
  if (isTRUE(cond)) n_ok <<- n_ok + 1L else n_bad <<- n_bad + 1L
  cat(sprintf("%-4s %-82s %s\n", if (isTRUE(cond)) "ok" else "FAIL", substr(desc, 1, 82), detail))
}
set.seed(20261105L)
## Proposition 1: closed form against a direct minimisation in the span, with two regressors
T_ <- 25L; J <- 6L; h <- c(1.2, 0.8)
xs <- list(matrix(rnorm(T_ * (J + 1L)), T_), matrix(rnorm(T_ * (J + 1L)), T_))
beta <- list(rep(1 / (J + 1L), J + 1L), { b <- rexp(J + 1L); b / sum(b) })
Cm <- diag(T_) - 1 / T_; y <- rnorm(T_); lam2 <- 0.7
Kb <- matrix(0, T_, T_)
for (i in 1:2) for (s in 1:T_) for (t in 1:T_) Kb[s, t] <- Kb[s, t] + sum(outer(beta[[i]], beta[[i]]) * exp(-outer(xs[[i]][s, ], xs[[i]][t, ], "-")^2 / (2 * h[i]^2)))
chat <- solve(Cm %*% Kb %*% Cm + lam2 * diag(T_), Cm %*% y)
q <- function(c_) sum((Cm %*% (y - Kb %*% c_))^2) + lam2 * sum(c_ * (Kb %*% c_))
qhat <- q(chat); pert <- vapply(1:2000, function(k) q(chat + 0.05 * rnorm(T_)), 0)
ok("Prop 1: the closed form is not beaten by random perturbations", all(pert >= qhat - 1e-10), sprintf("min gap %.2e", min(pert) - qhat))
ok("Prop 1: C c_hat = c_hat", max(abs(Cm %*% chat - chat)) < 1e-10)
ok("Prop 1: C(y - K c_hat) = lambda2 c_hat", max(abs(Cm %*% (y - Kb %*% chat) - lam2 * chat)) < 1e-10)
## Corollary 1, proof: the value of the minimum over phi
val <- lam2 * drop(t(Cm %*% y) %*% solve(Cm %*% Kb %*% Cm + lam2 * diag(T_), Cm %*% y))
ok("Cor 1: min Q over phi equals lambda2 y'C(CKC + lambda2 I)^{-1}Cy", abs(val - qhat) < 1e-10, sprintf("gap %.2e", abs(val - qhat)))
## Proposition 4: the path on the hyperplane
for (J in c(1L, 2L, 7L, 50L)) {
  tau <- 0:J - J / 2; cJ <- J * (J + 1) * (J + 2) / 12
  ok(sprintf("Prop 4: ||tau||^2 = c_J at J = %d", J), abs(sum(tau^2) - cJ) < 1e-10)
  D <- diff(diag(J + 1L), differences = 2L)
  if (J >= 2L) ok(sprintf("Prop 4: second differences of the tilt vanish at J = %d", J), max(abs(D %*% tau)) < 1e-10)
  a2 <- 3.1; l2 <- 2; e0 <- 1e-3
  u <- exp(seq(log(1e-6), log(1e6), length.out = 200001)); f <- l2 * a2 / u + e0 * cJ * u
  ok(sprintf("Prop 4: minimum over s at J = %d", J), abs(min(f) - 2 * sqrt(a2) * sqrt(l2 * e0 * cJ)) < 1e-5 && abs(u[which.min(f)] / (sqrt(a2) * sqrt(l2 / (e0 * cJ))) - 1) < 1e-3)
}
## Proposition 4: the identity for G_t, with the whitened features of the code
z <- quantile(rnorm(500), (1:10 - 0.5) / 10, names = FALSE); b <- kn_basis(z, 1); J <- 9L; x <- rnorm(J + 1L); Psi <- kn_features(b, x); a <- rnorm(ncol(Psi))
tau <- 0:J - J / 2; f_ <- rep(1 / (J + 1L), J + 1L); s <- 37
G_s <- sum((f_ + s * tau) * drop(Psi %*% (a / s))); rhs <- sum(f_ * drop(Psi %*% a)) / s + sum(tau * drop(Psi %*% a))
ok("Prop 4: G_t(beta_s, a/s) = G_t(f, a)/s + v_t(a)", abs(G_s - rhs) < 1e-10)
ok("Prop 4: |phi(x)| <= ||a|| for the whitened basis", all(abs(drop(kn_features(b, seq(-6, 6, 0.01)) %*% a)) <= sqrt(sum(a^2)) + 1e-10))
## Proposition 5: the two inequalities, by brute force on the elementary step, for random numbers
viol <- 0L
for (r in 1:20000) {
  W <- rexp(1); l <- rexp(1); ph <- rexp(1); pc <- rexp(1)
  if (2 * W * ph > l * ph^2 + W^2 / l + 1e-12) viol <- viol + 1L
  if (2 * W * ph > l / 2 * ph^2 + 2 * W^2 / l + 1e-12) viol <- viol + 1L
}
ok("Prop 5: 2ab <= ca^2 + b^2/c for both choices of c", viol == 0L)
sigma <- 0.7; rho <- 4.2; N <- 3L; TT <- 200L; R <- 1.9; l2 <- sigma * rho * sqrt(N * TT) / R
ok("Prop 5: the balanced lambda2 gives 4 sigma rho R (N/T)^{1/2}", abs(2 * l2 * R^2 / TT + 2 * N * sigma^2 * rho^2 / l2 - 4 * sigma * rho * R * sqrt(N / TT)) < 1e-10)
## Proposition 5: tail of W against its bound, for a kernel with many lags and dependent rows
hits <- 0L; nrep <- 2000L; TT <- 60L; J <- 30L; delta <- 0.1; p <- J + 1L; rho <- 1 + sqrt(2 * log(p / delta)); bound <- sqrt(TT) * rho
x <- matrix(rnorm(TT * (J + 1L)), TT); Ks <- lapply(1:(J + 1L), function(j) exp(-outer(x[, j], x[, j], "-")^2 / 2)); Cm <- diag(TT) - 1 / TT
for (r in seq_len(nrep)) { e <- drop(Cm %*% rnorm(TT)); W <- sqrt(max(vapply(Ks, function(K) sum(e * drop(K %*% e)), 0))); if (W >= bound) hits <- hits + 1L }
ok("Prop 5: Pr(W >= sigma T^{1/2} rho) <= delta in a direct simulation", hits / nrep <= delta, sprintf("frequency %.4f against %.2f", hits / nrep, delta))
## Corollary 1: orthogonality step, Fourier transform of the Gaussian kernel in z
hh <- 1.3; om <- 0.9; x0 <- 0.4
ft <- integrate(function(z) exp(-(x0 - z)^2 / (2 * hh^2)) * cos(om * z), -Inf, Inf)$value
ok("Cor 1: the integral over z equals h (2 pi)^{1/2} exp(-h^2 w^2 / 2) cos(w x)", abs(ft - hh * sqrt(2 * pi) * exp(-hh^2 * om^2 / 2) * cos(om * x0)) < 1e-6)
## Proposition 6: the constants
ok("Prop 6: (1 + a)^2 <= 2 + 2 a^2", all(vapply(seq(0, 50, 0.1), function(a) (1 + a)^2 <= 2 + 2 * a^2 + 1e-12, TRUE)))
u <- seq(-5, 5, 0.01); ok("Prop 6: {2 - 2 k(u, 0)}^{1/2} <= |u| / h", all(sqrt(2 - 2 * exp(-u^2 / (2 * 0.7^2))) <= abs(u) / 0.7 + 1e-12))
ok("Prop 6: T^{3/4} and T^{3/5} meet the rate conditions, with (T log T)^{1/2} / lambda2 falling at large T", all(vapply(c(0.75, 0.6), function(pw) { t1 <- 10^c(4, 8, 16, 32); r <- sqrt(t1 * log(t1)) / t1^pw; all(diff(r) < 0) && all(t1^pw / t1 < 1) }, TRUE)))
## Text after Proposition 6: which functions lie in the RKHS. The squared norm is the integral of |f^|^2 / k^ against frequency.
nrm <- function(hh, up) integrate(function(w) exp(-(1 - hh^2) * w^2 / 2), 0, up, stop.on.error = FALSE)$value
ok("Text: e^{-x^2} has finite norm for h < 1", nrm(0.54, Inf) < Inf && nrm(0.9, Inf) < 5)
ok("Text: e^{-x^2} has no finite norm for h = 1, the integral grows with the range", abs(nrm(1, 1000) / nrm(1, 100) - 10) < 1e-8)
## Text: the factors at the end of Section 4
w_slow <- almon_weights(100L, c(0.0007, -0.006)); w_flat <- almon_weights(100L, c(0, -0.0005))
ok("Text: factor is about 17 under slow weights", round(1 / sum(w_slow^2)) == 17, sprintf("%.2f", 1 / sum(w_slow^2))); ok("Text: factor is about 56 under near-flat weights", round(1 / sum(w_flat^2)) == 56, sprintf("%.2f", 1 / sum(w_flat^2)))
## Text after Proposition 1 in Section S2
ok("S2: 3^{-25.5} is about 7e-13", abs(3^(-25.5) / 7e-13 - 1) < 0.03, sprintf("%.3g", 3^(-25.5)))
xa <- matrix(rnorm(2e5 * 3), ncol = 3); xb <- matrix(rnorm(2e5 * 3), ncol = 3); g <- 0.5
ok("S2: E k(x, x') = (1 + 4 gamma sigma^2)^{-d/2}", abs(mean(exp(-g * rowSums((xa - xb)^2))) - (1 + 4 * g)^(-1.5)) < 2e-3)
## ARCH and AR moments in the text
x2 <- gen_x(2L, 2e6); x3 <- gen_x(3L, 2e6)
ok("Text: ARCH variance 0.29", abs(var(x2) - 0.25 / 0.85) < 2e-3, sprintf("%.4f", var(x2))); ok("Text: AR mean 0.625", abs(mean(x3) - 0.625) < 5e-3, sprintf("%.4f", mean(x3)))
ok("Text: phi2 is in the RKHS at c = 1 for the ARCH regressor, whose sd is below one", sd(x2) < 1, sprintf("sd %.3f", sd(x2)))
ok("Text: phi2 is not in the RKHS at c = 1 for the AR regressor, whose sd is above one", sd(x3) >= 1, sprintf("sd %.3f", sd(x3)))
cat(sprintf("\n%d checks passed, %d failed\n", n_ok, n_bad))
