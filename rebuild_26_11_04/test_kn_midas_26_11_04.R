# Unit tests for the rebuild. Each test states what must hold and fails loudly if it does not.
root <- local({ f <- grep("^--file=", commandArgs(FALSE), value = TRUE); if (length(f)) dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", f[1L]), fixed = TRUE), winslash = "/")) else getwd() })
source(file.path(root, "kn_midas_core_26_11_04.R"))
n_pass <- 0L; n_fail <- 0L
check <- function(label, ok, detail = "") {
  if (isTRUE(ok)) { n_pass <<- n_pass + 1L; cat(sprintf("PASS  %-68s %s\n", label, detail)) }
  else { n_fail <<- n_fail + 1L; cat(sprintf("FAIL  %-68s %s\n", label, detail)) }
}
TH <- list(fast = c(0.0007, -0.05), slow = c(0.0007, -0.006), flat = c(0, -0.0005))

## 1 alignment and data generation
set.seed(11)
d <- sim_data(50, 5, 20, 3, 1, 1, TH$slow, 0.1)
check("row t lag j is position (t+p0)m - j", all(d$idx[7, 1:21] == (7 + d$p0) * 3 - 0:20))
check("every index is valid", min(d$idx) >= 1 && max(d$idx) <= length(d$x))
check("lag columns are distinct series", nrow(unique(t(d$X))) == 21)
w <- almon_weights(50, TH$fast)
check("Almon weights positive and sum to one", all(w > 0) && abs(sum(w) - 1) < 1e-12)
if (requireNamespace("midasr", quietly = TRUE)) {
  mls_mat <- midasr::mls(d$x[seq_len((55 + d$p0) * 3)], 0:20, 3)
  check("midasr mls row t + p0 equals design row t", max(abs(mls_mat[(1:55) + d$p0, ] - d$X)) < 1e-12)
} else cat("SKIP  midasr is not installed under this R, so the mls alignment cross-check did not run\n")
d0 <- sim_data(4000, 1, 20, 3, 1, 1, TH$slow, 0.1)
r <- d0$y - (0.5 + 1.5 * d0$X %*% d0$w)
check("response equals index plus noise of the stated sd", abs(sd(r) - 0.1) < 0.005, sprintf("sd=%.4f", sd(r)))
set.seed(12)
xa <- gen_x(2, 200000); xb <- gen_x(3, 200000)
ac <- function(z) cor(z[-1], z[-length(z)])
check("ARCH variance 0.25/0.85", abs(var(xa) - 0.25 / 0.85) < 0.005, sprintf("var=%.4f", var(xa)))
check("ARCH lag-1 acf of x near 0", abs(ac(xa)) < 0.01, sprintf("%.4f", ac(xa)))
check("ARCH lag-1 acf of x^2 near 0.15", abs(ac(xa^2) - 0.15) < 0.02, sprintf("%.4f", ac(xa^2)))
check("AR mean 0.625", abs(mean(xb) - 0.625) < 0.01, sprintf("%.4f", mean(xb)))
check("AR variance 1/0.96", abs(var(xb) - 1 / 0.96) < 0.01, sprintf("%.4f", var(xb)))
check("AR lag-1 acf 0.2", abs(ac(xb) - 0.2) < 0.01, sprintf("%.4f", ac(xb)))

## 2 block coordinate descent
set.seed(13)
d <- sim_data(120, 20, 30, 3, 1, 2, TH$slow, 0.1)
tr <- 1:120; idx_tr <- d$idx[tr, ]
ys <- (d$y[tr] - mean(d$y[tr])) / sd(d$y[tr])
xs <- d$x[unique(as.vector(idx_tr))]
z <- quantile(xs, (1:25 - 0.5) / 25, names = FALSE)
b <- kn_basis(z, sd(xs)); Psi <- kn_features(b, d$x); B <- kn_stack(Psi, idx_tr); DtD <- d2_penalty(30)
fit <- kn_bcd(ys, B, Psi, idx_tr, DtD, 100, 0.01, iters = 50, tol = 1e-12, keep_path = TRUE)
check("objective never increases across half steps", all(diff(fit$path) <= 1e-8 * max(fit$path)),
      sprintf("max rise %.2e over %d half steps", max(diff(fit$path)), length(fit$path)))
check("sum(beta) = 1", abs(sum(fit$beta) - 1) < 1e-8)
check("beta >= 0", min(fit$beta) >= 0)
fit_s <- kn_bcd(ys, B, Psi, idx_tr, DtD, 100, 0.01, iters = 50, tol = 1e-12, keep_path = TRUE, constraint = "sum")
check("hyperplane variant: objective never increases and sum(beta) = 1", all(diff(fit_s$path) <= 1e-8 * max(fit_s$path)) && abs(sum(fit_s$beta) - 1) < 1e-8)
check("hyperplane optimum is at least as low as the simplex optimum at the end of the run", tail(fit_s$path, 1L) <= tail(fit$path, 1L) * (1 + 1e-6),
      sprintf("hyperplane %.4f simplex %.4f", tail(fit_s$path, 1L), tail(fit$path, 1L)))
fit_c <- kn_bcd(ys, B, Psi, idx_tr, DtD, 100, 0.01, iters = 50, tol = 1e-12, keep_path = TRUE, exact_qp = FALSE)
check("capped inner solver: objective still never increases", all(diff(fit_c$path) <= 1e-8 * max(fit_c$path)) && min(fit_c$beta) >= 0 && abs(sum(fit_c$beta) - 1) < 1e-8)

## 2b exact weight update on the simplex
set.seed(131)
worst <- 0; agree <- 0; beats <- TRUE
for (k in 1:60) {
  p <- sample(c(5, 21, 51, 101), 1L); n <- sample(c(40, 150), 1L)
  Ph <- matrix(rnorm(n * p), n, p)
  A <- crossprod(Ph) + 10^runif(1, -2, 6) * d2_penalty(p - 1L); diag(A) <- diag(A) + 1e-6
  r <- drop(crossprod(Ph, rnorm(n) + 0.3 * Ph[, 1L]))
  b1 <- simplex_qp(A, r, rep(1 / p, p)); b2 <- simplex_qp_active(A, r, rep(1 / p, p))
  g <- drop(A %*% b1) - r; act <- b1 > 1e-12; mu <- mean(g[act]); sc <- max(1, max(abs(diag(A))))
  worst <- max(worst, abs(sum(b1) - 1), -min(b1), max(abs(g[act] - mu)) / sc, if (any(!act)) -min(g[!act] - mu) / sc else 0)
  agree <- max(agree, max(abs(b1 - b2)))
  f <- function(b) 0.5 * sum(b * drop(A %*% b)) - sum(r * b)
  for (i in 1:10) { w <- rexp(p); w <- w / sum(w); if (f(w) < f(b1) - 1e-8 * abs(f(b1))) beats <- FALSE }
}
check("simplex update satisfies the Karush-Kuhn-Tucker conditions", worst < 1e-8, sprintf("worst violation %.1e", worst))
check("principal pivoting and the primal active set give the same solution", agree < 1e-7, sprintf("largest gap %.1e", agree))
check("no random feasible point has a lower objective", beats)

## 2c the scale bound and its failure on the hyperplane (Proposition 2 of the rerun report)
set.seed(132)
d <- sim_data(120, 20, 30, 3, 1, 2, TH$slow, 0.1)
tr <- 1:120; idx_tr <- d$idx[tr, ]
b <- kn_basis(quantile(d$x, (1:25 - 0.5) / 25, names = FALSE), sd(d$x)); Psi <- kn_features(b, d$x)
a0 <- rnorm(ncol(Psi))
Phi0 <- matrix(drop(Psi %*% a0)[idx_tr], 120, 31)
wok <- TRUE
for (i in 1:200) { w <- rexp(31); w <- w / sum(w); if (max(abs(Phi0 %*% w)) > sqrt(sum(a0^2)) + 1e-10) wok <- FALSE }
check("simplex: |sum_j beta_j phi(x_tj)| never exceeds ||a||_2", wok && max(abs(drop(Psi %*% a0))) <= sqrt(sum(a0^2)) + 1e-10)
tau <- (0:30) - 15
bs <- function(s) rep(1 / 31, 31) + s * tau
check("hyperplane: the linear tilt keeps sum(beta) = 1 and has zero second differences", abs(sum(bs(7)) - 1) < 1e-10 && max(abs(diff(bs(7), differences = 2))) < 1e-10)
g_s <- function(s) drop(Phi0 %*% bs(s)) / s
Tt <- drop(Phi0 %*% tau)
check("hyperplane: index at (beta_s, a/s) tends to the tilt functional as s grows", max(abs(g_s(1e4) - Tt)) < 1e-3 && max(abs(g_s(10) - (Tt + drop(Phi0 %*% rep(1 / 31, 31)) / 10))) < 1e-10)

Z <- matrix(kn_stack(Psi, idx_tr) %*% d$w, 120, ncol(Psi))
Ztest <- sapply(seq_len(ncol(Psi)), function(k) drop(matrix(Psi[idx_tr, k], 120, 31) %*% d$w))
check("stacked features equal the direct weighted sum for a second basis", max(abs(Z - Ztest)) < 1e-10)
set.seed(13)
d <- sim_data(120, 20, 30, 3, 1, 2, TH$slow, 0.1)
tr <- 1:120; idx_tr <- d$idx[tr, ]
xs <- d$x[unique(as.vector(idx_tr))]
z <- quantile(xs, (1:25 - 0.5) / 25, names = FALSE)
b <- kn_basis(z, sd(xs)); Psi <- kn_features(b, d$x); B <- kn_stack(Psi, idx_tr)
Z <- matrix(B %*% fit$beta, 120, ncol(Psi))
Ztest <- sapply(seq_len(ncol(Psi)), function(k) drop(matrix(Psi[idx_tr, k], 120, 31) %*% fit$beta))
check("stacked features equal the direct weighted sum", max(abs(Z - Ztest)) < 1e-10)

## 3 agreement with the exact RKHS solution of Proposition 2
set.seed(14)
d <- sim_data(60, 5, 12, 3, 1, 2, TH$slow, 0.1)
tr <- 1:60; idx_tr <- d$idx[tr, ]; ys <- (d$y[tr] - mean(d$y[tr])) / sd(d$y[tr]); be <- d$w; lam <- 0.05
hf <- sort(unique(as.vector(idx_tr))); h <- sd(d$x[hf])
Gall <- exp(-outer(d$x[hf], d$x[hf], "-")^2 / (2 * h^2))
W <- matrix(0, 60, length(hf))
for (t in 1:60) W[t, match(idx_tr[t, ], hf)] <- be
Kb <- W %*% Gall %*% t(W)
C <- diag(60) - 1 / 60
exact_fit <- drop(C %*% Kb %*% C %*% solve(C %*% Kb %*% C + lam * diag(60), ys))
one_step <- function(q) {
  zz <- if (q >= length(hf)) d$x[hf] else quantile(d$x[hf], (1:q - 0.5) / q, names = FALSE)
  b <- kn_basis(zz, h); Psi <- kn_features(b, d$x); B <- kn_stack(Psi, idx_tr)
  Z <- matrix(B %*% be, 60, ncol(Psi)); Zc <- Z - rep(colMeans(Z), each = 60)
  a <- solve(crossprod(Zc) + diag(lam, ncol(Psi)), crossprod(Zc, ys))
  drop(Zc %*% a)
}
g_all <- one_step(length(hf)); g25 <- one_step(25)
check("all-landmark basis reproduces the exact K_beta solution", max(abs(g_all - exact_fit)) < 1e-4, sprintf("max gap %.2e", max(abs(g_all - exact_fit))))
check("25-landmark basis is close to the exact solution", max(abs(g25 - exact_fit)) < 1e-3, sprintf("max gap %.2e", max(abs(g25 - exact_fit))))

## 4 recovery with a long sample and low noise
for (ph in 1:3) {
  set.seed(100 + ph)
  d <- sim_data(1500, 50, 40, 3, 1, ph, TH$slow, 0.02)
  f <- kn_fit_cv(d$y, d$x, d$idx, 1:1500, 3, K = 3L)
  be <- beta_error(f$beta, d$w); pe <- phi_error(kn_phi(f, d$grid_x), d$phi_star)
  fc <- kn_predict(f, d$idx[1501:1550, ])
  check(sprintf("recovery phi type %d: beta L1 and phi MAE small", ph), be < 0.25 && pe < 0.05,
        sprintf("beta_L1=%.3f phi_MAE=%.4f lam1=%g lam2=%g hm=%g", be, pe, f$lam1, f$lam2, f$hm))
  check(sprintf("recovery phi type %d: forecast close to oracle", ph), mean(abs(fc - d$y[1501:1550])) < 1.5 * mean(abs(d$mu[1501:1550] - d$y[1501:1550])),
        sprintf("KN=%.4f oracle=%.4f", mean(abs(fc - d$y[1501:1550])), mean(abs(d$mu[1501:1550] - d$y[1501:1550]))))
}

## 5 no use of test rows
set.seed(15)
d <- sim_data(100, 10, 30, 3, 1, 2, TH$slow, 0.1)
f1 <- kn_fit_cv(d$y, d$x, d$idx, 1:100, 3)
y2 <- d$y; y2[101:110] <- y2[101:110] + 100
f2 <- kn_fit_cv(y2, d$x, d$idx, 1:100, 3)
check("changing y in test rows leaves the KN fit unchanged", identical(f1$beta, f2$beta) && identical(f1$a, f2$a))
k1 <- krr_fit_cv(d$y, d$X, 1:100, 101:110, 3); k2 <- krr_fit_cv(y2, d$X, 1:100, 101:110, 3)
check("changing y in test rows leaves the KRR forecast unchanged", identical(k1$pred, k2$pred))

## 6 CV folds and filter
fo <- block_folds(103, 5, 7)
check("validation blocks are contiguous and cover all rows", identical(sort(unlist(lapply(fo, `[[`, "val"))), 1:103) && all(sapply(fo, function(z) all(diff(z$val) == 1))))
check("training rows keep the gap from the validation block", all(sapply(fo, function(z) min(abs(outer(z$train, z$val, "-"))) > 7)))
fl <- insanity_filter(c(0, 100, -100, NA), c(-1, 0, 1))
check("filter replaces only implausible forecasts, with the training mean", identical(fl$f, c(0, 0, 0, 0)) && fl$flagged == 3L)

## 7 benchmarks
set.seed(16)
d <- sim_data(800, 50, 30, 3, 1, 1, TH$slow, 0.1)
tr <- 1:800; te <- 801:850
nl <- nl_fit(d$y[tr], d$X[tr, ])
check("NL coefficients recover the Almon weights", beta_error(nl$beta, d$w) < 0.1, sprintf("beta_L1=%.3f sum=%.3f", beta_error(nl$beta, d$w), sum(nl$beta)))
fnl <- nl$alpha + drop(d$X[te, ] %*% nl$beta)
check("NL forecast is close to the oracle for linear phi", mean(abs(fnl - d$y[te])) < 1.1 * mean(abs(d$mu[te] - d$y[te])),
      sprintf("NL=%.4f oracle=%.4f", mean(abs(fnl - d$y[te])), mean(abs(d$mu[te] - d$y[te]))))
check("NL recovers the scale 1.5 and the weights parameter", abs(nl$b - 1.5) < 0.05 && abs(nl$theta[2] + 0.006) < 0.002, sprintf("b=%.3f theta2=%.4f", nl$b, nl$theta[2]))
oc <- optim(c(0.5, nl$b, nl$theta), function(p) sum((d$y[tr] - p[1] - p[2] * drop(d$X[tr, ] %*% almon_weights(30, p[3:4])))^2), control = list(maxit = 4000, reltol = 1e-12))
check("variable projection reaches the same RSS as a direct four-parameter NLS", abs(oc$value - sum((d$y[tr] - nl$alpha - d$X[tr, ] %*% nl$beta)^2)) < 1e-3 * oc$value)
if (requireNamespace("midasr", quietly = TRUE)) {
  y_pad <- c(rep(NA_real_, d$p0), d$y[tr]); xs <- d$x[seq_len((800 + d$p0) * 3)]
  mm <- midasr::midas_r(y_pad ~ mls(xs, 0:30, 3, nealmon), start = list(xs = c(1, 0, -0.005)))
  check("NL forecast agrees with midasr::midas_r", max(abs(mm$midas_coefficients[-1] - nl$beta)) < 1e-2)
} else cat("SKIP  midasr is not installed under this R, so the midas_r cross-check did not run\n")
npf <- np_fit_cv(d$y[tr], d$X[tr, ], 3)
check("NP forecast is close to the oracle for linear phi", mean(abs(npf$alpha + d$X[te, ] %*% npf$beta - d$y[te])) < 1.15 * mean(abs(d$mu[te] - d$y[te])))
kc <- exp(-0.5 * as.matrix(dist(d$X[c(1:100, 801), ]))^2)
check("KRR at the old fixed bandwidth has K near the identity at J=30 (motivates median heuristic)", median(kc[upper.tri(kc)]) < 1e-5, sprintf("median offdiag %.1e", median(kc[upper.tri(kc)])))
set.seed(17)
d <- sim_data(200, 30, 50, 3, 1, 3, TH$fast, 0.1)
si <- si_fit(d$y[1:200], d$X[1:200, ])
fs <- si_predict(si, d$X[201:230, ])
check("SI forecast beats the mean when the index is informative", mean(abs(fs - d$y[201:230])) < mean(abs(mean(d$y[1:200]) - d$y[201:230])),
      sprintf("SI=%.4f mean=%.4f", mean(abs(fs - d$y[201:230])), mean(abs(mean(d$y[1:200]) - d$y[201:230]))))
set.seed(18)
d <- sim_data(400, 50, 10, 3, 1, 3, TH$fast, 0.05)
npf <- np_fit_cv(d$y[1:400], d$X[1:400, ], 3)
ff <- fnp_fit(d$y[1:400], d$X[1:400, ], npf$lam, df = 5)
ep <- fnp_predict(ff, d$X[401:450, ])
check("FNP forecast is finite and beats the mean", all(is.finite(ep)) && mean(abs(ep - d$y[401:450])) < mean(abs(mean(d$y[1:400]) - d$y[401:450])),
      sprintf("FNP=%.4f mean=%.4f iters=%d", mean(abs(ep - d$y[401:450])), mean(abs(mean(d$y[1:400]) - d$y[401:450])), ff$iters))

f2 <- fnp_fit(d$y[1:400], 3 + 2 * d$X[1:400, ], npf$lam, df = 5)
e2 <- fnp_predict(f2, 3 + 2 * d$X[401:450, ])
check("FNP standardises its inputs, so location and scale of x do not change the forecast", max(abs(e2 - ep)) < 1e-6, sprintf("max gap %.1e", max(abs(e2 - ep))))
set.seed(19)
d <- sim_data(100, 10, 8, 8, 1, 2, TH$fast, sqrt(0.125))
check("Wei and Nason layout J = m gives J+1 lags spanning one low-frequency period", ncol(d$X) == 9 && d$idx[1, 1] - d$idx[1, 9] == 8)
ws <- signed_weights(100L)
check("grid D profile sums to one, changes sign at lag 10, negative mass near 0.40", abs(sum(ws) - 1) < 1e-12 && ws[11] == 0 && all(ws[1:10] > 0) && all(ws[12:30] < 0) && abs(-sum(ws[ws < 0]) - 0.40) < 0.005)
set.seed(20)
d <- sim_data(400, 20, 100, 7, 1, 1, "signed", 0.02)
check("grid D data use the signed profile", identical(d$w, ws) && abs(sd(d$y - (0.5 + 1.5 * d$X %*% ws)) - 0.02) < 0.003)
fk <- kn_fit_cv(d$y, d$x, d$idx, 1:400, 7, constraint = "sum")
check("the estimator without the sign constraint recovers a signed profile at low noise", beta_error(fk$beta, ws) < 0.35, sprintf("beta_L1=%.3f", beta_error(fk$beta, ws)))

## 8 run_one
cell <- list(cell_id = 1L, T = 80L, H = 20L, J = 20L, m = 3L, x = 3L, phi = 2L, theta = "slow", sigma = 0.1)
r1 <- run_one(cell, 5L, c("oracle", "mean", "ar1", "nl", "np", "si", "krr", "fnp", "kn"))
r2 <- run_one(cell, 5L, c("oracle", "mean", "ar1", "nl", "np", "si", "krr", "fnp", "kn"))
check("run_one is reproducible for a given cell and replication", isTRUE(all.equal(r1$mae, r2$mae)))
check("oracle has zero beta and phi error", r1$beta_l1[r1$method == "oracle"] == 0 && r1$phi_mae[r1$method == "oracle"] == 0)
print(r1[, c("method", "mae", "mse", "flagged", "beta_l1", "phi_mae", "seconds", "lam1", "lam2", "hm", "iters", "conv")], digits = 3)
cat(sprintf("\n%d passed, %d failed\n", n_pass, n_fail))
