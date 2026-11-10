# Unit tests for the multi-regressor code. Usage: Rscript test_kn_multi_26_11_05.R
args <- commandArgs(FALSE)
this <- dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
root <- dirname(dirname(this))
source(file.path(root, "rebuild_26_11_04", "kn_midas_core_26_11_04.R"))
source(file.path(this, "kn_midas_multi_26_11_05.R"))
passed <- 0L; failed <- 0L
check <- function(name, ok, detail = "") {
  if (isTRUE(ok)) { passed <<- passed + 1L; cat("PASS", name, detail, "\n") }
  else { failed <<- failed + 1L; cat("FAIL", name, detail, "\n") }
}

## With one regressor the multi-regressor code reproduces the single-regressor code
set.seed(1)
d <- sim_data(150, 20, 40, 7, 1L, 2L, c(0.0007, -0.006), 0.1)
tr <- seq_len(150); te <- 151:170
f1 <- kn_fit_cv(d$y, d$x, d$idx, tr, d$m)
f2 <- kn_multi_fit_cv(d$y, list(d$x), list(d$idx), tr, d$m)
check("N=1 KN: same tuning", f1$lam1 == f2$lam1 && f1$lam2 == f2$lam2 && f1$hm == f2$hm)
check("N=1 KN: same weights", max(abs(f1$beta - f2$beta[[1]])) < 1e-8, sprintf("gap %.1e", max(abs(f1$beta - f2$beta[[1]]))))
p1 <- kn_predict(f1, d$idx[te, ]); p2 <- kn_multi_predict(f2, list(d$idx[te, ]))
check("N=1 KN: same forecasts", max(abs(p1 - p2)) < 1e-8, sprintf("gap %.1e", max(abs(p1 - p2))))
check("N=1 KN: same phi", max(abs(kn_phi(f1, d$grid_x) - kn_multi_phi(f2, 1L, d$grid_x))) < 1e-8)

np1 <- np_fit_cv(d$y[tr], d$X[tr, ], d$m); np2 <- np_multi_fit_cv(d$y[tr], d$X[tr, ], d$J, d$m)
check("N=1 NP: same fit", max(abs(np1$beta - np2$beta)) < 1e-10 && np1$lam == np2$lam)
nl1 <- nl_fit(d$y[tr], d$X[tr, ]); nl2 <- nl_multi_fit(d$y[tr], list(d$X[tr, ]))
check("N=1 NL: same fit", max(abs(nl1$beta - nl2$beta[[1]])) < 1e-10)
fn1 <- fnp_fit(d$y[tr], d$X[tr, ], np1$lam, df = 3, kmax0 = 15L)
fn2 <- fnp_multi_fit(d$y[tr], list(d$X[tr, ]), np1$lam, df = 3, kmax0 = 15L)
check("N=1 FNP: same coefficients", max(abs(fn1$beta - fn2$beta[[1]])) < 1e-10, sprintf("gap %.1e", max(abs(fn1$beta - fn2$beta[[1]]))))
check("N=1 FNP: same forecasts", max(abs(fnp_predict(fn1, d$X[te, ]) - fnp_multi_predict(fn2, list(d$X[te, ])))) < 1e-10)

## The objective, the constraint and the block optimality with two regressors
set.seed(2)
th <- c(0.0007, -0.006)
dm <- sim_data_multi(200, 20, 30, 7, 1L, c(2L, 1L), th, 0.1)
tr <- 1:200; te <- 201:220
idx_tr <- lapply(dm$idxs, function(z) z[tr, , drop = FALSE])
ys <- (dm$y[tr] - mean(dm$y[tr])) / sd(dm$y[tr])
bases <- lapply(1:2, function(i) { v <- dm$xs[[i]][unique(as.vector(idx_tr[[i]]))]; kn_basis(quantile(v, (1:25 - 0.5) / 25, names = FALSE), sd(v)) })
Psis <- lapply(1:2, function(i) kn_features(bases[[i]], dm$xs[[i]]))
Bs <- lapply(1:2, function(i) kn_stack(Psis[[i]], idx_tr[[i]]))
DtDs <- rep(list(d2_penalty(30)), 2)
fb <- kn_multi_bcd(ys, Bs, Psis, idx_tr, DtDs, 1e3, 1, iters = 40L, tol = 1e-9, keep_path = TRUE)
check("N=2: objective never rises over half steps", all(diff(fb$path) <= 1e-9), sprintf("largest rise %.1e", max(diff(fb$path))))
check("N=2: weights on the simplex", all(vapply(fb$beta, function(b) all(b >= 0) && abs(sum(b) - 1) < 1e-10, logical(1L))))
## block optimality: no random feasible change of one block lowers the objective at the end of a converged run
Qfun <- function(betas, as) {
  fit <- Reduce(`+`, lapply(1:2, function(i) drop(matrix(drop(Psis[[i]] %*% as[[i]])[idx_tr[[i]]], 200, 31) %*% betas[[i]])))
  fit <- fit - mean(fit)
  sum((ys - mean(ys) - fit)^2) + 1 * sum(unlist(as)^2) + sum(vapply(betas, function(b) 1e3 * sum(drop(DtDs[[1]] %*% b) * b) + 1e-6 * sum(b^2), numeric(1L)))
}
Q0 <- Qfun(fb$beta, fb$a)
check("N=2: Q_end agrees with a direct evaluation", abs(Q0 - fb$Q_end) < 1e-8, sprintf("gap %.1e", abs(Q0 - fb$Q_end)))
worse <- vapply(1:2000, function(s) {
  set.seed(s); i <- sample(1:2, 1)
  v <- rexp(31); v <- v / sum(v)
  b2 <- fb$beta; b2[[i]] <- 0.9 * b2[[i]] + 0.1 * v
  Qfun(b2, fb$a) >= Q0 - 1e-6
}, logical(1L))
check("N=2: no feasible weight perturbation lowers the objective", all(worse), sprintf("%d of 2000", sum(worse)))
Zc <- do.call(cbind, lapply(1:2, function(i) matrix(Bs[[i]] %*% fb$beta[[i]], 200, ncol(Psis[[i]])))); Zc <- Zc - rep(colMeans(Zc), each = 200)
a_ex <- solve(crossprod(Zc) + diag(1, ncol(Zc)), crossprod(Zc, ys))
check("N=2: phi block is the exact ridge solution", max(abs(drop(a_ex) - unlist(fb$a))) < 1e-8)

## Proposition 1: with all distinct observations as landmarks, the ridge in the whitened basis is the closed form in K_beta
set.seed(21)
dr <- sim_data_multi(60, 0, 5, 3, 1L, c(2L, 1L), th, 0.1)
tr0 <- 1:60; idr <- lapply(dr$idxs, function(z) z[tr0, , drop = FALSE])
br <- list(kn_start(5, "decay"), kn_start(5, "flat"))
hs <- c(0.7, 1.3); lam <- 0.5
yy <- dr$y[tr0]; Cm <- diag(60) - 1 / 60
Kb <- Reduce(`+`, lapply(1:2, function(i) {
  X <- matrix(dr$xs[[i]][idr[[i]]], 60, 6)
  A <- matrix(0, 60, 60)
  for (j in 1:6) for (l in 1:6) A <- A + br[[i]][j] * br[[i]][l] * exp(-outer(X[, j], X[, l], "-")^2 / (2 * hs[i]^2))
  A
}))
chat <- solve(Cm %*% Kb %*% Cm + diag(lam, 60), Cm %*% yy)
fit_rep <- drop(Cm %*% Kb %*% chat)
Zr <- do.call(cbind, lapply(1:2, function(i) {
  z <- unique(dr$xs[[i]][unique(as.vector(idr[[i]]))])
  b <- kn_basis(z, hs[i]); P <- kn_features(b, dr$xs[[i]])
  matrix(kn_stack(P, idr[[i]]) %*% br[[i]], 60, ncol(P))
}))
Zr <- Zr - rep(colMeans(Zr), each = 60)
fit_bas <- drop(Zr %*% solve(crossprod(Zr) + diag(lam, ncol(Zr)), crossprod(Zr, yy - mean(yy))))
check("Proposition 1: closed form agrees with the whitened basis on all observations", max(abs(fit_rep - fit_bas)) < 1e-4, sprintf("gap %.1e", max(abs(fit_rep - fit_bas))))
check("Proposition 1: the solution c is centred", abs(sum(chat)) < 1e-10, sprintf("sum %.1e", sum(chat)))

## Recovery with two relevant regressors at low noise
set.seed(3)
dm2 <- sim_data_multi(800, 20, 30, 7, 1L, c(2L, 1L), th, 0.02)
fm2 <- kn_multi_fit_cv(dm2$y, dm2$xs, dm2$idxs, 1:800, dm2$m)
be <- vapply(fm2$beta, function(b) sum(abs(b - dm2$w)), numeric(1L))
pm <- vapply(1:2, function(i) phi_mse(kn_multi_phi(fm2, i, dm2$grids[[i]]), dm2$stars[[i]]), numeric(1L))
check("N=2: recovery of both weights at low noise", all(be < 0.15), sprintf("beta error %.3f %.3f", be[1], be[2]))
check("N=2: recovery of both functions at low noise", all(pm < 0.02), sprintf("phi MSE %.4f %.4f", pm[1], pm[2]))
pf <- kn_multi_predict(fm2, lapply(dm2$idxs, function(z) z[801:820, , drop = FALSE]))
check("N=2: forecasts near the conditional mean", mean(abs(pf - dm2$mu[801:820])) < 0.03, sprintf("%.4f", mean(abs(pf - dm2$mu[801:820]))))

## An irrelevant regressor gets a small component function
set.seed(4)
dm3 <- sim_data_multi(400, 20, 30, 7, 1L, c(2L, 0L), th, 0.05)
fm3 <- kn_multi_fit_cv(dm3$y, dm3$xs, dm3$idxs, 1:400, dm3$m)
s1 <- sd(kn_multi_phi(fm3, 1L, dm3$grids[[1]])); s2 <- sd(kn_multi_phi(fm3, 2L, dm3$grids[[2]]))
check("N=2: irrelevant regressor is small against the relevant one", s2 < 0.25 * s1, sprintf("sd %.3f and %.3f", s1, s2))

## No leakage: changing y in the test rows leaves the KN-MIDAS fit unchanged
y2 <- dm$y; y2[te] <- y2[te] + 100
g1 <- kn_multi_fit_cv(dm$y, dm$xs, dm$idxs, tr, dm$m); g2 <- kn_multi_fit_cv(y2, dm$xs, dm$idxs, tr, dm$m)
check("N=2: no leakage from test rows", identical(g1$beta, g2$beta) && identical(g1$a, g2$a))

## NL and FNP with two regressors: the benchmarks recover what they should
set.seed(5)
dm4 <- sim_data_multi(400, 20, 30, 7, 1L, c(1L, 1L), th, 0.02)
Xs <- lapply(1:2, function(i) matrix(dm4$xs[[i]][dm4$idxs[[i]][1:400, ]], 400, 31))
nlm <- nl_multi_fit(dm4$y[1:400], Xs)
be <- vapply(nlm$beta, function(b) sum(abs(b / sum(b) - dm4$w)), numeric(1L))
check("N=2 NL: recovers the weights", all(be < 0.05), sprintf("%.3f %.3f", be[1], be[2]))
check("N=2 NL: recovers the slopes", all(abs(vapply(nlm$beta, sum, numeric(1L)) - 1.5) < 0.02), sprintf("%.3f %.3f", sum(nlm$beta[[1]]), sum(nlm$beta[[2]])))
fm <- fnp_multi_run(dm4$y[1:400], Xs, dm4$m, kmax_holdout = 5L)
Xn <- lapply(1:2, function(i) matrix(dm4$xs[[i]][dm4$idxs[[i]][401:420, ]], 20, 31))
check("N=2 FNP: forecasts near the conditional mean for linear phi", mean(abs(fnp_multi_predict(fm, Xn) - dm4$mu[401:420])) < 0.03,
      sprintf("%.4f", mean(abs(fnp_multi_predict(fm, Xn) - dm4$mu[401:420]))))

## Data generator: signal is additive in the two regressors
set.seed(6)
dg <- sim_data_multi(50, 10, 20, 4, 1L, c(2L, 3L), th, 0)
m0 <- 0.5 + 1.5 * drop(matrix(exp(-dg$xs[[1]][dg$idxs[[1]]]^2), 60, 21) %*% dg$w) + 1.5 * drop(matrix(1 / (1 + exp(-dg$xs[[2]][dg$idxs[[2]]])), 60, 21) %*% dg$w)
check("Grid E data: mean equals the stated formula", max(abs(m0 - dg$mu)) < 1e-12 && max(abs(dg$y - dg$mu)) < 1e-12)
check("Grid E data: the two regressors differ", abs(cor(dg$xs[[1]], dg$xs[[2]])) < 0.3)

cat(sprintf("\n%d passed, %d failed\n", passed, failed))
