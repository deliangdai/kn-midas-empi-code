## Held-out simulation design of the revision of 2026-11-10 (concerns M6, M7 and M8).
##
## The design was fixed before any run and no setting of KN-MIDAS was changed for it: the grids, the number
## of landmarks, the starting values and the stopping rule are those of the paper.
##
##   T = 200, J = 100, m = 7, H = 20 evaluation rows, intercept 0.5, phi scaled by 1.5 as in the paper.
##   phi:      |x|,  1{x > 0},  sin(2x)
##   x:        i.i.d. N(0,1),  i.i.d. (chi^2_3 - 3) / 6^(1/2)   (mean 0, variance 1, skewed to the right)
##   weights:  hump       c_j proportional to exp(0.12 j - 0.004 j^2), mode at lag 15,
##             two-regime c_j proportional to 3 on lags 0 to 6 and 1 on lags 7 to 48, zero beyond
##   noise:    variance 0.125 and 0.01
## That is 24 cells. Seeds are BASE_SEED + 100000 * cell + replication.
##
## Methods: the benchmarks of the paper (mean, NL, NP, SI, KRR, FNP with damping 0.01), KN-MIDAS, KN^0,
## KN-MIDAS on the hyperplane (KN^*), and three comparators that the paper did not have:
##   fnpcv  FNP with (damping, degrees of freedom) chosen from {0.01, 0.1, 0.5} x {3, 6} by the block
##          cross-validation that KN-MIDAS uses,
##   clip   weights proportional to max(L - j, 0) with one free end point L, the function fitted by the
##          same kernel ridge, and (L, bandwidth, lambda_2) chosen by the same block cross-validation,
##   gam    the penalised surface model  y = a + (J+1)^(-1) sum_j F(x_{t,j}, j) + e  with F a tensor
##          product of cubic regression splines (10 by 10), smoothing parameters by REML (mgcv). This is
##          the form of the penalised distributed lag non-linear model and of the functional generalized
##          additive model.
##
## Replications: 100 per cell. The two FNP variants take about 54 of the 61 seconds of a replication, so
## they are run on the first 30 replications of each cell, as the paper runs FNP on a subset. Both numbers
## were fixed from the timing of replication 0, which is outside the design, before any replication of
## the design was run.
##
## Usage:  Rscript sim_extension_26_11_10.R            full run (KN_WORKERS, KN_REPS, KN_FNP_REPS)
##         Rscript sim_extension_26_11_10.R time       one replication outside the design, with timings

args_all <- commandArgs(FALSE)
f_arg <- sub("^--file=", "", args_all[grep("^--file=", args_all)])
here <- if (length(f_arg)) dirname(normalizePath(f_arg)) else getwd()
core <- normalizePath(file.path(here, "..", "..", "rebuild_26_11_04", "kn_midas_core_26_11_04.R"))
out_dir <- file.path(here, "..", "results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
source(core)
suppressPackageStartupMessages(library(mgcv))

BASE_SEED <- 20261110L + 9000000L
T_TRAIN <- 200L; H_EVAL <- 20L; J_WIN <- 100L; M_RATIO <- 7L
CLIP_ENDS <- c(2, 3, 5, 8, 12, 18, 27, 40, 60, 90, 135, 200, 400, Inf)

cells <- expand.grid(noise = c(0.125, 0.01), profile = c("hump", "two"), xlaw = c("normal", "chisq"),
                     phi = c("abs", "step", "sine"), stringsAsFactors = FALSE)
cells$cell_id <- seq_len(nrow(cells))

ext_phi <- list(abs = function(x) abs(x), step = function(x) as.numeric(x > 0), sine = function(x) sin(2 * x))
ext_x <- function(law, n) if (law == "normal") rnorm(n) else (rchisq(n, 3) - 3) / sqrt(6)
ext_w <- function(profile, J) {
  j <- 0:J
  w <- if (profile == "hump") exp(0.12 * j - 0.004 * j^2) else 3 * (j <= 6) + (j >= 7 & j <= 48)
  w / sum(w)
}

## same layout as sim_data() of the core file
ext_data <- function(T_train, H, J, m, law, phi, profile, sigma, n_grid = 400L) {
  p0 <- ceiling(J / m); Tt <- T_train + H
  x <- ext_x(law, (Tt + p0) * m)
  idx <- outer(seq_len(Tt), 0:J, function(t, j) (t + p0) * m - j)
  X <- matrix(x[idx], Tt, J + 1L)
  w <- ext_w(profile, J)
  ph <- ext_phi[[phi]]
  mu <- 0.5 + 1.5 * drop(matrix(ph(X), Tt, J + 1L) %*% w)
  y <- mu + rnorm(Tt, 0, sigma)
  grid_x <- ext_x(law, n_grid)
  list(x = x, idx = idx, X = X, y = y, mu = mu, w = w, p0 = p0, m = m, J = J, T_train = T_train, H = H,
       grid_x = grid_x, phi_star = 1.5 * ph(grid_x), sigma = sigma)
}

## weights proportional to max(L - j, 0), kernel ridge for phi, block cross-validation over (L, h, lambda_2)
clip_fit <- function(y, x, idx, train, new, m, ends = CLIP_ENDS, q = 25L, K = 5L, grid = KN_GRID) {
  n <- length(train); J <- ncol(idx) - 1L
  ybar <- mean(y[train]); sy <- sd(y[train]); ys <- (y[train] - ybar) / sy
  xs <- x[unique(as.vector(idx[train, ]))]; sx <- sd(xs)
  z <- quantile(xs, probs = (seq_len(q) - 0.5) / q, names = FALSE)
  folds <- block_folds(n, K, cv_gap(J, m, n))
  Wm <- vapply(ends, function(L) { w <- if (is.finite(L)) pmax(L - 0:J, 0) else rep(1, J + 1L); w / sum(w) }, numeric(J + 1L))
  ridge <- function(Z, yv, l2) {
    cm <- colMeans(Z); Zc <- Z - rep(cm, each = nrow(Z))
    list(a = solve(crossprod(Zc) + diag(l2, ncol(Z)), crossprod(Zc, yv - mean(yv))), cm = cm, ym = mean(yv))
  }
  best <- list(cv = Inf)
  for (ih in seq_along(grid$hm)) {
    b <- kn_basis(z, grid$hm[ih] * sx)
    Psi <- kn_features(b, x); r <- ncol(Psi)
    Bst <- kn_stack(Psi, idx[train, , drop = FALSE])
    for (ie in seq_along(ends)) {
      Z <- matrix(Bst %*% Wm[, ie], n, r)
      for (l2 in grid$lam2) {
        cv <- mean(vapply(folds, function(f) {
          ft <- ridge(Z[f$train, , drop = FALSE], ys[f$train], l2)
          pred <- ft$ym + drop((Z[f$val, , drop = FALSE] - rep(ft$cm, each = length(f$val))) %*% ft$a)
          mean((ys[f$val] - pred)^2)
        }, numeric(1L)))
        if (cv < best$cv) best <- list(cv = cv, ih = ih, ie = ie, l2 = l2, basis = b, Psi = Psi, Z = Z)
      }
    }
  }
  ft <- ridge(best$Z, ys, best$l2)
  w <- Wm[, best$ie]
  Znew <- matrix(kn_stack(best$Psi, idx[new, , drop = FALSE]) %*% w, length(new), ncol(best$Psi))
  list(pred = ybar + sy * drop((Znew - rep(ft$cm, each = length(new))) %*% ft$a), beta = w, a = drop(ft$a),
       basis = best$basis, sy = sy, lam2 = best$l2, hm = grid$hm[best$ih], end = ends[best$ie])
}

## FNP with damping and degrees of freedom chosen by the block cross-validation of KN-MIDAS
fnp_cv <- function(y_tr, X_tr, m, damps = c(0.01, 0.1, 0.5), dfs = c(3, 6)) {
  n <- length(y_tr); J <- ncol(X_tr) - 1L
  npf <- np_fit_cv(y_tr, X_tr, m)
  folds <- block_folds(n, 5L, cv_gap(J, m, n))
  gr <- expand.grid(damp = damps, df = dfs)
  sc <- vapply(seq_len(nrow(gr)), function(i) {
    mean(vapply(folds, function(f) {
      ft <- tryCatch(fnp_fit(y_tr[f$train], X_tr[f$train, , drop = FALSE], npf$lam, df = gr$df[i], kmax0 = 20L,
                             damp = gr$damp[i]), error = function(e) NULL)
      if (is.null(ft)) return(Inf)
      mean((y_tr[f$val] - fnp_predict(ft, X_tr[f$val, , drop = FALSE]))^2)
    }, numeric(1L)))
  }, numeric(1L))
  i <- which.min(sc)
  fit <- fnp_fit(y_tr, X_tr, npf$lam, df = gr$df[i], damp = gr$damp[i])
  fit$damp <- gr$damp[i]
  fit
}

## penalised surface model with the summation convention of mgcv
gam_surface <- function(y_tr, X_tr, X_te) {
  J1 <- ncol(X_tr)
  mk <- function(X) list(X = X, L = matrix(0:(J1 - 1L), nrow(X), J1, byrow = TRUE), W = matrix(1 / J1, nrow(X), J1))
  dtr <- mk(X_tr); dtr$y <- y_tr
  fit <- mgcv::gam(y ~ te(X, L, by = W, k = c(10, 10)), data = dtr, method = "REML")
  list(pred = as.numeric(predict(fit, newdata = mk(X_te))), edf = sum(fit$edf))
}

one_rep <- function(cell, rep_id, methods = c("oracle", "mean", "np", "nl", "si", "krr", "fnp", "fnpcv", "kn", "kn0", "kns", "clip", "gam")) {
  set.seed(BASE_SEED + 100000L * cell$cell_id + rep_id)
  d <- ext_data(T_TRAIN, H_EVAL, J_WIN, M_RATIO, cell$xlaw, cell$phi, cell$profile, sqrt(cell$noise))
  tr <- seq_len(d$T_train); te <- (d$T_train + 1L):(d$T_train + d$H)
  y_tr <- d$y[tr]; X_tr <- d$X[tr, , drop = FALSE]; X_te <- d$X[te, , drop = FALSE]
  timed <- function(expr) { t0 <- proc.time()[["elapsed"]]; v <- expr; list(v = v, s = proc.time()[["elapsed"]] - t0) }
  sc <- function(method, f, secs, beta = NA, phi_hat = NULL, extra = list(), tune = NA_real_) {
    z <- score_row(method, f, d, y_tr, secs, beta = beta, phi_hat = phi_hat, extra = extra)
    z$mse_mu <- mean((insanity_filter(f, y_tr)$f - d$mu[te])^2)
    z$beta_sq <- if (length(beta) > 1L) sum(beta^2) else NA_real_
    z$tune <- tune
    z
  }
  fail <- function(method, secs) sc(method, rep(mean(y_tr), d$H), secs, extra = list(failed = TRUE))
  out <- list()
  if ("oracle" %in% methods) out$oracle <- sc("oracle", d$mu[te], 0, beta = d$w, phi_hat = d$phi_star)
  if ("mean" %in% methods) out$mean <- sc("mean", rep(mean(y_tr), d$H), 0)
  if ("np" %in% methods) {
    r <- timed(np_fit_cv(y_tr, X_tr, d$m))
    out$np <- sc("np", r$v$alpha + drop(X_te %*% r$v$beta), r$s, beta = r$v$beta, phi_hat = sum(r$v$beta) * d$grid_x,
                 extra = list(lam1 = r$v$lam))
  }
  if ("nl" %in% methods) {
    r <- timed(tryCatch(nl_fit(y_tr, X_tr), error = function(e) NULL))
    out$nl <- if (is.null(r$v)) fail("nl", r$s) else
      sc("nl", r$v$alpha + drop(X_te %*% r$v$beta), r$s, beta = r$v$beta, phi_hat = sum(r$v$beta) * d$grid_x)
  }
  if ("si" %in% methods) {
    r <- timed(tryCatch({ fi <- si_fit(y_tr, X_tr); list(fit = fi, f = si_predict(fi, X_te)) }, error = function(e) NULL))
    out$si <- if (is.null(r$v)) fail("si", r$s) else sc("si", r$v$f, r$s, beta = r$v$fit$beta, extra = list(hm = r$v$fit$h))
  }
  if ("krr" %in% methods) {
    r <- timed(krr_fit_cv(d$y, d$X, tr, te, d$m))
    out$krr <- sc("krr", r$v$pred, r$s, extra = list(lam2 = r$v$lam, hm = r$v$gm))
  }
  if ("fnp" %in% methods) {
    r <- timed(tryCatch({
      npf <- np_fit_cv(y_tr, X_tr, d$m)
      cut <- floor(0.8 * d$T_train); a <- seq_len(cut); v <- (cut + 1L):d$T_train
      s2 <- vapply(c(3, 6), function(df) {
        ft <- fnp_fit(y_tr[a], X_tr[a, , drop = FALSE], npf$lam, df = df, kmax0 = 20L, damp = 0.01)
        sum((y_tr[v] - fnp_predict(ft, X_tr[v, , drop = FALSE]))^2)
      }, numeric(1L))
      fnp_fit(y_tr, X_tr, npf$lam, df = c(3, 6)[which.min(s2)], damp = 0.01)
    }, error = function(e) NULL))
    out$fnp <- if (is.null(r$v)) fail("fnp", r$s) else
      sc("fnp", fnp_predict(r$v, X_te), r$s, beta = r$v$beta, phi_hat = sum(r$v$beta) * fnp_phi(r$v, d$grid_x),
         extra = list(hm = r$v$df, iters = r$v$iters, conv = r$v$conv), tune = 0.01)
  }
  if ("fnpcv" %in% methods) {
    r <- timed(tryCatch(fnp_cv(y_tr, X_tr, d$m), error = function(e) NULL))
    out$fnpcv <- if (is.null(r$v)) fail("fnpcv", r$s) else
      sc("fnpcv", fnp_predict(r$v, X_te), r$s, beta = r$v$beta, phi_hat = sum(r$v$beta) * fnp_phi(r$v, d$grid_x),
         extra = list(hm = r$v$df, iters = r$v$iters, conv = r$v$conv), tune = r$v$damp)
  }
  kn_run <- function(tag, ...) {
    r <- timed(tryCatch(kn_fit_cv(d$y, d$x, d$idx, tr, d$m, ...), error = function(e) NULL))
    if (is.null(r$v)) return(fail(tag, r$s))
    fi <- r$v
    sc(tag, kn_predict(fi, d$idx[te, , drop = FALSE]), r$s, beta = fi$beta, phi_hat = kn_phi(fi, d$grid_x),
       extra = list(lam1 = fi$lam1, lam2 = fi$lam2, hm = fi$hm, iters = fi$iters, conv = fi$conv))
  }
  if ("kn" %in% methods) out$kn <- kn_run("kn")
  if ("kn0" %in% methods) out$kn0 <- kn_run("kn0", se_rule = FALSE)
  if ("kns" %in% methods) out$kns <- kn_run("kns", constraint = "sum")
  if ("clip" %in% methods) {
    r <- timed(tryCatch(clip_fit(d$y, d$x, d$idx, tr, te, d$m), error = function(e) NULL))
    out$clip <- if (is.null(r$v)) fail("clip", r$s) else
      sc("clip", r$v$pred, r$s, beta = r$v$beta, phi_hat = r$v$sy * drop(kn_features(r$v$basis, d$grid_x) %*% r$v$a),
         extra = list(lam2 = r$v$lam2, hm = r$v$hm), tune = r$v$end)
  }
  if ("gam" %in% methods) {
    r <- timed(tryCatch(gam_surface(y_tr, X_tr, X_te), error = function(e) NULL))
    out$gam <- if (is.null(r$v)) fail("gam", r$s) else sc("gam", r$v$pred, r$s, tune = r$v$edf)
  }
  res <- do.call(rbind, out)
  res$rep <- rep_id; res$cell_id <- cell$cell_id
  rownames(res) <- NULL
  res
}

mode <- commandArgs(TRUE)
if (length(mode) && mode[1L] == "time") {
  ## replication 0 is outside the design (replications are numbered from 1)
  for (i in c(1L, 12L, 23L)) {
    z <- one_rep(cells[i, ], 0L)
    cat(sprintf("\ncell %d: %s, %s, %s, noise %g\n", i, cells$phi[i], cells$xlaw[i], cells$profile[i], cells$noise[i]))
    print(z[, c("method", "mae", "mse", "mse_mu", "beta_l1", "beta_sq", "seconds", "lam1", "lam2", "tune", "failed")], digits = 3)
  }
  quit(save = "no")
}

suppressPackageStartupMessages(library(parallel))
n_workers <- as.integer(Sys.getenv("KN_WORKERS", "14"))
n_reps <- as.integer(Sys.getenv("KN_REPS", "100"))
n_fnp <- as.integer(Sys.getenv("KN_FNP_REPS", "30"))
ALL_METHODS <- c("oracle", "mean", "np", "nl", "si", "krr", "fnp", "fnpcv", "kn", "kn0", "kns", "clip", "gam")
cl <- makeCluster(n_workers)
clusterExport(cl, c("core", "BASE_SEED", "T_TRAIN", "H_EVAL", "J_WIN", "M_RATIO", "CLIP_ENDS", "ext_phi", "ext_x", "ext_w",
                    "ext_data", "clip_fit", "fnp_cv", "gam_surface", "one_rep"))
invisible(clusterEvalQ(cl, { source(core); suppressPackageStartupMessages(library(mgcv)) }))
res <- list()
for (i in seq_len(nrow(cells))) {
  t0 <- proc.time()[["elapsed"]]
  cell <- cells[i, ]
  rr <- clusterApplyLB(cl, seq_len(n_reps), function(rep_id, cell, n_fnp, all_methods) {
    mm <- if (rep_id <= n_fnp) all_methods else setdiff(all_methods, c("fnp", "fnpcv"))
    tryCatch(one_rep(cell, rep_id, mm), error = function(e) data.frame(cell_id = cell$cell_id, rep = rep_id, error = conditionMessage(e)))
  }, cell = cell, n_fnp = n_fnp, all_methods = ALL_METHODS)
  ok <- vapply(rr, function(z) is.null(z$error), logical(1L))
  res[[i]] <- do.call(rbind, rr[ok])
  cat(sprintf("cell %d done: %d of %d replications, %.0f s\n", i, sum(ok), n_reps, proc.time()[["elapsed"]] - t0))
  if (any(!ok)) print(do.call(rbind, rr[!ok]))
  saveRDS(list(cells = cells, res = do.call(rbind, res)), file.path(out_dir, "sim_extension_26_11_10.rds"))
}
stopCluster(cl)
write.csv(merge(cells, do.call(rbind, res), by = "cell_id"), file.path(out_dir, "sim_extension_26_11_10.csv"), row.names = FALSE)
cat("finished\n")
