# KN-MIDAS with several high-frequency regressors, and the benchmarks with several regressors.
#
# Model:
#   y_{t+h} = alpha + sum_{i=1}^{N} sum_{j=0}^{J_i} beta_{i,j} phi_i(x_{i,t,j}) + eps_{t+h},
# with beta_i on the simplex for each i and phi_i in the RKHS of a Gaussian kernel. All regressors share lambda1,
# lambda2 and the bandwidth multiplier, and the bandwidth of regressor i is the multiplier times sd(x_i).
#
# Estimator: block coordinate descent with blocks a = (a_1, ..., a_N), beta_1, ..., beta_N on
#   Q = ||C(y - sum_i Z_i(beta_i) a_i)||^2 + lambda2 ||a||^2 + lambda1 sum_i ||D2 beta_i||^2 + eps sum_i ||beta_i||^2.
# With N = 1 this is the estimator in kn_midas_core_26_11_04.R, and the unit tests check that the two agree.
#
# Inputs: xs is a list of high-frequency vectors, and idxs a list of index matrices with T rows, where
# idxs[[i]][t, j + 1] is the position in xs[[i]] of lag j of regressor i at the end of period t.

## ------------------------------------------------------------------ KN-MIDAS

kn_multi_bcd <- function(ys, Bs, Psis, idx_list, DtDs, lam1, lam2, iters = 20L, tol = 1e-5,
                         eps = 1e-6, beta0 = NULL, keep_path = FALSE, exact_qp = TRUE) {
  N <- length(Bs); n <- length(ys)
  J1s <- vapply(idx_list, ncol, integer(1L)); rs <- vapply(Psis, ncol, integer(1L)); r <- sum(rs)
  ends <- cumsum(rs); starts <- c(1L, head(ends, -1L) + 1L)
  betas <- if (is.null(beta0)) lapply(J1s, function(p) rep(1 / p, p)) else beta0
  Ps <- lapply(seq_len(N), function(i) { P <- lam1 * DtDs[[i]]; diag(P) <- diag(P) + eps; P })
  Ir <- diag(lam2, r)
  a <- numeric(r); Qold <- Inf; path <- numeric(0); conv <- FALSE; it <- 0L
  make_Z <- function() {
    Zs <- lapply(seq_len(N), function(i) matrix(Bs[[i]] %*% betas[[i]], n, rs[i]))
    Z <- do.call(cbind, Zs)
    Z - rep(colMeans(Z), each = n)
  }
  make_Phi <- function(i) {
    pv <- drop(Psis[[i]] %*% a[starts[i]:ends[i]])
    Phi <- matrix(pv[idx_list[[i]]], n, J1s[i])
    list(pv = pv, Phi = Phi, Phic = Phi - rep(colMeans(Phi), each = n))
  }
  pen_val <- function() sum(vapply(seq_len(N), function(i) sum(drop(Ps[[i]] %*% betas[[i]]) * betas[[i]]), numeric(1L)))
  repeat {
    it <- it + 1L
    # block a, joint ridge for all component functions
    Zc <- make_Z()
    a <- drop(solve(crossprod(Zc) + Ir, crossprod(Zc, ys)))
    res <- ys - drop(Zc %*% a)
    Q1 <- sum(res^2) + lam2 * sum(a^2) + pen_val()
    # blocks beta_1, ..., beta_N, one at a time
    Phs <- lapply(seq_len(N), make_Phi)
    fit_i <- lapply(seq_len(N), function(i) drop(Phs[[i]]$Phic %*% betas[[i]]))
    for (i in seq_len(N)) {
      others <- if (N > 1L) Reduce(`+`, fit_i[-i]) else 0
      A <- crossprod(Phs[[i]]$Phic) + Ps[[i]]
      rhs <- drop(crossprod(Phs[[i]]$Phic, ys - others))
      betas[[i]] <- simplex_qp(A, rhs, betas[[i]], exact = exact_qp)
      fit_i[[i]] <- drop(Phs[[i]]$Phic %*% betas[[i]])
    }
    res <- ys - Reduce(`+`, fit_i)
    Q2 <- sum(res^2) + lam2 * sum(a^2) + pen_val()
    if (keep_path) path <- c(path, Q1, Q2)
    if (is.finite(Qold) && (Qold - Q2) <= tol * Qold) { conv <- TRUE; break }
    if (it >= iters) break
    Qold <- Q2
  }
  # end on the exact update of the component functions for the final weights
  Zc <- make_Z()
  a <- drop(solve(crossprod(Zc) + Ir, crossprod(Zc, ys)))
  Phs <- lapply(seq_len(N), make_Phi)
  fit <- Reduce(`+`, lapply(seq_len(N), function(i) drop(Phs[[i]]$Phi %*% betas[[i]])))
  alpha <- -mean(fit)
  Q_end <- sum((ys - fit - alpha)^2) + lam2 * sum(a^2) + pen_val()
  list(beta = betas, a = lapply(seq_len(N), function(i) a[starts[i]:ends[i]]), alpha = alpha, iters = it, conv = conv,
       path = path, Q_end = Q_end, pv = lapply(Phs, `[[`, "pv"))
}

# Fit with block CV on the training rows. Same sequential search and one-standard-error rule as kn_fit_cv.
kn_multi_fit_cv <- function(y, xs, idxs, train, m, q = 25L, K = 5L, grid = KN_GRID, cv_iters = 3L, cv_tol = 1e-3,
                            final_iters = 50L, final_tol = 1e-5, se_rule = TRUE, cv_start = "decay",
                            final_starts = c("decay", "flat"), eps = 1e-6, cv_exact = FALSE) {
  N <- length(xs); n <- length(train)
  Js <- vapply(idxs, function(z) ncol(z) - 1L, integer(1L))
  ybar <- mean(y[train]); sy <- sd(y[train])
  ys_all <- (y[train] - ybar) / sy
  idx_tr <- lapply(idxs, function(z) z[train, , drop = FALSE])
  sxs <- numeric(N); zs <- vector("list", N)
  for (i in seq_len(N)) {
    v <- xs[[i]][unique(as.vector(idx_tr[[i]]))]
    sxs[i] <- sd(v)
    zs[[i]] <- quantile(v, probs = (seq_len(q) - 0.5) / q, names = FALSE)
  }
  DtDs <- lapply(Js, d2_penalty)
  folds <- block_folds(n, K, cv_gap(max(Js), m, n))
  cache <- vector("list", length(grid$hm))
  get_cache <- function(ih) {
    if (is.null(cache[[ih]])) {
      bases <- lapply(seq_len(N), function(i) kn_basis(zs[[i]], grid$hm[ih] * sxs[i]))
      Psis <- lapply(seq_len(N), function(i) kn_features(bases[[i]], xs[[i]]))
      stacks <- lapply(folds, function(f) lapply(seq_len(N), function(i) kn_stack(Psis[[i]], idx_tr[[i]][f$train, , drop = FALSE])))
      cache[[ih]] <<- list(bases = bases, Psis = Psis, stacks = stacks)
    }
    cache[[ih]]
  }
  starts_of <- function(type) lapply(Js, function(J) kn_start(J, type))
  score <- function(ih, l1, l2) {
    ch <- get_cache(ih)
    fm <- numeric(length(folds))
    for (k in seq_along(folds)) {
      f <- folds[[k]]
      ytr <- ys_all[f$train]; yc <- ytr - mean(ytr)
      fit <- tryCatch(kn_multi_bcd(yc, ch$stacks[[k]], ch$Psis, lapply(idx_tr, function(z) z[f$train, , drop = FALSE]), DtDs, l1, l2,
                                   iters = cv_iters, tol = cv_tol, eps = eps, beta0 = starts_of(cv_start), exact_qp = cv_exact),
                      error = function(e) NULL)
      if (is.null(fit)) return(c(cv = Inf, se = Inf))
      pred <- mean(ytr) + fit$alpha
      for (i in seq_len(N)) pred <- pred + drop(matrix(fit$pv[[i]][idx_tr[[i]][f$val, ]], length(f$val), Js[i] + 1L) %*% fit$beta[[i]])
      fm[k] <- mean((ys_all[f$val] - pred)^2)
    }
    c(cv = mean(fm), se = sd(fm) / sqrt(length(fm)))
  }
  tab <- list()
  evaluate <- function(ih, l1, l2) {
    key <- paste(ih, l1, l2)
    if (is.null(tab[[key]])) {
      s <- score(ih, l1, l2)
      tab[[key]] <<- data.frame(ih = ih, l1 = l1, l2 = l2, cv = s[["cv"]], se = s[["se"]])
    }
    tab[[key]]$cv
  }
  l1_cur <- grid$lam1[ceiling(length(grid$lam1) / 2)]; ih_cur <- 1L
  v <- vapply(grid$lam2, function(l2) evaluate(ih_cur, l1_cur, l2), numeric(1L))
  l2_cur <- grid$lam2[which.min(v)]
  v <- vapply(seq_along(grid$hm), function(ih) evaluate(ih, l1_cur, l2_cur), numeric(1L))
  ih_cur <- which.min(v)
  v <- vapply(grid$lam1, function(l1) evaluate(ih_cur, l1, l2_cur), numeric(1L))
  l1_cur <- grid$lam1[which.min(v)]
  p <- match(l2_cur, grid$lam2)
  nb <- grid$lam2[c(max(1L, p - 1L), p, min(length(grid$lam2), p + 1L))]
  v <- vapply(nb, function(l2) evaluate(ih_cur, l1_cur, l2), numeric(1L))
  tb <- do.call(rbind, tab)
  bst <- tb[which.min(tb$cv), ]
  if (isTRUE(se_rule)) {
    ok <- tb[tb$ih == bst$ih & tb$cv <= bst$cv + bst$se, ]
    ok <- ok[order(-ok$l2, -ok$l1), ]
    bst <- ok[1L, ]
  }
  ch <- get_cache(bst$ih)
  Bs <- lapply(seq_len(N), function(i) kn_stack(ch$Psis[[i]], idx_tr[[i]]))
  fits <- lapply(final_starts, function(s) kn_multi_bcd(ys_all, Bs, ch$Psis, idx_tr, DtDs, bst$l1, bst$l2, iters = final_iters,
                                                        tol = final_tol, eps = eps, beta0 = starts_of(s), keep_path = TRUE))
  fit <- fits[[which.min(vapply(fits, function(z) z$Q_end, numeric(1L)))]]
  list(beta = fit$beta, a = fit$a, alpha = fit$alpha, pv = fit$pv, ybar = ybar, sy = sy, bases = ch$bases,
       lam1 = bst$l1, lam2 = bst$l2, hm = grid$hm[bst$ih], iters = fit$iters, conv = fit$conv, Q_end = fit$Q_end)
}

kn_multi_predict <- function(fit, idx_new) {
  f <- rep(fit$alpha, nrow(idx_new[[1L]]))
  for (i in seq_along(idx_new)) f <- f + drop(matrix(fit$pv[[i]][idx_new[[i]]], nrow(idx_new[[i]]), ncol(idx_new[[i]])) %*% fit$beta[[i]])
  fit$ybar + fit$sy * f
}

kn_multi_phi <- function(fit, i, xv) fit$sy * drop(kn_features(fit$bases[[i]], xv) %*% fit$a[[i]])

## ------------------------------------------------------------------ NP-MIDAS with several regressors

block_diag <- function(ms) {
  p <- vapply(ms, nrow, integer(1L)); e <- cumsum(p); s <- c(1L, head(e, -1L) + 1L)
  A <- matrix(0, sum(p), sum(p))
  for (i in seq_along(ms)) A[s[i]:e[i], s[i]:e[i]] <- ms[[i]]
  A
}

# X is the cbind of the lag matrices, and Js the lag orders. One penalty for all regressors, by block CV.
np_multi_fit_cv <- function(y, X, Js, m, K = 5L, grid = 10^seq(-1, 7, 1)) {
  n <- nrow(X)
  DtD <- block_diag(lapply(Js, d2_penalty))
  folds <- block_folds(n, K, cv_gap(max(Js), m, n))
  pre <- lapply(folds, function(f) {
    Xm <- colMeans(X[f$train, , drop = FALSE]); ym <- mean(y[f$train])
    Xc <- X[f$train, , drop = FALSE] - rep(Xm, each = length(f$train))
    list(XtX = crossprod(Xc), Xty = crossprod(Xc, y[f$train] - ym), Xm = Xm, ym = ym)
  })
  sc <- sapply(grid, function(l) {
    s <- 0
    for (k in seq_along(folds)) {
      p <- pre[[k]]; f <- folds[[k]]
      b <- np_solve(p$XtX, p$Xty, DtD, l)
      s <- s + sum((y[f$val] - (p$ym + (X[f$val, , drop = FALSE] - rep(p$Xm, each = length(f$val))) %*% b))^2)
    }
    s
  })
  lam <- grid[which.min(sc)]
  Xm <- colMeans(X); ym <- mean(y); Xc <- X - rep(Xm, each = n)
  b <- drop(np_solve(crossprod(Xc), crossprod(Xc, y - ym), DtD, lam))
  list(beta = b, alpha = ym - sum(Xm * b), lam = lam)
}

## ------------------------------------------------------------------ NL-MIDAS with several regressors
# y = alpha + sum_i b_i sum_j w_j(theta_i) x_{i,t,j} + e, exponential Almon weights, by nonlinear least squares with
# variable projection for alpha and b. Each regressor starts from its own best one-regressor fit.
nl_multi_fit <- function(y, Xs, maxit = 200L) {
  N <- length(Xs)
  if (N == 1L) {
    f <- nl_fit(y, Xs[[1L]], maxit = maxit)
    return(list(alpha = f$alpha, beta = list(f$beta), theta = f$theta))
  }
  js <- lapply(Xs, function(X) 0:(ncol(X) - 1L))
  wf <- function(th, j) { z <- th[1L] * j + th[2L] * j^2; z <- z - max(z); w <- exp(z); w / sum(w) }
  yc <- y - mean(y)
  idxv <- function(par) lapply(seq_len(N), function(i) drop(Xs[[i]] %*% wf(par[(2L * i - 1L):(2L * i)], js[[i]])))
  rss <- function(par) {
    S <- do.call(cbind, idxv(par)); S <- S - rep(colMeans(S), each = nrow(S))
    if (any(!is.finite(S))) return(1e30)
    q <- qr(S)
    if (q$rank < N) return(1e30)
    sum(qr.resid(q, yc)^2)
  }
  st <- unlist(lapply(Xs, function(X) nl_fit(y, X, maxit = 50L)$theta))
  op <- optim(st, rss, method = "BFGS", control = list(maxit = maxit, parscale = rep(c(0.01, 0.001), N)))
  S <- do.call(cbind, idxv(op$par)); Sm <- colMeans(S); Sc <- S - rep(Sm, each = nrow(S))
  bs <- qr.coef(qr(Sc), yc)
  beta <- lapply(seq_len(N), function(i) bs[i] * wf(op$par[(2L * i - 1L):(2L * i)], js[[i]]))
  list(alpha = mean(y) - sum(Sm * bs), beta = beta, theta = op$par, b = bs, rss = op$value)
}

nl_multi_predict <- function(fit, Xs_new) {
  f <- rep(fit$alpha, nrow(Xs_new[[1L]]))
  for (i in seq_along(Xs_new)) f <- f + drop(Xs_new[[i]] %*% fit$beta[[i]])
  f
}

## ------------------------------------------------------------------ FNP-MIDAS with several regressors
# Algorithms 1 and 3 of Wei and Nason (2025) with the same settings and computational departures as fnp_fit.
# One backfitting sweep updates all coefficients, then each component function in turn from its partial residual.
# With N = 1 this is fnp_fit, and the unit tests check that the two agree.
fnp_multi_fit <- function(y, Xs, lam1, df = 5, tol = 1e-4, kmax0 = 100L, damp = 0.01, mass = 0.95, max_lags = 40L, n_g = 101L) {
  N <- length(Xs); n <- nrow(Xs[[1L]])
  J1s <- vapply(Xs, ncol, integer(1L)); e <- cumsum(J1s); s <- c(1L, head(e, -1L) + 1L)
  DtD <- block_diag(lapply(J1s - 1L, d2_penalty))
  mxs <- vapply(Xs, mean, numeric(1L)); sxs <- vapply(Xs, function(X) sd(as.vector(X)), numeric(1L))
  XZ <- lapply(seq_len(N), function(i) (Xs[[i]] - mxs[i]) / sxs[i])
  gs <- lapply(XZ, function(X) { rg <- range(X); seq(rg[1L], rg[2L], length.out = n_g) })
  phi_gs <- gs
  ym <- mean(y); yc <- y - ym
  coef_step <- function(phi_gs) {
    Phis <- lapply(seq_len(N), function(i) matrix(interp_lin(gs[[i]], phi_gs[[i]], as.vector(XZ[[i]])), n, J1s[i]))
    P <- do.call(cbind, Phis); Pm <- colMeans(P); Pc <- P - rep(Pm, each = n)
    b <- drop(np_solve(crossprod(Pc), crossprod(Pc, yc), DtD, lam1))
    list(Phis = Phis, beta = lapply(seq_len(N), function(i) b[s[i]:e[i]]), alpha = ym - sum(Pm * b))
  }
  rss_old <- Inf; k <- 0L; conv <- FALSE
  repeat {
    k <- k + 1L
    cs <- coef_step(phi_gs)
    fit_i <- lapply(seq_len(N), function(i) drop(cs$Phis[[i]] %*% cs$beta[[i]]))
    stop_now <- FALSE
    for (i in seq_len(N)) {
      b <- cs$beta[[i]]; ab <- abs(b)
      if (sum(ab) <= 0) { if (N == 1L) stop_now <- TRUE; next }
      z <- y - cs$alpha - if (N > 1L) Reduce(`+`, fit_i[-i]) else 0
      ord <- order(ab, decreasing = TRUE)
      keep <- ord[seq_len(min(max_lags, which(cumsum(ab[ord]) / sum(ab) >= mass)[1L]))]
      phi_new <- numeric(n_g); wsum <- 0
      for (j in keep) {
        if (abs(b[j]) < 1e-10) next
        r <- (z - fit_i[[i]] + b[j] * cs$Phis[[i]][, j]) / b[j]
        ft <- tryCatch(stats::smooth.spline(XZ[[i]][, j], r, df = df), error = function(e) NULL)
        if (is.null(ft)) next
        phi_new <- phi_new + ab[j] * stats::predict(ft, gs[[i]])$y
        wsum <- wsum + ab[j]
      }
      if (wsum <= 0) { if (N == 1L) stop_now <- TRUE; next }
      phi_gs[[i]] <- damp * (phi_new / wsum) + (1 - damp) * phi_gs[[i]]
      fit_i[[i]] <- drop(matrix(interp_lin(gs[[i]], phi_gs[[i]], as.vector(XZ[[i]])), n, J1s[i]) %*% b)
    }
    if (stop_now) break
    cs2 <- coef_step(phi_gs)
    fit2 <- Reduce(`+`, lapply(seq_len(N), function(i) drop(cs2$Phis[[i]] %*% cs2$beta[[i]])))
    rss <- sum((y - cs2$alpha - fit2)^2)
    if (is.finite(rss_old) && (rss_old - rss) <= tol * rss_old) { conv <- TRUE; break }
    if (k >= kmax0) break
    rss_old <- rss
  }
  cs <- coef_step(phi_gs)
  list(alpha = cs$alpha, beta = cs$beta, gs = gs, phi_gs = phi_gs, iters = k, conv = conv, df = df, mxs = mxs, sxs = sxs)
}

fnp_multi_predict <- function(fit, Xs_new) {
  f <- rep(fit$alpha, nrow(Xs_new[[1L]]))
  for (i in seq_along(Xs_new)) {
    X <- Xs_new[[i]]
    f <- f + drop(matrix(interp_lin(fit$gs[[i]], fit$phi_gs[[i]], (as.vector(X) - fit$mxs[i]) / fit$sxs[i]), nrow(X), ncol(X)) %*% fit$beta[[i]])
  }
  f
}

fnp_multi_phi <- function(fit, i, xv) interp_lin(fit$gs[[i]], fit$phi_gs[[i]], (xv - fit$mxs[i]) / fit$sxs[i])

# Tuning as in run_one: penalty from the NP-MIDAS cross-validation, smoothing df by hold-out on the last 20 percent.
fnp_multi_run <- function(y, Xs, m, damp = 0.01, kmax_holdout = 20L) {
  Js <- vapply(Xs, function(X) ncol(X) - 1L, integer(1L))
  npf <- np_multi_fit_cv(y, do.call(cbind, Xs), Js, m)
  n <- length(y); cut <- floor(0.8 * n); a <- seq_len(cut); v <- (cut + 1L):n
  sc <- vapply(c(3, 6), function(df) {
    ft <- fnp_multi_fit(y[a], lapply(Xs, function(X) X[a, , drop = FALSE]), npf$lam, df = df, kmax0 = kmax_holdout, damp = damp)
    sum((y[v] - fnp_multi_predict(ft, lapply(Xs, function(X) X[v, , drop = FALSE])))^2)
  }, numeric(1L))
  fnp_multi_fit(y, Xs, npf$lam, df = c(3, 6)[which.min(sc)], damp = damp)
}

## ------------------------------------------------------------------ simulation with several regressors (grid E)
# y_{t+1} = 0.5 + 1.5 sum_i sum_j c_j phi_i(x_{i,t,j}) + eps, with independent regressors of the given type. A phi code
# of 0 makes a regressor irrelevant. Row t uses lags at the end of period t, as in sim_data.
sim_data_multi <- function(T_train, H, J, m, x_type, phi_types, theta, sigma, n_grid = 400L) {
  p0 <- ceiling(J / m); Tt <- T_train + H; L <- (Tt + p0) * m
  N <- length(phi_types)
  xs <- lapply(seq_len(N), function(i) gen_x(x_type, L))
  idx <- outer(seq_len(Tt), 0:J, function(t, j) (t + p0) * m - j)
  w <- almon_weights(J, theta)
  mu <- rep(0.5, Tt); grids <- vector("list", N); stars <- vector("list", N)
  for (i in seq_len(N)) {
    ph <- if (phi_types[i] == 0L) function(x) 0 * x else phi_fun(phi_types[i])
    mu <- mu + 1.5 * drop(matrix(ph(xs[[i]][idx]), Tt, J + 1L) %*% w)
    grids[[i]] <- gen_x(x_type, n_grid)
    stars[[i]] <- 1.5 * ph(grids[[i]])
  }
  list(xs = xs, idxs = rep(list(idx), N), y = mu + rnorm(Tt, 0, sigma), mu = mu, w = w, m = m, J = J, T_train = T_train, H = H,
       grids = grids, stars = stars, sigma = sigma, phi_types = phi_types)
}

# One replication of one cell of grid E. Results are per method, with beta and phi errors averaged over relevant regressors.
run_one_multi <- function(cell, rep_id, methods, base_seed = 20261105L) {
  set.seed(base_seed + 100000L * cell$cell_id + rep_id)
  theta <- list(fast = c(0.0007, -0.05), slow = c(0.0007, -0.006), flat = c(0, -0.0005))[[cell$theta]]
  phis <- as.integer(strsplit(as.character(cell$phis), "+", fixed = TRUE)[[1]])
  d <- sim_data_multi(cell$T, cell$H, cell$J, cell$m, cell$x, phis, theta, cell$sigma)
  N <- length(phis); tr <- seq_len(d$T_train); te <- (d$T_train + 1L):(d$T_train + d$H)
  y_tr <- d$y[tr]; y_te <- d$y[te]
  X_all <- lapply(seq_len(N), function(i) matrix(d$xs[[i]][d$idxs[[i]]], d$T_train + d$H, d$J + 1L))
  X_tr <- lapply(X_all, function(X) X[tr, , drop = FALSE]); X_te <- lapply(X_all, function(X) X[te, , drop = FALSE])
  relevant <- which(phis != 0L)
  timed <- function(expr) { t0 <- proc.time()[["elapsed"]]; v <- expr; list(v = v, s = proc.time()[["elapsed"]] - t0) }
  score <- function(method, f, s, betas = NULL, phi_hats = NULL, extra = list()) {
    fl <- insanity_filter(f, y_tr)
    e <- fl$f - y_te
    be <- if (!is.null(betas)) mean(vapply(relevant, function(i) beta_error(betas[[i]], d$w), numeric(1L))) else NA_real_
    pm <- if (!is.null(phi_hats)) mean(vapply(relevant, function(i) phi_mse(phi_hats[[i]], d$stars[[i]]), numeric(1L))) else NA_real_
    irr <- if (!is.null(phi_hats) && any(phis == 0L)) mean(vapply(which(phis == 0L), function(i) sd(phi_hats[[i]]), numeric(1L))) else NA_real_
    data.frame(method = method, e1 = e[1L], mae = mean(abs(e)), mse = mean(e^2), flagged = fl$flagged, beta_l1 = be, phi_mse = pm,
               sd_irrelevant = irr, seconds = s, lam1 = if (is.null(extra$lam1)) NA_real_ else extra$lam1,
               lam2 = if (is.null(extra$lam2)) NA_real_ else extra$lam2, hm = if (is.null(extra$hm)) NA_real_ else extra$hm,
               conv = if (is.null(extra$conv)) NA else extra$conv, stringsAsFactors = FALSE)
  }
  out <- list()
  if ("oracle" %in% methods) out$oracle <- score("oracle", d$mu[te], 0)
  if ("mean" %in% methods) out$mean <- score("mean", rep(mean(y_tr), d$H), 0)
  if ("nl" %in% methods) {
    r <- timed(nl_multi_fit(y_tr, X_tr))
    ph <- lapply(seq_len(N), function(i) sum(r$v$beta[[i]]) * d$grids[[i]])
    out$nl <- score("nl", nl_multi_predict(r$v, X_te), r$s, betas = r$v$beta, phi_hats = ph)
  }
  if ("np" %in% methods) {
    Xc <- do.call(cbind, X_tr); r <- timed(np_multi_fit_cv(y_tr, Xc, rep(d$J, N), d$m))
    bl <- split(r$v$beta, rep(seq_len(N), each = d$J + 1L))
    ph <- lapply(seq_len(N), function(i) sum(bl[[i]]) * d$grids[[i]])
    out$np <- score("np", r$v$alpha + drop(do.call(cbind, X_te) %*% r$v$beta), r$s, betas = bl, phi_hats = ph, extra = list(lam1 = r$v$lam))
  }
  if ("krr" %in% methods) {
    r <- timed(krr_fit_cv(d$y, do.call(cbind, X_all), tr, te, d$m))
    out$krr <- score("krr", r$v$pred, r$s, extra = list(lam2 = r$v$lam, hm = r$v$gm))
  }
  if ("fnp" %in% methods) {
    r <- timed(fnp_multi_run(y_tr, X_tr, d$m))
    ph <- lapply(seq_len(N), function(i) sum(r$v$beta[[i]]) * fnp_multi_phi(r$v, i, d$grids[[i]]))
    out$fnp <- score("fnp", fnp_multi_predict(r$v, X_te), r$s, betas = r$v$beta, phi_hats = ph, extra = list(conv = r$v$conv))
  }
  if ("kn" %in% methods) {
    r <- timed(kn_multi_fit_cv(d$y, d$xs, d$idxs, tr, d$m))
    ph <- lapply(seq_len(N), function(i) kn_multi_phi(r$v, i, d$grids[[i]]))
    out$kn <- score("kn", kn_multi_predict(r$v, lapply(d$idxs, function(z) z[te, , drop = FALSE])), r$s, betas = r$v$beta, phi_hats = ph,
                    extra = list(lam1 = r$v$lam1, lam2 = r$v$lam2, hm = r$v$hm, conv = r$v$conv))
  }
  res <- do.call(rbind, out)
  res$rep <- rep_id; res$cell_id <- cell$cell_id
  rownames(res) <- NULL
  res
}
