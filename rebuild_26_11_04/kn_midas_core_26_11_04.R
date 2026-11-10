# KN-MIDAS rebuild: data generator, estimators and benchmarks.
#
# Model, one regressor:
#   y_{t+1} = alpha + sum_{j=0}^{J} beta_j phi(x_{t-j/m}) + eps_{t+1},   beta_j >= 0, sum_j beta_j = 1,
# with phi in the RKHS of a Gaussian kernel. Row t of every design matrix holds the lags
# observed at the end of period t, and the response in the same row is the value one
# low-frequency period later, so all forecasts use information available at the origin.
#
# Estimator: block coordinate descent on
#   Q(beta, a) = ||y_s - alpha - Z(beta) a||^2 + lambda2 ||a||^2 + lambda1 ||D2 beta||^2 + eps ||beta||^2
# with beta on the simplex, where a are coefficients in a whitened Nystrom basis of the RKHS.
# With landmarks at all distinct high-frequency values the update for phi is the exact RKHS solution.
# The constraint sum(beta) = 1 alone is available as constraint = "sum". It lets the amplitude of beta
# grow without bound while phi shrinks (pilot 4), so it is used only for the robustness grid D.
#
# Base R only. NL-MIDAS is the same model as midasr::midas_r(y ~ mls(x, 0:J, m, nealmon)) fitted
# by nonlinear least squares with variable projection, so no package has to be installed.

## ------------------------------------------------------------------ data generation

almon_weights <- function(J, theta) {
  j <- 0:J
  w <- exp(theta[1] * j + theta[2] * j^2)
  w / sum(w)
}

# Robustness design only: a lag profile that changes sign at lag 10, normalised to sum to one.
signed_weights <- function(J) {
  j <- 0:J
  a <- exp(-0.006 * j^2) * (1 - j / 10)
  a / sum(a)
}

phi_fun <- function(type) {
  switch(type, function(x) x, function(x) exp(-x^2), function(x) 1 / (1 + exp(-x)))
}

# type 1: i.i.d. N(0,1). type 2: ARCH(1). type 3: AR(1). As stated in the manuscript.
gen_x <- function(type, n, burn = 500L) {
  N <- n + burn
  e <- rnorm(N)
  if (type == 1L) return(e[(burn + 1L):N])
  x <- numeric(N)
  if (type == 2L) {
    x[1L] <- sqrt(0.25 / 0.85) * e[1L]
    for (i in 2L:N) x[i] <- sqrt(0.25 + 0.15 * x[i - 1L]^2) * e[i]
  } else {
    x[1L] <- 0.625 + e[1L]
    for (i in 2L:N) x[i] <- 0.5 + 0.2 * x[i - 1L] + e[i]
  }
  x[(burn + 1L):N]
}

# Rows 1..T_train are for estimation and rows T_train+1..T_train+H for evaluation.
# idx[t, j+1] is the position of lag j of row t in the high-frequency vector x.
sim_data <- function(T_train, H, J, m, x_type, phi_type, theta, sigma, n_grid = 400L) {
  p0 <- ceiling(J / m)
  Tt <- T_train + H
  L <- (Tt + p0) * m
  x <- gen_x(x_type, L)
  idx <- outer(seq_len(Tt), 0:J, function(t, j) (t + p0) * m - j)
  X <- matrix(x[idx], Tt, J + 1L)
  w <- if (is.character(theta)) signed_weights(J) else almon_weights(J, theta)
  ph <- phi_fun(phi_type)
  mu <- 0.5 + 1.5 * drop(matrix(ph(X), Tt, J + 1L) %*% w)
  y <- mu + rnorm(Tt, 0, sigma)
  grid_x <- gen_x(x_type, n_grid)
  list(x = x, idx = idx, X = X, y = y, mu = mu, w = w, p0 = p0, m = m, J = J, T_train = T_train, H = H,
       grid_x = grid_x, phi_star = 1.5 * ph(grid_x), sigma = sigma)
}

## ------------------------------------------------------------------ shared utilities

d2_penalty <- function(J) {
  D <- diff(diag(J + 1L), differences = 2L)
  crossprod(D)
}

# Second-difference penalty with the endpoint conditions beta_{J+1} = beta_{J+2} = 0 (Shiller, 1973).
d2_tail_penalty <- function(J) {
  D <- diff(diag(J + 1L), differences = 2L)
  e1 <- numeric(J + 1L); e1[J] <- 1; e1[J + 1L] <- -2
  e2 <- numeric(J + 1L); e2[J + 1L] <- 1
  crossprod(rbind(D, e1, e2))
}

# Exact minimiser of 0.5 b'Ab - r'b over the simplex {b >= 0, sum(b) = 1}, A positive definite.
# Block principal pivoting with Murty's backup rule. The primal active-set method is the fallback, and
# both stop only at a point satisfying the Karush-Kuhn-Tucker conditions up to the tolerance.
simplex_eqp <- function(A, r, iF) {
  R <- chol(A[iF, iF, drop = FALSE])
  u <- backsolve(R, backsolve(R, r[iF], transpose = TRUE))
  v <- backsolve(R, backsolve(R, rep(1, length(iF)), transpose = TRUE))
  mu <- (1 - sum(u)) / sum(v)
  list(b = u + mu * v, mu = mu)
}

simplex_qp_active <- function(A, r, beta0, tol = 1e-10, maxit = 20000L) {
  p <- length(r)
  beta <- pmax(beta0, 0); beta <- beta / sum(beta)
  Fs <- beta > 0
  stol <- tol * max(1, max(abs(diag(A))))
  for (it in seq_len(maxit)) {
    iF <- which(Fs)
    s <- simplex_eqp(A, r, iF)
    if (any(s$b < -tol)) {
      neg <- which(s$b < -tol)
      ratio <- beta[iF[neg]] / (beta[iF[neg]] - s$b[neg])
      al <- min(ratio)
      cand <- numeric(p); cand[iF] <- s$b
      beta <- beta + al * (cand - beta)
      drop_ <- iF[neg[ratio <= al + 1e-14]]
      beta[drop_] <- 0; Fs[drop_] <- FALSE
    } else {
      beta <- numeric(p); beta[iF] <- pmax(s$b, 0)
      iG <- which(!Fs)
      if (!length(iG)) break
      gG <- drop(A[iG, iF, drop = FALSE] %*% s$b) - r[iG] - s$mu
      if (all(gG >= -stol)) break
      Fs[iG[which.min(gG)]] <- TRUE
    }
  }
  beta / sum(beta)
}

# With exact = FALSE the search stops after maxit pivoting steps at the best point seen, clipped to the
# simplex, which never has a larger objective than beta0. Cross-validation uses that, the final fit does not.
simplex_qp <- function(A, r, beta0, tol = 1e-10, maxit = 12L, exact = TRUE) {
  p <- length(r)
  Fs <- beta0 > 0
  if (!any(Fs)) Fs[which.max(r)] <- TRUE
  stol <- tol * max(1, max(abs(diag(A))))
  best <- p + 1L; left <- 3L
  fval <- function(b) 0.5 * sum(b * drop(A %*% b)) - sum(r * b)
  start <- pmax(beta0, 0)
  start <- if (sum(start) > 0) start / sum(start) else rep(1 / p, p)
  fbest <- fval(start)
  for (it in seq_len(maxit)) {
    iF <- which(Fs); iG <- which(!Fs)
    s <- simplex_eqp(A, r, iF)
    gG <- if (length(iG)) drop(A[iG, iF, drop = FALSE] %*% s$b) - r[iG] - s$mu else numeric(0L)
    V <- c(iF[s$b < -tol], iG[gG < -stol])
    if (!length(V)) {
      beta <- numeric(p); beta[iF] <- pmax(s$b, 0)
      return(beta / sum(beta))
    }
    if (any(s$b > 0)) {
      cand <- numeric(p); cand[iF] <- pmax(s$b, 0); cand <- cand / sum(cand)
      fc <- fval(cand)
      if (fc < fbest) { fbest <- fc; start <- cand }
    }
    if (length(V) < best) { best <- length(V); left <- 3L; flip <- V }
    else if (left > 0L) { left <- left - 1L; flip <- V }
    else flip <- max(V)
    Fs[flip] <- !Fs[flip]
    if (!any(Fs)) break
  }
  if (exact) simplex_qp_active(A, r, start) else start
}

# Contiguous validation blocks. Training rows exclude the block and a gap on both sides.
block_folds <- function(n, K = 5L, gap = 0L) {
  size <- floor(n / K)
  lapply(seq_len(K), function(k) {
    start <- (k - 1L) * size + 1L
    end <- if (k == K) n else k * size
    excl <- max(1L, start - gap):min(n, end + gap)
    list(val = start:end, train = setdiff(seq_len(n), excl))
  })
}

cv_gap <- function(J, m, n) min(ceiling(J / m), floor(n / 10))

# One filter rule for all models, using training data only.
insanity_filter <- function(f, y_train, k = 5) {
  m0 <- mean(y_train)
  bad <- !is.finite(f) | abs(f - m0) > k * sd(y_train)
  f[bad] <- m0
  list(f = f, flagged = sum(bad))
}

# Linear interpolation with linear extrapolation beyond the grid.
interp_lin <- function(g, v, x) {
  n <- length(g)
  i <- findInterval(x, g, all.inside = TRUE)
  v[i] + (v[i + 1L] - v[i]) * (x - g[i]) / (g[i + 1L] - g[i])
}

## ------------------------------------------------------------------ KN-MIDAS

# Whitened Nystrom basis of the Gaussian-kernel RKHS. Psi %*% a gives phi at xv and ||a||
# equals the RKHS norm of phi within the span of the landmark kernels.
kn_basis <- function(z, h, jitter = 1e-10) {
  G <- exp(-outer(z, z, "-")^2 / (2 * h^2))
  eg <- eigen(G, symmetric = TRUE)
  keep <- eg$values > max(eg$values) * 1e-8
  list(z = z, h = h, W = eg$vectors[, keep, drop = FALSE] %*% diag(1 / sqrt(eg$values[keep]), sum(keep)))
}

kn_features <- function(basis, xv) {
  exp(-outer(xv, basis$z, "-")^2 / (2 * basis$h^2)) %*% basis$W
}

# Stack features so that matrix(B %*% beta, n, r) = sum_j beta_j Psi[idx[, j], ].
kn_stack <- function(Psi, idx_rows) {
  n <- nrow(idx_rows); J1 <- ncol(idx_rows); r <- ncol(Psi)
  A <- array(Psi[as.vector(idx_rows), ], c(n, J1, r))
  matrix(aperm(A, c(1L, 3L, 2L)), n * r, J1)
}

# Block coordinate descent for fixed tuning parameters. ys must be centred.
kn_bcd <- function(ys, B, Psi, idx_rows, DtD, lam1, lam2, iters = 20L, tol = 1e-5,
                   eps = 1e-6, beta0 = NULL, keep_path = FALSE, constraint = "simplex", exact_qp = TRUE) {
  n <- length(ys); J1 <- ncol(idx_rows); r <- ncol(Psi)
  one <- rep(1, J1)
  beta <- if (is.null(beta0)) one / J1 else beta0
  Ir <- diag(lam2, r)
  P <- lam1 * DtD; diag(P) <- diag(P) + eps
  a <- numeric(r); Qold <- Inf; path <- numeric(0); conv <- FALSE; it <- 0L
  obj <- function(res) sum(res^2) + lam2 * sum(a^2) + sum(drop(P %*% beta) * beta)
  repeat {
    it <- it + 1L
    # block 1: phi given beta
    Z <- matrix(B %*% beta, n, r)
    Zc <- Z - rep(colMeans(Z), each = n)
    a <- solve(crossprod(Zc) + Ir, crossprod(Zc, ys))
    res1 <- ys - Zc %*% a
    Q1 <- obj(res1)
    # block 2: beta given phi, under sum(beta) = 1
    pv <- drop(Psi %*% a)
    Phi <- matrix(pv[idx_rows], n, J1)
    Phic <- Phi - rep(colMeans(Phi), each = n)
    A <- crossprod(Phic) + P
    rhs <- drop(crossprod(Phic, ys))
    if (constraint == "simplex") {
      beta <- simplex_qp(A, rhs, beta, exact = exact_qp)
    } else {
      cA <- chol(A)
      u <- backsolve(cA, backsolve(cA, rhs, transpose = TRUE))
      v <- backsolve(cA, backsolve(cA, one, transpose = TRUE))
      beta <- drop(u - v * ((sum(u) - 1) / sum(v)))
    }
    res2 <- ys - Phic %*% beta
    Q2 <- obj(res2)
    if (keep_path) path <- c(path, Q1, Q2)
    if (is.finite(Qold) && (Qold - Q2) <= tol * Qold) { conv <- TRUE; break }
    if (it >= iters) break
    Qold <- Q2
  }
  # end on the exact phi update for the final beta
  Z <- matrix(B %*% beta, n, r)
  Zc <- Z - rep(colMeans(Z), each = n)
  a <- solve(crossprod(Zc) + Ir, crossprod(Zc, ys))
  pv <- drop(Psi %*% a)
  Phi <- matrix(pv[idx_rows], n, J1)
  alpha <- -mean(Phi %*% beta)
  list(beta = beta, a = drop(a), alpha = alpha, iters = it, conv = conv, path = path, pv = pv)
}

KN_GRID <- list(lam1 = 10^(2:6), lam2 = 10^(-3:3), hm = c(2, 1, 4))

kn_start <- function(J, type = c("decay", "flat")) {
  type <- match.arg(type)
  if (type == "flat") return(rep(1 / (J + 1), J + 1))
  w <- exp(-5 * (0:J) / J)
  w / sum(w)
}

# Fit with block CV on the training rows and return what is needed for forecasting.
# Search: lambda2 at the starting bandwidth and central lambda1, then bandwidth, then lambda1, then the
# lambda2 neighbours. With se_rule the most regularised evaluated setting within one standard error of
# the best CV error is used, which guards against overfitting at low signal-to-noise ratios.
kn_fit_cv <- function(y, x, idx, train, m, q = 25L, K = 5L, grid = KN_GRID, cv_iters = 3L, cv_tol = 1e-3,
                      final_iters = 50L, final_tol = 1e-5, se_rule = TRUE, cv_start = "decay", final_starts = c("decay", "flat"),
                      constraint = "simplex", pen = "d2", eps = 1e-6, cv_exact = FALSE) {
  n <- length(train); J <- ncol(idx) - 1L
  ybar <- mean(y[train]); sy <- sd(y[train])
  ys_all <- (y[train] - ybar) / sy
  hf <- unique(as.vector(idx[train, ]))
  xs <- x[hf]; sx <- sd(xs)
  z <- quantile(xs, probs = (seq_len(q) - 0.5) / q, names = FALSE)
  DtD <- if (pen == "d2tail") d2_tail_penalty(J) else d2_penalty(J)
  folds <- block_folds(n, K, cv_gap(J, m, n))
  idx_tr <- idx[train, , drop = FALSE]
  cache <- vector("list", length(grid$hm))
  get_cache <- function(ih) {
    if (is.null(cache[[ih]])) {
      b <- kn_basis(z, grid$hm[ih] * sx)
      Psi <- kn_features(b, x)
      cache[[ih]] <<- list(basis = b, Psi = Psi, stacks = lapply(folds, function(f) kn_stack(Psi, idx_tr[f$train, , drop = FALSE])))
    }
    cache[[ih]]
  }
  score <- function(ih, l1, l2) {
    ch <- get_cache(ih)
    fm <- numeric(length(folds))
    for (k in seq_along(folds)) {
      f <- folds[[k]]
      ytr <- ys_all[f$train]; yc <- ytr - mean(ytr)
      fit <- tryCatch(kn_bcd(yc, ch$stacks[[k]], ch$Psi, idx_tr[f$train, , drop = FALSE], DtD, l1, l2,
                             iters = cv_iters, tol = cv_tol, eps = eps, beta0 = kn_start(J, cv_start), constraint = constraint, exact_qp = cv_exact), error = function(e) NULL)
      if (is.null(fit)) return(c(cv = Inf, se = Inf))
      pred <- mean(ytr) + fit$alpha + drop(matrix(fit$pv[idx_tr[f$val, ]], length(f$val), J + 1L) %*% fit$beta)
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
  l2_cur <- nb[which.min(v)]
  tb <- do.call(rbind, tab)
  bst <- tb[which.min(tb$cv), ]
  if (isTRUE(se_rule)) {
    ok <- tb[tb$ih == bst$ih & tb$cv <= bst$cv + bst$se, ]
    ok <- ok[order(-ok$l2, -ok$l1), ]
    bst <- ok[1L, ]
  } else if (identical(se_rule, "lam1")) {
    ok <- tb[tb$ih == bst$ih & tb$l2 == bst$l2 & tb$cv <= bst$cv + bst$se, ]
    bst <- ok[which.max(ok$l1), ]
  }
  ch <- get_cache(bst$ih)
  B <- kn_stack(ch$Psi, idx_tr)
  # the objective is biconvex, so the final fit keeps the best of the starting values by objective
  fits <- lapply(final_starts, function(s) kn_bcd(ys_all, B, ch$Psi, idx_tr, DtD, bst$l1, bst$l2, iters = final_iters, tol = final_tol, eps = eps, beta0 = kn_start(J, s), keep_path = TRUE, constraint = constraint))
  fit <- fits[[which.min(vapply(fits, function(z) tail(z$path, 1L), numeric(1L)))]]
  list(beta = fit$beta, a = fit$a, alpha = fit$alpha, pv = fit$pv, ybar = ybar, sy = sy, basis = ch$basis,
       lam1 = bst$l1, lam2 = bst$l2, hm = grid$hm[bst$ih], iters = fit$iters, conv = fit$conv)
}

kn_predict <- function(fit, idx_new) {
  n <- nrow(idx_new); J1 <- ncol(idx_new)
  fit$ybar + fit$sy * (fit$alpha + drop(matrix(fit$pv[idx_new], n, J1) %*% fit$beta))
}

kn_phi <- function(fit, xv) fit$sy * drop(kn_features(fit$basis, xv) %*% fit$a)

## ------------------------------------------------------------------ NP-MIDAS

np_solve <- function(XtX, Xty, DtD, lam, eps = 1e-6) {
  A <- XtX + lam * DtD; diag(A) <- diag(A) + eps
  solve(A, Xty)
}

np_fit_cv <- function(y, X, m, K = 5L, grid = 10^seq(-1, 7, 1)) {
  n <- nrow(X); J <- ncol(X) - 1L
  DtD <- d2_penalty(J)
  folds <- block_folds(n, K, cv_gap(J, m, n))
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

## ------------------------------------------------------------------ NL-MIDAS
# y = alpha + b * sum_j w_j(theta) x_{t-j/m} + e with exponential Almon weights, by nonlinear least
# squares. alpha and b are profiled out, and the best of several starting values is refined.

nl_fit <- function(y, X, maxit = 200L) {
  J1 <- ncol(X); j <- 0:(J1 - 1L)
  yc <- y - mean(y)
  wf <- function(th) { z <- th[1L] * j + th[2L] * j^2; z <- z - max(z); w <- exp(z); w / sum(w) }
  rss <- function(th) {
    s <- drop(X %*% wf(th)); s <- s - mean(s)
    ss <- sum(s^2)
    if (!is.finite(ss) || ss <= 0) return(1e30)
    sum((yc - s * (sum(s * yc) / ss))^2)
  }
  starts <- list(c(0, -0.05), c(0, -0.006), c(0, -0.0005), c(-0.1, 0), c(-0.5, 0), c(0.01, -0.01))
  v <- vapply(starts, rss, numeric(1L))
  op <- optim(starts[[which.min(v)]], rss, method = "BFGS", control = list(maxit = maxit, parscale = c(0.01, 0.001)))
  th <- op$par
  w <- wf(th)
  s <- drop(X %*% w)
  b <- sum((s - mean(s)) * yc) / sum((s - mean(s))^2)
  beta <- b * w
  list(alpha = mean(y) - sum(colMeans(X) * beta), beta = beta, theta = th, b = b, rss = op$value)
}

## ------------------------------------------------------------------ global kernel ridge on the lag vector

krr_fit_cv <- function(y, X, train, new, m, K = 5L, gmult = c(0.5, 1, 2), lams = 10^seq(-3, 3, 1)) {
  n <- length(train); J <- ncol(X) - 1L
  D2 <- as.matrix(dist(X[c(train, new), , drop = FALSE]))^2
  med <- median(D2[seq_len(n), seq_len(n)][upper.tri(diag(n))])
  folds <- block_folds(n, K, cv_gap(J, m, n))
  yt <- y[train]
  best <- list(s = Inf)
  for (gm in gmult) {
    Kf <- exp(-gm * D2 / med)
    for (lam in lams) {
      s <- 0
      for (f in folds) {
        ym <- mean(yt[f$train])
        al <- solve(Kf[f$train, f$train] + diag(lam, length(f$train)), yt[f$train] - ym)
        s <- s + sum((yt[f$val] - (ym + Kf[f$val, f$train, drop = FALSE] %*% al))^2)
      }
      if (s < best$s) best <- list(s = s, gm = gm, lam = lam)
    }
  }
  Kf <- exp(-best$gm * D2 / med)
  ym <- mean(yt)
  al <- solve(Kf[seq_len(n), seq_len(n)] + diag(best$lam, n), yt - ym)
  list(pred = drop(ym + Kf[n + seq_along(new), seq_len(n), drop = FALSE] %*% al), gm = best$gm, lam = best$lam, med = med)
}

## ------------------------------------------------------------------ SI-MIDAS, single index with exponential Almon weights

si_loo <- function(s, y, h) {
  # leave-one-out local-linear fit of y on the index s
  n <- length(s)
  d <- outer(s, s, "-")               # d[i, k] = s_i - s_k
  W <- exp(-0.5 * (d / h)^2); diag(W) <- 0
  S0 <- rowSums(W); S1 <- rowSums(W * d); S2 <- rowSums(W * d^2)
  T0 <- drop(W %*% y); T1 <- rowSums(sweep(W * d, 2L, y, "*"))
  den <- S0 * S2 - S1^2
  den[abs(den) < 1e-12] <- 1e-12
  (S2 * T0 - S1 * T1) / den
}

si_predict_ll <- function(s_new, s, y, h) {
  vapply(s_new, function(s0) {
    d <- s0 - s
    w <- exp(-0.5 * (d / h)^2)
    S0 <- sum(w); S1 <- sum(w * d); S2 <- sum(w * d^2)
    den <- S0 * S2 - S1^2
    if (abs(den) < 1e-12) return(if (S0 > 1e-12) sum(w * y) / S0 else mean(y))
    (S2 * sum(w * y) - S1 * sum(w * d * y)) / den
  }, numeric(1L))
}

si_fit <- function(y, X, maxit = 60L) {
  n <- nrow(X); J <- ncol(X) - 1L; j <- 0:J
  wfun <- function(th) { w <- exp(th[1L] * j + th[2L] * j^2); w / sum(w) }
  hrule <- function(s) 1.06 * sd(s) * n^(-1 / 5)
  obj <- function(th) {
    if (th[2L] > 0.0005 || abs(th[1L]) > 1) return(1e10)
    s <- drop(X %*% wfun(th))
    sum((y - si_loo(s, y, hrule(s)))^2)
  }
  starts <- list(c(0, -0.05), c(0, -0.006), c(0, -0.0005))
  v <- vapply(starts, obj, numeric(1L))
  op <- optim(starts[[which.min(v)]], obj, method = "Nelder-Mead", control = list(maxit = maxit, reltol = 1e-5))
  th <- op$par
  s <- drop(X %*% wfun(th))
  h0 <- hrule(s)
  hs <- h0 * c(0.5, 1, 2)
  hv <- vapply(hs, function(h) sum((y - si_loo(s, y, h))^2), numeric(1L))
  list(theta = th, beta = wfun(th), h = hs[which.min(hv)], s = s, y = y)
}

si_predict <- function(fit, X_new) si_predict_ll(drop(X_new %*% fit$beta), fit$s, fit$y, fit$h)

## ------------------------------------------------------------------ FNP-MIDAS (Wei and Nason structure)
# Wei and Nason (2025), Algorithms 1 and 3, with their settings: standardised inputs (Section 3.1),
# identity start, lag-wise regressions of rescaled partial residuals, averaging with weights |beta_j|,
# damping 0.01 and 0.99, tol 1e-4, k_max,0 = 100, k_max,1 = 1 (Section 5.1). Three departures, all
# computational: the L2 second-difference penalty of their Eq. (18) in place of the L1 path they use in
# CoefEst, a cubic smoothing spline in place of trend filtering (Section 3.2 allows any plug-in), and
# lag-wise fits only for the largest coefficients, in the spirit of their Eq. (26).
fnp_fit <- function(y, X, lam1, df = 5, tol = 1e-4, kmax0 = 100L, damp = 0.01, mass = 0.95, max_lags = 40L, n_g = 101L) {
  n <- nrow(X); J <- ncol(X) - 1L; J1 <- J + 1L
  DtD <- d2_penalty(J)
  mx <- mean(X); sx <- sd(as.vector(X))
  X <- (X - mx) / sx
  rg <- range(X)
  g <- seq(rg[1L], rg[2L], length.out = n_g)
  phi_g <- g
  ym <- mean(y); yc <- y - ym
  rss_old <- Inf; k <- 0L; conv <- FALSE
  coef_step <- function(phi_g) {
    Phi <- matrix(interp_lin(g, phi_g, as.vector(X)), n, J1)
    Pm <- colMeans(Phi)
    Pc <- Phi - rep(Pm, each = n)
    b <- drop(np_solve(crossprod(Pc), crossprod(Pc, yc), DtD, lam1))
    list(Phi = Phi, Pm = Pm, beta = b, alpha = ym - sum(Pm * b))
  }
  repeat {
    k <- k + 1L
    cs <- coef_step(phi_g)
    b <- cs$beta
    idx_full <- drop(cs$Phi %*% b)
    z <- y - cs$alpha
    ab <- abs(b); ord <- order(ab, decreasing = TRUE)
    if (sum(ab) <= 0) break
    keep <- ord[seq_len(min(max_lags, which(cumsum(ab[ord]) / sum(ab) >= mass)[1L]))]
    phi_new <- numeric(n_g); wsum <- 0
    for (j in keep) {
      if (abs(b[j]) < 1e-10) next
      r <- (z - idx_full + b[j] * cs$Phi[, j]) / b[j]
      fit <- tryCatch(stats::smooth.spline(X[, j], r, df = df), error = function(e) NULL)
      if (is.null(fit)) next
      phi_new <- phi_new + ab[j] * stats::predict(fit, g)$y
      wsum <- wsum + ab[j]
    }
    if (wsum <= 0) break
    phi_g <- damp * (phi_new / wsum) + (1 - damp) * phi_g
    cs2 <- coef_step(phi_g)
    rss <- sum((y - cs2$alpha - cs2$Phi %*% cs2$beta)^2)
    if (is.finite(rss_old) && (rss_old - rss) <= tol * rss_old) { conv <- TRUE; break }
    if (k >= kmax0) break
    rss_old <- rss
  }
  cs <- coef_step(phi_g)
  list(alpha = cs$alpha, beta = cs$beta, g = g, phi_g = phi_g, iters = k, conv = conv, df = df, mx = mx, sx = sx)
}

fnp_predict <- function(fit, X_new) {
  n <- nrow(X_new)
  fit$alpha + drop(matrix(interp_lin(fit$g, fit$phi_g, (as.vector(X_new) - fit$mx) / fit$sx), n, ncol(X_new)) %*% fit$beta)
}

fnp_phi <- function(fit, xv) interp_lin(fit$g, fit$phi_g, (xv - fit$mx) / fit$sx)

## ------------------------------------------------------------------ evaluation helpers

# Weights are compared after scaling both vectors to unit L1 norm and fixing the sign of the sum, so that
# methods with and without a normalisation are on the same footing. Almon weights are unchanged by this.
beta_error <- function(b, w) {
  s <- sum(abs(b))
  if (!is.finite(s) || s == 0) return(NA_real_)
  bt <- b / s * sign(sum(b) + (sum(b) == 0))
  sum(abs(bt - w / sum(abs(w))))
}

beta_mse <- function(b, w) {
  s <- sum(abs(b))
  if (!is.finite(s) || s == 0) return(NA_real_)
  bt <- b / s * sign(sum(b) + (sum(b) == 0))
  mean((bt - w / sum(abs(w)))^2)
}

phi_error <- function(phi_hat, phi_star) {
  mean(abs((phi_hat - mean(phi_hat)) - (phi_star - mean(phi_star))))
}

phi_mse <- function(phi_hat, phi_star) {
  mean(((phi_hat - mean(phi_hat)) - (phi_star - mean(phi_star)))^2)
}

score_row <- function(method, f_raw, d, y_train, seconds, beta = NA, phi_hat = NULL, extra = list()) {
  te <- (d$T_train + 1L):(d$T_train + d$H)
  y_te <- d$y[te]
  fl <- insanity_filter(f_raw, y_train)
  e_raw <- f_raw - y_te; e <- fl$f - y_te
  be <- if (length(beta) > 1L) beta_error(beta, d$w) else NA_real_
  pe <- if (!is.null(phi_hat)) phi_error(phi_hat, d$phi_star) else NA_real_
  data.frame(method = method, e1 = e[1L], e1_raw = e_raw[1L], mae = mean(abs(e)), mse = mean(e^2),
             mae_raw = mean(abs(e_raw)), mse_raw = mean(e_raw^2), flagged = fl$flagged,
             beta_l1 = be, phi_mae = pe,
             beta_mse = if (length(beta) > 1L) beta_mse(beta, d$w) else NA_real_,
             phi_mse = if (!is.null(phi_hat)) phi_mse(phi_hat, d$phi_star) else NA_real_,
             seconds = seconds,
             lam1 = if (is.null(extra$lam1)) NA_real_ else extra$lam1,
             lam2 = if (is.null(extra$lam2)) NA_real_ else extra$lam2,
             hm = if (is.null(extra$hm)) NA_real_ else extra$hm,
             iters = if (is.null(extra$iters)) NA_integer_ else as.integer(extra$iters),
             conv = if (is.null(extra$conv)) NA else extra$conv,
             failed = if (is.null(extra$failed)) FALSE else extra$failed,
             stringsAsFactors = FALSE)
}

# One replication of one cell.
run_one <- function(cell, rep_id, methods, base_seed = 20261104L) {
  set.seed(base_seed + 100000L * cell$cell_id + rep_id)
  theta <- list(fast = c(0.0007, -0.05), slow = c(0.0007, -0.006), flat = c(0, -0.0005), signed = "signed")[[cell$theta]]
  d <- sim_data(cell$T, cell$H, cell$J, cell$m, cell$x, cell$phi, theta, cell$sigma)
  tr <- seq_len(d$T_train); te <- (d$T_train + 1L):(d$T_train + d$H)
  y_tr <- d$y[tr]; X_tr <- d$X[tr, , drop = FALSE]; X_te <- d$X[te, , drop = FALSE]
  timed <- function(expr) { t0 <- proc.time()[["elapsed"]]; v <- expr; list(v = v, s = proc.time()[["elapsed"]] - t0) }
  out <- list()
  if ("oracle" %in% methods) out$oracle <- score_row("oracle", d$mu[te], d, y_tr, 0, beta = d$w, phi_hat = d$phi_star)
  if ("mean" %in% methods) out$mean <- score_row("mean", rep(mean(y_tr), d$H), d, y_tr, 0)
  if ("ar1" %in% methods) {
    b <- coef(lm(y_tr[-1L] ~ y_tr[-length(y_tr)]))
    out$ar1 <- score_row("ar1", drop(b[1L] + b[2L] * d$y[te - 1L]), d, y_tr, 0)
  }
  if ("np" %in% methods) {
    r <- timed(np_fit_cv(y_tr, X_tr, d$m))
    f <- r$v$alpha + drop(X_te %*% r$v$beta)
    b <- sum(r$v$beta)
    out$np <- score_row("np", f, d, y_tr, r$s, beta = r$v$beta, phi_hat = b * d$grid_x, extra = list(lam1 = r$v$lam))
  }
  if ("nl" %in% methods) {
    r <- timed(tryCatch(nl_fit(y_tr, X_tr), error = function(e) NULL))
    if (is.null(r$v)) {
      out$nl <- score_row("nl", rep(mean(y_tr), d$H), d, y_tr, r$s, extra = list(failed = TRUE))
    } else {
      f <- r$v$alpha + drop(X_te %*% r$v$beta)
      out$nl <- score_row("nl", f, d, y_tr, r$s, beta = r$v$beta, phi_hat = sum(r$v$beta) * d$grid_x)
    }
  }
  if ("si" %in% methods) {
    r <- timed(tryCatch({ fi <- si_fit(y_tr, X_tr); list(fit = fi, f = si_predict(fi, X_te)) }, error = function(e) NULL))
    if (is.null(r$v)) {
      out$si <- score_row("si", rep(mean(y_tr), d$H), d, y_tr, r$s, extra = list(failed = TRUE))
    } else {
      out$si <- score_row("si", r$v$f, d, y_tr, r$s, beta = r$v$fit$beta, extra = list(hm = r$v$fit$h))
    }
  }
  if ("krr" %in% methods) {
    r <- timed(krr_fit_cv(d$y, d$X, tr, te, d$m))
    out$krr <- score_row("krr", r$v$pred, d, y_tr, r$s, extra = list(lam2 = r$v$lam, hm = r$v$gm))
  }
  fnp_run <- function(tag, damp) {
    r <- timed({
      npf <- np_fit_cv(y_tr, X_tr, d$m)
      # smoothing degrees of freedom by hold-out on the last 20 percent of the training window
      cut <- floor(0.8 * d$T_train); a <- seq_len(cut); v <- (cut + 1L):d$T_train
      sc <- vapply(c(3, 6), function(df) {
        ft <- fnp_fit(y_tr[a], X_tr[a, , drop = FALSE], npf$lam, df = df, kmax0 = 20L, damp = damp)
        sum((y_tr[v] - fnp_predict(ft, X_tr[v, , drop = FALSE]))^2)
      }, numeric(1L))
      fnp_fit(y_tr, X_tr, npf$lam, df = c(3, 6)[which.min(sc)], damp = damp)
    })
    fi <- r$v
    ph <- sum(fi$beta) * fnp_phi(fi, d$grid_x)   # same normalisation as sum(beta) = 1
    score_row(tag, fnp_predict(fi, X_te), d, y_tr, r$s, beta = fi$beta, phi_hat = ph,
              extra = list(lam1 = NA_real_, hm = fi$df, iters = fi$iters, conv = fi$conv))
  }
  if ("fnp" %in% methods) out$fnp <- fnp_run("fnp", 0.01)
  # sensitivity analysis only: larger damping weights than the 0.01 of Wei and Nason
  if ("fnp10" %in% methods) out$fnp10 <- fnp_run("fnp10", 0.1)
  if ("fnp50" %in% methods) out$fnp50 <- fnp_run("fnp50", 0.5)
  if ("kn0" %in% methods) {
    # sensitivity analysis only: the best validation error, without the one-standard-error rule
    r <- timed(kn_fit_cv(d$y, d$x, d$idx, tr, d$m, se_rule = FALSE))
    fi <- r$v
    out$kn0 <- score_row("kn0", kn_predict(fi, d$idx[te, , drop = FALSE]), d, y_tr, r$s, beta = fi$beta,
                         phi_hat = kn_phi(fi, d$grid_x),
                         extra = list(lam1 = fi$lam1, lam2 = fi$lam2, hm = fi$hm, iters = fi$iters, conv = fi$conv))
  }
  if ("kn" %in% methods) {
    r <- timed(kn_fit_cv(d$y, d$x, d$idx, tr, d$m))
    fi <- r$v
    out$kn <- score_row("kn", kn_predict(fi, d$idx[te, , drop = FALSE]), d, y_tr, r$s, beta = fi$beta,
                        phi_hat = kn_phi(fi, d$grid_x),
                        extra = list(lam1 = fi$lam1, lam2 = fi$lam2, hm = fi$hm, iters = fi$iters, conv = fi$conv))
  }
  if ("kns" %in% methods) {
    # robustness design only: the same estimator with the non-negativity constraint removed
    r <- timed(kn_fit_cv(d$y, d$x, d$idx, tr, d$m, constraint = "sum"))
    fi <- r$v
    out$kns <- score_row("kns", kn_predict(fi, d$idx[te, , drop = FALSE]), d, y_tr, r$s, beta = fi$beta,
                         phi_hat = kn_phi(fi, d$grid_x),
                         extra = list(lam1 = fi$lam1, lam2 = fi$lam2, hm = fi$hm, iters = fi$iters, conv = fi$conv))
  }
  res <- do.call(rbind, out)
  res$rep <- rep_id
  res$cell_id <- cell$cell_id
  rownames(res) <- NULL
  res
}
