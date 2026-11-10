# Pilot 4: KN-MIDAS variants aimed at the trade-off between the scale of phi and the amplitude of beta.
# All variants see the same data in each replication. Usage: Rscript pilot4_26_11_04.R <out_rds> <workers> <R>
args <- commandArgs(TRUE)
out_rds <- args[1]; n_workers <- as.integer(args[2]); R <- as.integer(args[3])
suppressMessages(library(parallel))
root <- local({ f <- grep("^--file=", commandArgs(FALSE), value = TRUE); if (length(f)) dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", f[1L]), fixed = TRUE), winslash = "/")) else getwd() })
core <- file.path(root, "kn_midas_core_26_11_04.R")
source(core)

CELLS <- list(
  A1 = list(T = 200L, J = 100L, m = 7L, x = 1L, phi = 1L, th = "slow", s = 0.1),
  A2 = list(T = 200L, J = 100L, m = 7L, x = 1L, phi = 2L, th = "slow", s = 0.1),
  A3 = list(T = 200L, J = 100L, m = 7L, x = 1L, phi = 3L, th = "slow", s = 0.1),
  B2 = list(T = 100L, J = 100L, m = 7L, x = 1L, phi = 2L, th = "slow", s = sqrt(0.125)),
  B3 = list(T = 100L, J = 100L, m = 7L, x = 1L, phi = 3L, th = "slow", s = sqrt(0.125)),
  C2 = list(T = 100L, J = 50L, m = 3L, x = 3L, phi = 2L, th = "slow", s = 0.1),
  D2 = list(T = 200L, J = 100L, m = 7L, x = 1L, phi = 2L, th = "fast", s = 0.1),
  E2 = list(T = 200L, J = 100L, m = 7L, x = 1L, phi = 2L, th = "flat", s = 0.1),
  F2 = list(T = 100L, J = 8L, m = 8L, x = 1L, phi = 2L, th = "slow", s = sqrt(0.125)),
  G3 = list(T = 200L, J = 16L, m = 16L, x = 1L, phi = 3L, th = "flat", s = sqrt(0.125))
)
THETA <- list(fast = c(0.0007, -0.05), slow = c(0.0007, -0.006), flat = c(0, -0.0005))

VARIANTS <- list(
  base      = list(),
  base_nose = list(se_rule = FALSE),
  tail      = list(pen = "d2tail"),
  ridge1    = list(eps = 1),
  ridge10   = list(eps = 10),
  simp      = list(constraint = "simplex"),
  simp_nose = list(constraint = "simplex", se_rule = FALSE),
  simptail  = list(constraint = "simplex", pen = "d2tail")
)

job <- function(name, r) {
  cl <- CELLS[[name]]
  set.seed(7000000L + 100000L * match(name, names(CELLS)) + r)
  d <- sim_data(cl$T, 20L, cl$J, cl$m, cl$x, cl$phi, THETA[[cl$th]], cl$s)
  tr <- seq_len(d$T_train); te <- (d$T_train + 1L):(d$T_train + d$H)
  y_tr <- d$y[tr]; X_tr <- d$X[tr, , drop = FALSE]; X_te <- d$X[te, , drop = FALSE]
  sc_phi <- sd(d$phi_star)
  out <- list()
  add <- function(tag, f, beta, phi_hat, secs, extra = list()) {
    rw <- score_row(tag, f, d, y_tr, secs, beta = beta, phi_hat = phi_hat, extra = extra)
    rw$phi_scale <- if (is.null(phi_hat)) NA_real_ else sd(phi_hat) / sc_phi
    rw$b2 <- if (length(beta) > 1L) sum((beta / sum(beta))^2) else NA_real_
    rw$bneg <- if (length(beta) > 1L) sum(abs(beta[beta * sign(sum(beta)) < 0])) / abs(sum(beta)) else NA_real_
    out[[tag]] <<- rw
  }
  add("oracle", d$mu[te], d$w, d$phi_star, 0)
  t0 <- proc.time()[["elapsed"]]
  nl <- tryCatch(nl_fit(y_tr, X_tr), error = function(e) NULL)
  if (!is.null(nl)) add("nl", nl$alpha + drop(X_te %*% nl$beta), nl$beta, sum(nl$beta) * d$grid_x, proc.time()[["elapsed"]] - t0)
  t0 <- proc.time()[["elapsed"]]
  npf <- np_fit_cv(y_tr, X_tr, d$m)
  cut <- floor(0.8 * d$T_train); a <- seq_len(cut); v <- (cut + 1L):d$T_train
  sc <- vapply(c(3, 6), function(df) {
    ft <- fnp_fit(y_tr[a], X_tr[a, , drop = FALSE], npf$lam, df = df, kmax0 = 20L)
    sum((y_tr[v] - fnp_predict(ft, X_tr[v, , drop = FALSE]))^2)
  }, numeric(1L))
  fn <- fnp_fit(y_tr, X_tr, npf$lam, df = c(3, 6)[which.min(sc)])
  add("fnp", fnp_predict(fn, X_te), fn$beta, sum(fn$beta) * fnp_phi(fn, d$grid_x), proc.time()[["elapsed"]] - t0)
  for (vn in names(VARIANTS)) {
    t0 <- proc.time()[["elapsed"]]
    fi <- tryCatch(do.call(kn_fit_cv, c(list(y = d$y, x = d$x, idx = d$idx, train = tr, m = d$m), VARIANTS[[vn]])), error = function(e) NULL)
    if (is.null(fi)) next
    add(vn, kn_predict(fi, d$idx[te, , drop = FALSE]), fi$beta, kn_phi(fi, d$grid_x), proc.time()[["elapsed"]] - t0,
        extra = list(lam1 = fi$lam1, lam2 = fi$lam2, hm = fi$hm, iters = fi$iters, conv = fi$conv))
  }
  res <- do.call(rbind, out)
  res$cell <- name; res$rep <- r
  rownames(res) <- NULL
  res
}

jobs <- expand.grid(name = names(CELLS), r = seq_len(R), stringsAsFactors = FALSE)
cl <- makeCluster(n_workers)
invisible(clusterExport(cl, c("core", "job", "CELLS", "THETA", "VARIANTS")))
invisible(clusterEvalQ(cl, { source(core); NULL }))
t_start <- Sys.time()
res <- parLapplyLB(cl, seq_len(nrow(jobs)), function(i, jobs) tryCatch(job(jobs$name[i], jobs$r[i]), error = function(e) conditionMessage(e)), jobs = jobs, chunk.size = 1L)
stopCluster(cl)
bad <- vapply(res, is.character, logical(1L))
cat("failed jobs:", sum(bad), "\n"); if (any(bad)) print(table(unlist(res[bad])))
O <- do.call(rbind, res[!bad])
saveRDS(O, out_rds)
cat("minutes:", round(as.numeric(difftime(Sys.time(), t_start, units = "mins")), 1), "\n")

tag_order <- c("oracle", "nl", "fnp", names(VARIANTS))
agg <- function(col) {
  tb <- tapply(O[[col]], list(O$method, O$cell), mean, na.rm = TRUE)
  round(tb[intersect(tag_order, rownames(tb)), names(CELLS)], 3)
}
cat("\nForecast MAE\n"); print(agg("mae"))
cat("\nphi MSE\n"); print(agg("phi_mse"))
cat("\nbeta L1\n"); print(agg("beta_l1"))
cat("\nscale of phi-hat relative to truth (sd ratio)\n"); print(agg("phi_scale"))
cat("\nsum of squared normalised beta\n"); print(agg("b2"))
cat("\nnegative mass in beta\n"); print(agg("bneg"))
cat("\nseconds\n"); print(agg("seconds"))
cat("\nconvergence share\n"); print(agg("conv"))
med <- function(col) { tb <- tapply(O[[col]], list(O$method, O$cell), function(z) { z <- z[is.finite(z)]; if (!length(z)) NA else median(z) }); tb[intersect(tag_order, rownames(tb)), names(CELLS)] }
cat("\nmedian lam1\n"); print(med("lam1"))
cat("\nmedian lam2\n"); print(med("lam2"))
cat("\ntrue sum of squared weights\n"); print(round(sapply(CELLS, function(cl) sum(almon_weights(cl$J, THETA[[cl$th]])^2)), 3))
