# Pilot 5: tuning rule and lambda1 grid for KN-MIDAS on the simplex, including the riskiest low-signal cells.
# Usage: Rscript pilot5_26_11_04.R <out_rds> <workers> <R>
args <- commandArgs(TRUE)
out_rds <- args[1]; n_workers <- as.integer(args[2]); R <- as.integer(args[3])
suppressMessages(library(parallel))
root <- local({ f <- grep("^--file=", commandArgs(FALSE), value = TRUE); if (length(f)) dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", f[1L]), fixed = TRUE), winslash = "/")) else getwd() })
core <- file.path(root, "kn_midas_core_26_11_04.R")
source(core)

st <- sqrt(0.125)
CELLS <- list(
  R1 = list(T = 100L, J = 200L, m = 3L, x = 1L, phi = 3L, th = "slow", s = st),
  R2 = list(T = 100L, J = 200L, m = 7L, x = 2L, phi = 3L, th = "slow", s = st),
  R3 = list(T = 100L, J = 200L, m = 3L, x = 2L, phi = 2L, th = "slow", s = st),
  R4 = list(T = 100L, J = 50L, m = 7L, x = 2L, phi = 3L, th = "slow", s = st),
  R5 = list(T = 50L, J = 16L, m = 16L, x = 2L, phi = 3L, th = "flat", s = st),
  R6 = list(T = 50L, J = 4L, m = 4L, x = 2L, phi = 2L, th = "fast", s = st),
  R7 = list(T = 50L, J = 16L, m = 16L, x = 2L, phi = 2L, th = "slow", s = st),
  R8 = list(T = 100L, J = 200L, m = 7L, x = 3L, phi = 1L, th = "slow", s = st),
  A2 = list(T = 200L, J = 100L, m = 7L, x = 1L, phi = 2L, th = "slow", s = 0.1),
  A3 = list(T = 200L, J = 100L, m = 7L, x = 1L, phi = 3L, th = "slow", s = 0.1),
  B2 = list(T = 100L, J = 100L, m = 7L, x = 1L, phi = 2L, th = "slow", s = st),
  C2 = list(T = 100L, J = 50L, m = 3L, x = 3L, phi = 2L, th = "slow", s = 0.1),
  E2 = list(T = 200L, J = 100L, m = 7L, x = 1L, phi = 2L, th = "flat", s = 0.1),
  F2 = list(T = 100L, J = 8L, m = 8L, x = 1L, phi = 2L, th = "slow", s = st),
  G3 = list(T = 200L, J = 16L, m = 16L, x = 1L, phi = 3L, th = "flat", s = st)
)
THETA <- list(fast = c(0.0007, -0.05), slow = c(0.0007, -0.006), flat = c(0, -0.0005))
G6 <- KN_GRID
G8 <- KN_GRID; G8$lam1 <- 10^(2:8)

VARIANTS <- list(
  se6    = list(constraint = "simplex", se_rule = TRUE, grid = G6),
  nose6  = list(constraint = "simplex", se_rule = FALSE, grid = G6),
  se8    = list(constraint = "simplex", se_rule = TRUE, grid = G8, eps = 1e-4),
  nose8  = list(constraint = "simplex", se_rule = FALSE, grid = G8, eps = 1e-4),
  sel8   = list(constraint = "simplex", se_rule = "lam1", grid = G8, eps = 1e-4)
)

job <- function(name, r) {
  cl <- CELLS[[name]]
  set.seed(8000000L + 100000L * match(name, names(CELLS)) + r)
  d <- sim_data(cl$T, 20L, cl$J, cl$m, cl$x, cl$phi, THETA[[cl$th]], cl$s)
  tr <- seq_len(d$T_train); te <- (d$T_train + 1L):(d$T_train + d$H)
  y_tr <- d$y[tr]; X_tr <- d$X[tr, , drop = FALSE]; X_te <- d$X[te, , drop = FALSE]
  sc_phi <- sd(d$phi_star)
  out <- list()
  add <- function(tag, f, beta, phi_hat, secs, extra = list()) {
    rw <- score_row(tag, f, d, y_tr, secs, beta = beta, phi_hat = phi_hat, extra = extra)
    rw$phi_scale <- if (is.null(phi_hat)) NA_real_ else sd(phi_hat) / sc_phi
    rw$b2 <- if (length(beta) > 1L) sum((beta / sum(beta))^2) else NA_real_
    out[[tag]] <<- rw
  }
  add("oracle", d$mu[te], d$w, d$phi_star, 0)
  add("mean", rep(mean(y_tr), d$H), NA, NULL, 0)
  t0 <- proc.time()[["elapsed"]]
  nl <- tryCatch(nl_fit(y_tr, X_tr), error = function(e) NULL)
  if (!is.null(nl)) add("nl", nl$alpha + drop(X_te %*% nl$beta), nl$beta, sum(nl$beta) * d$grid_x, proc.time()[["elapsed"]] - t0)
  for (vn in names(VARIANTS)) {
    t0 <- proc.time()[["elapsed"]]
    fi <- tryCatch(do.call(kn_fit_cv, c(list(y = d$y, x = d$x, idx = d$idx, train = tr, m = d$m), VARIANTS[[vn]])), error = function(e) conditionMessage(e))
    if (is.character(fi)) { cat("variant", vn, "failed:", fi, "\n"); next }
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

tag_order <- c("oracle", "mean", "nl", names(VARIANTS))
agg <- function(col) {
  tb <- tapply(O[[col]], list(O$method, O$cell), mean, na.rm = TRUE)
  round(tb[intersect(tag_order, rownames(tb)), names(CELLS)], 3)
}
cat("\nForecast MAE\n"); print(agg("mae"))
cat("\nForecast MAE before the filter\n"); print(agg("mae_raw"))
cat("\nphi MSE\n"); print(agg("phi_mse"))
cat("\nbeta L1\n"); print(agg("beta_l1"))
cat("\nscale of phi-hat relative to truth (sd ratio)\n"); print(agg("phi_scale"))
cat("\nsum of squared beta\n"); print(agg("b2"))
cat("\nseconds\n"); print(agg("seconds"))
cat("\nconvergence share\n"); print(agg("conv"))
cat("\nshare of filtered forecasts\n"); print(round(agg("flagged") / 20, 4))
kn_only <- O[O$method %in% names(VARIANTS), ]
cat("\nlam1 picks over all cells\n"); print(table(kn_only$method, kn_only$lam1))
cat("\nlam2 picks over all cells\n"); print(table(kn_only$method, kn_only$lam2))
cat("\nbandwidth multiplier picks over all cells\n"); print(table(kn_only$method, kn_only$hm))
# paired comparison of the variants against se6 on the forecast MAE
d <- reshape(kn_only[, c("cell", "rep", "method", "mae")], idvar = c("cell", "rep"), timevar = "method", direction = "wide")
names(d) <- sub("mae.", "", names(d), fixed = TRUE)
cat("\nmean paired difference in forecast MAE against se6, with t statistic, by cell\n")
for (v in setdiff(names(VARIANTS), "se6")) {
  z <- tapply(d[[v]] - d$se6, d$cell, function(q) c(mean(q), mean(q) / (sd(q) / sqrt(length(q)))))
  cat(v, ": ", paste(sprintf("%s %+.4f (%.1f)", names(z), sapply(z, `[`, 1L), sapply(z, `[`, 2L)), collapse = "  "), "\n", sep = "")
}
