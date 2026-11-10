# Focused pilot: CV rule and grids for KN-MIDAS on the hard and easy corners, and the effect of
# the active-lag cap on FNP-MIDAS.
suppressMessages(library(parallel))
root <- local({ f <- grep("^--file=", commandArgs(FALSE), value = TRUE); if (length(f)) dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", f[1L]), fixed = TRUE), winslash = "/")) else getwd() })
core <- file.path(root, "kn_midas_core_26_11_04.R")
source(core)
s <- sqrt(0.125)
cells <- read.table(header = TRUE, stringsAsFactors = FALSE, text = "
T J m x phi theta noise
100 200 3 1 2 slow hi
100 200 3 1 3 slow hi
100 200 7 1 1 fast hi
100 200 3 1 1 flat hi
200 200 3 1 3 flat hi
100 50 7 1 2 slow hi
100 50 3 1 1 fast lo
100 200 7 1 1 fast lo
200 50 7 1 2 slow lo
100 50 7 1 2 fast lo
200 200 3 1 2 fast lo
100 50 3 3 1 flat lo
100 200 7 2 2 slow lo
")
cells$sigma <- ifelse(cells$noise == "hi", s, 0.1); cells$H <- 20L; cells$cell_id <- 8000L + seq_len(nrow(cells))
TH <- list(fast = c(0.0007, -0.05), slow = c(0.0007, -0.006), flat = c(0, -0.0005))
job <- function(cc, r) {
  set.seed(777000L + 100L * cc$cell_id + r)
  d <- sim_data(cc$T, cc$H, cc$J, cc$m, cc$x, cc$phi, TH[[cc$theta]], cc$sigma)
  tr <- seq_len(d$T_train); te <- (d$T_train + 1L):(d$T_train + d$H)
  y_tr <- d$y[tr]; X_tr <- d$X[tr, , drop = FALSE]; X_te <- d$X[te, , drop = FALSE]
  ae <- function(f) mean(abs(insanity_filter(f, y_tr)$f - d$y[te]))
  out <- list(oracle = ae(d$mu[te]), mean = ae(rep(mean(y_tr), d$H)))
  nl <- nl_fit(y_tr, X_tr); out$nl <- ae(nl$alpha + drop(X_te %*% nl$beta))
  np <- np_fit_cv(y_tr, X_tr, d$m); out$np <- ae(np$alpha + drop(X_te %*% np$beta)); out$np_lam <- np$lam
  for (v in list(list("kn_se", TRUE, 3L), list("kn_min", FALSE, 3L), list("kn_se4", TRUE, 5L))) {
    t0 <- proc.time()[["elapsed"]]
    f <- kn_fit_cv(d$y, d$x, d$idx, tr, d$m, se_rule = v[[2]], cv_iters = v[[3]])
    out[[v[[1]]]] <- ae(kn_predict(f, d$idx[te, , drop = FALSE]))
    out[[paste0(v[[1]], "_sec")]] <- proc.time()[["elapsed"]] - t0
    out[[paste0(v[[1]], "_b")]] <- beta_error(f$beta, d$w)
    out[[paste0(v[[1]], "_p")]] <- phi_error(kn_phi(f, d$grid_x), d$phi_star)
    out[[paste0(v[[1]], "_l1")]] <- f$lam1; out[[paste0(v[[1]], "_l2")]] <- f$lam2; out[[paste0(v[[1]], "_h")]] <- f$hm
    out[[paste0(v[[1]], "_it")]] <- f$iters
  }
  if (r <= 8L) {
    t0 <- proc.time()[["elapsed"]]
    ff <- fnp_fit(y_tr, X_tr, np$lam, df = 3); out$fnp_cap <- ae(fnp_predict(ff, X_te)); out$fnp_cap_sec <- proc.time()[["elapsed"]] - t0
    t0 <- proc.time()[["elapsed"]]
    ff <- fnp_fit(y_tr, X_tr, np$lam, df = 3, mass = 0.99, max_lags = 10000L); out$fnp_full <- ae(fnp_predict(ff, X_te)); out$fnp_full_sec <- proc.time()[["elapsed"]] - t0
  }
  as.data.frame(c(list(cell_id = cc$cell_id, rep = r), out))
}
R <- 32L
jobs <- list(); for (i in seq_len(nrow(cells))) for (r in seq_len(R)) jobs[[length(jobs) + 1L]] <- list(cc = as.list(cells[i, ]), r = r)
cl <- makeCluster(14L)
invisible(clusterExport(cl, c("core", "job", "TH")))
invisible(clusterEvalQ(cl, { source(core); NULL }))
t0 <- Sys.time()
res <- parLapplyLB(cl, jobs, function(j) tryCatch(job(j$cc, j$r), error = function(e) data.frame(cell_id = j$cc$cell_id, rep = j$r, err = conditionMessage(e))), chunk.size = 4L)
stopCluster(cl)
cat("minutes:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 2), "\n")
bad <- sapply(res, function(z) "err" %in% names(z)); cat("errors:", sum(bad), "\n"); if (any(bad)) print(table(sapply(res[bad], `[[`, "err")))
O <- do.call(rbind, lapply(res[!bad], function(z) { for (n in c("fnp_cap", "fnp_cap_sec", "fnp_full", "fnp_full_sec")) if (!n %in% names(z)) z[[n]] <- NA; z }))
saveRDS(O, file.path(root, "results", "pilot2_26_11_04.rds"))
A <- aggregate(O[, c("oracle", "mean", "nl", "np", "kn_se", "kn_min", "kn_se4", "fnp_cap", "fnp_full", "kn_se_sec", "kn_min_sec", "kn_se4_sec", "fnp_cap_sec", "fnp_full_sec")], by = list(cell_id = O$cell_id), mean, na.rm = TRUE)
print(cbind(cells[match(A$cell_id, cells$cell_id), c("T", "J", "m", "x", "phi", "theta", "noise")], round(A[, -1], 3)), row.names = FALSE)
cat("\nBeta L1 and phi MAE for kn_se, kn_min\n")
print(cbind(cells[, c("J", "phi", "theta", "noise")], round(aggregate(O[, c("kn_se_b", "kn_min_b", "kn_se_p", "kn_min_p")], by = list(O$cell_id), mean)[, -1], 3)), row.names = FALSE)
cat("\nkn_se tuning: lam1, lam2, hm\n"); print(table(O$kn_se_l1)); print(table(O$kn_se_l2)); print(table(O$kn_se_h))
cat("kn_min tuning: lam1, lam2, hm\n"); print(table(O$kn_min_l1)); print(table(O$kn_min_l2)); print(table(O$kn_min_h))
cat("NP lambda\n"); print(table(O$np_lam))
cat("final iterations of kn_se:\n"); print(summary(O$kn_se_it))
