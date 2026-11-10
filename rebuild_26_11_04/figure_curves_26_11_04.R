# Estimated component functions and lag weights against the truth, for KN-MIDAS and FNP-MIDAS.
# Cell: T = 200, J = 100, m = 7, i.i.d. x, slow-decay weights, noise sd = 0.1, 100 replications.
suppressMessages(library(parallel))
root <- local({ f <- grep("^--file=", commandArgs(FALSE), value = TRUE); if (length(f)) dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", f[1L]), fixed = TRUE), winslash = "/")) else getwd() })
core <- file.path(root, "kn_midas_core_26_11_04.R")
source(core)
grid_x <- seq(-2.5, 2.5, length.out = 61)
TH <- c(0.0007, -0.006)
job <- function(phi_type, r) {
  set.seed(5000000L + 100000L * phi_type + r)
  d <- sim_data(200L, 20L, 100L, 7L, 1L, phi_type, TH, 0.1)
  tr <- 1:200; y_tr <- d$y[tr]; X_tr <- d$X[tr, ]
  kn <- kn_fit_cv(d$y, d$x, d$idx, tr, 7L)
  npf <- np_fit_cv(y_tr, X_tr, 7L)
  cut <- 160L; a <- 1:cut; v <- 161:200
  sc <- vapply(c(3, 6), function(df) { ft <- fnp_fit(y_tr[a], X_tr[a, ], npf$lam, df = df, kmax0 = 20L); sum((y_tr[v] - fnp_predict(ft, X_tr[v, ]))^2) }, numeric(1L))
  fn <- fnp_fit(y_tr, X_tr, npf$lam, df = c(3, 6)[which.min(sc)])
  phi_k <- kn_phi(kn, grid_x)
  phi_f <- sum(fn$beta) * fnp_phi(fn, grid_x)
  list(phi = phi_type, r = r, phi_k = phi_k - mean(phi_k), phi_f = phi_f - mean(phi_f), beta_k = kn$beta, beta_f = fn$beta / sum(fn$beta))
}
jobs <- expand.grid(phi = 1:3, r = 1:100)
cl <- makeCluster(12L)
invisible(clusterExport(cl, c("core", "job", "grid_x", "TH")))
invisible(clusterEvalQ(cl, { source(core); NULL }))
res <- parLapplyLB(cl, seq_len(nrow(jobs)), function(i, jobs) job(jobs$phi[i], jobs$r[i]), jobs = jobs, chunk.size = 2L)
stopCluster(cl)
saveRDS(list(res = res, grid_x = grid_x, w = almon_weights(100L, TH)), file.path(root, "results", "curves_26_11_04.rds"))
cat("done\n")
