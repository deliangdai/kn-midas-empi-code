# Does the scale of the regressor matter for FNP-MIDAS in the simulation? Usage: Rscript check_fnp_arch_scale_26_11_05.R <n_workers> [n_reps] [grid, A or C]
#
# In the simulation FNP-MIDAS takes its penalty from the cross-validation of NP-MIDAS on the raw regressor and applies it to standardised inputs. The i.i.d. and AR
# regressors have standard deviation close to one, so this is harmless there. The ARCH regressor has standard deviation 0.54, so the penalty acts about 3.4 times
# weaker than NP-MIDAS chose it. This check reruns FNP-MIDAS on the 12 ARCH cells of grid A with J = 100 and m = 7, on the seeds of the main run, with the regressor scaled to unit standard
# deviation before NP-MIDAS sees it, and compares with the stored results of the main run. Paired t tests with a Holm adjustment over the cells.
suppressMessages(library(parallel))
args <- commandArgs(FALSE)
this <- dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
base <- dirname(this); root <- dirname(base)
ca <- commandArgs(TRUE); nw <- as.integer(ca[1]); nrep <- if (length(ca) >= 2L) as.integer(ca[2]) else 30L; grid <- if (length(ca) >= 3L) ca[3] else "A"
reb <- file.path(root, "rebuild_26_11_04"); core <- file.path(reb, "kn_midas_core_26_11_04.R")
D <- read.csv(file.path(reb, if (grid == "C") "design_C_26_11_04.csv" else "design_AB_26_11_04.csv"), stringsAsFactors = FALSE)
cells <- D[D$grid == grid & grepl("fnp", D$methods) & D$x == 2L, ]
cat("cells:", nrow(cells), " regressor code 2, J =", unique(cells$J), " m =", unique(cells$m), "\n")
job <- function(a) {
  cell <- a$cell; rep_id <- a$rep
  set.seed(20261104L + 100000L * cell$cell_id + rep_id)
  theta <- list(fast = c(0.0007, -0.05), slow = c(0.0007, -0.006), flat = c(0, -0.0005))[[cell$theta]]
  d <- sim_data(cell$T, cell$H, cell$J, cell$m, cell$x, cell$phi, theta, cell$sigma)
  tr <- seq_len(d$T_train); te <- (d$T_train + 1L):(d$T_train + d$H); y_tr <- d$y[tr]; X_tr <- d$X[tr, , drop = FALSE]; X_te <- d$X[te, , drop = FALSE]
  s <- sd(as.vector(X_tr)); Xs <- X_tr / s; Xt <- X_te / s
  npf <- np_fit_cv(y_tr, Xs, d$m)
  cut <- floor(0.8 * d$T_train); ia <- seq_len(cut); iv <- (cut + 1L):d$T_train
  sc <- vapply(c(3, 6), function(df) { ft <- fnp_fit(y_tr[ia], Xs[ia, , drop = FALSE], npf$lam, df = df, kmax0 = 20L); sum((y_tr[iv] - fnp_predict(ft, Xs[iv, , drop = FALSE]))^2) }, 0)
  fi <- fnp_fit(y_tr, Xs, npf$lam, df = c(3, 6)[which.min(sc)])
  z <- score_row("fnp", fnp_predict(fi, Xt), d, y_tr, 0, beta = fi$beta, phi_hat = sum(fi$beta) * fnp_phi(fi, d$grid_x / s))
  data.frame(cell_id = cell$cell_id, rep = rep_id, mae = z$mae, beta_l1 = z$beta_l1, phi_mse = z$phi_mse, s = s, lam = npf$lam)
}
tasks <- unlist(lapply(seq_len(nrow(cells)), function(i) lapply(seq_len(nrep), function(r) list(cell = as.list(cells[i, ]), rep = r))), recursive = FALSE)
cl <- makeCluster(nw); invisible(clusterExport(cl, "core")); invisible(clusterEvalQ(cl, { source(core); NULL }))
t0 <- Sys.time(); out <- do.call(rbind, parLapplyLB(cl, tasks, job, chunk.size = 1L)); stopCluster(cl)
cat("minutes:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "  mean sd of the regressor:", round(mean(out$s), 3), "\n")
raw <- file.path(reb, "results", "raw_26_11_04")
st <- do.call(rbind, lapply(cells$cell_id, function(id) { f <- list.files(raw, pattern = sprintf("^cell_%05d_", id), full.names = TRUE); z <- do.call(rbind, lapply(f, readRDS)); z[z$method == "fnp" | z$method == "kn", c("cell_id", "rep", "method", "mae", "beta_l1", "phi_mse")] }))
fn <- st[st$method == "fnp", ]; kn <- st[st$method == "kn", ]
m <- merge(out, fn, by = c("cell_id", "rep"), suffixes = c("_s", "_o")); m <- merge(m, kn[, c("cell_id", "rep", "mae", "phi_mse", "beta_l1")], by = c("cell_id", "rep")); names(m)[names(m) == "mae"] <- "mae_k"; names(m)[names(m) == "phi_mse"] <- "phi_k"; names(m)[names(m) == "beta_l1"] <- "beta_k"
res <- do.call(rbind, lapply(split(m, m$cell_id), function(z) { d <- z$mae_s - z$mae_o; data.frame(cell_id = z$cell_id[1L], n = nrow(z), mae_first = mean(z$mae_o), mae_scaled = mean(z$mae_s), mae_kn = mean(z$mae_k), p = 2 * pt(-abs(mean(d) / (sd(d) / sqrt(length(d)))), length(d) - 1L), phi_first = mean(z$phi_mse_o), phi_scaled = mean(z$phi_mse_s), phi_kn = mean(z$phi_k), beta_first = mean(z$beta_l1_o), beta_scaled = mean(z$beta_l1_s), beta_kn = mean(z$beta_k)) }))
res$p_holm <- p.adjust(res$p, "holm"); res <- merge(cells[, c("cell_id", "T", "phi", "sigma")], res, by = "cell_id")
options(width = 170); print(cbind(res[, 1:5], round(res[, 6:ncol(res)], 3)), row.names = FALSE)
cat("largest relative change in MAE:", round(max(abs(res$mae_scaled / res$mae_first - 1)), 4), "\n")
cat("cells where the winner between FNP and KN by mean MAE changes:", sum((res$mae_first < res$mae_kn) != (res$mae_scaled < res$mae_kn)), "of", nrow(res), "\n")
write.csv(res, file.path(base, "results", if (grid == "C") "check_fnp_arch_scale_gridC_26_11_05.csv" else "check_fnp_arch_scale_26_11_05.csv"), row.names = FALSE)
