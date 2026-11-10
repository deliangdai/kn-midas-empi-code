# What would the scaling do in the cells with FNP-MIDAS and an i.i.d. or AR regressor? Usage: Rscript check_np_penalty_change_26_11_05.R <n_workers> [n_reps]
#
# The i.i.d. regressor has standard deviation 1 and the AR regressor 1.02, so the main run leaves them unscaled. fnp_fit standardises its input, so FNP-MIDAS changes only in a replication
# where NP-MIDAS chooses another penalty on the scaled regressor. This check finds those replications on the seeds of the main run, reruns FNP-MIDAS on them only, and carries the stored result
# for the others. The effect on the MAE of a cell is then exact on these replications, at a small part of the cost of a full rerun.
suppressMessages(library(parallel))
args <- commandArgs(FALSE)
this <- dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
base <- dirname(this); root <- dirname(base)
ca <- commandArgs(TRUE); nw <- as.integer(ca[1]); nrep <- if (length(ca) >= 2L) as.integer(ca[2]) else 30L
reb <- file.path(root, "rebuild_26_11_04"); core <- file.path(reb, "kn_midas_core_26_11_04.R"); job <- file.path(this, "fnp_scaled_job_26_11_05.R")
D <- read.csv(file.path(reb, "design_26_11_04.csv"), stringsAsFactors = FALSE)
cells <- D[grepl("fnp", D$methods) & D$x != 2L, ]
cat("cells:", nrow(cells), " replications per cell:", nrep, "\n"); print(with(cells, table(grid, x)))
st <- do.call(rbind, lapply(cells$cell_id, function(id) { f <- list.files(file.path(reb, "results", "raw_26_11_04"), pattern = sprintf("^cell_%05d_", id), full.names = TRUE); z <- do.call(rbind, lapply(f, readRDS)); z[z$rep <= nrep & z$method %in% c("np", "fnp", "kn"), c("cell_id", "rep", "method", "mae", "lam1")] }))
lam_o <- st[st$method == "np", c("cell_id", "rep", "lam1")]; names(lam_o)[3L] <- "lam_o"
tasks <- lapply(seq_len(nrow(lam_o)), function(i) list(cell = as.list(cells[cells$cell_id == lam_o$cell_id[i], ]), rep = lam_o$rep[i], lam_o = lam_o$lam_o[i]))
cl <- makeCluster(nw); invisible(clusterExport(cl, c("core", "job"))); invisible(clusterEvalQ(cl, { source(core); source(job); NULL }))
t0 <- Sys.time()
out <- do.call(rbind, parLapplyLB(cl, tasks, function(a) {
  cell <- a$cell
  set.seed(20261104L + 100000L * cell$cell_id + a$rep)
  theta <- list(fast = c(0.0007, -0.05), slow = c(0.0007, -0.006), flat = c(0, -0.0005), signed = "signed")[[cell$theta]]
  d <- sim_data(cell$T, cell$H, cell$J, cell$m, cell$x, cell$phi, theta, cell$sigma)
  tr <- seq_len(d$T_train); s <- sd(as.vector(d$X[tr, , drop = FALSE]))
  lam_s <- np_fit_cv(d$y[tr], d$X[tr, , drop = FALSE] / s, d$m)$lam
  mae_s <- if (lam_s == a$lam_o) NA_real_ else { z <- run_fnp_scaled(cell, a$rep); z$mae[z$method == "fnp"] }
  data.frame(cell_id = cell$cell_id, rep = a$rep, s = s, lam_o = a$lam_o, lam_s = lam_s, mae_s = mae_s)
}, chunk.size = 8L))
stopCluster(cl)
cat("minutes:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "\n")
fn <- st[st$method == "fnp", c("cell_id", "rep", "mae")]; names(fn)[3L] <- "mae_o"
kn <- st[st$method == "kn", c("cell_id", "rep", "mae")]; names(kn)[3L] <- "mae_k"
m <- merge(merge(out, fn, by = c("cell_id", "rep")), kn, by = c("cell_id", "rep"))
m$changed <- m$lam_s != m$lam_o; m$mae_new <- ifelse(m$changed, m$mae_s, m$mae_o)
res <- do.call(rbind, lapply(split(m, m$cell_id), function(z) data.frame(cell_id = z$cell_id[1L], n = nrow(z), changed = sum(z$changed), mae_first = mean(z$mae_o), mae_scaled = mean(z$mae_new), mae_kn = mean(z$mae_k))))
res <- merge(cells[, c("cell_id", "grid", "x", "T", "J", "m", "phi", "theta", "sigma")], res, by = "cell_id")
res$rel <- res$mae_scaled / res$mae_first - 1
cat("\nshare of replications with another penalty, by regressor and T:\n")
print(round(tapply(res$changed, list(res$x, res$T), sum) / tapply(res$n, list(res$x, res$T), sum), 4))
cat("all:", sum(res$changed), "of", sum(res$n), "=", round(sum(res$changed) / sum(res$n), 4), "\n")
cat("sd of the regressor on the training rows, 1 and 99 percent, by regressor:\n"); mx <- merge(m, cells[, c("cell_id", "x")], by = "cell_id"); print(round(tapply(mx$s, mx$x, quantile, c(0.01, 0.5, 0.99)) |> do.call(what = rbind), 3))
cat("largest relative change in the MAE of a cell:", round(max(abs(res$rel)), 4), "\n")
cat("mean relative change:", round(mean(res$rel), 5), "\n")
cat("cells with any change:", sum(res$changed > 0), "of", nrow(res), "\n")
cat("cells where the order of FNP and KN by MAE changes:", sum((res$mae_first < res$mae_kn) != (res$mae_scaled < res$mae_kn)), "of", nrow(res), "\n")
write.csv(res, file.path(base, "results", "check_np_penalty_change_26_11_05.csv"), row.names = FALSE)
