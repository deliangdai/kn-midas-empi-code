# Grid E: KN-MIDAS and benchmarks with two high-frequency regressors. Resumable, one file per cell.
# Usage: Rscript run_grid_e_26_11_05.R <n_workers> [R]
# Design fixed before the run: T {100, 200}, J = 50, m = 7, i.i.d. regressors, slow-decay weights for both regressors,
# component functions (phi2, phi1), (phi2, phi2), (phi1, none), (phi2, none), noise sd sqrt(0.125) and 0.1, 100 replications.
suppressMessages(library(parallel))
args <- commandArgs(FALSE)
this <- dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
root <- dirname(dirname(this))
a <- commandArgs(TRUE); nw <- as.integer(a[1]); R <- if (length(a) >= 2L) as.integer(a[2]) else 100L
outdir <- file.path(dirname(this), "results", "raw_grid_e_26_11_05"); dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
core <- file.path(root, "rebuild_26_11_04", "kn_midas_core_26_11_04.R"); multi <- file.path(this, "kn_midas_multi_26_11_05.R")
D <- expand.grid(T = c(100L, 200L), J = 50L, m = 7L, x = 1L, phis = c("2+1", "2+2", "1+0", "2+0"), theta = "slow",
                 sigma = c(sqrt(0.125), 0.1), H = 20L, stringsAsFactors = FALSE)
D$cell_id <- 9000L + seq_len(nrow(D))
write.csv(D, file.path(dirname(this), "results", "design_grid_e_26_11_05.csv"), row.names = FALSE)
methods <- c("oracle", "mean", "nl", "np", "krr", "fnp", "kn")
cl <- makeCluster(nw)
invisible(clusterExport(cl, c("core", "multi")))
invisible(clusterEvalQ(cl, { source(core); source(multi); NULL }))
t_all <- Sys.time()
for (i in seq_len(nrow(D))) {
  cell <- as.list(D[i, ])
  f <- file.path(outdir, sprintf("cell_%05d_rep_0001_%04d.rds", cell$cell_id, R))
  if (file.exists(f)) next
  t0 <- Sys.time()
  res <- parLapplyLB(cl, seq_len(R), function(r, cell, methods) {
    tryCatch(run_one_multi(cell, r, methods), error = function(e) data.frame(method = "ERROR", rep = r, cell_id = cell$cell_id, msg = substr(conditionMessage(e), 1, 200)))
  }, cell = cell, methods = methods, chunk.size = 2L)
  nms <- unique(unlist(lapply(res, names)))
  res <- lapply(res, function(z) { for (n in setdiff(nms, names(z))) z[[n]] <- NA; z[nms] })
  saveRDS(do.call(rbind, res), f)
  cat(sprintf("%s cell %d (%d of %d): %.1f s\n", format(Sys.time(), "%H:%M:%S"), cell$cell_id, i, nrow(D), as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  flush.console()
}
stopCluster(cl)
cat("finished in", round(as.numeric(difftime(Sys.time(), t_all, units = "mins")), 1), "minutes\n")
