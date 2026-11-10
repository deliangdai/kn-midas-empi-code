# FNP-MIDAS with the scaled regressor on the 93 ARCH cells: 12 of grid A and 81 of grid C, replications 1 to 200, on the seeds of the main run.
# Usage: Rscript run_fnp_arch_scaled_26_11_05.R <outdir> <n_workers> [to_rep]
# One file per cell, and a finished cell is never redone, so the run can be resumed. The seed of a replication does not depend on the order of execution or the number of workers.
suppressMessages(library(parallel))
args <- commandArgs(FALSE)
this <- dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
base <- dirname(this); root <- dirname(base)
ca <- commandArgs(TRUE); outdir <- ca[1]; nw <- as.integer(ca[2]); to_rep <- if (length(ca) >= 3L) as.integer(ca[3]) else 200L
core <- file.path(root, "rebuild_26_11_04", "kn_midas_core_26_11_04.R"); job <- file.path(this, "fnp_scaled_job_26_11_05.R")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
D <- read.csv(file.path(root, "rebuild_26_11_04", "design_26_11_04.csv"), stringsAsFactors = FALSE)
cells <- D[grepl("fnp", D$methods) & D$x == 2L, ]
stopifnot(nrow(cells) == 93L, sum(cells$grid == "A") == 12L, sum(cells$grid == "C") == 81L)
cl <- makeCluster(nw)
invisible(clusterExport(cl, c("core", "job")))
invisible(clusterEvalQ(cl, { source(core); source(job); NULL }))
t_all <- Sys.time()
for (i in seq_len(nrow(cells))) {
  cell <- as.list(cells[i, ])
  f <- file.path(outdir, sprintf("cell_%05d_fnp_scaled_rep_0001_%04d.rds", cell$cell_id, to_rep))
  if (file.exists(f)) next
  t0 <- Sys.time()
  res <- parLapplyLB(cl, seq_len(to_rep), function(r, cell) tryCatch(run_fnp_scaled(cell, r), error = function(e) fnp_scaled_error(cell, r, e)),
                     cell = cell, chunk.size = max(1L, floor(to_rep / (4L * nw))))
  saveRDS(do.call(rbind, res), f)
  cat(sprintf("%s cell %d (%d of %d) reps 1-%d: %.1f s\n", format(Sys.time(), "%H:%M:%S"), cell$cell_id, i, nrow(cells), to_rep, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  flush.console()
}
stopCluster(cl)
cat("finished in", round(as.numeric(difftime(Sys.time(), t_all, units = "mins")), 1), "minutes\n")
