# Full Monte Carlo for the rebuilt KN-MIDAS study. Resumable: a finished cell-batch file is never redone.
# Usage: Rscript run_simulation_26_11_04.R <outdir> <n_workers> <design_csv> [from_rep] [to_rep]
# Every replication has its own seed, base + 100000 * cell_id + rep, so results do not depend on the
# order of execution, the number of workers or on which batch a replication was run in.
suppressMessages(library(parallel))
args <- commandArgs(TRUE)
outdir <- args[1]; nw <- as.integer(args[2]); design_file <- args[3]
from_rep <- if (length(args) >= 4L) as.integer(args[4]) else 1L
to_rep <- if (length(args) >= 5L) as.integer(args[5]) else NA_integer_
root <- local({ f <- grep("^--file=", commandArgs(FALSE), value = TRUE); if (length(f)) dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", f[1L]), fixed = TRUE), winslash = "/")) else getwd() })
core <- file.path(root, "kn_midas_core_26_11_04.R")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
design <- read.csv(design_file, stringsAsFactors = FALSE)
cl <- makeCluster(nw)
invisible(clusterExport(cl, "core"))
invisible(clusterEvalQ(cl, { source(core); NULL }))
worker <- function(rep_id, cell, methods) {
  tryCatch(run_one(cell, rep_id, methods), error = function(e) {
    data.frame(method = "ERROR", e1 = NA, e1_raw = NA, mae = NA, mse = NA, mae_raw = NA, mse_raw = NA, flagged = NA,
               beta_l1 = NA, phi_mae = NA, beta_mse = NA, phi_mse = NA, seconds = NA, lam1 = NA, lam2 = NA, hm = NA, iters = NA, conv = NA,
               failed = TRUE, rep = rep_id, cell_id = cell$cell_id, msg = substr(conditionMessage(e), 1, 200))
  })
}
invisible(clusterExport(cl, "worker"))
t_all <- Sys.time()
for (i in seq_len(nrow(design))) {
  cell <- as.list(design[i, ])
  R_cell <- if (is.na(to_rep)) cell$R else min(to_rep, cell$R)
  if (from_rep > R_cell) next
  f <- file.path(outdir, sprintf("cell_%05d_rep_%04d_%04d.rds", cell$cell_id, from_rep, R_cell))
  if (file.exists(f)) next
  methods <- strsplit(cell$methods, "|", fixed = TRUE)[[1]]
  reps <- from_rep:R_cell
  # heavy methods can be limited to fewer replications through R_heavy
  t0 <- Sys.time()
  res <- parLapplyLB(cl, reps, function(r, cell, methods, heavy, R_heavy) {
    m <- if (!is.na(R_heavy) && r > R_heavy) setdiff(methods, heavy) else methods
    worker(r, cell, m)
  }, cell = cell, methods = methods, heavy = "fnp", R_heavy = if (is.null(cell$R_heavy)) NA else cell$R_heavy,
  chunk.size = max(1L, floor(length(reps) / (4L * nw))))
  # keep the columns identical across rows so that error rows bind cleanly
  res <- lapply(res, function(z) { if (!"msg" %in% names(z)) z$msg <- ""; z })
  saveRDS(do.call(rbind, res), f)
  cat(sprintf("%s cell %d (%d of %d) reps %d-%d: %.1f s\n", format(Sys.time(), "%H:%M:%S"), cell$cell_id, i, nrow(design), from_rep, R_cell,
              as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  flush.console()
}
stopCluster(cl)
cat("finished in", round(as.numeric(difftime(Sys.time(), t_all, units = "mins")), 1), "minutes\n")
