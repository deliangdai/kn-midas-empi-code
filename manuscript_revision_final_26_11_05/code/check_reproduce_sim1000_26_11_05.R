# Reproducibility of the replications 101 to 1000 of grids A and B. Eight random pairs of cell and replication are rerun from their seeds with the unchanged
# function run_one() of rebuild_26_11_04/kn_midas_core_26_11_04.R and compared with the stored rows, seconds aside. Three of the pairs are drawn from the cells
# with FNP-MIDAS and replications 101 to 200, so that FNP-MIDAS is checked too. Usage: Rscript check_reproduce_sim1000_26_11_05.R <n_workers>
suppressMessages(library(parallel))
args <- commandArgs(FALSE)
this <- dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
base <- dirname(this); root <- dirname(base)
nw <- as.integer(commandArgs(TRUE)[1])
reb <- file.path(root, "rebuild_26_11_04"); core <- file.path(reb, "kn_midas_core_26_11_04.R")
raw <- file.path(root, "manuscript_revision_weather_26_11_05", "results", "raw_sim1000_26_11_05")
D <- read.csv(file.path(reb, "design_AB_26_11_04.csv"), stringsAsFactors = FALSE)
stopifnot(all(D$R == 1000L))
set.seed(20261105L)
fc <- D$cell_id[grepl("fnp", D$methods)]
picks <- rbind(data.frame(cell = sample(fc, 3L), rep = sample(101:200, 3L)),
               data.frame(cell = sample(D$cell_id, 5L), rep = sample(201:1000, 5L)))
cl <- makeCluster(nw); invisible(clusterExport(cl, "core")); invisible(clusterEvalQ(cl, { source(core); NULL }))
t0 <- Sys.time()
out <- parLapply(cl, seq_len(nrow(picks)), function(k, picks, D) {
  cell <- as.list(D[D$cell_id == picks$cell[k], ]); r <- picks$rep[k]
  m <- strsplit(cell$methods, "|", fixed = TRUE)[[1]]
  if (!is.na(cell$R_heavy) && r > cell$R_heavy) m <- setdiff(m, "fnp")
  run_one(cell, r, m)
}, picks = picks, D = D)
stopCluster(cl)
cols <- c("e1", "e1_raw", "mae", "mse", "mae_raw", "mse_raw", "flagged", "beta_l1", "phi_mae", "beta_mse", "phi_mse", "lam1", "lam2", "hm", "iters", "conv")
worst <- 0
for (k in seq_len(nrow(picks))) {
  f <- list.files(raw, pattern = sprintf("^cell_%05d_", picks$cell[k]), full.names = TRUE)
  st <- readRDS(f); st <- st[st$rep == picks$rep[k], ]
  a <- out[[k]]; mm <- match(a$method, st$method)
  stopifnot(!anyNA(mm), nrow(st) == nrow(a))
  gap <- max(vapply(cols, function(cc) { u <- as.numeric(a[[cc]]); v <- as.numeric(st[[cc]][mm]); if (all(is.na(u) & is.na(v))) 0 else max(abs(u - v), na.rm = TRUE) + 1e300 * any(is.na(u) != is.na(v)) }, 0))
  worst <- max(worst, gap)
  cat(sprintf("cell %d (grid %s) replication %d, methods %s: largest gap %.1e\n", picks$cell[k], D$grid[D$cell_id == picks$cell[k]], picks$rep[k], paste(a$method, collapse = " "), gap))
}
cat(sprintf("largest gap over the %d pairs: %.1e, in %.1f minutes\n", nrow(picks), worst, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
