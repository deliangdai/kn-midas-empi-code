# Integrity checks on the new runs. Usage: Rscript reproduce_new_runs_26_11_05.R <n_workers>
#
# 1. Reproducibility: six random replications of grid E are rerun from their seeds and compared with the stored results, seconds aside.
# 2. Reproducibility: six random origins of the application are rerun and compared with the stored forecasts.
# 3. No look-ahead: at the same origins, every daily value and every weekly response dated after the origin week is replaced by noise.
#    All forecasts must stay the same, because no method may use later data, and only the realised value of the target may change.
suppressMessages(library(parallel))
args <- commandArgs(FALSE)
this <- dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
base <- dirname(this); root <- dirname(base)
nw <- as.integer(commandArgs(TRUE)[1])
core <- file.path(root, "rebuild_26_11_04", "kn_midas_core_26_11_04.R"); multi <- file.path(this, "kn_midas_multi_26_11_05.R"); dataf <- file.path(this, "empirical_data_26_11_05.R")
src <- readLines(file.path(this, "run_empirical_26_11_05.R"), warn = FALSE)
a <- grep("^emp_job <- function", src); b <- grep("^cfg <- rbind", src)
eval(parse(text = src[a:(b - 1L)]))          # the same function that produced the stored forecasts
source(dataf); B <- load_beijing(file.path(root, "beijing-air-quality.csv"))
PHI_GRID <- seq(-1.5, 1.5, by = 0.05)
cl <- makeCluster(nw)
invisible(clusterExport(cl, c("core", "multi", "dataf", "emp_job")))
invisible(clusterEvalQ(cl, { source(core); source(multi); source(dataf); NULL }))
set.seed(20261105L)
## grid E
D <- read.csv(file.path(base, "results", "design_grid_e_26_11_05.csv"), stringsAsFactors = FALSE)
picks <- data.frame(cell = sample(D$cell_id, 6L, replace = TRUE), rep = sample(1:100, 6L))
cat("Grid E\n")
ge <- parLapply(cl, seq_len(nrow(picks)), function(k, picks, D) {
  run_one_multi(as.list(D[D$cell_id == picks$cell[k], ]), picks$rep[k], c("oracle", "mean", "nl", "np", "krr", "fnp", "kn"))
}, picks = picks, D = D)
for (k in seq_len(nrow(picks))) {
  st <- readRDS(list.files(file.path(base, "results", "raw_grid_e_26_11_05"), pattern = sprintf("^cell_%05d_", picks$cell[k]), full.names = TRUE)); st <- st[st$rep == picks$rep[k], ]
  mm <- match(ge[[k]]$method, st$method)
  gap <- max(abs(ge[[k]]$mae - st$mae[mm]), abs(ge[[k]]$mse - st$mse[mm]), abs(ge[[k]]$beta_l1 - st$beta_l1[mm]), abs(ge[[k]]$phi_mse - st$phi_mse[mm]), na.rm = TRUE)
  cat(sprintf("cell %d replication %d: largest gap %.1e\n", picks$cell[k], picks$rep[k], gap))
}
## application
sets_of <- list(own = "o3", all = c("o3", "no2", "pm25"))
FIRST <- which(B$end_pos - 55L >= 1L)[1L] + 2L * 4L + 260L - 1L
cfg <- data.frame(set = c("own", "all", "own", "all", "own", "all"), h = c(1L, 1L, 2L, 2L, 4L, 4L))
cfg$o <- vapply(cfg$h, function(h) sample((FIRST - h):(length(B$y) - h), 1L), 1L)
noise_after <- function(B, o, h) {
  Bn <- B; last <- B$end_pos[o]; n <- nrow(B$lx)
  if (last < n) Bn$lx[(last + 1L):n, ] <- matrix(rnorm((n - last) * ncol(B$lx), 3, 1), n - last, ncol(B$lx))
  w <- length(B$y); if (o < w) Bn$y[(o + 1L):w] <- rnorm(w - o, 3, 1)
  Bn
}
cat("\nApplication\n")
Bn <- lapply(seq_len(nrow(cfg)), function(k) noise_after(B, cfg$o[k], cfg$h[k]))
ap <- parLapply(cl, seq_len(nrow(cfg)), function(k, cfg, B, Bn, sets_of, PHI_GRID) {
  s <- sets_of[[cfg$set[k]]]
  list(a = emp_job(cfg$o[k], cfg$h[k], s, 55L, 260L, B, PHI_GRID), b = emp_job(cfg$o[k], cfg$h[k], s, 55L, 260L, Bn[[k]], PHI_GRID))
}, cfg = cfg, B = B, Bn = Bn, sets_of = sets_of, PHI_GRID = PHI_GRID)
stopCluster(cl)
worst_rep <- 0; worst_look <- 0
for (k in seq_len(nrow(cfg))) {
  st <- readRDS(file.path(base, "results", "raw_empirical_26_11_05", sprintf("emp_%s_h%d_J55.rds", cfg$set[k], cfg$h[k])))
  ans <- Filter(function(z) !is.null(z$res) && z$res$origin[1L] == cfg$o[k], st$answers)[[1L]]$res
  ra <- ap[[k]]$a$res; rb <- ap[[k]]$b$res
  g1 <- max(abs(ra$forecast - ans$forecast[match(ra$method, ans$method)])); g2 <- max(abs(ra$forecast - rb$forecast[match(ra$method, rb$method)]))
  worst_rep <- max(worst_rep, g1); worst_look <- max(worst_look, g2)
  cat(sprintf("%s h=%d origin %d: gap to stored forecasts %.1e, change under noise after the origin %.1e, changed target value %s\n", cfg$set[k], cfg$h[k], cfg$o[k], g1, g2, rb$actual[1L] != ra$actual[1L]))
}
cat(sprintf("\nLargest gap to stored forecasts %.1e. Largest change under noise after the origin %.1e.\n", worst_rep, worst_look))
