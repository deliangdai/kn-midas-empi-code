# Integrity checks on the application with weather. Usage: Rscript reproduce_weather_runs_26_11_05.R <n_workers>
#
# 1. Reproducibility: eight random origins, across the regressor sets and horizons, are rerun and compared with the stored forecasts, which are those of
#    the first run for all methods except NP and FNP, and those of the rerun with scaled regressors for NP and FNP.
# 2. No look-ahead: at the same origins, every daily value dated after the last lag of the origin and every weekly response dated after the
#    origin week is replaced by noise. At h = 0 the response of the target week is replaced as well, since it is not known at the origin.
#    All forecasts must stay the same, because no method may use later data, and only the realised value of the target may change.
suppressMessages(library(parallel))
args <- commandArgs(FALSE)
this <- dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
base <- dirname(this); root <- dirname(base)
nw <- as.integer(commandArgs(TRUE)[1])
core <- file.path(root, "rebuild_26_11_04", "kn_midas_core_26_11_04.R")
oldcode <- file.path(root, "manuscript_revision_26_11_05", "code")
multi <- file.path(oldcode, "kn_midas_multi_26_11_05.R"); olddata <- file.path(oldcode, "empirical_data_26_11_05.R"); jobf <- file.path(this, "emp_job_weather_26_11_05.R")
source(olddata); source(file.path(this, "weather_data_26_11_05.R")); source(file.path(this, "empirical_data_weather_26_11_05.R"))
B <- load_beijing_aligned(file.path(root, "beijing-air-quality.csv"), file.path(base, "weather_data", "nasa_power_beijing_daily_26_11_05.csv"))
sets_of <- list(own = "o3", all = c("o3", "no2", "pm25"), wx = c("o3", "tmax", "rh", "wind", "srad"), full = c("o3", "no2", "pm25", "tmax", "rh", "wind", "srad"), w0 = c("tmax", "rh", "wind", "srad"))
Z <- seq(-3, 3, by = 0.1); FIRST <- which(B$end_pos - 55L >= 1L)[1L] + 2L * 4L + 260L - 1L
set.seed(20261105L)
cfg <- data.frame(set = c("own", "all", "own", "all", "wx", "wx", "full", "w0"), h = c(1L, 2L, 4L, 1L, 1L, 4L, 1L, 0L), stringsAsFactors = FALSE)
cfg$o <- vapply(cfg$h, function(h) sample((FIRST - h):(length(B$y) - h), 1L), 1L)
noise_after <- function(B, o, h) {
  Bn <- B; last <- B$end_pos[o]; n <- nrow(B$lx)
  if (last < n) Bn$lx[(last + 1L):n, ] <- matrix(rnorm((n - last) * ncol(B$lx), 3, 1), n - last, ncol(B$lx))
  from <- if (h == 0L) o else o + 1L; w <- length(B$y)
  if (from <= w) Bn$y[from:w] <- rnorm(w - from + 1L, 3, 1)
  Bn
}
Bn <- lapply(seq_len(nrow(cfg)), function(k) noise_after(B, cfg$o[k], cfg$h[k]))
cl <- makeCluster(nw)
invisible(clusterExport(cl, c("core", "multi", "olddata", "jobf")))
invisible(clusterEvalQ(cl, { source(core); source(multi); source(olddata); source(jobf); NULL }))
t0 <- Sys.time()
out <- parLapplyLB(cl, seq_len(nrow(cfg)), function(k, cfg, B, Bn, sets_of, Z) {
  s <- sets_of[[cfg$set[k]]]
  list(a = emp_job_weather(cfg$o[k], cfg$h[k], s, 55L, 260L, B, Z, scale_np = TRUE), b = emp_job_weather(cfg$o[k], cfg$h[k], s, 55L, 260L, Bn[[k]], Z, scale_np = TRUE))
}, cfg = cfg, B = B, Bn = Bn, sets_of = sets_of, Z = Z, chunk.size = 1L)
stopCluster(cl)
worst_rep <- 0; worst_look <- 0; n_changed <- 0L
for (k in seq_len(nrow(cfg))) {
  st <- readRDS(file.path(base, "results", "raw_empirical_weather_26_11_05", sprintf("emp_%s_h%d_J55.rds", cfg$set[k], cfg$h[k])))
  ans <- Filter(function(z) !is.null(z$res) && z$res$origin[1L] == cfg$o[k], st$answers)[[1L]]$res
  st2 <- readRDS(file.path(base, "results", "raw_np_fnp_scaled_26_11_05", sprintf("emp_%s_h%d_J55.rds", cfg$set[k], cfg$h[k])))
  an2 <- Filter(function(z) !is.null(z$res) && z$res$origin[1L] == cfg$o[k], st2$answers)[[1L]]$res
  ans <- rbind(ans[!ans$method %in% c("np", "fnp"), ], an2[an2$method %in% c("np", "fnp"), ])
  ra <- out[[k]]$a$res; rb <- out[[k]]$b$res
  g1 <- max(abs(ra$forecast - ans$forecast[match(ra$method, ans$method)])); g2 <- max(abs(ra$forecast - rb$forecast[match(ra$method, rb$method)]))
  worst_rep <- max(worst_rep, g1); worst_look <- max(worst_look, g2); n_changed <- n_changed + (rb$actual[1L] != ra$actual[1L])
  cat(sprintf("%-4s h=%d origin %d: %2d methods, gap to stored forecasts %.1e, change under noise after the origin %.1e, changed target value %s\n", cfg$set[k], cfg$h[k], cfg$o[k], nrow(ra), g1, g2, rb$actual[1L] != ra$actual[1L]))
}
cat(sprintf("\nLargest gap to stored forecasts %.1e. Largest change under noise after the origin %.1e. Targets changed under noise: %d of %d. Time %.1f minutes.\n", worst_rep, worst_look, n_changed, nrow(cfg), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
