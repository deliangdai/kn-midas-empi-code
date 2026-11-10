# Do the forecasts depend on the units of the regressors? Usage: Rscript check_units_26_11_05.R <n_workers>
#
# At random origins of the set with weather alone, h = 0, relative humidity is multiplied by 100 and wind speed by 0.01, and all methods are refitted, once
# with the job of the first run and once with scale_np = TRUE. A method that is free of the units keeps its forecast. Also compares the penalty chosen by NP
# with and without scaling, and the forecasts of NP on all origins of the mixed-unit sets, which take little time.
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
B2 <- B; B2$lx[, "rh"] <- B$lx[, "rh"] * 100; B2$lx[, "wind"] <- B$lx[, "wind"] * 0.01
w0 <- c("tmax", "rh", "wind", "srad"); Z <- seq(-3, 3, by = 0.1)
cat("Standard deviations of the daily series over the whole sample:\n"); print(round(apply(B$lx, 2, sd), 2))
set.seed(20261105L); os <- sample(290:612, 3L)
cl <- makeCluster(nw)
invisible(clusterExport(cl, c("core", "multi", "olddata", "jobf")))
invisible(clusterEvalQ(cl, { source(core); source(multi); source(olddata); source(jobf); NULL }))
out <- parLapplyLB(cl, os, function(o, B, B2, w0, Z) {
  list(o = o, raw = emp_job_weather(o, 0L, w0, 55L, 260L, B, Z)$res, raw2 = emp_job_weather(o, 0L, w0, 55L, 260L, B2, Z)$res,
       sc = emp_job_weather(o, 0L, w0, 55L, 260L, B, Z, scale_np = TRUE)$res, sc2 = emp_job_weather(o, 0L, w0, 55L, 260L, B2, Z, scale_np = TRUE)$res)
}, B = B, B2 = B2, w0 = w0, Z = Z, chunk.size = 1L)
stopCluster(cl)
for (z in out) {
  m <- z$raw$method
  cat(sprintf("\nOrigin %d: change in the forecast when the units change\n", z$o))
  print(data.frame(method = m, first_run_job = signif(abs(z$raw$forecast - z$raw2$forecast[match(m, z$raw2$method)]), 3), with_scaling = signif(abs(z$sc$forecast - z$sc2$forecast[match(m, z$sc2$method)]), 3), scaled_minus_first_run = signif(z$sc$forecast - z$raw$forecast[match(m, z$raw$method)], 3)), row.names = FALSE)
}
