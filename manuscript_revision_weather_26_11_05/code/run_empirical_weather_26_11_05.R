# Beijing application with corrected dates and with weather. Resumable, one file per configuration.
# Usage: Rscript run_empirical_weather_26_11_05.R <n_workers>
#
# Design, fixed before any forecast with weather or with corrected dates was computed. The results of the earlier run on the misdated file
# had been seen, for the sets own and all below.
#   Dates: O3 and NO2 moved forward one day, as in empirical_data_weather_26_11_05.R. The same design as run_empirical_26_11_05.R is rerun.
#   Response, window, seasonal adjustment, filter, tuning: unchanged. Log weekly mean of daily O3, weeks Monday to Sunday, m = 7, rolling
#   260 rows, trend and two annual harmonics refitted at each origin on data up to the origin.
#   Weather regressors, in this order: daily maximum temperature, relative humidity, wind speed, surface shortwave radiation, from NASA POWER,
#   in their own units. These are the standard meteorological drivers of ozone, and no other variable was tried.
#   Regressor sets:
#     own   O3                                   h = 1, 2, 4, and J = 27 at h = 1      as before
#     all   O3, NO2, PM2.5                       h = 1, 2, 4, and J = 27 at h = 1      as before
#     wx    O3 and the four weather series       h = 1, 2, 4                           new: does past weather help a forecast?
#     full  all seven series                     h = 1                                 new: to limit run time, h = 1 only
#     w0    the four weather series, no O3       h = 0                                 new: same-week weather, see below
#   Same-week weather, h = 0: the lags end on the Sunday of the target week, so this is a prediction given the weather of that week and not a
#   forecast. It measures what weather explains out of sample, and it is the setting closest to the independence assumed by the theory.
#   Training rows are the 260 weeks before the target week. The AR(1) benchmark uses the anomaly of the previous week.
#   Benchmarks: as before, plus LF, a low-frequency regression by least squares on the mean of lags 0 to 6 of each regressor.
#   Evaluation: the same 338 target weeks for all sets and horizons. Tests are in summarise_empirical_weather_26_11_05.R.
suppressMessages(library(parallel))
args <- commandArgs(FALSE)
this <- dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
base <- dirname(this); root <- dirname(base)
nw <- as.integer(commandArgs(TRUE)[1])
core <- file.path(root, "rebuild_26_11_04", "kn_midas_core_26_11_04.R")
multi <- file.path(root, "manuscript_revision_26_11_05", "code", "kn_midas_multi_26_11_05.R")
olddata <- file.path(root, "manuscript_revision_26_11_05", "code", "empirical_data_26_11_05.R")
wxdata <- file.path(this, "weather_data_26_11_05.R"); newdata <- file.path(this, "empirical_data_weather_26_11_05.R"); jobf <- file.path(this, "emp_job_weather_26_11_05.R")
source(olddata); source(wxdata); source(newdata); source(jobf)
outdir <- file.path(base, "results", "raw_empirical_weather_26_11_05"); dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
B <- load_beijing_aligned(file.path(root, "beijing-air-quality.csv"), file.path(base, "weather_data", "nasa_power_beijing_daily_26_11_05.csv"))
sets_of <- list(own = "o3", all = c("o3", "no2", "pm25"), wx = c("o3", "tmax", "rh", "wind", "srad"),
                full = c("o3", "no2", "pm25", "tmax", "rh", "wind", "srad"), w0 = c("tmax", "rh", "wind", "srad"))
cfg <- data.frame(set = c("w0", "own", "all", "own", "all", "own", "all", "own", "all", "wx", "wx", "wx", "full"),
                  h = c(0L, 1L, 1L, 2L, 2L, 4L, 4L, 1L, 1L, 1L, 2L, 4L, 1L),
                  J = c(55L, 55L, 55L, 55L, 55L, 55L, 55L, 27L, 27L, 55L, 55L, 55L, 55L), stringsAsFactors = FALSE)
Ttrain <- 260L; Z_GRID <- seq(-3, 3, by = 0.1)
cl <- makeCluster(nw)
invisible(clusterExport(cl, c("core", "multi", "olddata", "jobf")))
invisible(clusterEvalQ(cl, { source(core); source(multi); source(olddata); source(jobf); NULL }))
t_all <- Sys.time()
for (k in seq_len(nrow(cfg))) {
  cc <- cfg[k, ]
  f <- file.path(outdir, sprintf("emp_%s_h%d_J%d.rds", cc$set, cc$h, cc$J))
  if (file.exists(f)) next
  first_target <- which(B$end_pos - 55L >= 1L)[1L] + 4L + Ttrain - 1L + 1L
  origins <- (first_target - cc$h):(length(B$y) - cc$h)
  t0 <- Sys.time()
  ans <- parLapplyLB(cl, origins, function(o, h, sets, J, Ttrain, B, Z_GRID) {
    tryCatch(emp_job_weather(o, h, sets, J, Ttrain, B, Z_GRID), error = function(e) list(error = conditionMessage(e), origin = o))
  }, h = cc$h, sets = sets_of[[cc$set]], J = cc$J, Ttrain = Ttrain, B = B, Z_GRID = Z_GRID, chunk.size = 4L)
  saveRDS(list(cfg = cc, sets = sets_of[[cc$set]], answers = ans), f)
  n_err <- sum(vapply(ans, function(z) !is.null(z$error), logical(1L)))
  cat(sprintf("%s %s h=%d J=%d: %d origins, %d errors, %.1f min\n", format(Sys.time(), "%H:%M:%S"), cc$set, cc$h, cc$J, length(origins), n_err, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  flush.console()
}
stopCluster(cl)
cat("finished in", round(as.numeric(difftime(Sys.time(), t_all, units = "mins")), 1), "minutes\n")
