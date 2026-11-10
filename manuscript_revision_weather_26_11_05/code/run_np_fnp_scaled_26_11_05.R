# Reruns NP and FNP in the Beijing application with each regressor scaled to unit standard deviation on the training rows. Resumable, one file per configuration.
# Usage: Rscript run_np_fnp_scaled_26_11_05.R <n_workers>
#
# Why: the penalty of these two methods acts on coefficients, whose size depends on the units of the regressor. NP uses one penalty across regressors, and FNP
# takes the value of NP and applies it to standardised inputs. On the first run, which gave them the regressors in their own units, changing the units of humidity
# and wind speed moved the forecast of NP by up to 0.13, see check_units_26_11_05.R. This was found on review, after the results of the first run had been seen.
# All other methods are free of the units, so their forecasts of the first run stand. The same rule is applied to every regressor set and horizon.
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
outdir <- file.path(base, "results", "raw_np_fnp_scaled_26_11_05"); dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
B <- load_beijing_aligned(file.path(root, "beijing-air-quality.csv"), file.path(base, "weather_data", "nasa_power_beijing_daily_26_11_05.csv"))
sets_of <- list(own = "o3", all = c("o3", "no2", "pm25"), wx = c("o3", "tmax", "rh", "wind", "srad"),
                full = c("o3", "no2", "pm25", "tmax", "rh", "wind", "srad"), w0 = c("tmax", "rh", "wind", "srad"))
cfg <- data.frame(set = c("w0", "wx", "full", "all", "own", "wx", "wx", "all", "all", "own", "own", "own", "all"),
                  h = c(0L, 1L, 1L, 1L, 1L, 2L, 4L, 2L, 4L, 2L, 4L, 1L, 1L),
                  J = c(55L, 55L, 55L, 55L, 55L, 55L, 55L, 55L, 55L, 55L, 55L, 27L, 27L), stringsAsFactors = FALSE)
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
    tryCatch(emp_job_weather(o, h, sets, J, Ttrain, B, Z_GRID, methods = c("np", "fnp"), scale_np = TRUE), error = function(e) list(error = conditionMessage(e), origin = o))
  }, h = cc$h, sets = sets_of[[cc$set]], J = cc$J, Ttrain = Ttrain, B = B, Z_GRID = Z_GRID, chunk.size = 4L)
  saveRDS(list(cfg = cc, sets = sets_of[[cc$set]], answers = ans), f)
  n_err <- sum(vapply(ans, function(z) !is.null(z$error), logical(1L)))
  cat(sprintf("%s %s h=%d J=%d: %d origins, %d errors, %.1f min\n", format(Sys.time(), "%H:%M:%S"), cc$set, cc$h, cc$J, length(origins), n_err, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  flush.console()
}
stopCluster(cl)
cat("finished in", round(as.numeric(difftime(Sys.time(), t_all, units = "mins")), 1), "minutes\n")
