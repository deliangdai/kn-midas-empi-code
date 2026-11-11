## Penalised surface model in the Beijing application (concern M9(iv) of the review of 2026-11-10). Resumable, one file per configuration.
## Usage: Rscript run_emp_surface_26_11_11.R <n_workers> [timing]
##
## The 13 configurations, the 338 target weeks, the rolling window of 260 rows, the seasonal adjustment and the filter are those of
## run_empirical_weather_26_11_05.R. Only the surface model is fitted, with the AR(1) and LF forecasts recomputed as a check of the rows.
## With the second argument "timing" the script fits three origins of each regressor set and prints run times, effective degrees of
## freedom, warnings and failures only. No forecast is printed in that mode, so that the basis can be judged before any accuracy is seen.
suppressMessages(library(parallel))
args <- commandArgs(FALSE)
this <- dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
base <- dirname(this); root <- dirname(base)
wbase <- file.path(root, "manuscript_revision_weather_26_11_05")
ca <- commandArgs(TRUE)
nw <- as.integer(ca[1]); timing <- length(ca) > 1L && ca[2] == "timing"
olddata <- file.path(root, "manuscript_revision_26_11_05", "code", "empirical_data_26_11_05.R")
wxdata <- file.path(wbase, "code", "weather_data_26_11_05.R"); newdata <- file.path(wbase, "code", "empirical_data_weather_26_11_05.R")
jobf <- file.path(this, "emp_job_surface_26_11_11.R")
source(olddata); source(wxdata); source(newdata); source(jobf)
outdir <- file.path(base, "results", "raw_emp_surface_26_11_11"); dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
B <- load_beijing_aligned(file.path(root, "beijing-air-quality.csv"), file.path(wbase, "weather_data", "nasa_power_beijing_daily_26_11_05.csv"))
sets_of <- list(own = "o3", all = c("o3", "no2", "pm25"), wx = c("o3", "tmax", "rh", "wind", "srad"),
                full = c("o3", "no2", "pm25", "tmax", "rh", "wind", "srad"), w0 = c("tmax", "rh", "wind", "srad"))
cfg <- data.frame(set = c("w0", "own", "all", "own", "all", "own", "all", "own", "all", "wx", "wx", "wx", "full"),
                  h = c(0L, 1L, 1L, 2L, 2L, 4L, 4L, 1L, 1L, 1L, 2L, 4L, 1L),
                  J = c(55L, 55L, 55L, 55L, 55L, 55L, 55L, 27L, 27L, 55L, 55L, 55L, 55L), stringsAsFactors = FALSE)
Ttrain <- 260L
first_target <- which(B$end_pos - 55L >= 1L)[1L] + 4L + Ttrain - 1L + 1L
origins_of <- function(h) (first_target - h):(length(B$y) - h)

if (timing) {
  for (s in c("own", "all", "w0", "wx", "full")) {
    h <- if (s == "w0") 0L else 1L
    og <- origins_of(h); og <- og[c(1L, length(og) %/% 2L, length(og))]
    for (o in og) {
      a <- emp_job_surface(o, h, sets_of[[s]], 55L, Ttrain, B)
      cat(sprintf("%-4s N=%d k=%d origin=%d seconds=%.1f edf=%.1f warned=%s conv=%s failed=%s %s\n", s, length(sets_of[[s]]), a$k, o,
                  a$res$seconds[a$res$method == "surface"], a$edf, a$warned, a$conv, a$res$failed[a$res$method == "surface"], a$msg))
      flush.console()
    }
  }
  quit(save = "no")
}

cl <- makeCluster(nw)
invisible(clusterExport(cl, c("olddata", "jobf")))
invisible(clusterEvalQ(cl, { source(olddata); source(jobf); NULL }))
t_all <- Sys.time()
for (k in seq_len(nrow(cfg))) {
  cc <- cfg[k, ]
  f <- file.path(outdir, sprintf("emp_%s_h%d_J%d.rds", cc$set, cc$h, cc$J))
  if (file.exists(f)) next
  origins <- origins_of(cc$h)
  t0 <- Sys.time()
  ans <- parLapplyLB(cl, origins, function(o, h, sets, J, Ttrain, B) {
    tryCatch(emp_job_surface(o, h, sets, J, Ttrain, B), error = function(e) list(error = conditionMessage(e), origin = o))
  }, h = cc$h, sets = sets_of[[cc$set]], J = cc$J, Ttrain = Ttrain, B = B, chunk.size = 4L)
  saveRDS(list(cfg = cc, sets = sets_of[[cc$set]], answers = ans), f)
  n_err <- sum(vapply(ans, function(z) !is.null(z$error), logical(1L)))
  cat(sprintf("%s %s h=%d J=%d: %d origins, %d errors, %.1f min\n", format(Sys.time(), "%H:%M:%S"), cc$set, cc$h, cc$J, length(origins), n_err,
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  flush.console()
}
stopCluster(cl)
cat("finished in", round(as.numeric(difftime(Sys.time(), t_all, units = "mins")), 1), "minutes\n")
