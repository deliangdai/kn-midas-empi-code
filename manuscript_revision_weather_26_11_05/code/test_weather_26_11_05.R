# Unit tests for the data and the job of the run with weather. Usage: Rscript test_weather_26_11_05.R <n_workers>
suppressMessages(library(parallel))
args <- commandArgs(FALSE)
this <- dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
base <- dirname(this); root <- dirname(base)
nw <- as.integer(commandArgs(TRUE)[1])
core <- file.path(root, "rebuild_26_11_04", "kn_midas_core_26_11_04.R")
oldcode <- file.path(root, "manuscript_revision_26_11_05", "code")
multi <- file.path(oldcode, "kn_midas_multi_26_11_05.R"); olddata <- file.path(oldcode, "empirical_data_26_11_05.R"); jobf <- file.path(this, "emp_job_weather_26_11_05.R")
source(olddata); source(file.path(this, "weather_data_26_11_05.R")); source(file.path(this, "empirical_data_weather_26_11_05.R")); source(jobf)
n_ok <- 0L; n_bad <- 0L
ok <- function(desc, cond, detail = "") { if (isTRUE(cond)) n_ok <<- n_ok + 1L else n_bad <<- n_bad + 1L; cat(sprintf("%-4s %-84s %s\n", if (isTRUE(cond)) "PASS" else "FAIL", substr(desc, 1, 84), detail)) }
csv <- file.path(root, "beijing-air-quality.csv"); pw <- file.path(base, "weather_data", "nasa_power_beijing_daily_26_11_05.csv")
B <- load_beijing_aligned(csv, pw); B0 <- load_beijing_aligned(csv, NULL, shift = c(o3 = 0L, no2 = 0L, pm25 = 0L)); Bold <- load_beijing(csv)
f <- read.csv(csv, strip.white = TRUE, na.strings = c("", "NA"), stringsAsFactors = FALSE); f$date <- as.Date(f$date, "%Y/%m/%d")
## data
ok("no shift reproduces the old loader: response", identical(B0$y, Bold$y))
ok("no shift reproduces the old loader: regressors", isTRUE(all.equal(unname(B0$lx), unname(Bold$lx))))
ok("no shift reproduces the old loader: dates and weeks", identical(B0$date, Bold$date) && identical(B0$wk_end, Bold$wk_end) && identical(B0$end_pos, Bold$end_pos))
set.seed(20261105L); s <- sample(which(!is.na(B$raw$o3) & !is.na(B$raw$no2) & !is.na(B$raw$pm25)), 400L)
vo <- f$o3[match(B$date[s] - 1L, f$date)]; vn <- f$no2[match(B$date[s] - 1L, f$date)]; vp <- f$pm25[match(B$date[s], f$date)]
ok("O3 on true date d is the file value labelled d - 1", identical(as.numeric(B$raw$o3[s]), as.numeric(vo)))
ok("NO2 on true date d is the file value labelled d - 1", identical(as.numeric(B$raw$no2[s]), as.numeric(vn)))
ok("PM2.5 on true date d is the file value labelled d", identical(as.numeric(B$raw$pm25[s]), as.numeric(vp)))
ok("every series has a value for each calendar day", !anyNA(B$lx) && all(diff(B$date) == 1L))
ok("seven regressors in the stated order", identical(colnames(B$lx), c("o3", "no2", "pm25", "tmax", "rh", "wind", "srad")))
Wp <- load_power(pw); m <- match(B$date, Wp$date)
ok("weather matches the NASA file by date", identical(unname(B$lx[, "srad"]), Wp$srad[m]) && identical(unname(B$lx[, "tmax"]), Wp$tmax[m]))
ok("weeks run from Monday to Sunday in true dates", all(format(B$wk_end, "%u") == "7") && length(B$wk_end) == 612L)
w <- which(B$ndays == 7L)[100L]; ok("the response is the log of the weekly mean of daily O3", abs(B$y[w] - log(mean(B$raw$o3[(B$end_pos[w] - 6L):B$end_pos[w]]))) < 1e-12)
ano <- function(v, X) residuals(lm(v ~ X - 1)); keep <- B$date <= B$wk_end[260L]; X0 <- season_design(B$date[keep], B$date[1L]); a <- apply(B$lx[keep, ], 2, function(v) ano(v, X0))
xc <- function(p, q, ks = -3:3) { n <- length(p); vapply(ks, function(k) if (k >= 0L) cor(p[seq_len(n - k)], q[(k + 1L):n]) else cor(p[(-k + 1L):n], q[seq_len(n + k)]), 0) }
for (pr in list(c("o3", "srad"), c("o3", "rh"), c("no2", "wind"), c("pm25", "wind"), c("pm25", "no2"))) { cc <- xc(a[, pr[1]], a[, pr[2]]); ok(sprintf("after the correction %s and %s peak at lag zero, first 260 weeks", pr[1], pr[2]), (-3:3)[which.max(abs(cc))] == 0L, sprintf("%.2f", cc[4L])) }
## the job
cl <- makeCluster(nw); invisible(clusterExport(cl, c("core", "multi", "olddata", "jobf"))); invisible(clusterEvalQ(cl, { source(core); source(multi); source(olddata); source(jobf); NULL }))
Z <- seq(-3, 3, by = 0.1); sets <- list(own = "o3", all = c("o3", "no2", "pm25"), wx = c("o3", "tmax", "rh", "wind", "srad"), full = c("o3", "no2", "pm25", "tmax", "rh", "wind", "srad"), w0 = c("tmax", "rh", "wind", "srad"))
## equality with the stored forecasts of the earlier run, on the uncorrected dates
st <- readRDS(file.path(root, "manuscript_revision_26_11_05", "results", "raw_empirical_26_11_05", "emp_all_h2_J55.rds"))
o1 <- 400L; a1 <- Filter(function(z) !is.null(z$res) && z$res$origin[1L] == o1, st$answers)[[1L]]$res
noise_after <- function(B, o) { Bn <- B; last <- B$end_pos[o]; n <- nrow(B$lx); Bn$lx[(last + 1L):n, ] <- matrix(rnorm((n - last) * ncol(B$lx), 3, 1), n - last, ncol(B$lx)); Bn$y[(o + 1L):length(B$y)] <- rnorm(length(B$y) - o, 3, 1); Bn }
noise_h0 <- function(B, o) { Bn <- noise_after(B, o); Bn$y[o] <- rnorm(1L, 3, 1); Bn }
Bu <- B; Bu$lx[, "rh"] <- B$lx[, "rh"] * 100; Bu$lx[, "wind"] <- B$lx[, "wind"] * 0.01   # the same data in other units
t0 <- Sys.time()
out <- parLapply(cl, list(
  list(o = o1, h = 2L, set = "all", B = B0),
  list(o = 450L, h = 1L, set = "wx", B = B), list(o = 450L, h = 1L, set = "wx", B = noise_after(B, 450L)),
  list(o = 500L, h = 0L, set = "w0", B = B), list(o = 500L, h = 0L, set = "w0", B = noise_h0(B, 500L)),
  list(o = 320L, h = 1L, set = "full", B = B)), function(a, sets, Z) { t0 <- proc.time()[["elapsed"]]; r <- emp_job_weather(a$o, a$h, sets[[a$set]], 55L, 260L, a$B, Z); r$elapsed <- proc.time()[["elapsed"]] - t0; r }, sets = sets, Z = Z)
## the scaling of NP and FNP: forecasts must not depend on the units of the regressors
out_u <- parLapply(cl, list(list(B = B, sc = TRUE), list(B = Bu, sc = TRUE), list(B = B, sc = FALSE), list(B = Bu, sc = FALSE)), function(a, sets, Z) emp_job_weather(500L, 0L, sets$w0, 55L, 260L, a$B, Z, methods = c("np", "fnp", "krr", "kn", "kn0"), scale_np = a$sc)$res, sets = sets, Z = Z)
stopCluster(cl)
gu <- function(p, q, me) abs(p$forecast[p$method == me] - q$forecast[q$method == me])
for (me in c("np", "fnp", "krr", "kn", "kn0", "lf")) { g <- gu(out_u[[1L]], out_u[[2L]], me); ok(sprintf("with scaled inputs, %s does not depend on the units of the regressors", me), g < 1e-8, sprintf("gap %.1e", g)) }
g <- gu(out_u[[3L]], out_u[[4L]], "np"); ok("without scaling NP does depend on the units, so this test has power", g > 1e-4, sprintf("gap %.1e", g))
r <- out[[1L]]$res; mm <- match(a1$method, r$method); ok("the new job reproduces the stored forecasts of the earlier run, N = 3, h = 2", max(abs(a1$forecast - r$forecast[mm])) < 1e-8, sprintf("gap %.1e", max(abs(a1$forecast - r$forecast[mm]))))
ok("LF is a finite benchmark", is.finite(r$forecast[r$method == "lf"]))
g <- max(abs(out[[2L]]$res$forecast - out[[3L]]$res$forecast)); ok("no look-ahead with five regressors at h = 1: noise after the origin changes nothing", g == 0, sprintf("gap %.1e", g))
g <- max(abs(out[[4L]]$res$forecast - out[[5L]]$res$forecast)); ok("no look-ahead with same-week weather: noise in later data and in the target itself changes nothing", g == 0, sprintf("gap %.1e", g))
ok("the target changes under noise, so the noise was applied", out[[4L]]$res$actual[1L] != out[[5L]]$res$actual[1L])
ok("same-week weather uses the target week for the lags and not for the training rows", out[[4L]]$res$target_week[1L] == 500L)
ok("fitted functions are stored per regressor on the standardised grid", length(out[[4L]]$kn$phi) == 4L && length(out[[4L]]$kn$phi[[1L]]) == length(Z))
for (i in c(2L, 4L, 6L)) { z <- out[[i]]; cat(sprintf("     time for one origin, %d methods: %.0f s, of which FNP %.1f, KN %.1f, KN0 %.1f, NL %.1f, NP %.1f, KRR %.1f\n", nrow(z$res), z$elapsed, z$res$seconds[z$res$method == "fnp"], z$res$seconds[z$res$method == "kn"], z$res$seconds[z$res$method == "kn0"], z$res$seconds[z$res$method == "nl"], z$res$seconds[z$res$method == "np"], z$res$seconds[z$res$method == "krr"])) }
cat(sprintf("\nData: first day %s, days %d, missing %s, non-positive %s, weeks with 7 days %d, weeks with fewer than 4 days %d\n", format(B$date[1L]), nrow(B$lx), paste(B$missing, collapse = " "), paste(B$nonpositive, collapse = " "), sum(B$ndays == 7L), sum(B$ndays < 4L)))
cat(sprintf("\n%d passed, %d failed\n", n_ok, n_bad))
