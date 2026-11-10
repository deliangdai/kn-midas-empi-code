# Checks the weather data before the design of the runs with weather is fixed. Usage: Rscript check_weather_26_11_05.R
#
# 1. Coverage and missing values of the NASA POWER file.
# 2. Agreement between NASA POWER and the Beijing Capital Airport station, on raw values and on anomalies, daily and weekly.
# 3. Alignment of dates, by correlations at leads and lags. For ozone this uses only the first 260 weeks, which are never forecast
#    targets, so the evaluation period stays unseen.
args <- commandArgs(FALSE)
this <- dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
base <- dirname(this); root <- dirname(base)
old_code <- file.path(root, "manuscript_revision_26_11_05", "code")
source(file.path(this, "weather_data_26_11_05.R")); source(file.path(old_code, "empirical_data_26_11_05.R"))
wdir <- file.path(base, "weather_data")
W <- load_power(file.path(wdir, "nasa_power_beijing_daily_26_11_05.csv")); S <- load_gsod(wdir)
B <- load_beijing(file.path(root, "beijing-air-quality.csv"))
cat("NASA POWER: days", nrow(W), "from", format(min(W$date)), "to", format(max(W$date)), "\n")
cat("Missing by variable:\n"); print(colSums(is.na(W[, -1L])))
cat("Same calendar as the pollutant file:", identical(W$date, B$date), "\n")
print(round(sapply(W[, -1L], function(v) c(mean = mean(v, na.rm = TRUE), sd = sd(v, na.rm = TRUE), min = min(v, na.rm = TRUE), max = max(v, na.rm = TRUE))), 2))
cat("\nStation:", unique(S$name), " lat", unique(S$lat), " lon", unique(S$lon), "\n")
cat("Days", nrow(S), "from", format(min(S$date)), "to", format(max(S$date)), "\n")
cat("Missing by variable:\n"); print(colSums(is.na(S[, c("tmax", "rh", "wind")])))
cat("Days by year:\n"); print(table(format(S$date, "%Y")))
J <- merge(W, S[, c("date", "tmax", "rh", "wind")], by = "date", suffixes = c("_p", "_s"))
sdes <- function(dates) { tt <- as.numeric(dates - dates[1L]) / 365.25; doy <- as.numeric(format(dates, "%j")); cbind(1, tt, cos(2 * pi * doy / 365.25), sin(2 * pi * doy / 365.25), cos(4 * pi * doy / 365.25), sin(4 * pi * doy / 365.25)) }
ano <- function(v, X) { ok <- is.finite(v); r <- rep(NA_real_, length(v)); r[ok] <- residuals(lm(v[ok] ~ X[ok, ] - 1)); r }
X <- sdes(J$date); wk <- as.integer(J$date - J$date[1L]) %/% 7L
res <- do.call(rbind, lapply(c("tmax", "rh", "wind"), function(v) {
  p <- J[[paste0(v, "_p")]]; s <- J[[paste0(v, "_s")]]; ap <- ano(p, X); as <- ano(s, X)
  wa <- tapply(ap, wk, mean, na.rm = TRUE); wb <- tapply(as, wk, mean, na.rm = TRUE)
  data.frame(variable = v, r_raw = cor(p, s, use = "complete.obs"), r_anomaly = cor(ap, as, use = "complete.obs"), r_weekly_anomaly = cor(wa, wb, use = "complete.obs"), mean_gap = mean(p - s, na.rm = TRUE), sd_p = sd(p, na.rm = TRUE), sd_s = sd(s, na.rm = TRUE))
}))
print(cbind(res[1L], round(res[-1L], 3)))
cat("\nAlignment of the two weather sources, correlation of daily anomalies with the station shifted by k days:\n")
for (v in c("tmax", "rh", "wind")) {
  ap <- ano(J[[paste0(v, "_p")]], X); as <- ano(J[[paste0(v, "_s")]], X)
  sh <- function(k) { n <- length(ap); if (k >= 0L) cor(ap[seq_len(n - k)], as[(k + 1L):n], use = "complete.obs") else cor(ap[(-k + 1L):n], as[seq_len(n + k)], use = "complete.obs") }
  cat(v, ":", paste(sprintf("k=%+d %.3f", -1:1, vapply(-1:1, sh, 0)), collapse = "  "), "\n")
}
## ozone: first 260 weeks only
last_day <- B$wk_end[260L]; keep <- B$date <= last_day
X0 <- sdes(B$date[keep]); o3 <- ano(B$lx[keep, "o3"], X0)
cat("\nFirst 260 weeks, to", format(last_day), ": correlation of the daily O3 anomaly with the weather anomaly k days earlier\n")
for (v in c("tmax", "rh", "wind", "srad")) {
  aw <- ano(W[[v]][keep], X0); n <- length(aw)
  cc <- vapply(-2:2, function(k) if (k >= 0L) cor(o3[(k + 1L):n], aw[seq_len(n - k)], use = "complete.obs") else cor(o3[seq_len(n + k)], aw[(-k + 1L):n], use = "complete.obs"), 0)
  cat(sprintf("%-5s", v), paste(sprintf("k=%+d %.2f", -2:2, cc), collapse = "  "), "\n")
}
