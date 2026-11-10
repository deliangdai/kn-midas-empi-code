# Are the dates of the pollutant file aligned with the calendar? Usage: Rscript check_date_alignment_26_11_05.R
#
# The first check of the weather data found that daily O3 correlates most with weather dated one day later, which ozone chemistry cannot
# explain. This script tests that finding in four ways: all pollutants against all weather variables, by period; pollutants against each
# other; the file against dated events that are on public record; and the size of the shift year by year. No forecast is involved.
args <- commandArgs(FALSE)
this <- dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
base <- dirname(this); root <- dirname(base)
source(file.path(this, "weather_data_26_11_05.R"))
W <- load_power(file.path(base, "weather_data", "nasa_power_beijing_daily_26_11_05.csv"))
b <- read.csv(file.path(root, "beijing-air-quality.csv"), strip.white = TRUE, na.strings = c("", "NA"), stringsAsFactors = FALSE)
b$date <- as.Date(b$date, "%Y/%m/%d"); b <- b[order(b$date), ]
cal <- data.frame(date = W$date); P <- merge(cal, b, by = "date", all.x = TRUE)
stopifnot(identical(P$date, W$date))
sdes <- function(dates) { tt <- as.numeric(dates - dates[1L]) / 365.25; doy <- as.numeric(format(dates, "%j")); cbind(1, tt, cos(2 * pi * doy / 365.25), sin(2 * pi * doy / 365.25), cos(4 * pi * doy / 365.25), sin(4 * pi * doy / 365.25)) }
ano <- function(v, X) { ok <- is.finite(v); r <- rep(NA_real_, length(v)); r[ok] <- residuals(lm(v[ok] ~ X[ok, , drop = FALSE] - 1)); r }
X <- sdes(W$date)
## correlation of the pollutant at file date d with the weather at date d + k
xc <- function(a, b, ks = -2:2) { n <- length(a); vapply(ks, function(k) if (k >= 0L) cor(a[seq_len(n - k)], b[(k + 1L):n], use = "complete.obs") else cor(a[(-k + 1L):n], b[seq_len(n + k)], use = "complete.obs"), 0) }
pol <- c("o3", "no2", "pm25", "pm10", "so2", "co"); met <- c("tmax", "rh", "wind", "srad")
Ap <- sapply(pol, function(v) ano(log(pmax(P[[v]], 1)), X)); Am <- sapply(met, function(v) ano(W[[v]], X))
periods <- list("2014 to 2018" = W$date <= as.Date("2018-12-30"), "2019 to 2025" = W$date > as.Date("2018-12-30"))
for (nm in names(periods)) {
  keep <- periods[[nm]]
  cat("\n", nm, ": correlation of the pollutant anomaly at file date d with the weather anomaly at date d + k\n", sep = "")
  for (p in pol) for (m in met) cat(sprintf("%-5s %-5s", p, m), paste(sprintf("k=%+d %+.2f", -2:2, xc(Ap[keep, p], Am[keep, m])), collapse = "  "), "\n")
}
cat("\nPollutants against O3 and PM2.5, whole sample, k days later:\n")
for (p in c("no2", "pm10", "so2", "co")) cat(sprintf("pm25 %-5s", p), paste(sprintf("k=%+d %+.2f", -2:2, xc(Ap[, "pm25"], Ap[, p])), collapse = "  "), "\n")
for (p in c("no2", "pm25")) cat(sprintf("o3   %-5s", p), paste(sprintf("k=%+d %+.2f", -2:2, xc(Ap[, "o3"], Ap[, p])), collapse = "  "), "\n")
## by year: the shift k with the largest absolute correlation of O3 with solar radiation and with humidity, and of PM2.5 with wind
cat("\nBy year, shift k that maximises the absolute correlation, with the correlations at k = 0 and k = 1:\n")
for (y in 2014:2025) {
  keep <- format(W$date, "%Y") == as.character(y); ks <- -3:3
  f <- function(a, b) { cc <- xc(a[keep], b[keep], ks); sprintf("best k=%+d (k0 %+.2f, k1 %+.2f)", ks[which.max(abs(cc))], cc[ks == 0L], cc[ks == 1L]) }
  cat(y, "O3-srad:", f(Ap[, "o3"], Am[, "srad"]), " O3-rh:", f(Ap[, "o3"], Am[, "rh"]), " PM2.5-wind:", f(Ap[, "pm25"], Am[, "wind"]), "\n")
}
## dated events on public record
show <- function(from, to, cols, label) { z <- P[P$date >= as.Date(from) & P$date <= as.Date(to), c("date", cols)]; z$wind <- W$wind[match(z$date, W$date)]; cat("\n", label, "\n", sep = ""); print(z, row.names = FALSE) }
show("2021-03-12", "2021-03-18", c("pm10", "pm25"), "Sandstorm reaching Beijing on 15 March 2021, the strongest in a decade:")
show("2021-03-25", "2021-03-30", c("pm10", "pm25"), "Sandstorm on 28 March 2021:")
show("2023-04-09", "2023-04-14", c("pm10", "pm25"), "Sandstorm on 11 and 12 April 2023:")
show("2015-08-29", "2015-09-06", c("pm25", "pm10"), "Parade restrictions ending after 3 September 2015:")
show("2015-11-28", "2015-12-03", c("pm25", "pm10"), "Severe smog peaking on 30 November and 1 December 2015:")
show("2016-02-05", "2016-02-11", c("pm25", "so2"), "Lunar New Year fireworks, night of 7 to 8 February 2016:")
show("2017-01-25", "2017-01-31", c("pm25", "so2"), "Lunar New Year fireworks, night of 27 to 28 January 2017:")

## is the offset between the columns the same in every year?
cat("\nBy year, shift k that maximises the correlation of PM2.5 at file date d with the other pollutant at file date d + k, and of O3 with NO2 (largest absolute value):\n")
for (y in 2014:2025) {
  keep <- format(W$date, "%Y") == as.character(y); ks <- -3:3
  f <- function(a, b, ab = FALSE) { cc <- xc(a[keep], b[keep], ks); ks[which.max(if (ab) abs(cc) else cc)] }
  cat(y, " PM2.5-PM10", sprintf("%+d", f(Ap[, "pm25"], Ap[, "pm10"])), " PM2.5-NO2", sprintf("%+d", f(Ap[, "pm25"], Ap[, "no2"])), " PM2.5-CO", sprintf("%+d", f(Ap[, "pm25"], Ap[, "co"])), " PM2.5-SO2", sprintf("%+d", f(Ap[, "pm25"], Ap[, "so2"])), " O3-NO2", sprintf("%+d", f(Ap[, "o3"], Ap[, "no2"], TRUE)), " NO2-CO", sprintf("%+d", f(Ap[, "no2"], Ap[, "co"])), " NO2-wind", sprintf("%+d", f(Ap[, "no2"], Am[, "wind"], TRUE)), "\n")
}
## after moving O3, NO2, PM10, SO2 and CO forward one day
cat("\nAfter the correction, O3 and NO2 moved forward one day, whole sample, correlation at k:\n")
fw <- function(v) c(NA, v[-length(v)])
for (m in met) { cat(sprintf("o3 %-5s", m), paste(sprintf("k=%+d %+.2f", -2:2, xc(fw(Ap[, "o3"]), Am[, m])), collapse = "  "), "\n"); cat(sprintf("no2 %-5s", m), paste(sprintf("k=%+d %+.2f", -2:2, xc(fw(Ap[, "no2"]), Am[, m])), collapse = "  "), "\n"); cat(sprintf("pm25 %-5s", m), paste(sprintf("k=%+d %+.2f", -2:2, xc(Ap[, "pm25"], Am[, m])), collapse = "  "), "\n") }
cat("pm25 no2", paste(sprintf("k=%+d %+.2f", -2:2, xc(Ap[, "pm25"], fw(Ap[, "no2"]))), collapse = "  "), "\n")
cat("File dates: first", format(min(b$date)), "last", format(max(b$date)), "\n")
