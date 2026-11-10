# Tables for the Supplementary Material on the dates of the pollutant file and on the weather data. Usage: Rscript table_data_checks_26_11_05.R
args <- commandArgs(FALSE)
this <- dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
base <- dirname(this); root <- dirname(base); tabs <- file.path(base, "tables")
source(file.path(this, "weather_data_26_11_05.R"))
W <- load_power(file.path(base, "weather_data", "nasa_power_beijing_daily_26_11_05.csv")); S <- load_gsod(file.path(base, "weather_data"))
b <- read.csv(file.path(root, "beijing-air-quality.csv"), strip.white = TRUE, na.strings = c("", "NA"), stringsAsFactors = FALSE)
b$date <- as.Date(b$date, "%Y/%m/%d"); b <- b[order(b$date), ]
P <- merge(data.frame(date = W$date), b, by = "date", all.x = TRUE); stopifnot(identical(P$date, W$date))
sdes <- function(dates) { tt <- as.numeric(dates - dates[1L]) / 365.25; doy <- as.numeric(format(dates, "%j")); cbind(1, tt, cos(2 * pi * doy / 365.25), sin(2 * pi * doy / 365.25), cos(4 * pi * doy / 365.25), sin(4 * pi * doy / 365.25)) }
ano <- function(v, X) { ok <- is.finite(v); r <- rep(NA_real_, length(v)); r[ok] <- residuals(lm(v[ok] ~ X[ok, , drop = FALSE] - 1)); r }
X <- sdes(W$date)
xc <- function(a, b, ks) { n <- length(a); vapply(ks, function(k) if (k >= 0L) cor(a[seq_len(n - k)], b[(k + 1L):n], use = "complete.obs") else cor(a[(-k + 1L):n], b[seq_len(n + k)], use = "complete.obs"), 0) }
pol <- c("o3", "no2", "pm25", "pm10", "so2", "co"); met <- c("tmax", "rh", "wind", "srad")
Ap <- sapply(pol, function(v) ano(log(pmax(P[[v]], 1)), X)); Am <- sapply(met, function(v) ano(W[[v]], X))
fm <- function(v, d = 2) formatC(v, format = "f", digits = d)
nm <- c(o3 = "O$_3$", no2 = "NO$_2$", pm25 = "PM$_{2.5}$", pm10 = "PM$_{10}$", so2 = "SO$_2$", co = "CO", tmax = "maximum temperature", rh = "relative humidity", wind = "wind speed", srad = "solar radiation")
pairs <- list(c("o3", "srad"), c("o3", "rh"), c("no2", "wind"), c("co", "wind"), c("pm10", "wind"), c("pm25", "wind"), c("pm25", "rh"), c("pm25", "no2"), c("pm25", "pm10"), c("pm25", "co"), c("no2", "co"), c("o3", "no2"))
L <- c("\\begin{table}[htbp]", "\\centering", "\\small",
       "\\caption{Correlation of daily anomalies in the file as supplied, between the first series at file date $d$ and the second at date $d+k$, 2014 to 2025. The second series is a pollutant at its file date or weather at its true date. The largest absolute value in each row is in bold.}\\label{tab:date_check}",
       "\\begin{tabular}{llccccc}", "\\toprule", "First series & Second series & $k=-2$ & $k=-1$ & $k=0$ & $k=1$ & $k=2$ \\\\", "\\midrule")
for (pr in pairs) {
  a <- Ap[, pr[1]]; q <- if (pr[2] %in% met) Am[, pr[2]] else Ap[, pr[2]]
  cc <- xc(a, q, -2:2); tx <- fm(cc); i <- which.max(abs(cc)); tx[i] <- paste0("\\textbf{", tx[i], "}")
  L <- c(L, paste0(paste(c(nm[pr[1]], nm[pr[2]], tx), collapse = " & "), " \\\\"))
}
L <- c(L, "\\bottomrule", "\\end{tabular}", "\\end{table}", "")
writeLines(L, file.path(tabs, "tab_date_check_26_11_05.tex"))
## year by year counts, for the text
ks <- -3:3; yrs <- 2014:2025
by_year <- function(a, b) vapply(yrs, function(y) { keep <- format(W$date, "%Y") == as.character(y); cc <- xc(a[keep], b[keep], ks); ks[which.max(abs(cc))] }, 0L)
cnt <- function(v, k) sum(v == k)
cat("Years, out of 12, with the peak at the stated shift:\n")
cat("O3 and solar radiation at k = 1:", cnt(by_year(Ap[, "o3"], Am[, "srad"]), 1L), "\n"); cat("O3 and humidity at k = 1:", cnt(by_year(Ap[, "o3"], Am[, "rh"]), 1L), "\n")
cat("NO2 and wind at k = 1:", cnt(by_year(Ap[, "no2"], Am[, "wind"]), 1L), "\n"); cat("PM2.5 and wind at k = 0:", cnt(by_year(Ap[, "pm25"], Am[, "wind"]), 0L), "\n")
cat("PM2.5 and PM10 at k = -1:", cnt(by_year(Ap[, "pm25"], Ap[, "pm10"]), -1L), "\n"); cat("PM2.5 and NO2 at k = -1:", cnt(by_year(Ap[, "pm25"], Ap[, "no2"]), -1L), "\n"); cat("PM2.5 and CO at k = -1:", cnt(by_year(Ap[, "pm25"], Ap[, "co"]), -1L), "\n"); cat("NO2 and CO at k = 0:", cnt(by_year(Ap[, "no2"], Ap[, "co"]), 0L), "\n")
ev <- function(v, from, to) { z <- P[P$date >= as.Date(from) & P$date <= as.Date(to), c("date", v)]; z[which.max(z[[v]]), ] }
cat("Largest PM10, 12 to 18 March 2021:"); print(ev("pm10", "2021-03-12", "2021-03-18"), row.names = FALSE); cat("Largest PM2.5, 12 to 18 March 2021:"); print(ev("pm25", "2021-03-12", "2021-03-18"), row.names = FALSE)
cat("Smallest PM10 and PM2.5, 28 November to 3 December 2015, by date:\n"); print(P[P$date >= as.Date("2015-11-28") & P$date <= as.Date("2015-12-03"), c("date", "pm10", "pm25", "no2", "co")], row.names = FALSE)
## NASA POWER against the station
J <- merge(W, S[, c("date", "tmax", "rh", "wind")], by = "date", suffixes = c("_p", "_s")); XJ <- sdes(J$date); wk <- as.integer(J$date - J$date[1L]) %/% 7L
res <- do.call(rbind, lapply(c("tmax", "rh", "wind"), function(v) {
  p <- J[[paste0(v, "_p")]]; s <- J[[paste0(v, "_s")]]; ap <- ano(p, XJ); as <- ano(s, XJ)
  data.frame(v = v, r_raw = cor(p, s, use = "complete.obs"), r_an = cor(ap, as, use = "complete.obs"), r_wk = cor(tapply(ap, wk, mean, na.rm = TRUE), tapply(as, wk, mean, na.rm = TRUE), use = "complete.obs"), gap = mean(p - s, na.rm = TRUE), sd_p = sd(p, na.rm = TRUE), sd_s = sd(s, na.rm = TRUE),
             k0 = xc(ap, as, 0L), km = xc(ap, as, -1L), kp = xc(ap, as, 1L))
}))
un <- c(tmax = "$^\\circ$C", rh = "percent", wind = "m/s")
M <- c("\\begin{table}[htbp]", "\\centering", "\\small",
       sprintf("\\caption{NASA POWER for the Beijing grid cell against the Global Summary of the Day of station 54511099999, Beijing Capital International Airport, on %d common days from %s to %s. The correlations are of daily values, of daily anomalies and of weekly anomalies. Anomalies remove a linear trend and two annual harmonics, and weekly anomalies are means over seven days. The mean gap is NASA minus station.}\\label{tab:weather_check}", nrow(J), sub("^0", "", format(min(J$date), "%d %B %Y")), sub("^0", "", format(max(J$date), "%d %B %Y"))),
       "\\begin{tabular}{lccccccc}", "\\toprule", " & \\multicolumn{3}{c}{Correlation} & Mean & SD & SD & \\\\", "\\cmidrule(lr){2-4}", "Variable & Daily & Anomaly & Weekly & gap & NASA & station & Unit \\\\", "\\midrule")
nm2 <- c(tmax = "Maximum temperature", rh = "Relative humidity", wind = "Wind speed")
for (i in seq_len(nrow(res))) { r <- res[i, ]; M <- c(M, paste0(paste(c(nm2[r$v], fm(r$r_raw), fm(r$r_an), fm(r$r_wk), fm(r$gap), fm(r$sd_p), fm(r$sd_s), un[r$v]), collapse = " & "), " \\\\")) }
M <- c(M, "\\bottomrule", "\\end{tabular}", "\\end{table}", "")
writeLines(M, file.path(tabs, "tab_weather_check_26_11_05.tex"))
print(cbind(res[1L], round(res[-1L], 3)))
write.csv(res, file.path(base, "results", "weather_check_26_11_05.csv"), row.names = FALSE)
cat("Common days", nrow(J), "\n")
