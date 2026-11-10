# Recomputes the numbers quoted in Section 6 of the main paper and in Section S6 of the Supplementary Material from the data and the stored
# forecasts, and compares them with the quoted values after rounding. Quantities are computed here from the raw forecast files wherever that is
# possible, not read from the summary script, and the summary file is compared with them. Usage: Rscript verify_numbers_final_26_11_05.R
# This is manuscript_revision_weather_26_11_05/code/verify_weather_numbers_26_11_05.R for the final version. The data, the forecasts and the scripts of the application
# stay in the weather folder, so base and this point there. Only the last block changes: the ARCH cells of the simulation now use the rerun of FNP-MIDAS with the scaled
# regressor over 200 replications, compared with the first run by compare_fnp_arch_runs_26_11_05.R in the folder of this version, and the check of the i.i.d. and AR cells is added.
args <- commandArgs(FALSE)
fbase <- dirname(dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)]))))
root <- dirname(fbase); base <- file.path(root, "manuscript_revision_weather_26_11_05"); this <- file.path(base, "code"); oldres <- file.path(root, "manuscript_revision_26_11_05", "results")
source(file.path(root, "manuscript_revision_26_11_05", "code", "empirical_data_26_11_05.R")); source(file.path(this, "weather_data_26_11_05.R")); source(file.path(this, "empirical_data_weather_26_11_05.R"))
n_bad <- 0L; n_ok <- 0L
chk <- function(desc, quoted, computed, d = 3) {
  same <- isTRUE(abs(round(computed, d) - quoted) < 0.5 * 10^(-d))   # absolute comparison after rounding; a relative tolerance let counts above 100 pass when off by one
  if (same) n_ok <<- n_ok + 1L else n_bad <<- n_bad + 1L
  cat(sprintf("%-4s %-78s quoted %-9s computed %.5g\n", if (same) "ok" else "DIFF", substr(desc, 1, 78), format(quoted), computed))
}
yes <- function(desc, cond) { same <- isTRUE(cond); if (same) n_ok <<- n_ok + 1L else n_bad <<- n_bad + 1L; cat(sprintf("%-4s %s\n", if (same) "ok" else "DIFF", substr(desc, 1, 110))) }
csv <- file.path(root, "beijing-air-quality.csv"); pw <- file.path(base, "weather_data", "nasa_power_beijing_daily_26_11_05.csv")
B <- load_beijing_aligned(csv, pw); W <- load_power(pw); S_st <- load_gsod(file.path(base, "weather_data"))
## ------------------------------------------------------------------ data
cat("\nData\n")
chk("days", 4289, nrow(B$lx), 0); chk("weeks", 612, length(B$y), 0)
yes("first day is 1 January 2014", format(B$date[1L]) == "2014-01-01"); yes("last day is 28 September 2025", format(tail(B$date, 1L)) == "2025-09-28")
chk("days lacking O3", 25, unname(B$missing["o3"]), 0); chk("days lacking NO2", 14, unname(B$missing["no2"]), 0); chk("days lacking PM2.5", 14, unname(B$missing["pm25"]), 0)
chk("values zero or negative", 0, sum(B$nonpositive), 0); chk("weeks with seven days", 599, sum(B$ndays == 7L), 0); chk("weeks with fewer than four days", 1, sum(B$ndays < 4L), 0)
yes("weeks run from Monday to Sunday", all(format(B$wk_end, "%u") == "7"))
yes("weather has no missing values over the sample", !anyNA(W[W$date >= as.Date("2014-01-01") & W$date <= as.Date("2025-09-28"), c("tmax", "rh", "wind", "srad")]))
w260 <- 1:260; X <- season_design(B$wk_end[w260] - 3L, B$wk_end[1L] - 3L); fit <- lm(B$y[w260] ~ X - 1); ano <- residuals(fit)
chk("seasonal share of variance, first 260 weeks", 0.88, 1 - sum(ano^2) / sum((B$y[w260] - mean(B$y[w260]))^2), 2); chk("sd of the anomaly", 0.255, sd(ano), 3)
ac <- acf(ano, lag.max = 4L, plot = FALSE)$acf[-1L]; for (k in 1:4) chk(paste("anomaly autocorrelation lag", k), c(0.24, 0.03, 0.15, 0.01)[k], ac[k], 2)
## ------------------------------------------------------------------ date check and events
cat("\nDates of the pollutant file\n")
f <- read.csv(csv, strip.white = TRUE, na.strings = c("", "NA"), stringsAsFactors = FALSE); f$date <- as.Date(f$date, "%Y/%m/%d"); f <- f[order(f$date), ]
P <- merge(data.frame(date = W$date), f, by = "date", all.x = TRUE); stopifnot(identical(P$date, W$date))
sdes <- function(dates) { tt <- as.numeric(dates - dates[1L]) / 365.25; doy <- as.numeric(format(dates, "%j")); cbind(1, tt, cos(2 * pi * doy / 365.25), sin(2 * pi * doy / 365.25), cos(4 * pi * doy / 365.25), sin(4 * pi * doy / 365.25)) }
anom <- function(v, X) { ok <- is.finite(v); r <- rep(NA_real_, length(v)); r[ok] <- residuals(lm(v[ok] ~ X[ok, , drop = FALSE] - 1)); r }
Xd <- sdes(W$date); xc <- function(a, b, ks) { n <- length(a); vapply(ks, function(k) if (k >= 0L) cor(a[seq_len(n - k)], b[(k + 1L):n], use = "complete.obs") else cor(a[(-k + 1L):n], b[seq_len(n + k)], use = "complete.obs"), 0) }
pol <- c("o3", "no2", "pm25", "pm10", "so2", "co"); met <- c("tmax", "rh", "wind", "srad")
Ap <- sapply(pol, function(v) anom(log(pmax(P[[v]], 1)), Xd)); Am <- sapply(met, function(v) anom(W[[v]], Xd))
ks <- -3:3; yrs <- 2014:2025; by_year <- function(a, b) vapply(yrs, function(y) { keep <- format(W$date, "%Y") == as.character(y); cc <- xc(a[keep], b[keep], ks); ks[which.max(abs(cc))] }, 0L)
chk("years with O3 and solar radiation peaking at k = 1", 12, sum(by_year(Ap[, "o3"], Am[, "srad"]) == 1L), 0); chk("years with NO2 and wind peaking at k = 1", 12, sum(by_year(Ap[, "no2"], Am[, "wind"]) == 1L), 0)
chk("years with PM2.5 and wind peaking at k = 0", 10, sum(by_year(Ap[, "pm25"], Am[, "wind"]) == 0L), 0)
for (v in c("pm10", "no2", "co")) chk(paste("years with PM2.5 and", v, "peaking at k = -1"), 12, sum(by_year(Ap[, "pm25"], Ap[, v]) == -1L), 0)
cc <- function(a, b, k) xc(Ap[, a], if (b %in% met) Am[, b] else Ap[, b], k)
chk("PM2.5 and PM10 at k = -1", 0.85, cc("pm25", "pm10", -1L), 2); chk("PM2.5 and CO at k = -1", 0.81, cc("pm25", "co", -1L), 2); chk("PM2.5 and NO2 at k = -1", 0.71, cc("pm25", "no2", -1L), 2)
chk("PM2.5 and PM10 at k = 0", 0.41, cc("pm25", "pm10", 0L), 2); chk("PM2.5 and CO at k = 0", 0.43, cc("pm25", "co", 0L), 2); chk("PM2.5 and NO2 at k = 0", 0.21, cc("pm25", "no2", 0L), 2)
yes("NO2 and CO peak at k = 0", (-3:3)[which.max(abs(cc("no2", "co", -3:3)))] == 0L)
yes("PM2.5 correlates most with the weather of its own file date, wind and humidity", (-3:3)[which.max(abs(cc("pm25", "wind", -3:3)))] == 0L && (-3:3)[which.max(abs(cc("pm25", "rh", -3:3)))] == 0L)
ev <- function(v, from, to) { z <- P[P$date >= as.Date(from) & P$date <= as.Date(to), c("date", v)]; z[which.max(z[[v]]), ] }
a <- ev("pm10", "2021-03-12", "2021-03-18"); chk("largest PM10 in the storm", 886, a$pm10, 0); yes("largest PM10 is at file date 14 March 2021", format(a$date) == "2021-03-14")
a <- ev("pm25", "2021-03-12", "2021-03-18"); chk("largest PM2.5 in the storm", 301, a$pm25, 0); yes("largest PM2.5 is at file date 15 March 2021", format(a$date) == "2021-03-15")
d1 <- P[P$date == as.Date("2015-12-01"), ]; d0 <- P[P$date == as.Date("2015-11-30"), ]; d2 <- P[P$date == as.Date("2015-12-02"), ]
chk("NO2 at file date 1 December 2015", 8, d1$no2, 0); chk("CO at file date 1 December 2015", 3, d1$co, 0); chk("PM10 at file date 1 December 2015", 5, d1$pm10, 0); chk("PM2.5 at file date 2 December 2015", 29, d2$pm25, 0)
yes("PM2.5 has not yet collapsed at file date 1 December 2015", d1$pm25 > 5 * d2$pm25); yes("NO2 was high the day before", d0$no2 > 5 * d1$no2)
## after the correction: all series on true dates
cat("\nAfter the correction, whole sample\n")
sh <- function(v) c(NA_real_, v[-length(v)]); A2 <- Ap; A2[, "o3"] <- sh(Ap[, "o3"]); A2[, "no2"] <- sh(Ap[, "no2"])
pk <- function(a, b) xc(A2[, a], if (b %in% met) Am[, b] else A2[, b], -3:3)
for (p in list(list("o3", "tmax", 0.27), list("o3", "rh", -0.33), list("o3", "wind", 0.18), list("o3", "srad", 0.36), list("no2", "tmax", 0.46), list("no2", "rh", 0.25), list("no2", "wind", -0.58), list("pm25", "no2", 0.71))) {
  v <- pk(p[[1]], p[[2]]); chk(paste("corrected", p[[1]], p[[2]], "at lag zero"), p[[3]], v[4L], 2); yes(paste("corrected", p[[1]], p[[2]], "peaks at lag zero"), (-3:3)[which.max(abs(v))] == 0L)
}
v <- pk("no2", "srad"); chk("corrected NO2 and solar radiation at lag zero", -0.17, v[4L], 2); chk("corrected NO2 and solar radiation one day later", -0.19, v[5L], 2)
## ------------------------------------------------------------------ weather check
cat("\nWeather check\n")
Rw <- read.csv(file.path(base, "results", "weather_check_26_11_05.csv"), stringsAsFactors = FALSE)
chk("weekly anomalies, temperature", 0.92, Rw$r_wk[Rw$v == "tmax"], 2); chk("weekly anomalies, humidity", 0.88, Rw$r_wk[Rw$v == "rh"], 2); chk("weekly anomalies, wind", 0.87, Rw$r_wk[Rw$v == "wind"], 2)
yes("daily anomalies correlate most at no shift", all(Rw$k0 > Rw$km & Rw$k0 > Rw$kp)); yes("NASA has smaller sd of humidity and wind", all(Rw$sd_p[Rw$v != "tmax"] < Rw$sd_s[Rw$v != "tmax"]))
yes("the station file stops on 24 August 2025", format(max(S_st$date)) == "2025-08-24"); chk("weeks from the end of the station file to the end of the sample", 5, as.numeric(as.Date("2025-09-28") - max(S_st$date)) / 7, 0)
hav <- function(a1, o1, a2, o2) { r <- pi / 180; h <- sin((a2 - a1) * r / 2)^2 + cos(a1 * r) * cos(a2 * r) * sin((o2 - o1) * r / 2)^2; 2 * 6371 * asin(sqrt(h)) }; chk("distance to the station, km", 25, hav(39.9042, 116.4074, 40.0801, 116.5846), 0)
## ------------------------------------------------------------------ forecasts, computed from the raw files
raw <- file.path(base, "results", "raw_empirical_weather_26_11_05"); FIRST <- which(B$end_pos - 55L >= 1L)[1L] + 2L * 4L + 260L - 1L
yes("first target week is 14 April 2019", format(B$wk_end[FIRST]) == "2019-04-14"); yes("last target week is 28 September 2025", format(tail(B$wk_end, 1L)) == "2025-09-28"); chk("target weeks", 338, length(B$y) - FIRST + 1L, 0)
rd <- function(set, h, J = 55L) {
  z <- readRDS(file.path(raw, sprintf("emp_%s_h%d_J%d.rds", set, h, J))); stopifnot(!any(vapply(z$answers, function(a) !is.null(a$error), TRUE)))
  z2 <- readRDS(file.path(base, "results", "raw_np_fnp_scaled_26_11_05", sprintf("emp_%s_h%d_J%d.rds", set, h, J))); stopifnot(!any(vapply(z2$answers, function(a) !is.null(a$error), TRUE)))
  r <- do.call(rbind, lapply(z$answers, `[[`, "res")); r2 <- do.call(rbind, lapply(z2$answers, `[[`, "res"))
  k <- paste(r2$target_week, r2$method); k1 <- paste(r$target_week, r$method); cm <- r2$method %in% c("seasonal", "ar1", "lf"); stopifnot(max(abs(r2$forecast[cm] - r$forecast[match(k[cm], k1)])) == 0)
  r <- rbind(r[!r$method %in% c("np", "fnp"), ], r2[r2$method %in% c("np", "fnp"), ]); r <- r[r$target_week >= FIRST, ]; r$e <- r$forecast - r$actual
  E <- reshape(r[, c("target_week", "method", "e")], idvar = "target_week", timevar = "method", direction = "wide"); names(E) <- sub("e.", "", names(E), fixed = TRUE); E <- E[order(E$target_week), ]
  stopifnot(nrow(E) == 338L, !anyNA(E))
  list(E = E, r = r, kn = Filter(function(k) !is.null(k) && k$origin + h >= FIRST, lapply(z$answers, `[[`, "kn")), kn0 = Filter(function(k) !is.null(k) && k$origin + h >= FIRST, lapply(z$answers, `[[`, "kn0")), sets = z$sets)
}
cfg <- list(c("own", 1, 55), c("all", 1, 55), c("own", 2, 55), c("all", 2, 55), c("own", 4, 55), c("all", 4, 55), c("own", 1, 27), c("all", 1, 27), c("wx", 1, 55), c("wx", 2, 55), c("wx", 4, 55), c("full", 1, 55), c("w0", 0, 55))
RR <- lapply(cfg, function(z) rd(z[1], as.integer(z[2]), as.integer(z[3]))); names(RR) <- vapply(cfg, function(z) paste(z[1], z[2], z[3], sep = "_"), "")
G <- function(set, h, J = 55L) RR[[paste(set, h, J, sep = "_")]]
EE <- function(set, h, J = 55L) G(set, h, J)$E
dm <- function(e1, e2, h, loss) { h <- max(h, 1L); d <- loss(e1) - loss(e2); n <- length(d); dc <- d - mean(d); g <- vapply(0:(h - 1L), function(k) sum(dc[(k + 1L):n] * dc[1L:(n - k)]) / n, 0); v <- g[1L] + if (h > 1L) 2 * sum(g[-1L]) else 0; if (v <= 0) v <- g[1L]; st <- mean(d) / sqrt(v / n) * sqrt((n + 1 - 2 * h + h * (h - 1) / n) / n); 2 * pt(-abs(st), n - 1L) }
nw <- function(d, L = 4L) { n <- length(d); dc <- d - mean(d); v <- sum(dc^2) / n; for (k in 1:L) v <- v + 2 * (1 - k / (L + 1)) * sum(dc[(k + 1L):n] * dc[1L:(n - k)]) / n; 2 * pt(-abs(mean(d) / sqrt(v / n)), n - 1L) }
sq <- function(z) z^2
rmse <- function(v) sqrt(mean(v^2)); rel <- function(set, h, me, J = 55L) { E <- EE(set, h, J); rmse(E[[me]]) / rmse(E$seasonal) }; relm <- function(set, h, me, J = 55L) { E <- EE(set, h, J); mean(abs(E[[me]])) / mean(abs(E$seasonal)) }
P_ <- function(set, h, a, b, loss = sq, J = 55L) { E <- EE(set, h, J); dm(E[[a]], E[[b]], h, loss) }
holm <- function(set, h, me, loss = sq, J = 55L) { E <- EE(set, h, J); ms <- setdiff(intersect(c("seasonal", "ar1", "lf", "nl", "np", "si", "krr", "fnp", "kn0"), names(E)), "kn"); p <- vapply(ms, function(q) dm(E$kn, E[[q]], h, loss), 0); p.adjust(p, "holm")[[me]] }
cat("\nSummary file against the raw forecasts\n")
TAB <- read.csv(file.path(base, "results", "empirical_summary_weather_26_11_05.csv"), stringsAsFactors = FALSE); TU <- read.csv(file.path(base, "results", "empirical_tuning_weather_26_11_05.csv"), stringsAsFactors = FALSE)
gap <- max(vapply(seq_len(nrow(TAB)), function(i) { z <- TAB[i, ]; E <- EE(z$set, z$h, z$J); max(abs(rmse(E[[z$method]]) - z$rmse), abs(mean(abs(E[[z$method]])) - z$mae), if (z$method == "kn") 0 else abs(holm(z$set, z$h, z$method, sq, z$J) - z$dm_sq_holm), if (z$method == "kn") 0 else abs(holm(z$set, z$h, z$method, abs, z$J) - z$dm_ab_holm)) }, 0))
chk("largest gap between the summary file and the raw forecasts is below 1e-10", 1, as.numeric(gap < 1e-10), 0)
cat("\nForecasts, pollutant sets\n")
for (i in 1:3) { h <- c(1L, 2L, 4L)[i]; chk(paste("seasonal RMSE h", h), c(0.247, 0.248, 0.251)[i], rmse(EE("own", h)$seasonal)); chk(paste("seasonal MAE h", h), c(0.194, 0.195, 0.196)[i], mean(abs(EE("own", h)$seasonal))) }
fall <- function(set, h, me, J = 55L) 100 * (1 - rel(set, h, me, J))
chk("fall NL own h1", 4.3, fall("own", 1L, "nl"), 1); chk("fall KN0 own h1", 3.6, fall("own", 1L, "kn0"), 1); chk("fall KN0 all h1", 3.5, fall("all", 1L, "kn0"), 1); chk("fall SI own h1", 3.5, fall("own", 1L, "si"), 1)
chk("fall KN own h1", 1.2, fall("own", 1L, "kn"), 1); chk("fall KN all h1", 1.2, fall("all", 1L, "kn"), 1); chk("fall AR1 h1", 2.2, fall("own", 1L, "ar1"), 1); chk("fall LF own h1", 2.5, fall("own", 1L, "lf"), 1); chk("fall LF all h1", 1.9, fall("all", 1L, "lf"), 1)
yes("the largest fall at h1 on these sets is NL own", all(c(fall("own", 1L, "nl") > sapply(c("ar1", "lf", "np", "si", "krr", "fnp", "kn", "kn0"), function(m) fall("own", 1L, m)), fall("own", 1L, "nl") > sapply(c("ar1", "lf", "nl", "np", "krr", "fnp", "kn", "kn0"), function(m) fall("all", 1L, m)))))
yes("KN against AR1 and LF, h1, 2, 4, both sets, unadjusted p above 0.05, squared", all(unlist(lapply(c("own", "all"), function(s) lapply(c(1L, 2L, 4L), function(h) c(P_(s, h, "kn", "ar1"), P_(s, h, "kn", "lf"))))) > 0.05))
chk("adjusted p KN vs seasonal, all, h1", 0.004, holm("all", 1L, "seasonal")); chk("adjusted p KN vs seasonal, own, h1", 0.71, holm("own", 1L, "seasonal"), 2)
bet <- function(set, h, loss, J = 55L) { E <- EE(set, h, J); ms <- setdiff(intersect(c("seasonal", "ar1", "lf", "nl", "np", "si", "krr", "fnp", "kn0"), names(E)), "kn"); sum(vapply(ms, function(q) holm(set, h, q, loss, J) < 0.05 && mean(loss(E$kn)) > mean(loss(E[[q]])), TRUE)) }
yes("no method significantly more accurate than KN after the adjustment, any column, both losses, Tables 11, 12 and S19", sum(vapply(cfg, function(z) bet(z[1], as.integer(z[2]), sq, as.integer(z[3])) + bet(z[1], as.integer(z[2]), abs, as.integer(z[3])), 0)) == 0L)
chk("p NL own h1", 0.009, P_("own", 1L, "kn", "nl")); chk("p KN0 own h1", 0.015, P_("own", 1L, "kn", "kn0")); chk("p KN0 all h1", 0.016, P_("all", 1L, "kn", "kn0"))
chk("adjusted NL own h1", 0.083, holm("own", 1L, "nl")); chk("adjusted KN0 own h1", 0.12, holm("own", 1L, "kn0"), 2); chk("adjusted KN0 all h1", 0.11, holm("all", 1L, "kn0"), 2)
chk("abs p NL own h1", 0.072, P_("own", 1L, "kn", "nl", abs)); chk("abs p KN0 own h1", 0.22, P_("own", 1L, "kn", "kn0", abs), 2); chk("abs p KN0 all h1", 0.069, P_("all", 1L, "kn", "kn0", abs))
yes("NL and KN0 have the lower error in these comparisons", mean(sq(EE("own", 1L)$nl)) < mean(sq(EE("own", 1L)$kn)) && mean(sq(EE("own", 1L)$kn0)) < mean(sq(EE("own", 1L)$kn)) && mean(sq(EE("all", 1L)$kn0)) < mean(sq(EE("all", 1L)$kn)))
OLD <- read.csv(file.path(oldres, "empirical_summary_26_11_05.csv"), stringsAsFactors = FALSE); og <- function(s, me, col = "dm_sq_holm") OLD[[col]][OLD$set == s & OLD$h == 1L & OLD$J == 55L & OLD$method == me]
yes("on the file dates these three comparisons had adjusted p below 0.05, squared", og("own", "nl") < 0.05 && og("own", "kn0") < 0.05 && og("all", "kn0") < 0.05); cat(sprintf("     old adjusted p: NL own %.3f, KN0 own %.3f, KN0 all %.3f\n", og("own", "nl"), og("own", "kn0"), og("all", "kn0")))
chk("old adjusted p, NL own", 0.013, og("own", "nl")); chk("old adjusted p, KN0 own", 0.024, og("own", "kn0")); chk("old adjusted p, KN0 all", 0.022, og("all", "kn0"))
yes("adding NO2 and PM2.5 leaves KN and KN0 almost unchanged", abs(rel("own", 1L, "kn") - rel("all", 1L, "kn")) < 0.002 && abs(rel("own", 1L, "kn0") - rel("all", 1L, "kn0")) < 0.002)
yes("adding NO2 and PM2.5 worsens NL, NP, FNP and LF", all(sapply(c("nl", "np", "fnp", "lf"), function(m) rel("all", 1L, m) > rel("own", 1L, m))))
top5 <- function(set, me, h = 1L) { E <- EE(set, h); d <- E$seasonal^2 - E[[me]]^2; sum(sort(d, decreasing = TRUE)[1:5]) / sum(d) }
sh5 <- c(top5("own", "nl"), top5("all", "nl"), top5("own", "kn0"), top5("all", "kn0"), top5("own", "kn"), top5("all", "kn")); chk("smallest share of the five best weeks", 0.40, min(sh5), 2); chk("largest share of the five best weeks", 0.99, max(sh5), 2); yes("the largest share is KN with O3 alone", which.max(sh5) == 5L)
TAB1 <- read.csv(file.path(base, "results", "empirical_summary_first_run_26_11_05.csv"), stringsAsFactors = FALSE)
oldnew <- merge(OLD[, c("set", "h", "J", "method", "rel_rmse")], TAB1[, c("set", "h", "J", "method", "rel_rmse")], by = c("set", "h", "J", "method"), suffixes = c("_o", "_n")); dd <- abs(oldnew$rel_rmse_n - oldnew$rel_rmse_o)
chk("largest change in an RMSE ratio from the date correction", 0.016, max(dd)); z <- oldnew[which.max(dd), ]; yes("that change is FNP with O3 alone at h = 2", z$set == "own" && z$h == 2L && z$method == "fnp" && z$J == 55L)
chk("seasonal RMSE h1 on the file dates", 0.242, OLD$rmse[OLD$set == "own" & OLD$h == 1L & OLD$J == 55L & OLD$method == "seasonal"])
ms2 <- function(s) intersect(c("seasonal", "ar1", "lf", "nl", "np", "si", "krr", "fnp", "kn", "kn0"), names(EE(s, 2L))); r2 <- unlist(lapply(c("own", "all"), function(s) sapply(ms2(s), function(m) rel(s, 2L, m))))
chk("lowest ratio h2", 0.984, min(r2)); chk("highest ratio h2", 1.040, max(r2)); yes("no method differs significantly from KN at h2, both sets and losses", all(unlist(lapply(c("own", "all"), function(s) lapply(list(sq, abs), function(l) sapply(setdiff(ms2(s), "kn"), function(m) holm(s, 2L, m, l))))) > 0.05))
r4 <- unlist(lapply(c("own", "all"), function(s) sapply(setdiff(ms2(s), "seasonal"), function(m) rel(s, 4L, m)))); yes("no method improves on the RMSE of the benchmark by more than 0.1 percent at h4", round(min(r4), 3) >= 0.999)
chk("KN own h4", 1.000, rel("own", 4L, "kn")); chk("KN all h4", 1.000, rel("all", 4L, "kn")); chk("FNP all h4", 1.091, rel("all", 4L, "fnp")); chk("NP all h4", 1.036, rel("all", 4L, "np")); chk("NL all h4", 1.028, rel("all", 4L, "nl"))
yes("FNP all h4 significantly less accurate under both losses", holm("all", 4L, "fnp") < 0.05 && holm("all", 4L, "fnp", abs) < 0.05 && rel("all", 4L, "fnp") > 1)
for (s in c("own", "all")) for (m in c("ar1", "lf")) { yes(paste(m, "has lower RMSE than KN at h1 and h2,", s), rel(s, 1L, m) < rel(s, 1L, "kn") && rel(s, 2L, m) < rel(s, 2L, "kn")); yes(paste(m, "is within 0.2 percent of KN at h4,", s), round(abs(rel(s, 4L, m) - rel(s, 4L, "kn")), 3) <= 0.002) }
## ------------------------------------------------------------------ the scaling of NP and FNP
cat("\nScaling of NP and FNP\n")
cm <- merge(TAB1[, c("set", "h", "J", "method", "rel_rmse", "dm_sq_holm", "dm_ab_holm")], TAB[, c("set", "h", "J", "method", "rel_rmse", "dm_sq_holm", "dm_ab_holm")], by = c("set", "h", "J", "method"), suffixes = c("_f", "_s")); cd <- abs(cm$rel_rmse_f - cm$rel_rmse_s)
chk("largest change in an RMSE ratio from the scaling", 0.014, max(cd)); z <- cm[which.max(cd), ]; yes("that change is FNP at h = 0", z$set == "w0" && z$method == "fnp"); chk("FNP h = 0, first run", 0.951, z$rel_rmse_f); chk("FNP h = 0, scaled", 0.937, z$rel_rmse_s)
mm <- merge(TAB1[, c("set", "h", "J", "method", "rel_mae")], TAB[, c("set", "h", "J", "method", "rel_mae")], by = c("set", "h", "J", "method"), suffixes = c("_f", "_s")); dm_ <- abs(mm$rel_mae_f - mm$rel_mae_s); z <- mm[which.max(dm_), ]; yes("the largest change in an MAE ratio is also FNP at h = 0", z$set == "w0" && z$method == "fnp"); chk("MAE ratio FNP h = 0, first run", 0.946, z$rel_mae_f); chk("MAE ratio FNP h = 0, scaled", 0.927, z$rel_mae_s)
yes("the ratios of the other methods do not change", max(cd[!cm$method %in% c("np", "fnp")]) < 1e-12)
cr <- cm[!is.na(cm$dm_sq_holm_f) & ((cm$dm_sq_holm_f < 0.05) != (cm$dm_sq_holm_s < 0.05) | (cm$dm_ab_holm_f < 0.05) != (cm$dm_ab_holm_s < 0.05)), ]
yes("one adjusted comparison crosses 5 percent, FNP with O3 and weather at h = 4", nrow(cr) == 1L && cr$set == "wx" && cr$h == 4L && cr$method == "fnp"); chk("FNP wx h4, first run", 1.080, cr$rel_rmse_f); chk("FNP wx h4, scaled", 1.067, cr$rel_rmse_s)
yes("significant under both losses on the first run, under neither after scaling", cr$dm_sq_holm_f < 0.05 && cr$dm_ab_holm_f < 0.05 && cr$dm_sq_holm_s > 0.05 && cr$dm_ab_holm_s > 0.05)
rk0 <- function(T_) { z <- T_[T_$set == "w0" & T_$h == 0L, ]; paste(z$method[order(z$rel_rmse)], collapse = " ") }; yes("the ranking at h = 0 is the same in both versions", rk0(TAB1) == rk0(TAB))
## ------------------------------------------------------------------ past weather
cat("\nPast weather\n")
chk("KN0 wx h1", 0.952, rel("wx", 1L, "kn0")); chk("LF wx h1", 0.956, rel("wx", 1L, "lf")); chk("NL wx h1", 0.966, rel("wx", 1L, "nl")); chk("KN wx h1", 0.979, rel("wx", 1L, "kn")); chk("adjusted p KN vs seasonal, wx h1, squared", 0.023, holm("wx", 1L, "seasonal"))
chk("KN0 full h1", 0.961, rel("full", 1L, "kn0")); chk("LF full h1", 0.965, rel("full", 1L, "lf")); chk("NL full h1", 0.992, rel("full", 1L, "nl")); chk("KN full h1", 0.985, rel("full", 1L, "kn")); chk("FNP full h1", 1.020, rel("full", 1L, "fnp"))
useR <- c("lf", "nl", "np", "krr", "fnp", "kn", "kn0"); wr <- function(a, b, h, m) rmse(EE(a, h)[[m]]) / rmse(EE(b, h)[[m]]); wp <- function(a, b, h, m, l = sq) dm(EE(a, h)[[m]], EE(b, h)[[m]], h, l)
v1 <- sapply(useR, function(m) wr("wx", "own", 1L, m)); v2 <- sapply(useR, function(m) wr("full", "all", 1L, m)); chk("lowest with to without, joins O3", 0.981, min(v1)); chk("highest, joins O3", 1.012, max(v1)); chk("lowest, joins pollutants", 0.983, min(v2)); chk("highest, joins pollutants", 1.031, max(v2))
pp <- c(sapply(useR, function(m) wp("wx", "own", 1L, m)), sapply(useR, function(m) wp("full", "all", 1L, m)), sapply(useR, function(m) wp("wx", "own", 1L, m, abs)), sapply(useR, function(m) wp("full", "all", 1L, m, abs))); yes("no unadjusted p below 0.09 in these comparisons", min(pp) > 0.09)
chk("rise NL h2", 2.9, 100 * (wr("wx", "own", 2L, "nl") - 1), 1); chk("rise KN0 h2", 2.3, 100 * (wr("wx", "own", 2L, "kn0") - 1), 1); chk("rise FNP h2", 5.6, 100 * (wr("wx", "own", 2L, "fnp") - 1), 1); chk("rise FNP h4", 6.0, 100 * (wr("wx", "own", 4L, "fnp") - 1), 1)
chk("p NL h2", 0.043, wp("wx", "own", 2L, "nl")); chk("p KN0 h2", 0.028, wp("wx", "own", 2L, "kn0")); chk("p FNP h2", 0.024, wp("wx", "own", 2L, "fnp")); chk("p FNP h4", 0.026, wp("wx", "own", 4L, "fnp"))
yes("KN is unaffected at h2 and h4", abs(wr("wx", "own", 2L, "kn") - 1) < 0.002 && abs(wr("wx", "own", 4L, "kn") - 1) < 0.002)
Xw <- season_design(B$wk_end - 3L, B$wk_end[1L] - 3L); ya <- residuals(lm(B$y ~ Xw - 1)); nwk <- length(ya); wka <- function(v) { w <- vapply(seq_along(B$wk_end), function(i) mean(B$lx[(B$end_pos[i] - 6L):B$end_pos[i], v]), 0); residuals(lm(w ~ Xw - 1)) }
nx <- function(v) cor(wka(v)[-nwk], ya[-1L]); chk("humidity with ozone one week later", -0.25, nx("rh"), 2); chk("solar radiation with ozone one week later", 0.24, nx("srad"), 2); chk("ozone with ozone one week later", 0.28, nx("o3"), 2)
## ------------------------------------------------------------------ the rule
cat("\nThe rule\n")
fsd <- function(set, h, me) { r <- G(set, h)$r; sd((r$forecast - r$seasonal_mean)[r$method == me]) }
for (z in list(list("own", 0.032, 0.055, 0.063), list("all", 0.015, 0.054, 0.075), list("wx", 0.030, 0.081, 0.100))) { chk(paste("sd anomaly KN", z[[1]]), z[[2]], fsd(z[[1]], 1L, "kn")); chk(paste("sd anomaly KN0", z[[1]]), z[[3]], fsd(z[[1]], 1L, "kn0")); chk(paste("sd anomaly NL", z[[1]]), z[[4]], fsd(z[[1]], 1L, "nl")) }
r <- G("own", 1L)$r; chk("sd realised anomaly", 0.247, sd((r$actual - r$seasonal_mean)[r$method == "kn"]))
top <- function(set, h) mean(vapply(G(set, h)$kn, function(k) k$lam2 == 1e3, TRUE))
for (z in list(list("own", 1L, 0.30), list("all", 1L, 0.36), list("own", 2L, 0.55), list("all", 2L, 0.74), list("own", 4L, 0.93), list("all", 4L, 0.81))) chk(paste("lambda2 at top", z[[1]], z[[2]]), z[[3]], top(z[[1]], z[[2]]), 2)
chk("p KN0 vs NL own", 0.41, P_("own", 1L, "kn0", "nl"), 2); chk("p KN0 vs NL all", 0.74, P_("all", 1L, "kn0", "nl"), 2); chk("p KN0 vs NL wx", 0.33, P_("wx", 1L, "kn0", "nl"), 2)
## ------------------------------------------------------------------ robustness
cat("\nRobustness\n")
dts <- function(E) B$wk_end[E$target_week]; rk <- function(E, me, keep) rmse(E[[me]][keep]) / rmse(E$seasonal[keep])
mv <- max(unlist(lapply(c("own", "all", "wx"), function(s) { E <- EE(s, 1L); ex <- format(dts(E), "%Y") != "2020"; sapply(c("nl", "kn", "kn0"), function(m) abs(rk(E, m, rep(TRUE, nrow(E))) - rk(E, m, ex))) }))); yes("excluding 2020 moves the ratios by less than 0.01", mv < 0.01)
E <- EE("all", 1L); su <- as.numeric(format(dts(E), "%m")) %in% 5:9
for (z in list(list("kn", 0.989, 0.987), list("nl", 0.957, 0.981), list("kn0", 0.968, 0.961))) { chk(paste(z[[1]], "May to September, pollutants"), z[[2]], rk(E, z[[1]], su)); chk(paste(z[[1]], "October to April, pollutants"), z[[3]], rk(E, z[[1]], !su)) }
chk("KN own J27", 0.992, rel("own", 1L, "kn", 27L)); chk("KN all J27", 0.983, rel("all", 1L, "kn", 27L)); chk("KN0 own J27", 0.970, rel("own", 1L, "kn0", 27L)); chk("KN0 all J27", 0.964, rel("all", 1L, "kn0", 27L)); chk("NL own J27", 0.957, rel("own", 1L, "nl", 27L)); chk("NL all J27", 0.964, rel("all", 1L, "nl", 27L))
Bl <- function(set, h, a, b, l = sq) { E <- EE(set, h); nw(l(E[[a]]) - l(E[[b]])) }
chk("Bartlett, KN vs NL, own", 0.029, Bl("own", 1L, "kn", "nl")); chk("Bartlett, KN vs KN0, own", 0.034, Bl("own", 1L, "kn", "kn0")); chk("Bartlett, KN vs KN0, all", 0.037, Bl("all", 1L, "kn", "kn0"))
LG <- readLines(file.path(base, "logs", "check_robust_tests_weather_26_11_05.txt")); lg <- function(pat, col) { l <- LG[grepl(pat, LG)][1L]; as.numeric(strsplit(trimws(sub(".*\\|\\s*", "", sub("\\|[^|]*$", "", l))), "\\s+")[[1]][col]) }
chk("block bootstrap, KN vs NL, own", 0.035, lg("^own +1 +kn +nl", 3L)); chk("block bootstrap, KN vs KN0, own", 0.034, lg("^own +1 +kn +kn0", 3L)); chk("block bootstrap, KN vs KN0, all", 0.046, lg("^all +1 +kn +kn0", 3L))
chk("KN met the tolerance at every origin", 1, min(TU$conv), 0)
yes("every KN fit is recorded as converged in the raw files", all(unlist(lapply(RR, function(x) vapply(x$kn, function(k) isTRUE(k$conv), TRUE)))))
sec <- function(set, me) mean(TAB$seconds[TAB$set == set & TAB$J == 55L & TAB$method == me])
chk("KN seconds N = 1", 0.7, sec("own", "kn"), 1); chk("KN seconds N = 3", 2.2, sec("all", "kn"), 1); chk("KN seconds N = 5", 3.9, sec("wx", "kn"), 1); chk("KN seconds N = 7", 5.7, sec("full", "kn"), 1); chk("FNP seconds N = 1", 7, sec("own", "fnp"), 0); chk("FNP seconds N = 3", 28, sec("all", "fnp"), 0); chk("FNP seconds N = 5", 53, sec("wx", "fnp"), 0); chk("FNP seconds N = 7", 81, sec("full", "fnp"), 0)
yes("the filter replaced no forecast and no forecast failed", all(unlist(lapply(RR, function(x) x$r$flagged)) == FALSE) && all(unlist(lapply(RR, function(x) x$r$failed)) == FALSE))
## ------------------------------------------------------------------ fitted components
cat("\nFitted components at h = 1, pollutants\n")
Z <- seq(-3, 3, by = 0.1); use2 <- abs(Z) <= 2; A <- G("all", 1L); chk("origins in the figures", 338, length(A$kn), 0)
s06 <- function(x, wh, i) median(vapply(x[[wh]], function(k) sum(k$beta[[i]][1:7]), 0)); ml <- function(x, wh, i) median(vapply(x[[wh]], function(k) sum(k$beta[[i]] * (seq_along(k$beta[[i]]) - 1L)), 0))
amp <- function(x, wh, i) median(vapply(x[[wh]], function(k) { v <- k$phi[[i]][use2] * k$sy; max(v) - min(v) }, 0)); md <- function(x, wh, i) { P <- do.call(rbind, lapply(x[[wh]], function(k) { v <- k$phi[[i]] * k$sy; v - v[Z == 0] })); apply(P, 2, median) }
at <- function(v, q) v[match(q, round(Z, 1))]
chk("share lags 0 to 6, O3", 0.86, s06(A, "kn", 1L), 2); chk("share lags 0 to 6, PM2.5", 0.53, s06(A, "kn", 3L), 2); chk("mean lag O3", 3.2, ml(A, "kn", 1L), 1); chk("mean lag PM2.5", 8.5, ml(A, "kn", 3L), 1); chk("mean lag NO2", 21, ml(A, "kn", 2L), 0)
for (i in 1:3) { chk(paste("range KN", A$sets[i]), c(0.005, 0.002, 0.005)[i], amp(A, "kn", i)); chk(paste("range KN0", A$sets[i]), c(0.053, 0.028, 0.037)[i], amp(A, "kn0", i)) }
m1 <- md(A, "kn", 1L); m2 <- md(A, "kn", 2L); m3 <- md(A, "kn", 3L)
yes("O3 function rises from -2 to +1 sd and flattens above", at(m1, 1) > at(m1, 0) && at(m1, 0) > at(m1, -2) && abs(at(m1, 2) - at(m1, 1)) < 0.5 * abs(at(m1, 1) - at(m1, 0)))
yes("PM2.5 function is highest after low values and flat above zero", at(m3, -2) > 0.003 && max(abs(m3[Z >= 0 & abs(Z) <= 2.5])) < 0.0005); yes("NO2 function is close to zero", max(abs(m2[abs(Z) <= 2.5])) < 0.0005)
cat("\nPrediction given the weather of the target week\n")
W0 <- G("w0", 0L); M <- list(kn0 = c(0.888, 0.871), kn = c(0.907, 0.906), krr = c(0.921, 0.916), nl = c(0.924, 0.910), lf = c(0.925, 0.908), np = c(0.933, 0.926), fnp = c(0.937, 0.927))
for (m in names(M)) { chk(paste("RMSE ratio", m), M[[m]][1L], rel("w0", 0L, m)); chk(paste("MAE ratio", m), M[[m]][2L], relm("w0", 0L, m)) }
chk("abstract: fall for KN", 9, fall("w0", 0L, "kn"), 0); chk("abstract: fall for KN0", 11, fall("w0", 0L, "kn0"), 0); chk("abstract: fall for LF", 8, fall("w0", 0L, "lf"), 0)
for (l in list(sq, abs)) yes("KN significantly more accurate than seasonal and AR(1) after adjustment", holm("w0", 0L, "seasonal", l) < 0.05 && holm("w0", 0L, "ar1", l) < 0.05 && rel("w0", 0L, "kn") < rel("w0", 0L, "ar1"))
yes("KN not significantly different from the others after adjustment, both losses", all(unlist(lapply(list(sq, abs), function(l) sapply(c("lf", "nl", "np", "krr", "fnp", "kn0"), function(m) holm("w0", 0L, m, l)))) > 0.05))
chk("p KN0 vs LF squared", 0.023, P_("w0", 0L, "kn0", "lf")); chk("p KN0 vs NL squared", 0.013, P_("w0", 0L, "kn0", "nl")); chk("p KN0 vs KRR squared", 0.050, P_("w0", 0L, "kn0", "krr"))
chk("p KN0 vs LF absolute", 0.057, P_("w0", 0L, "kn0", "lf", abs)); chk("p KN0 vs NL absolute", 0.045, P_("w0", 0L, "kn0", "nl", abs)); chk("p KN0 vs KRR absolute", 0.031, P_("w0", 0L, "kn0", "krr", abs))
chk("Bartlett KN0 vs LF squared", 0.061, Bl("w0", 0L, "kn0", "lf")); chk("Bartlett KN0 vs NL squared", 0.026, Bl("w0", 0L, "kn0", "nl")); chk("Bartlett KN0 vs KRR squared", 0.062, Bl("w0", 0L, "kn0", "krr"))
chk("Bartlett KN0 vs LF absolute", 0.081, Bl("w0", 0L, "kn0", "lf", abs)); chk("Bartlett KN0 vs NL absolute", 0.046, Bl("w0", 0L, "kn0", "nl", abs)); chk("Bartlett KN0 vs KRR absolute", 0.034, Bl("w0", 0L, "kn0", "krr", abs))
chk("p KN vs LF squared", 0.27, P_("w0", 0L, "kn", "lf"), 2)
E <- EE("w0", 0L); su <- as.numeric(format(dts(E), "%m")) %in% 5:9; ex <- format(dts(E), "%Y") != "2020"
for (z in list(list("kn0", 0.808, 0.969, 0.867), list("lf", 0.830, 1.021, 0.918), list("np", 0.838, 1.029, NA), list("nl", 0.848, 1.003, 0.916), list("fnp", 0.834, 1.041, NA), list("kn", 0.863, 0.955, 0.886), list("krr", 0.864, 0.981, NA))) { chk(paste(z[[1]], "May to September, same week"), z[[2]], rk(E, z[[1]], su)); chk(paste(z[[1]], "October to April, same week"), z[[3]], rk(E, z[[1]], !su)); if (!is.na(z[[4]])) chk(paste(z[[1]], "without 2020, same week"), z[[4]], rk(E, z[[1]], ex)) }
yes("KN, KN0 and KRR are the only methods below the benchmark in the cold months, of those using regressors", all(sapply(c("kn", "kn0", "krr"), function(m) rk(E, m, !su) < 1)) && all(sapply(c("lf", "np", "nl", "fnp"), function(m) rk(E, m, !su) > 1)))
yes("KN and KRR gain the least in the warm months", all(sapply(c("kn0", "lf", "np", "nl", "fnp"), function(m) rk(E, m, su) < min(rk(E, "kn", su), rk(E, "krr", su)))))
chk("share of the variance of the anomaly explained by KN0", 0.21, 1 - rel("w0", 0L, "kn0")^2, 2)
ee <- E$kn; ack <- acf(ee, lag.max = 2L, plot = FALSE)$acf[-1L]; chk("error autocorrelation lag 1", 0.18, ack[1L], 2); chk("error autocorrelation lag 2", 0.15, ack[2L], 2); chk("error skewness", -0.12, mean((ee - mean(ee))^3) / sd(ee)^3, 2); chk("error excess kurtosis", 0.25, mean((ee - mean(ee))^4) / sd(ee)^4 - 3, 2)
chk("lambda2 at the top, same week", 0, top("w0", 0L), 3); tb <- function(x, wh) prop.table(table(vapply(x[[wh]], function(k) k$lam2, 0)))
yes("the rule moves lambda2 mainly from 1 to 10 at h = 0", names(which.max(tb(W0, "kn0"))) == "1" && names(which.max(tb(W0, "kn"))) == "10")
a0 <- tb(A, "kn0"); a1 <- tb(A, "kn"); yes("at h = 1 with the pollutants, KN0 has lambda2 mainly at 1 and 10, KN spread over 10, 100, 1000", sum(a0[c("1", "10")]) > 0.95 && all(a1[c("10", "100", "1000")] > 0.3))
i_ <- match(c("tmax", "rh", "wind", "srad"), W0$sets); s_ <- c(0.85, 0.48, 0.85, 0.67); l_ <- c(3.8, 7.6, 3.7, 5.3); ak <- c(0.050, 0.043, 0.030, 0.056); ak0 <- c(0.097, 0.058, 0.099, 0.145)
for (j in 1:4) { chk(paste("share lags 0 to 6", W0$sets[i_[j]]), s_[j], s06(W0, "kn", i_[j]), 2); chk(paste("mean lag", W0$sets[i_[j]]), l_[j], ml(W0, "kn", i_[j]), 1); chk(paste("range KN", W0$sets[i_[j]]), ak[j], amp(W0, "kn", i_[j])); chk(paste("range KN0", W0$sets[i_[j]]), ak0[j], amp(W0, "kn0", i_[j])) }
mt <- md(W0, "kn", i_[1L]); mh <- md(W0, "kn", i_[2L]); mw <- md(W0, "kn", i_[3L]); ms <- md(W0, "kn", i_[4L])
yes("temperature rises from one sd below its mean", all(diff(mt[Z >= -1 & Z <= 2]) > 0) || at(mt, 2) > at(mt, 1) && at(mt, 1) > at(mt, 0) && at(mt, 0) > at(mt, -1)); yes("humidity falls over the same range", at(mh, -1) > at(mh, 0) && at(mh, 0) > at(mh, 1) && at(mh, 1) > at(mh, 2))
yes("wind is highest near its mean", abs(Z[which.max(mw)]) <= 0.5); chk("wind two sd below, about 0.025 lower", 0.024, -at(mw, -2)); chk("wind two sd above, about 0.025 lower", 0.025, -at(mw, 2)); yes("solar rises up to about one sd and then falls", Z[which.max(ms)] >= 0.5 && Z[which.max(ms)] <= 1.2 && at(ms, 2) < max(ms))
## ------------------------------------------------------------------ Section S6
cat("\nSection S6\n")
yes("J = 27: no method significantly more accurate than KN", bet("own", 1L, sq, 27L) + bet("all", 1L, sq, 27L) + bet("own", 1L, abs, 27L) + bet("all", 1L, abs, 27L) == 0L)
tv <- function(set, h, col, J = 55L) TU[[col]][TU$set == set & TU$h == h & TU$J == J]
chk("lambda2 top h1, lowest", 0.30, min(tv("own", 1L, "lam2_top"), tv("all", 1L, "lam2_top"), tv("wx", 1L, "lam2_top"), tv("full", 1L, "lam2_top")), 2); chk("lambda2 top h1, highest", 0.38, max(tv("own", 1L, "lam2_top"), tv("all", 1L, "lam2_top"), tv("wx", 1L, "lam2_top"), tv("full", 1L, "lam2_top")), 2)
chk("lambda2 top h4, lowest", 0.81, min(tv("own", 4L, "lam2_top"), tv("all", 4L, "lam2_top"), tv("wx", 4L, "lam2_top")), 2); chk("lambda2 top h4, highest", 0.93, max(tv("own", 4L, "lam2_top"), tv("all", 4L, "lam2_top"), tv("wx", 4L, "lam2_top")), 2)
chk("c = 1 at h2, own", 0.55, tv("own", 2L, "hm1"), 2); chk("c = 1 at h2, all", 0.60, tv("all", 2L, "hm1"), 2); chk("c = 1 at h = 0", 0.60, tv("w0", 0L, "hm1"), 2); chk("c = 4 at h4, own", 0.63, tv("own", 4L, "hm4"), 2); chk("c = 4 at h4, all", 0.70, tv("all", 4L, "hm4"), 2); chk("c = 4 at h4, wx", 0.70, tv("wx", 4L, "hm4"), 2); chk("c = 2 at h1, wx", 0.59, tv("wx", 1L, "hm2"), 2); chk("c = 2 at h1, full", 0.62, tv("full", 1L, "hm2"), 2)
## ------------------------------------------------------------------ Section S7 and the further check of Section 5
cat("\nUnits and scale, Section S7\n")
lu <- readLines(file.path(base, "logs", "check_units_26_11_05.txt"), warn = FALSE); gu <- function(me) do.call(rbind, lapply(strsplit(trimws(grep(paste0("^ *", me, " "), lu, value = TRUE)), " +"), function(z) as.numeric(z[-1L])))
u <- gu("np"); chk("NP moves, origin 1", 0.13, u[1L, 1L], 2); chk("NP moves, origin 2", 0.081, u[2L, 1L]); chk("NP moves, origin 3", 0.061, u[3L, 1L]); yes("NP with scaling moves by less than 2e-13", max(u[, 2L]) < 2e-13)
u <- gu("fnp"); yes("FNP moves by less than 2e-11 in both cases", max(u[, 1:2]) < 2e-11); chk("FNP scaled minus first, origin 1", 0.044, u[1L, 3L]); chk("FNP scaled minus first, origin 2", -0.043, u[2L, 3L]); chk("FNP scaled minus first, origin 3", -0.14, u[3L, 3L], 2)
yes("KN, KN0, KRR and LF move by less than 1e-13", max(sapply(c("kn", "kn0", "krr", "lf"), function(m) max(gu(m)[, 1:2]))) < 1e-13); yes("NL moves by at most 2.8e-3", max(gu("nl")[, 1:2]) <= 2.8e-3)
## the ARCH cells of the simulation: FNP-MIDAS with the scaled regressor against the first run, on the same 200 replications
R7 <- read.csv(file.path(fbase, "results", "compare_fnp_arch_runs_26_11_05.csv"), stringsAsFactors = FALSE); Ra <- R7[R7$grid == "A", ]; Rc <- R7[R7$grid == "C", ]
sc_dir <- file.path(base, "results", "raw_fnp_arch_scaled_26_11_05"); fr_dir <- file.path(fbase, "results", "raw_merged_first_26_11_05")
RR7 <- lapply(R7$cell_id, function(id) {
  s <- readRDS(list.files(sc_dir, pattern = sprintf("^cell_%05d_", id), full.names = TRUE)); z <- readRDS(file.path(fr_dir, sprintf("cell_%05d_merged.rds", id)))
  fs <- s[s$method == "fnp", ]; zf <- z[z$method == "fnp", ]; zn <- z[z$method == "np", ]; fo <- zf[match(fs$rep, zf$rep), ]; np <- zn[match(fs$rep, zn$rep), ]
  same <- fs$lam1 == np$lam1; d <- fs$mae - fo$mae
  list(cell = data.frame(cell_id = id, changed = sum(!same), n = nrow(fs), rel = mean(fs$mae) / mean(fo$mae) - 1, s = mean(fs$s)),
       same = data.frame(cell_id = id, gap = abs(d[same]), it_f = fo$iters[same], it_s = fs$iters[same], df_f = fo$hm[same], df_s = fs$hm[same]))
})
RW <- do.call(rbind, lapply(RR7, `[[`, "cell")); SM <- do.call(rbind, lapply(RR7, `[[`, "same"))
yes("the comparison file agrees with the raw files", max(abs(RW$rel - R7$rel)) < 1e-12 && identical(as.integer(RW$changed), as.integer(R7$lam_changed)))
chk("cells, grid A", 12, nrow(Ra), 0); chk("cells, grid C", 81, nrow(Rc), 0); yes("200 replications per cell", all(R7$n == 200L))
chk("sd of the ARCH regressor on the training rows", 0.54, mean(RW$s), 2); chk("the penalty acted weaker by a factor of about", 3.4, 0.54^-2, 1)
lt <- readLines(file.path(base, "logs", "test_fnp_arch_scaled_26_11_05.txt"), warn = FALSE); gt <- function(pat) as.numeric(sub(".*largest gap ([0-9.e+-]+).*", "\\1", grep(pat, lt, value = TRUE, fixed = TRUE)))
yes("unit tests of the rerun: 9 passed, 0 failed", any(lt == "9 passed, 0 failed")); chk("no scaling reproduces the stored FNP rows, gap", 0, gt("reproduces the stored FNP rows"), 3); chk("no scaling reproduces the stored NP rows, gap", 0, gt("reproduces the stored NP rows"), 3)
yes("scaled fit moves by at most 4e-10 under units", gt("do not depend on units") <= 4e-10); chk("the route of the first run moves by", 0.065, gt("does depend on units"))
pc <- function(x) 100 * sum(x$lam_changed) / sum(x$n)
chk("penalty changed, percent", 26, pc(R7), 0); chk("penalty changed, grid A, percent", 37, pc(Ra), 0); chk("penalty changed, grid C, percent", 25, pc(Rc), 0)
chk("replications with the same penalty", 13735, nrow(SM), 0); chk("same penalty, gaps above 1e-6", 27, sum(SM$gap > 1e-6), 0); chk("same penalty, gaps above 1e-4", 4, sum(SM$gap > 1e-4), 0)
big <- SM[order(-SM$gap), ][1:2, ]; chk("largest gap at the same penalty", 0.036, big$gap[1]); chk("second largest gap", 0.006, big$gap[2])
yes("in these two the first run stopped after 2 and 4 iterations and the rerun reached 100", setequal(big$it_f, c(2, 4)) && all(big$it_s == 100)); chk("of these two, cases with other degrees of freedom", 1, sum(big$df_f != big$df_s), 0)
chk("largest change, grid A, percent", 0.9, 100 * max(abs(Ra$rel)), 1); chk("largest change, grid C, percent", 1.1, 100 * max(abs(Rc$rel)), 1)
chk("falls, grid A", 12, sum(Ra$rel < 0), 0); chk("falls, grid C", 79, sum(Rc$rel < 0), 0)
chk("mean fall, grid A, percent", 0.43, -100 * mean(Ra$rel), 2); chk("mean fall, grid C, percent", 0.37, -100 * mean(Rc$rel), 2); chk("largest rise, percent", 0.12, 100 * max(R7$rel), 2)
chk("significant falls, grid A", 3, sum(Ra$p_holm_grid < 0.05 & Ra$rel < 0), 0); chk("significant falls, grid C", 6, sum(Rc$p_holm_grid < 0.05 & Rc$rel < 0), 0); chk("significant rises", 0, sum(R7$p_holm_grid < 0.05 & R7$rel > 0), 0)
chk("smallest adjusted p, grid A", 0.016, min(Ra$p_holm_grid)); chk("smallest adjusted p, grid C", 0.003, min(Rc$p_holm_grid))
chk("KN lower MAE before, grid A", 7, sum(Ra$kn_lower_first), 0); chk("KN lower MAE after, grid A", 6, sum(Ra$kn_lower_scaled), 0)
chk("KN lower MAE before, grid C", 48, sum(Rc$kn_lower_first), 0); chk("KN lower MAE after, grid C", 44, sum(Rc$kn_lower_scaled), 0)
sw7 <- R7$kn_lower_first != R7$kn_lower_scaled; chk("swaps", 5, sum(sw7), 0); chk("swaps in favour of FNP", 5, sum(sw7 & !R7$kn_lower_scaled), 0); chk("largest gap in a swapped cell", 0.002, max(abs(R7$mae_kn - R7$mae_scaled)[sw7]))
chk("median beta error before, grid A", 0.93, median(Ra$beta_first), 2); chk("median beta error after, grid A", 0.91, median(Ra$beta_scaled), 2)
chk("median beta error before, grid C", 0.47, median(Rc$beta_first), 2); chk("median beta error after, grid C", 0.43, median(Rc$beta_scaled), 2)
chk("KN lower beta error before, grid C", 62, sum(Rc$beta_kn < Rc$beta_first), 0); chk("KN lower beta error after, grid C", 50, sum(Rc$beta_kn < Rc$beta_scaled), 0)
chk("median phi MSE before, grid A", 0.101, median(Ra$phi_first)); chk("median phi MSE after, grid A", 0.099, median(Ra$phi_scaled)); chk("median phi MSE before, grid C", 0.043, median(Rc$phi_first)); chk("median phi MSE after, grid C", 0.042, median(Rc$phi_scaled))
chk("NP on the scaled regressor: largest change, percent", 0.4, 100 * max(abs(R7$np_rel)), 1); yes("NP on the scaled regressor: no change significant after Holm", min(R7$np_p_holm) >= 0.05)
vv <- function(f) { P <- read.csv(f, stringsAsFactors = FALSE); P$v <- ifelse(P$p_holm >= 0.05, "n", ifelse(P$diff < 0, "b", "w")); P }
P1 <- vv(file.path(fbase, "results", "summary_first_26_11_05", "pairwise_kn_26_11_04.csv")); P2 <- vv(file.path(fbase, "results", "summary_final_26_11_05", "pairwise_kn_26_11_04.csv"))
Mv <- merge(P1[, c("cell_id", "benchmark", "grid", "phi", "v", "dm_p_holm")], P2[, c("cell_id", "benchmark", "v", "dm_p_holm")], by = c("cell_id", "benchmark"), suffixes = c("_f", "_s")); chg <- Mv[Mv$v_f != Mv$v_s, ]
chk("verdicts that change", 7, nrow(chg), 0); yes("all in grid C, against FNP, in ARCH cells", all(chg$grid == "C" & chg$benchmark == "fnp" & chg$cell_id %in% R7$cell_id))
chk("phi2 wins that become insignificant", 5, sum(chg$phi == 2 & chg$v_f == "b" & chg$v_s == "n"), 0); chk("phi3 wins that become insignificant", 1, sum(chg$phi == 3 & chg$v_f == "b" & chg$v_s == "n"), 0)
chk("phi1 insignificant differences that become losses", 1, sum(chg$phi == 1 & chg$v_f == "n" & chg$v_s == "w"), 0); yes("no Diebold-Mariano verdict changes", all((Mv$dm_p_holm_f < 0.05) == (Mv$dm_p_holm_s < 0.05)))
## the i.i.d. and AR cells with FNP-MIDAS, first 100 replications
Q7 <- read.csv(file.path(base, "results", "check_np_penalty_change_26_11_05.csv"), stringsAsFactors = FALSE)
chk("i.i.d. and AR cells", 222, nrow(Q7), 0); yes("100 replications per cell", all(Q7$n == 100L)); chk("replications with another penalty", 238, sum(Q7$changed), 0); chk("of all replications", 22200, sum(Q7$n), 0)
chk("share, percent", 1.1, 100 * sum(Q7$changed) / sum(Q7$n), 1); chk("largest change in a cell, percent", 0.4, 100 * max(abs(Q7$rel)), 1); chk("mean absolute change, percent", 0.03, 100 * mean(abs(Q7$rel)), 2)
yes("KN and FNP keep their order by MAE in every cell", all((Q7$mae_first < Q7$mae_kn) == (Q7$mae_scaled < Q7$mae_kn)))
lq <- readLines(file.path(base, "logs", "check_np_penalty_change_26_11_05.txt"), warn = FALSE); i1 <- grep("^1 0\\.", lq); i3 <- grep("^3 [01]\\.", lq)
q1 <- as.numeric(strsplit(trimws(lq[i1[length(i1)]]), " +")[[1]][-1]); q3 <- as.numeric(strsplit(trimws(lq[i3[length(i3)]]), " +")[[1]][-1])
chk("i.i.d. sd, 1 percent point", 0.925, q1[1]); chk("i.i.d. sd, 99 percent point", 1.076, q1[3]); chk("AR sd, 1 percent point", 0.938, q3[1]); chk("AR sd, 99 percent point", 1.100, q3[3])
## the check on the first 30 replications of the first run, quoted at the start of the paragraph
Ca <- read.csv(file.path(base, "results", "check_fnp_arch_scale_26_11_05.csv")); Cc <- read.csv(file.path(base, "results", "check_fnp_arch_scale_gridC_26_11_05.csv")); rl <- function(x) x$mae_scaled / x$mae_first - 1
yes("30 replications per cell in that check", all(c(Ca$n, Cc$n) == 30L)); chk("check on 30 replications: largest change over the 93 cells, percent", 2.1, 100 * max(abs(c(rl(Ca), rl(Cc)))), 1)
cat(sprintf("\n%d values agree, %d differ\n", n_ok, n_bad))
