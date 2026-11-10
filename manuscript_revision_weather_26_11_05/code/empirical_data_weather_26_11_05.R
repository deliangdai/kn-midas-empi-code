# Data for the Beijing application with corrected dates and with weather.
#
# In beijing-air-quality.csv the PM2.5 column carries the true date, while O3, NO2, PM10, SO2 and CO are labelled one day before the true
# date. See check_date_alignment_26_11_05.R for the evidence. So the value of O3 or NO2 labelled d belongs to day d + 1. Everything else
# is as in load_beijing of empirical_data_26_11_05.R: a complete calendar in time order, the last observation carried forward over gaps
# so that nothing uses later data, and the log of the weekly mean of the observed daily O3 values as the response, for weeks that run
# from Monday to Sunday in true dates. Weather comes from NASA POWER and has no missing values. It enters in its own units, with no log.
#
# With shift = c(o3 = 0L, no2 = 0L, pm25 = 0L) the pollutant part reproduces load_beijing exactly, which the unit tests check.
load_beijing_aligned <- function(path, power_path = NULL, shift = c(o3 = 1L, no2 = 1L, pm25 = 0L)) {
  b <- read.csv(path, strip.white = TRUE, na.strings = c("", "NA"), stringsAsFactors = FALSE)
  b$date <- as.Date(b$date, "%Y/%m/%d")
  stopifnot(!anyDuplicated(b$date))
  pol <- c("o3", "no2", "pm25")
  first <- as.Date("2014-01-06"); last <- as.Date("2025-09-28")
  stopifnot(format(first, "%u") == "1", format(last, "%u") == "7")
  d <- data.frame(date = seq(first - 60L, last, by = 1L))
  for (v in pol) d[[v]] <- b[[v]][match(d$date, b$date + shift[[v]])]
  d <- d[d$date >= min(b$date), ]
  # start on the first day with all three series observed, which leaves the carried-forward rule well defined
  d <- d[which(complete.cases(d[, pol]))[1L]:nrow(d), ]
  miss <- colSums(is.na(d[, pol]))
  zero <- colSums(d[, pol] <= 0, na.rm = TRUE)
  locf <- function(v) { for (i in seq_along(v)[-1L]) if (is.na(v[i])) v[i] <- v[i - 1L]; v }
  raw <- d[, pol]
  filled <- as.data.frame(lapply(raw, locf))
  stopifnot(!anyNA(filled))
  lx <- log(pmax(as.matrix(filled), 1))
  if (!is.null(power_path)) {
    W <- load_power(power_path)
    m <- match(d$date, W$date)
    stopifnot(!anyNA(m))
    lx <- cbind(lx, as.matrix(W[m, c("tmax", "rh", "wind", "srad")]))
    stopifnot(!anyNA(lx))
  }
  wk_end <- seq(first + 6L, last, by = 7L)
  end_pos <- match(wk_end, d$date); stopifnot(!anyNA(end_pos))
  ndays <- integer(length(wk_end)); y <- numeric(length(wk_end))
  for (w in seq_along(wk_end)) {
    v <- raw$o3[(end_pos[w] - 6L):end_pos[w]]
    ndays[w] <- sum(!is.na(v))
    y[w] <- if (ndays[w] >= 4L) log(max(mean(v, na.rm = TRUE), 1)) else NA_real_
  }
  # a week with too few observed days takes the mean of the carried-forward values, so that no target is lost
  for (w in which(is.na(y))) y[w] <- log(max(mean(filled$o3[(end_pos[w] - 6L):end_pos[w]]), 1))
  list(date = d$date, lx = lx, raw = raw, wk_end = wk_end, end_pos = end_pos, y = y, ndays = ndays, missing = miss, nonpositive = zero)
}
