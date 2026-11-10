# Data for the Beijing application. Reads the authors' daily file, puts it on a complete calendar in time order,
# carries the last observation forward over gaps (so nothing uses later data), and builds the weekly response.
#
# Weeks run from Monday to Sunday. The first week starts on 6 January 2014 and the last ends on 28 September 2025.
# y_w is the log of the mean of the observed daily O3 values in week w. The daily regressors are logs of the daily values.
load_beijing <- function(path) {
  b <- read.csv(path, strip.white = TRUE, na.strings = c("", "NA"), stringsAsFactors = FALSE)
  b$date <- as.Date(b$date, "%Y/%m/%d")
  stopifnot(!anyDuplicated(b$date))
  b <- b[order(b$date), c("date", "o3", "no2", "pm25")]
  first <- as.Date("2014-01-06"); last <- as.Date("2025-09-28")
  stopifnot(format(first, "%u") == "1", format(last, "%u") == "7")
  cal <- data.frame(date = seq(first - 60L, last, by = 1L))
  d <- merge(cal, b, by = "date", all.x = TRUE)
  d <- d[d$date >= min(b$date), ]
  # start on the first day with all three series observed, which leaves the carried-forward rule well defined
  d <- d[which(complete.cases(d[, c("o3", "no2", "pm25")]))[1L]:nrow(d), ]
  miss <- colSums(is.na(d[, c("o3", "no2", "pm25")]))
  zero <- colSums(d[, c("o3", "no2", "pm25")] <= 0, na.rm = TRUE)
  locf <- function(v) { for (i in seq_along(v)[-1L]) if (is.na(v[i])) v[i] <- v[i - 1L]; v }
  raw <- d[, c("o3", "no2", "pm25")]
  filled <- as.data.frame(lapply(raw, locf))
  stopifnot(!anyNA(filled))
  lx <- log(pmax(as.matrix(filled), 1))
  # weekly response from the observed values only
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

# Seasonal mean used for all methods: linear trend and two annual harmonics, fitted on past data only.
season_design <- function(dates, origin0) {
  tt <- as.numeric(dates - origin0) / 365.25
  doy <- as.numeric(format(dates, "%j"))
  cbind(1, tt, cos(2 * pi * doy / 365.25), sin(2 * pi * doy / 365.25), cos(4 * pi * doy / 365.25), sin(4 * pi * doy / 365.25))
}
