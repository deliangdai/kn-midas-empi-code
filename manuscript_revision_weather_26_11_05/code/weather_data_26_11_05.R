# Reads the downloaded weather files. Sourced by the checks and by the run script.
#
# load_power(path): NASA POWER daily data for the Beijing grid cell, returned on a calendar, with -99 set to NA.
# load_gsod(dir):   NOAA Global Summary of the Day for station 54511099999, Beijing Capital International Airport, in metric units,
#                   used only to check the NASA data against a station.
load_power <- function(path) {
  raw <- readLines(path, warn = FALSE)
  end <- grep("^-END HEADER-", raw)
  stopifnot(length(end) == 1L)
  d <- read.csv(text = raw[(end + 1L):length(raw)], stringsAsFactors = FALSE)
  stopifnot(identical(names(d), c("YEAR", "DOY", "T2M_MAX", "RH2M", "WS2M", "ALLSKY_SFC_SW_DWN")))
  d$date <- as.Date(paste(d$YEAR, d$DOY), "%Y %j")
  stopifnot(!anyDuplicated(d$date), !is.unsorted(d$date), all(diff(d$date) == 1L))
  for (v in c("T2M_MAX", "RH2M", "WS2M", "ALLSKY_SFC_SW_DWN")) d[[v]][d[[v]] <= -99] <- NA_real_
  data.frame(date = d$date, tmax = d$T2M_MAX, rh = d$RH2M, wind = d$WS2M, srad = d$ALLSKY_SFC_SW_DWN)
}
load_gsod <- function(dir) {
  fs <- sort(list.files(dir, pattern = "^gsod_54511099999_[0-9]{4}_.*csv$", full.names = TRUE))
  d <- do.call(rbind, lapply(fs, function(f) read.csv(f, stringsAsFactors = FALSE, strip.white = TRUE)[, c("DATE", "NAME", "LATITUDE", "LONGITUDE", "TEMP", "DEWP", "WDSP", "MAX")]))
  d$date <- as.Date(d$DATE)
  f2c <- function(v) (v - 32) * 5 / 9
  temp <- ifelse(d$TEMP > 9000, NA, f2c(d$TEMP)); dewp <- ifelse(d$DEWP > 9000, NA, f2c(d$DEWP))
  magnus <- function(tc) exp(17.625 * tc / (243.04 + tc))
  data.frame(date = d$date, name = d$NAME, lat = d$LATITUDE, lon = d$LONGITUDE,
             tmax = ifelse(d$MAX > 9000, NA, f2c(d$MAX)), rh = 100 * magnus(dewp) / magnus(temp), wind = ifelse(d$WDSP > 900, NA, d$WDSP * 0.514444))
}
