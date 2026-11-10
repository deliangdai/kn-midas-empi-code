# Robustness of the Diebold-Mariano comparisons quoted in Section 6. Added after the results were seen.
# The pre-specified statistic has h - 1 autocovariances, so none at h <= 1. Here the same comparisons get a Bartlett long-run variance with
# 4 lags, and a circular block bootstrap of the mean loss difference with blocks of 8 weeks. Usage: Rscript check_robust_tests_weather_26_11_05.R
args <- commandArgs(FALSE)
this <- dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
base <- dirname(this); root <- dirname(base)
raw <- file.path(base, "results", "raw_empirical_weather_26_11_05")
FIRST <- 275L
errs <- function(set, h, J = 55L) {
  z <- readRDS(file.path(raw, sprintf("emp_%s_h%d_J%d.rds", set, h, J)))
  r <- do.call(rbind, lapply(z$answers, `[[`, "res"))
  z2 <- readRDS(file.path(base, "results", "raw_np_fnp_scaled_26_11_05", sprintf("emp_%s_h%d_J%d.rds", set, h, J))); r2 <- do.call(rbind, lapply(z2$answers, `[[`, "res"))
  r <- rbind(r[!r$method %in% c("np", "fnp"), ], r2[r2$method %in% c("np", "fnp"), ])
  r <- r[r$target_week >= FIRST, ]; r$e <- r$forecast - r$actual
  E <- reshape(r[, c("target_week", "method", "e")], idvar = "target_week", timevar = "method", direction = "wide"); names(E) <- sub("e.", "", names(E), fixed = TRUE)
  E[order(E$target_week), ]
}
dm0 <- function(d, h) { n <- length(d); dc <- d - mean(d); g <- vapply(0:(h - 1L), function(k) sum(dc[(k + 1L):n] * dc[1L:(n - k)]) / n, 0); v <- g[1L] + if (h > 1L) 2 * sum(g[-1L]) else 0; if (v <= 0) v <- g[1L]; st <- mean(d) / sqrt(v / n) * sqrt((n + 1 - 2 * h + h * (h - 1) / n) / n); 2 * pt(-abs(st), n - 1L) }
nw <- function(d, L = 4L) { n <- length(d); dc <- d - mean(d); v <- sum(dc^2) / n; for (k in 1:L) v <- v + 2 * (1 - k / (L + 1)) * sum(dc[(k + 1L):n] * dc[1L:(n - k)]) / n; 2 * pt(-abs(mean(d) / sqrt(v / n)), n - 1L) }
cbb <- function(d, b = 8L, B = 9999L) { n <- length(d); dc <- d - mean(d); k <- ceiling(n / b); m <- vapply(seq_len(B), function(i) { s <- sample.int(n, k, TRUE); idx <- (as.vector(outer(s, 0:(b - 1L), "+")) - 1L) %% n + 1L; mean(dc[idx][1:n]) }, 0); (1 + sum(abs(m) >= abs(mean(d)))) / (B + 1) }
set.seed(20261105L)
sq <- function(z) z^2
L <- list(list("own", 1L, "kn", "seasonal"), list("own", 1L, "kn", "nl"), list("own", 1L, "kn", "kn0"), list("all", 1L, "kn", "seasonal"), list("all", 1L, "kn", "nl"), list("all", 1L, "kn", "kn0"),
          list("wx", 1L, "kn", "seasonal"), list("wx", 1L, "kn", "kn0"), list("all", 4L, "kn", "fnp"), list("wx", 4L, "kn", "fnp"),
          list("w0", 0L, "kn", "seasonal"), list("w0", 0L, "kn", "ar1"), list("w0", 0L, "kn", "lf"), list("w0", 0L, "kn", "nl"), list("w0", 0L, "kn", "kn0"), list("w0", 0L, "kn0", "lf"), list("w0", 0L, "kn0", "nl"), list("w0", 0L, "kn0", "krr"), list("w0", 0L, "kn0", "seasonal"))
cat(sprintf("%-5s %-2s %-5s %-9s | squared: stated  Bartlett  block | absolute: stated  Bartlett  block\n", "set", "h", "a", "b"))
for (z in L) {
  E <- errs(z[[1]], z[[2]]); a <- E[[z[[3]]]]; b <- E[[z[[4]]]]; h <- max(z[[2]], 1L)
  ds <- a^2 - b^2; da <- abs(a) - abs(b)
  cat(sprintf("%-5s %-2d %-5s %-9s |         %.3f   %.3f    %.3f |          %.3f   %.3f    %.3f\n", z[[1]], z[[2]], z[[3]], z[[4]], dm0(ds, h), nw(ds), cbb(ds), dm0(da, h), nw(da), cbb(da)))
}
## the same comparisons with and without weather
wq <- list(list("wx", "own", 1L, "kn"), list("wx", "own", 1L, "kn0"), list("wx", "own", 1L, "lf"), list("wx", "own", 2L, "nl"), list("wx", "own", 2L, "kn0"), list("wx", "own", 2L, "fnp"), list("wx", "own", 4L, "fnp"))
cat("\nWith against without weather, squared error: stated, Bartlett, block\n")
for (z in wq) { A <- errs(z[[1]], z[[3]]); Z <- errs(z[[2]], z[[3]]); d <- A[[z[[4]]]]^2 - Z[[z[[4]]]]^2; cat(sprintf("%s vs %s h=%d %-4s  %.3f  %.3f  %.3f\n", z[[1]], z[[2]], z[[3]], z[[4]], dm0(d, z[[3]]), nw(d), cbb(d))) }
