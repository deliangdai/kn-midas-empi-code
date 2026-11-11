## Results of the penalised surface model in the Beijing application (concern M9(iv) of the review of 2026-11-10).
## Usage: Rscript summarise_emp_surface_26_11_11.R
##
## Reads the stored forecasts of the pre-specified methods (run_empirical_weather_26_11_05.R, with NP and FNP from the scaled rerun) and
## the forecasts of the surface model (run_emp_surface_26_11_11.R). It first requires the AR(1) and LF forecasts, the realised values and
## the seasonal means of the two runs to agree, which shows that the surface model saw the same rows. It then prints the errors of the
## surface model relative to the seasonal benchmark and its Diebold-Mariano tests against the other methods, with no adjustment, and
## writes tables/tab_emp_surface_26_11_11.tex. read_cfg, dm_test and FIRST_COMMON are copied from summarise_empirical_weather_26_11_05.R.
args <- commandArgs(FALSE)
this <- dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
base <- dirname(this); root <- dirname(base)
wbase <- file.path(root, "manuscript_revision_weather_26_11_05")
raw <- file.path(wbase, "results", "raw_empirical_weather_26_11_05"); raw2 <- file.path(wbase, "results", "raw_np_fnp_scaled_26_11_05")
raws <- file.path(base, "results", "raw_emp_surface_26_11_11"); tabs <- file.path(base, "tables")
source(file.path(root, "manuscript_revision_26_11_05", "code", "empirical_data_26_11_05.R")); source(file.path(wbase, "code", "weather_data_26_11_05.R"))
source(file.path(wbase, "code", "empirical_data_weather_26_11_05.R"))
B <- load_beijing_aligned(file.path(root, "beijing-air-quality.csv"), file.path(wbase, "weather_data", "nasa_power_beijing_daily_26_11_05.csv"))

read_cfg <- function(set, h, J) {
  z <- readRDS(file.path(raw, sprintf("emp_%s_h%d_J%d.rds", set, h, J)))
  res <- do.call(rbind, lapply(z$answers, `[[`, "res"))
  z2 <- readRDS(file.path(raw2, sprintf("emp_%s_h%d_J%d.rds", set, h, J)))
  r2 <- do.call(rbind, lapply(z2$answers, `[[`, "res"))
  rbind(res[!res$method %in% c("np", "fnp"), ], r2[r2$method %in% c("np", "fnp"), ])
}
dm_test <- function(e1, e2, h, loss) {
  h <- max(h, 1L)
  d <- loss(e1) - loss(e2); n <- length(d); db <- mean(d)
  dc <- d - db
  g <- vapply(0:(h - 1L), function(k) sum(dc[(k + 1L):n] * dc[1L:(n - k)]) / n, numeric(1L))
  v <- g[1L] + if (h > 1L) 2 * sum(g[-1L]) else 0
  if (v <= 0) v <- g[1L]
  stat <- db / sqrt(v / n) * sqrt((n + 1 - 2 * h + h * (h - 1) / n) / n)
  c(stat = stat, p = 2 * pt(-abs(stat), n - 1L))
}
sq <- function(z) z^2
FIRST_COMMON <- which(B$end_pos - 55L >= 1L)[1L] + 2L * 4L + 260L - 1L
cfg <- data.frame(set = c("own", "own", "own", "all", "all", "all", "wx", "wx", "wx", "full", "w0", "own", "all"),
                  h = c(1L, 2L, 4L, 1L, 2L, 4L, 1L, 2L, 4L, 1L, 0L, 1L, 1L),
                  J = c(rep(55L, 11L), 27L, 27L), stringsAsFactors = FALSE)
others <- c("seasonal", "ar1", "lf", "nl", "np", "krr", "fnp", "kn", "kn0")

one <- function(set, h, J) {
  r <- read_cfg(set, h, J); r <- r[r$target_week >= FIRST_COMMON, ]
  z <- readRDS(file.path(raws, sprintf("emp_%s_h%d_J%d.rds", set, h, J)))
  n_err <- sum(vapply(z$answers, function(a) !is.null(a$error), logical(1L)))
  stopifnot(n_err == 0L)
  # an origin whose training rows would start before the first complete lag window returns NULL, as in the run of the other methods
  A <- z$answers[!vapply(z$answers, is.null, logical(1L))]
  A <- A[vapply(A, function(a) a$res$target_week[1L] >= FIRST_COMMON, logical(1L))]
  rs <- do.call(rbind, lapply(A, `[[`, "res"))
  gap <- 0
  for (me in c("ar1", "lf")) {
    a <- r[r$method == me, ]; b <- rs[rs$method == me, ]
    a <- a[order(a$target_week), ]; b <- b[order(b$target_week), ]
    stopifnot(identical(a$target_week, b$target_week))
    gap <- max(gap, abs(a$forecast - b$forecast), abs(a$actual - b$actual), abs(a$seasonal_mean - b$seasonal_mean))
  }
  stopifnot(gap < 1e-10)
  cols <- c("target_week", "method", "forecast", "actual", "seasonal_mean", "flagged", "failed", "seconds")
  rr <- rbind(r[, cols], rs[rs$method == "surface", cols]); rr$e <- rr$forecast - rr$actual
  E <- reshape(rr[, c("target_week", "method", "e")], idvar = "target_week", timevar = "method", direction = "wide"); names(E) <- sub("e.", "", names(E), fixed = TRUE)
  E <- E[order(E$target_week), ]; stopifnot(!anyNA(E$surface), !anyNA(E$kn))
  rel <- function(me, f) f(E[[me]]) / f(E$seasonal)
  rmse <- function(e) sqrt(mean(e^2)); mae <- function(e) mean(abs(e))
  ms <- intersect(others, names(E))
  s <- rr[rr$method == "surface", ]
  out <- data.frame(set = set, h = h, J = J, n = nrow(E), k = A[[1L]]$k, gap = gap,
                    rmse_surface = rel("surface", rmse), mae_surface = rel("surface", mae),
                    edf = mean(vapply(A, `[[`, 0, "edf")), warned = sum(vapply(A, function(a) isTRUE(a$warned), logical(1L))),
                    conv = mean(vapply(A, function(a) isTRUE(a$conv), logical(1L))), flagged = sum(s$flagged), failed = sum(s$failed),
                    seconds = mean(s$seconds), sd_anom = sd(s$forecast - s$seasonal_mean))
  for (me in ms) {
    out[[paste0("rmse_", me)]] <- rel(me, rmse); out[[paste0("mae_", me)]] <- rel(me, mae)
    out[[paste0("p_sq_", me)]] <- dm_test(E$surface, E[[me]], h, sq)[["p"]]; out[[paste0("p_ab_", me)]] <- dm_test(E$surface, E[[me]], h, abs)[["p"]]
  }
  list(out = out, E = E)
}
R <- lapply(seq_len(nrow(cfg)), function(i) one(cfg$set[i], cfg$h[i], cfg$J[i]))
TAB <- do.call(rbind, lapply(R, function(z) { o <- z$out; for (v in setdiff(unique(unlist(lapply(R, function(q) names(q$out)))), names(o))) o[[v]] <- NA_real_; o }))
TAB <- TAB[, unique(unlist(lapply(R, function(q) names(q$out))))]
write.csv(TAB, file.path(base, "results", "emp_surface_summary_26_11_11.csv"), row.names = FALSE)

cat("Largest absolute gap between the two runs in the AR(1) and LF forecasts, the realised values and the seasonal means:", max(TAB$gap), "\n\n")
show <- function(v, d = 3) formatC(v, format = "f", digits = d)
cat("Run diagnostics of the surface model\n")
print(cbind(TAB[, c("set", "h", "J", "n", "k")], edf = round(TAB$edf, 1), warned = TAB$warned, conv = round(TAB$conv, 3), flagged = TAB$flagged, failed = TAB$failed,
            seconds = round(TAB$seconds, 1), sd_anom = round(TAB$sd_anom, 3)), row.names = FALSE)
cat("\nRMSE relative to the seasonal benchmark\n")
print(cbind(TAB[, c("set", "h", "J")], round(TAB[, c("rmse_surface", "rmse_ar1", "rmse_lf", "rmse_nl", "rmse_np", "rmse_krr", "rmse_fnp", "rmse_kn", "rmse_kn0")], 3)), row.names = FALSE)
cat("\nMAE relative to the seasonal benchmark\n")
print(cbind(TAB[, c("set", "h", "J")], round(TAB[, c("mae_surface", "mae_ar1", "mae_lf", "mae_nl", "mae_np", "mae_krr", "mae_fnp", "mae_kn", "mae_kn0")], 3)), row.names = FALSE)
cat("\nDiebold-Mariano p values of the surface model against each method, squared error, no adjustment\n")
print(cbind(TAB[, c("set", "h", "J")], round(TAB[, paste0("p_sq_", others)], 3)), row.names = FALSE)
cat("\nThe same under absolute error\n")
print(cbind(TAB[, c("set", "h", "J")], round(TAB[, paste0("p_ab_", others)], 3)), row.names = FALSE)

cat("\nRank of the surface model by RMSE among all methods of the column (1 = lowest), and the number of methods\n")
for (i in seq_len(nrow(cfg))) {
  E <- R[[i]]$E; ms <- setdiff(names(E), "target_week"); v <- vapply(ms, function(me) sqrt(mean(E[[me]]^2)), 0)
  cat(sprintf("%-5s h=%d J=%d  rank %d of %d   lowest: %s %.3f\n", cfg$set[i], cfg$h[i], cfg$J[i], rank(v)[["surface"]], length(v), names(which.min(v)), min(v) / v[["seasonal"]]))
}

cat("\nSame-week weather, h = 0, by season of the target week (month of the last day of the week). RMSE relative to the seasonal benchmark\n")
E <- R[[which(cfg$set == "w0")]]$E; mon <- as.integer(format(B$wk_end[E$target_week], "%m")); warm <- mon %in% 5:9
ms <- c("surface", "kn", "kn0", "lf", "nl", "np", "krr", "fnp")
cat("weeks, May to September:", sum(warm), " October to April:", sum(!warm), "\n")
for (me in ms) cat(sprintf("%-8s warm %.3f  cold %.3f\n", me, sqrt(mean(E[[me]][warm]^2) / mean(E$seasonal[warm]^2)), sqrt(mean(E[[me]][!warm]^2) / mean(E$seasonal[!warm]^2))))
cat("\nDiebold-Mariano p values of the surface model within each season, squared and absolute error, no adjustment (no autocovariance enters at h = 0)\n")
for (me in c("seasonal", "lf", "kn", "kn0")) cat(sprintf("%-8s warm %.3f %.3f  cold %.3f %.3f\n", me, dm_test(E$surface[warm], E[[me]][warm], 0L, sq)[["p"]], dm_test(E$surface[warm], E[[me]][warm], 0L, abs)[["p"]],
                                                    dm_test(E$surface[!warm], E[[me]][!warm], 0L, sq)[["p"]], dm_test(E$surface[!warm], E[[me]][!warm], 0L, abs)[["p"]]))

## table for the paper: the eleven columns with J = 55
T55 <- TAB[TAB$J == 55L, ]
row <- function(label, v, d = 3) paste0(label, " & ", paste(if (d == 0) formatC(v, format = "d") else show(v, d), collapse = " & "), " \\\\")
lines <- c("\\begin{table}[htbp]", "\\centering", "\\footnotesize", "\\setlength{\\tabcolsep}{3.5pt}",
  paste0("\\caption{The penalised surface model in the Beijing application, on the 338 target weeks and in the columns of Tables \\ref{tab:emp} and \\ref{tab:emp_wx}. ",
         "RMSE and MAE are relative to the seasonal benchmark, and the rows for KN and KN$^0$ repeat those tables. Each $p$ value is for the Diebold-Mariano test of the surface model ",
         "against the named method under squared error, with the correction of Harvey et al. and with no adjustment for multiple tests. ",
         "The column Seven has all seven series, and the column Weather has the four weather series with lags that end on the last day of the target week. ",
         "$k$ is the dimension of each marginal basis, and edf is the mean effective degrees of freedom of the fit.}\\label{tab:emp_surface}"),
  "\\begin{tabular}{lccccccccccc}", "\\toprule",
  " & \\multicolumn{3}{c}{O$_3$} & \\multicolumn{3}{c}{O$_3$, NO$_2$, PM$_{2.5}$} & \\multicolumn{3}{c}{O$_3$, weather} & Seven & Weather \\\\",
  "\\cmidrule(lr){2-4}\\cmidrule(lr){5-7}\\cmidrule(lr){8-10}",
  paste0(" & ", paste(sprintf("$h=%d$", T55$h), collapse = " & "), " \\\\"), "\\midrule",
  row("RMSE, Surface", T55$rmse_surface), row("RMSE, KN", T55$rmse_kn), row("RMSE, KN$^0$", T55$rmse_kn0),
  row("MAE, Surface", T55$mae_surface), row("MAE, KN", T55$mae_kn), row("MAE, KN$^0$", T55$mae_kn0), "\\midrule",
  row("$p$ against Seasonal", T55$p_sq_seasonal), row("$p$ against LF", T55$p_sq_lf), row("$p$ against KN", T55$p_sq_kn), row("$p$ against KN$^0$", T55$p_sq_kn0), "\\midrule",
  row("$k$", T55$k, 0), row("edf", T55$edf, 1), "\\bottomrule", "\\end{tabular}", "\\end{table}")
writeLines(lines, file.path(tabs, "tab_emp_surface_26_11_11.tex"))
cat("\nwrote", file.path(tabs, "tab_emp_surface_26_11_11.tex"), "\n")
