# Tables and figures for the Beijing application with corrected dates and weather. Usage: Rscript summarise_empirical_weather_26_11_05.R
args <- commandArgs(FALSE)
this <- dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
base <- dirname(this); root <- dirname(base)
raw <- file.path(base, "results", "raw_empirical_weather_26_11_05"); tabs <- file.path(base, "tables"); figs <- file.path(base, "figures")
source(file.path(root, "manuscript_revision_26_11_05", "code", "empirical_data_26_11_05.R")); source(file.path(this, "weather_data_26_11_05.R")); source(file.path(this, "empirical_data_weather_26_11_05.R"))
B <- load_beijing_aligned(file.path(root, "beijing-air-quality.csv"), file.path(base, "weather_data", "nasa_power_beijing_daily_26_11_05.csv"))
# NP and FNP come from the rerun with scaled regressors, all other methods from the first run, whose forecasts of the cheap benchmarks the rerun must repeat exactly
raw2 <- file.path(base, "results", "raw_np_fnp_scaled_26_11_05")
read_cfg <- function(set, h, J, first_run = FALSE) {
  z <- readRDS(file.path(raw, sprintf("emp_%s_h%d_J%d.rds", set, h, J)))
  err <- sum(vapply(z$answers, function(a) !is.null(a$error), logical(1L)))
  nul <- sum(vapply(z$answers, is.null, logical(1L)))
  res <- do.call(rbind, lapply(z$answers, `[[`, "res"))
  if (!first_run) {
    z2 <- readRDS(file.path(raw2, sprintf("emp_%s_h%d_J%d.rds", set, h, J)))
    err <- err + sum(vapply(z2$answers, function(a) !is.null(a$error), logical(1L)))
    r2 <- do.call(rbind, lapply(z2$answers, `[[`, "res"))
    k <- paste(r2$target_week, r2$method); k1 <- paste(res$target_week, res$method); cm <- r2$method %in% c("seasonal", "ar1", "lf")
    stopifnot(max(abs(r2$forecast[cm] - res$forecast[match(k[cm], k1)])) == 0)
    res <- rbind(res[!res$method %in% c("np", "fnp"), ], r2[r2$method %in% c("np", "fnp"), ])
  }
  list(res = res, kn = lapply(z$answers, `[[`, "kn"), kn0 = lapply(z$answers, `[[`, "kn0"), err = err, nul = nul, sets = z$sets)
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
meth <- c("seasonal", "ar1", "lf", "nl", "np", "si", "krr", "fnp", "kn", "kn0")
lab <- c(seasonal = "Seasonal", ar1 = "AR(1)", lf = "LF", nl = "NL", np = "NP", si = "SI", krr = "KRR", fnp = "FNP", kn = "KN", kn0 = "KN$^0$")
summ <- function(set, h, J, first_run = FALSE) {
  cc <- read_cfg(set, h, J, first_run)
  r <- cc$res; r <- r[r$target_week >= FIRST_COMMON, ]; r$e <- r$forecast - r$actual
  E <- reshape(r[, c("target_week", "method", "e")], idvar = "target_week", timevar = "method", direction = "wide"); names(E) <- sub("e.", "", names(E), fixed = TRUE)
  E <- E[order(E$target_week), ]
  ms <- intersect(meth, names(E))
  out <- do.call(rbind, lapply(ms, function(me) {
    data.frame(set = set, h = h, J = J, method = me, n = nrow(E), rmse = sqrt(mean(E[[me]]^2)), mae = mean(abs(E[[me]])),
               dm_sq = if (me == "kn") NA else dm_test(E$kn, E[[me]], h, sq)[["p"]],
               dm_ab = if (me == "kn") NA else dm_test(E$kn, E[[me]], h, abs)[["p"]],
               d_sq = if (me == "kn") NA else mean(E$kn^2 - E[[me]]^2), d_ab = if (me == "kn") NA else mean(abs(E$kn) - abs(E[[me]])),
               flag = mean(r$flagged[r$method == me]), failed = mean(r$failed[r$method == me]), seconds = mean(r$seconds[r$method == me]))
  }))
  out$rel_rmse <- out$rmse / out$rmse[out$method == "seasonal"]; out$rel_mae <- out$mae / out$mae[out$method == "seasonal"]
  idx <- out$method != "kn"
  out$dm_sq_holm <- NA; out$dm_ab_holm <- NA
  out$dm_sq_holm[idx] <- p.adjust(out$dm_sq[idx], "holm"); out$dm_ab_holm[idx] <- p.adjust(out$dm_ab[idx], "holm")
  out$dm_seas_sq <- vapply(out$method, function(me) if (me == "seasonal") NA_real_ else dm_test(E[[me]], E$seasonal, h, sq)[["p"]], numeric(1L))
  kn <- Filter(function(k) !is.null(k) && k$origin + h >= FIRST_COMMON, cc$kn)
  tun <- data.frame(set = set, h = h, J = J, errors = cc$err, nulls = cc$nul, origins = length(kn),
                    lam2_top = mean(vapply(kn, function(k) k$lam2 == 1e3, logical(1L))), lam1_top = mean(vapply(kn, function(k) k$lam1 == 1e6, logical(1L))),
                    conv = mean(vapply(kn, function(k) isTRUE(k$conv), logical(1L))), hm1 = mean(vapply(kn, function(k) k$hm == 1, logical(1L))),
                    hm2 = mean(vapply(kn, function(k) k$hm == 2, logical(1L))), hm4 = mean(vapply(kn, function(k) k$hm == 4, logical(1L))))
  list(tab = out, E = E, tun = tun, cc = cc)
}
cfg <- data.frame(set = c("own", "all", "own", "all", "own", "all", "own", "all", "wx", "wx", "wx", "full", "w0"),
                  h = c(1L, 1L, 2L, 2L, 4L, 4L, 1L, 1L, 1L, 2L, 4L, 1L, 0L),
                  J = c(55L, 55L, 55L, 55L, 55L, 55L, 27L, 27L, 55L, 55L, 55L, 55L, 55L), stringsAsFactors = FALSE)
R <- lapply(seq_len(nrow(cfg)), function(i) summ(cfg$set[i], cfg$h[i], cfg$J[i]))
TAB <- do.call(rbind, lapply(R, `[[`, "tab")); TUN <- do.call(rbind, lapply(R, `[[`, "tun"))
write.csv(TAB, file.path(base, "results", "empirical_summary_weather_26_11_05.csv"), row.names = FALSE)
write.csv(TUN, file.path(base, "results", "empirical_tuning_weather_26_11_05.csv"), row.names = FALSE)
get_R <- function(set, h, J = 55L) R[[which(cfg$set == set & cfg$h == h & cfg$J == J)]]
get_E <- function(set, h, J = 55L) get_R(set, h, J)$E
options(width = 170)
print(cbind(TAB[, c("set", "h", "J", "method", "n")], round(TAB[, c("rmse", "mae", "rel_rmse", "rel_mae", "dm_sq", "dm_ab", "dm_sq_holm", "dm_ab_holm", "dm_seas_sq", "flag", "failed", "seconds")], 3)), row.names = FALSE)
print(cbind(TUN[, 1:6], round(TUN[, 7:12], 3)), row.names = FALSE)

## ------------------------------------------------------------------ tables
fm <- function(v, d = 3) ifelse(is.finite(v), formatC(v, format = "f", digits = d), "")
sets_lab <- c(own = "O$_3$", all = "O$_3$, NO$_2$, PM$_{2.5}$", wx = "O$_3$, weather", full = "All seven", w0 = "Weather")
make_table <- function(cols, heads, label, cap, methods = meth) {
  # cols is a list of list(set, h, J), heads is a pair of header lines, already in LaTeX
  n_col <- length(cols)
  lines <- c("\\begin{table}[htbp]", "\\centering", "\\footnotesize", "\\setlength{\\tabcolsep}{5pt}", sprintf("\\caption{%s}\\label{%s}", cap, label),
             sprintf("\\begin{tabular}{l%s}", paste(rep("c", n_col), collapse = "")), "\\toprule", heads, "\\midrule")
  for (blk in list(list("rel_rmse", "dm_sq_holm", "RMSE relative to the seasonal benchmark"), list("rel_mae", "dm_ab_holm", "MAE relative to the seasonal benchmark"))) {
    lines <- c(lines, sprintf("\\multicolumn{%d}{l}{%s} \\\\", n_col + 1L, blk[[3]]))
    for (me in methods) {
      cells <- vapply(cols, function(cl) {
        z <- TAB[TAB$method == me & TAB$set == cl$set & TAB$h == cl$h & TAB$J == cl$J, ]
        if (!nrow(z)) return("")
        st <- if (me != "kn" && is.finite(z[[blk[[2]]]]) && z[[blk[[2]]]] < 0.05) "$^*$" else ""
        paste0(fm(z[[blk[[1]]]]), st)
      }, "")
      if (all(cells == "")) next
      lines <- c(lines, paste0(paste(c(lab[me], cells), collapse = " & "), " \\\\"))
    }
    if (blk[[1]] == "rel_rmse") lines <- c(lines, "\\midrule")
  }
  c(lines, "\\bottomrule", "\\end{tabular}", "\\end{table}", "")
}
cl <- function(set, h, J = 55L) list(set = set, h = h, J = J)
head_h <- function(hs) c(paste0(" & ", paste(sprintf("\\multicolumn{2}{c}{$h=%d$}", hs), collapse = " & "), " \\\\"),
                         paste(sprintf("\\cmidrule(lr){%d-%d}", 2L * seq_along(hs), 2L * seq_along(hs) + 1L), collapse = ""),
                         paste0("Method & ", paste(rep(c(sets_lab[["own"]], sets_lab[["all"]]), length(hs)), collapse = " & "), " \\\\"))
writeLines(make_table(list(cl("own", 1L), cl("all", 1L), cl("own", 2L), cl("all", 2L), cl("own", 4L), cl("all", 4L)), head_h(c(1L, 2L, 4L)), "tab:emp",
  "Weekly ozone forecasts for Beijing from daily pollutants, rolling window of 260 weeks, $J=55$, 338 target weeks from April 2019 to September 2025. The RMSE and MAE of the seasonal benchmark are in the text. A star marks a method that differs from KN at 5 percent by the Diebold-Mariano test with the correction of Harvey et al., with a Holm adjustment across methods within each column. LF is a regression on the mean of lags 0 to 6 of each regressor, and KN$^0$ is KN without the one-standard-error rule."),
  file.path(tabs, "tab_emp_26_11_05.tex"))
writeLines(make_table(list(cl("own", 1L, 27L), cl("all", 1L, 27L)), head_h(1L), "tab:emp27", "Sensitivity of the Beijing application to the lag window, $J=27$, $h=1$. Entries as in Table 11 of the main paper."),
  file.path(tabs, "tab_emp27_26_11_05.tex"))
head_w <- c(" & Same week & \\multicolumn{2}{c}{$h=1$} & $h=2$ & $h=4$ \\\\", "\\cmidrule(lr){3-4}", "Method & Weather & O$_3$, weather & All seven & O$_3$, weather & O$_3$, weather \\\\")
writeLines(make_table(list(cl("w0", 0L), cl("wx", 1L), cl("full", 1L), cl("wx", 2L), cl("wx", 4L)), head_w, "tab:emp_wx",
  "Beijing application with weather, on the same 338 target weeks and with the same entries as Table \\ref{tab:emp}. Weather is daily maximum temperature, relative humidity, wind speed and solar radiation. All seven is O$_3$, NO$_2$, PM$_{2.5}$ and weather. In the first column the lags end on the last day of the target week, so it is a prediction given the weather of that week and not a forecast. Its AR(1) uses the anomaly of the previous week."),
  file.path(tabs, "tab_emp_weather_26_11_05.tex"))
tl <- c("\\begin{table}[htbp]", "\\centering", "\\small",
        "\\caption{Selected tuning values of KN-MIDAS in the Beijing application, share of the 338 evaluated origins. The bandwidth multiplier is $c$ in $h_i=c\\,\\mathrm{sd}(x_i)$. No origin failed, and the alternation met the tolerance at the shares shown.}\\label{tab:emp_tun}",
        "\\begin{tabular}{lcccccccc}", "\\toprule",
        "Regressors & $h$ & $J$ & $\\lambda_2=10^3$ & $\\lambda_1=10^6$ & $c=1$ & $c=2$ & $c=4$ & Tolerance met \\\\", "\\midrule")
for (i in seq_len(nrow(TUN))) { r <- TUN[i, ]; tl <- c(tl, paste0(paste(c(sets_lab[[r$set]], r$h, r$J, fm(r$lam2_top, 2), fm(r$lam1_top, 2), fm(r$hm1, 2), fm(r$hm2, 2), fm(r$hm4, 2), fm(r$conv, 2)), collapse = " & "), " \\\\")) }
tl <- c(tl, "\\bottomrule", "\\end{tabular}", "\\end{table}", "")
writeLines(tl, file.path(tabs, "tab_emp_tuning_26_11_05.tex"))

## ------------------------------------------------------------------ figures
ink <- "#0b0b0b"; ink2 <- "#52514e"; muted <- "#898781"; grid_col <- "#e1e0d9"; axis_col <- "#c3c2b7"
blue <- "#2a78d6"; orange <- "#eb6834"; aqua <- "#1baf7a"; yellow <- "#eda100"
add_alpha <- function(col, a) { v <- col2rgb(col) / 255; rgb(v[1], v[2], v[3], a) }
frame_plot <- function(xlim, ylim, xlab = "", ylab = "", main = "", xat = NULL, xlabs = NULL) {
  plot.new(); plot.window(xlim, ylim)
  xt <- if (is.null(xat)) pretty(xlim, 5) else xat; yt <- pretty(ylim, 4)
  abline(h = yt[yt >= ylim[1] & yt <= ylim[2]], col = grid_col, lwd = 0.75)
  axis(1, at = xt, labels = if (is.null(xlabs)) xt else xlabs, col = axis_col, col.axis = muted, col.ticks = axis_col, lwd = 0.75, tcl = -0.25, cex.axis = 0.8, mgp = c(2, 0.45, 0))
  axis(2, at = yt, col = axis_col, col.axis = muted, col.ticks = axis_col, lwd = 0.75, tcl = -0.25, cex.axis = 0.8, las = 1, mgp = c(2, 0.5, 0))
  mtext(xlab, 1, 1.6, cex = 0.66, col = ink2); mtext(ylab, 2, 2.3, cex = 0.66, col = ink2); mtext(main, 3, 0.2, cex = 0.74, col = ink, adj = 0)
}
## Figure 4: cumulative fall in squared error against the seasonal benchmark, h = 1
pdf(file.path(figs, "fig_emp_errors_26_11_05.pdf"), width = 7.4, height = 2.9, family = "Helvetica")
par(mfrow = c(1, 3), mar = c(2.6, 3.4, 1.6, 2.4))
ti <- list(own = expression("Daily " * O[3]), all = expression("Daily " * O[3] * ", " * NO[2] * " and " * PM[2.5]), wx = expression("Daily " * O[3] * " and weather"))
for (s in c("own", "all", "wx")) {
  E <- get_E(s, 1L); dts <- B$wk_end[E$target_week]
  ms <- c("kn", "fnp", "nl", "np"); cols <- c(kn = blue, fnp = orange, nl = aqua, np = yellow); labs <- c(kn = "KN", fnp = "FNP", nl = "NL", np = "NP")
  cu <- lapply(ms, function(me) cumsum(E$seasonal^2 - E[[me]]^2)); names(cu) <- ms
  yl <- range(unlist(cu), 0); yrs <- as.Date(paste0(c(2020, 2022, 2024), "-01-01"))
  frame_plot(as.numeric(range(dts)), yl, ylab = if (s == "own") "Cumulative fall in squared error" else "", main = ti[[s]], xat = as.numeric(yrs), xlabs = c(2020, 2022, 2024))
  abline(h = 0, col = axis_col, lwd = 0.75)
  for (me in rev(ms)) lines(as.numeric(dts), cu[[me]], col = cols[me], lwd = 1.6)
  par(xpd = NA)
  ends <- sapply(cu, function(v) tail(v, 1L)); ord <- order(ends); gap <- diff(yl) * 0.06; yy <- ends[ord]
  for (k in seq_along(yy)[-1L]) if (yy[k] - yy[k - 1L] < gap) yy[k] <- yy[k - 1L] + gap
  text(as.numeric(max(dts)) + 70, yy, labs[ms[ord]], adj = c(0, 0.5), cex = 0.68, col = ink2)
  points(rep(as.numeric(max(dts)) + 30, length(yy)), yy, pch = 15, col = cols[ms[ord]], cex = 0.5)
  par(xpd = FALSE)
}
dev.off()
## fitted components, on the scale of the log weekly mean, with value zero at a zero anomaly
Z_GRID <- seq(-3, 3, by = 0.1); use <- abs(Z_GRID) <= 2.5
components <- function(set, h, names_i, file, width, height) {
  cc <- get_R(set, h)$cc; kn <- Filter(function(k) !is.null(k) && k$origin + h >= FIRST_COMMON, cc$kn)
  N <- length(names_i); J1 <- length(kn[[1L]]$beta[[1L]]); lags <- 0:(J1 - 1L)
  Qp <- lapply(seq_len(N), function(i) apply(do.call(rbind, lapply(kn, function(k) { v <- k$phi[[i]] * k$sy; v - v[Z_GRID == 0] })), 2, quantile, c(.05, .5, .95)))
  yl <- range(unlist(lapply(Qp, function(q) q[, use])))
  pdf(file.path(figs, file), width = width, height = height, family = "Helvetica")
  layout(matrix(seq_len(2L * N), 2L, N, byrow = TRUE)); par(mar = c(2.7, 3.4, 1.5, 0.7))
  for (i in seq_len(N)) {
    frame_plot(range(Z_GRID[use]), yl, xlab = "Anomaly, in sd", ylab = if (i == 1L) "Fitted function, log scale" else "", main = names_i[i])
    polygon(c(Z_GRID[use], rev(Z_GRID[use])), c(Qp[[i]][1, use], rev(Qp[[i]][3, use])), col = add_alpha(blue, 0.18), border = NA)
    lines(Z_GRID[use], Qp[[i]][2, use], col = blue, lwd = 2)
  }
  Qb <- lapply(seq_len(N), function(i) apply(do.call(rbind, lapply(kn, function(k) k$beta[[i]])), 2, quantile, c(.05, .5, .95)))
  yb <- c(0, max(unlist(lapply(Qb, function(q) q[3, ]))) * 1.05)
  for (i in seq_len(N)) {
    frame_plot(range(lags), yb, xlab = "Lag in days", ylab = if (i == 1L) "Lag weight" else "")
    polygon(c(lags, rev(lags)), c(Qb[[i]][1, ], rev(Qb[[i]][3, ])), col = add_alpha(blue, 0.18), border = NA)
    lines(lags, Qb[[i]][2, ], col = blue, lwd = 2)
  }
  dev.off()
}
components("all", 1L, c(expression(O[3]), expression(NO[2]), expression(PM[2.5])), "fig_emp_fit_26_11_05.pdf", 7.2, 4.4)
components("w0", 0L, c("Maximum temperature", "Relative humidity", "Wind speed", "Solar radiation"), "fig_emp_weather_26_11_05.pdf", 7.4, 4.0)

## ------------------------------------------------------------------ numbers for the text
cat("\nData: days", nrow(B$lx), "weeks", length(B$y), "missing", B$missing, "weeks with seven days", sum(B$ndays == 7L), "weeks with fewer than four observed days", sum(B$ndays < 4L), "\n")
Y <- B$y[1:260]; X0 <- season_design(B$wk_end[1:260] - 3L, B$wk_end[1L] - 3L); an <- residuals(lm(Y ~ X0 - 1))
cat("First 260 weeks: seasonal R2", round(1 - sum(an^2) / sum((Y - mean(Y))^2), 3), "anomaly sd", round(sd(an), 3), "acf", round(acf(an, lag.max = 4L, plot = FALSE)$acf[-1L], 3), "\n")
for (h in c(0L, 1L, 2L, 4L)) { s <- if (h == 0L) "w0" else "own"; z <- TAB[TAB$set == s & TAB$h == h & TAB$J == 55L & TAB$method == "seasonal", ]; cat("h", h, "seasonal rmse", round(z$rmse, 3), "mae", round(z$mae, 3), "\n") }
cat("\nScaling of NP and FNP: RMSE ratios and tests against KN, first run with the regressors in their own units against the rerun with scaled regressors\n")
R1 <- lapply(seq_len(nrow(cfg)), function(i) summ(cfg$set[i], cfg$h[i], cfg$J[i], first_run = TRUE)); TAB1 <- do.call(rbind, lapply(R1, `[[`, "tab"))
write.csv(TAB1, file.path(base, "results", "empirical_summary_first_run_26_11_05.csv"), row.names = FALSE)
sc <- merge(TAB1[TAB1$method %in% c("np", "fnp"), c("set", "h", "J", "method", "rel_rmse", "rel_mae", "dm_sq_holm", "seconds")], TAB[TAB$method %in% c("np", "fnp"), c("set", "h", "J", "method", "rel_rmse", "rel_mae", "dm_sq_holm", "seconds")], by = c("set", "h", "J", "method"), suffixes = c("_first", "_scaled"))
print(cbind(sc[order(sc$method, sc$set, sc$h, sc$J), 1:4], round(sc[order(sc$method, sc$set, sc$h, sc$J), 5:10], 3)), row.names = FALSE)
cat("largest absolute change in an RMSE ratio from the scaling:", round(max(abs(sc$rel_rmse_first - sc$rel_rmse_scaled)), 3), "\n")
cat("\nDate correction: RMSE ratios to the seasonal benchmark, earlier run on the misdated file against the first run on corrected dates, so that only the dates differ\n")
OLD <- read.csv(file.path(root, "manuscript_revision_26_11_05", "results", "empirical_summary_26_11_05.csv"), stringsAsFactors = FALSE)
cmp <- merge(OLD[, c("set", "h", "J", "method", "rel_rmse", "rel_mae", "rmse")], TAB1[, c("set", "h", "J", "method", "rel_rmse", "rel_mae", "rmse")], by = c("set", "h", "J", "method"), suffixes = c("_old", "_new"))
print(cbind(cmp[order(cmp$J, cmp$h, cmp$set), 1:4], round(cmp[order(cmp$J, cmp$h, cmp$set), 5:10], 3)), row.names = FALSE)
cat("largest absolute change in the RMSE ratio:", round(max(abs(cmp$rel_rmse_new - cmp$rel_rmse_old)), 3), "\n")
cat("\nDoes weather help? Diebold-Mariano p values, the same method with and without weather, squared and absolute loss, no multiplicity adjustment, and RMSE ratio with to without\n")
for (pr in list(list("wx", "own", 1L), list("wx", "own", 2L), list("wx", "own", 4L), list("full", "all", 1L))) for (me in c("ar1", "lf", "nl", "np", "krr", "fnp", "kn", "kn0")) {
  A <- get_E(pr[[1]], pr[[3]]); Z <- get_E(pr[[2]], pr[[3]]); stopifnot(identical(A$target_week, Z$target_week))
  if (me == "ar1") next
  cat(sprintf("%-5s vs %-4s h=%d %-4s ratio %.3f  p sq %.3f  p abs %.3f\n", pr[[1]], pr[[2]], pr[[3]], me, sqrt(mean(A[[me]]^2) / mean(Z[[me]]^2)), dm_test(A[[me]], Z[[me]], pr[[3]], sq)[["p"]], dm_test(A[[me]], Z[[me]], pr[[3]], abs)[["p"]]))
}
cat("\nPairwise p values, no adjustment, squared and absolute\n")
pw <- function(set, a, b, h, J = 55L) { E <- get_E(set, h, J); round(c(sq = dm_test(E[[a]], E[[b]], h, sq)[["p"]], ab = dm_test(E[[a]], E[[b]], h, abs)[["p"]]), 3) }
for (s in c("own", "all")) for (pr in list(c("kn0", "nl"), c("kn0", "ar1"), c("nl", "ar1"), c("kn", "ar1"), c("kn0", "seasonal"), c("nl", "seasonal"), c("kn", "lf"), c("nl", "lf"))) cat(s, "h1", pr[1], "vs", pr[2], pw(s, pr[1], pr[2], 1L), "\n")
for (pr in list(c("kn", "lf"), c("kn0", "lf"), c("nl", "lf"), c("kn", "nl"), c("kn0", "nl"), c("fnp", "lf"), c("kn", "kn0"))) cat("w0 h0", pr[1], "vs", pr[2], pw("w0", pr[1], pr[2], 0L), "\n")
for (pr in list(c("kn", "ar1"), c("kn0", "nl"), c("nl", "ar1"))) cat("wx h1", pr[1], "vs", pr[2], pw("wx", pr[1], pr[2], 1L), "\n")
cat("\nStandard deviation of the forecast anomaly, forecast minus the seasonal mean of the target week:\n")
fa <- function(set, h) { r <- get_R(set, h)$cc$res; r <- r[r$target_week >= FIRST_COMMON, ]; round(tapply(r$forecast - r$seasonal_mean, r$method, sd), 3) }
for (z in list(list("own", 1L), list("all", 1L), list("wx", 1L), list("full", 1L), list("w0", 0L))) { cat(z[[1]], "h", z[[2]], ":"); v <- fa(z[[1]], z[[2]]); cat(paste(names(v), v), "\n") }
r <- get_R("own", 1L)$cc$res; r <- r[r$target_week >= FIRST_COMMON & r$method == "kn", ]; cat("sd of the realised anomaly:", round(sd(r$actual - r$seasonal_mean), 3), "\n")
cat("\nFitted components: median over origins of the share of the weight on lags 0 to 6, the mean lag, and the range of the fitted function in log points over +-2 sd\n")
PHI <- abs(Z_GRID) <= 2
comp <- function(set, h, wh = "kn") {
  cc <- get_R(set, h)$cc; kn <- Filter(function(k) !is.null(k) && k$origin + h >= FIRST_COMMON, cc[[wh]])
  J1 <- length(kn[[1L]]$beta[[1L]])
  out <- t(vapply(seq_along(cc$sets), function(i) c(share06 = median(vapply(kn, function(k) sum(k$beta[[i]][1:7]), 0)), meanlag = median(vapply(kn, function(k) sum(k$beta[[i]] * (0:(J1 - 1L))), 0)),
    range = median(vapply(kn, function(k) { v <- k$phi[[i]][PHI] * k$sy; max(v) - min(v) }, 0))), numeric(3L)))
  rownames(out) <- cc$sets; round(out, 3)
}
for (z in list(list("own", 1L), list("all", 1L), list("wx", 1L), list("full", 1L), list("w0", 0L))) for (wh in c("kn", "kn0")) { cat(z[[1]], "h", z[[2]], wh, "\n"); print(comp(z[[1]], z[[2]], wh)) }
cat("\nShape of the fitted functions at h = 0, median function in log points at -2, -1, 0, 1, 2 sd, KN and KN0\n")
for (wh in c("kn", "kn0")) { cc <- get_R("w0", 0L)$cc; kn <- Filter(function(k) !is.null(k) && k$origin >= FIRST_COMMON, cc[[wh]])
  for (i in seq_along(cc$sets)) { P <- do.call(rbind, lapply(kn, function(k) { v <- k$phi[[i]] * k$sy; v - v[Z_GRID == 0] })); md <- apply(P, 2, median); cat(wh, cc$sets[i], round(md[match(c(-2, -1, 0, 1, 2), round(Z_GRID, 1))], 3), "\n") } }
cat("\nConcentration of the gain at h = 1: share of the total fall in squared error from the five best weeks\n")
for (pr in list(c("own", "nl"), c("all", "nl"), c("own", "kn0"), c("all", "kn0"), c("own", "kn"), c("all", "kn"), c("wx", "kn"), c("wx", "nl"), c("wx", "kn0"))) { E <- get_E(pr[1], 1L); d <- E$seasonal^2 - E[[pr[2]]]^2; o <- order(d, decreasing = TRUE)[1:5]; cat(pr[1], pr[2], "total", round(sum(d), 3), "share", round(sum(d[o]) / sum(d), 3), "\n") }
cat("\nRMSE ratios to the seasonal benchmark with and without 2020, and by season\n")
for (z in list(list("own", 1L), list("all", 1L), list("wx", 1L), list("w0", 0L))) { E <- get_E(z[[1]], z[[2]]); dts <- B$wk_end[E$target_week]; ex <- format(dts, "%Y") != "2020"; su <- as.numeric(format(dts, "%m")) %in% 5:9
  for (me in c("ar1", "lf", "nl", "np", "krr", "fnp", "kn", "kn0")) cat(z[[1]], "h", z[[2]], me, "all", round(sqrt(mean(E[[me]]^2) / mean(E$seasonal^2)), 3), "ex2020", round(sqrt(mean(E[[me]][ex]^2) / mean(E$seasonal[ex]^2)), 3), "May-Sep", round(sqrt(mean(E[[me]][su]^2) / mean(E$seasonal[su]^2)), 3), "Oct-Apr", round(sqrt(mean(E[[me]][!su]^2) / mean(E$seasonal[!su]^2)), 3), "\n") }
cat("first and last target dates:", format(B$wk_end[FIRST_COMMON]), format(tail(B$wk_end, 1L)), " May-Sep weeks", sum(as.numeric(format(B$wk_end[FIRST_COMMON:length(B$y)], "%m")) %in% 5:9), "\n")
cat("\nFilter and failures, largest share by method and mean seconds per origin by set\n"); print(aggregate(cbind(flag, failed) ~ method, TAB, max))
print(round(with(TAB[TAB$J == 55L, ], tapply(seconds, list(method, set), mean)), 2))
## ------------------------------------------------------------------ further numbers for the text, computed after the results above were seen
cat("\nSignificance after the Holm adjustment, squared and absolute loss: methods more accurate and less accurate than KN, by column\n")
for (i in seq_len(nrow(cfg))) { z <- TAB[TAB$set == cfg$set[i] & TAB$h == cfg$h[i] & TAB$J == cfg$J[i] & TAB$method != "kn", ]
  cat(sprintf("%-5s h=%d J=%d  better sq: %-12s worse sq: %-16s better abs: %-12s worse abs: %s\n", cfg$set[i], cfg$h[i], cfg$J[i], paste(z$method[z$dm_sq_holm < 0.05 & z$d_sq > 0], collapse = ","), paste(z$method[z$dm_sq_holm < 0.05 & z$d_sq < 0], collapse = ","), paste(z$method[z$dm_ab_holm < 0.05 & z$d_ab > 0], collapse = ","), paste(z$method[z$dm_ab_holm < 0.05 & z$d_ab < 0], collapse = ","))) }
cat("\nKN against KN0, unadjusted p values, squared and absolute\n")
for (z in list(list("own", 1L), list("all", 1L), list("wx", 1L), list("full", 1L), list("w0", 0L))) cat(z[[1]], "h", z[[2]], pw(z[[1]], "kn", "kn0", z[[2]]), "\n")
for (pr in list(c("kn0", "lf"), c("kn", "lf"), c("nl", "lf"))) for (s in c("wx", "full")) cat(s, "h1", pr[1], "vs", pr[2], pw(s, pr[1], pr[2], 1L), "\n")
for (pr in list(c("kn", "krr"), c("kn0", "krr"), c("kn0", "np"), c("kn0", "fnp"), c("krr", "lf"), c("np", "lf"))) cat("w0 h0", pr[1], "vs", pr[2], pw("w0", pr[1], pr[2], 0L), "\n")
cat("\nRealised anomaly of the target, by season, on the 338 target weeks\n")
r <- get_R("own", 1L)$cc$res; r <- r[r$target_week >= FIRST_COMMON & r$method == "kn", ]; mo <- as.numeric(format(as.Date(r$target_date, origin = "1970-01-01"), "%m")); an <- r$actual - r$seasonal_mean
cat("sd all", round(sd(an), 3), "May-Sep", round(sd(an[mo %in% 5:9]), 3), "Oct-Apr", round(sd(an[!mo %in% 5:9]), 3), "\n")
cat("\nAutocorrelation of the errors at lags 1 to 4, target weeks in order, and the skewness and excess kurtosis of the errors\n")
sk <- function(v) c(skew = mean((v - mean(v))^3) / sd(v)^3, kurt = mean((v - mean(v))^4) / sd(v)^4 - 3)
for (z in list(list("w0", 0L, "seasonal"), list("w0", 0L, "kn"), list("w0", 0L, "kn0"), list("w0", 0L, "lf"), list("own", 1L, "kn"), list("all", 1L, "kn"), list("wx", 1L, "kn"))) { e <- get_E(z[[1]], z[[2]])[[z[[3]]]]; cat(z[[1]], "h", z[[2]], z[[3]], "acf", round(acf(e, lag.max = 4L, plot = FALSE)$acf[-1L], 3), "skew, excess kurtosis", round(sk(e), 2), "\n") }
cat("\nSelected tuning values at h = 0, shares of origins\n")
for (wh in c("kn", "kn0")) { kn <- Filter(function(k) !is.null(k) && k$origin >= FIRST_COMMON, get_R("w0", 0L)$cc[[wh]]); cat(wh, "lam2:"); print(round(prop.table(table(vapply(kn, function(k) k$lam2, 0))), 3)); cat(wh, "lam1:"); print(round(prop.table(table(vapply(kn, function(k) k$lam1, 0))), 3)); cat(wh, "c:"); print(round(prop.table(table(vapply(kn, function(k) k$hm, 0))), 3)) }
for (wh in c("kn", "kn0")) { kn <- Filter(function(k) !is.null(k) && k$origin + 1L >= FIRST_COMMON, get_R("all", 1L)$cc[[wh]]); cat("all h1", wh, "lam2:"); print(round(prop.table(table(vapply(kn, function(k) k$lam2, 0))), 3)) }
cat("\nConcentration of the gain at h = 0: share of the total fall in squared error from the five best weeks\n")
for (me in c("kn", "kn0", "lf", "nl", "krr")) { E <- get_E("w0", 0L); d <- E$seasonal^2 - E[[me]]^2; o <- order(d, decreasing = TRUE)[1:5]; cat(me, "total", round(sum(d), 3), "share", round(sum(d[o]) / sum(d), 3), "\n") }
cat("\nWeekly anomalies, whole sample, after a trend and two harmonics: autocorrelation at lags 1 and 2, correlation with the anomaly of log weekly O3 in the same week and in the next week\n")
Xw <- season_design(B$wk_end - 3L, B$wk_end[1L] - 3L); ya <- residuals(lm(B$y ~ Xw - 1)); nw <- length(ya)
cat("O3 anomaly: acf", round(acf(ya, lag.max = 4L, plot = FALSE)$acf[-1L], 3), "\n")
for (v in colnames(B$lx)) { wk <- vapply(seq_along(B$wk_end), function(w) mean(B$lx[(B$end_pos[w] - 6L):B$end_pos[w], v]), 0); a <- residuals(lm(wk ~ Xw - 1)); ac <- acf(a, lag.max = 2L, plot = FALSE)$acf[-1L]
  cat(sprintf("%-5s acf %.3f %.3f  corr with O3 same week %.3f  next week %.3f\n", v, ac[1L], ac[2L], cor(a, ya), cor(a[-nw], ya[-1L]))) }
cat("figures and tables written\n")
