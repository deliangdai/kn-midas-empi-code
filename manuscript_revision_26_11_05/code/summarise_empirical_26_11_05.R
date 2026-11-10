# Tables and figures for the Beijing application. Usage: Rscript summarise_empirical_26_11_05.R
args <- commandArgs(FALSE)
this <- dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
base <- dirname(this); root <- dirname(base)
raw <- file.path(base, "results", "raw_empirical_26_11_05"); tabs <- file.path(base, "tables"); figs <- file.path(base, "figures")
source(file.path(this, "empirical_data_26_11_05.R"))
B <- load_beijing(file.path(root, "beijing-air-quality.csv"))
read_cfg <- function(set, h, J) {
  z <- readRDS(file.path(raw, sprintf("emp_%s_h%d_J%d.rds", set, h, J)))
  err <- sum(vapply(z$answers, function(a) !is.null(a$error), logical(1L)))
  nul <- sum(vapply(z$answers, is.null, logical(1L)))
  res <- do.call(rbind, lapply(z$answers, `[[`, "res"))
  list(res = res, kn = lapply(z$answers, `[[`, "kn"), kn0 = lapply(z$answers, `[[`, "kn0"), err = err, nul = nul)
}
dm_test <- function(e1, e2, h, loss) {
  d <- loss(e1) - loss(e2); n <- length(d); db <- mean(d)
  dc <- d - db
  g <- vapply(0:(h - 1L), function(k) sum(dc[(k + 1L):n] * dc[1L:(n - k)]) / n, numeric(1L))
  v <- g[1L] + if (h > 1L) 2 * sum(g[-1L]) else 0
  if (v <= 0) v <- g[1L]
  stat <- db / sqrt(v / n) * sqrt((n + 1 - 2 * h + h * (h - 1) / n) / n)
  c(stat = stat, p = 2 * pt(-abs(stat), n - 1L))
}
FIRST_COMMON <- which(B$end_pos - 55L >= 1L)[1L] + 2L * 4L + 260L - 1L
meth <- c("seasonal", "ar1", "nl", "np", "si", "krr", "fnp", "kn", "kn0")
lab <- c(seasonal = "Seasonal", ar1 = "AR(1)", nl = "NL", np = "NP", si = "SI", krr = "KRR", fnp = "FNP", kn = "KN", kn0 = "KN$^0$")
summ <- function(set, h, J) {
  cc <- read_cfg(set, h, J)
  # all horizons and regressor sets are evaluated on the same target weeks, the first one allowed by h = 4 and J = 55
  r <- cc$res; r <- r[r$target_week >= FIRST_COMMON, ]; r$e <- r$forecast - r$actual
  E <- reshape(r[, c("target_week", "method", "e")], idvar = "target_week", timevar = "method", direction = "wide"); names(E) <- sub("e.", "", names(E), fixed = TRUE)
  E <- E[order(E$target_week), ]
  ms <- intersect(meth, names(E))
  out <- do.call(rbind, lapply(ms, function(me) {
    data.frame(set = set, h = h, J = J, method = me, n = nrow(E), rmse = sqrt(mean(E[[me]]^2)), mae = mean(abs(E[[me]])),
               dm_sq = if (me == "kn") NA else dm_test(E$kn, E[[me]], h, function(z) z^2)[["p"]],
               dm_ab = if (me == "kn") NA else dm_test(E$kn, E[[me]], h, abs)[["p"]],
               d_sq = if (me == "kn") NA else mean(E$kn^2 - E[[me]]^2), d_ab = if (me == "kn") NA else mean(abs(E$kn) - abs(E[[me]])),
               flag = mean(r$flagged[r$method == me]), failed = mean(r$failed[r$method == me]), seconds = mean(r$seconds[r$method == me]))
  }))
  out$rel_rmse <- out$rmse / out$rmse[out$method == "seasonal"]; out$rel_mae <- out$mae / out$mae[out$method == "seasonal"]
  idx <- out$method != "kn"
  out$dm_sq_holm <- NA; out$dm_ab_holm <- NA
  out$dm_sq_holm[idx] <- p.adjust(out$dm_sq[idx], "holm"); out$dm_ab_holm[idx] <- p.adjust(out$dm_ab[idx], "holm")
  # against the seasonal benchmark, unadjusted
  out$dm_seas_sq <- vapply(out$method, function(me) if (me == "seasonal") NA_real_ else dm_test(E[[me]], E$seasonal, h, function(z) z^2)[["p"]], numeric(1L))
  kn <- Filter(function(k) !is.null(k) && k$origin + h >= FIRST_COMMON, cc$kn)
  tun <- data.frame(set = set, h = h, J = J, errors = cc$err, nulls = cc$nul, origins = length(kn),
                    lam2_top = mean(vapply(kn, function(k) k$lam2 == 1e3, logical(1L))), lam1_top = mean(vapply(kn, function(k) k$lam1 == 1e6, logical(1L))),
                    conv = mean(vapply(kn, function(k) isTRUE(k$conv), logical(1L))), hm1 = mean(vapply(kn, function(k) k$hm == 1, logical(1L))),
                    hm2 = mean(vapply(kn, function(k) k$hm == 2, logical(1L))), hm4 = mean(vapply(kn, function(k) k$hm == 4, logical(1L))))
  list(tab = out, E = E, tun = tun, cc = cc)
}
cfg <- rbind(expand.grid(set = c("own", "all"), h = c(1L, 2L, 4L), J = 55L, stringsAsFactors = FALSE), expand.grid(set = c("own", "all"), h = 1L, J = 27L, stringsAsFactors = FALSE))
R <- lapply(seq_len(nrow(cfg)), function(i) summ(cfg$set[i], cfg$h[i], cfg$J[i]))
TAB <- do.call(rbind, lapply(R, `[[`, "tab")); TUN <- do.call(rbind, lapply(R, `[[`, "tun"))
write.csv(TAB, file.path(base, "results", "empirical_summary_26_11_05.csv"), row.names = FALSE)
write.csv(TUN, file.path(base, "results", "empirical_tuning_26_11_05.csv"), row.names = FALSE)
options(width = 170)
print(cbind(TAB[, c("set", "h", "J", "method", "n")], round(TAB[, c("rmse", "mae", "rel_rmse", "rel_mae", "dm_sq", "dm_ab", "dm_sq_holm", "dm_ab_holm", "dm_seas_sq", "flag", "failed", "seconds")], 3)), row.names = FALSE)
print(cbind(TUN[, 1:6], round(TUN[, 7:12], 3)), row.names = FALSE)

fm <- function(v, d = 3) ifelse(is.finite(v), formatC(v, format = "f", digits = d), "")
panel <- function(J, col, holm, title, label, hs = c(1L, 2L, 4L), abs_col, cap) {
  lines <- c("\\begin{table}[htbp]", "\\centering", "\\footnotesize", "\\setlength{\\tabcolsep}{5pt}", sprintf("\\caption{%s}\\label{%s}", cap, label))
  n_col <- 2L * length(hs)
  lines <- c(lines, sprintf("\\begin{tabular}{l%s}", paste(rep("c", n_col), collapse = "")), "\\toprule",
             paste0(" & ", paste(sprintf("\\multicolumn{2}{c}{$h=%d$}", hs), collapse = " & "), " \\\\"),
             paste(sprintf("\\cmidrule(lr){%d-%d}", 2L * seq_along(hs), 2L * seq_along(hs) + 1L), collapse = ""),
             paste0("Method & ", paste(rep(c("O$_3$", "O$_3$, NO$_2$, PM$_{2.5}$"), length(hs)), collapse = " & "), " \\\\"), "\\midrule")
  q <- TAB[TAB$J == J, ]
  for (blk in list(list("rel_rmse", "dm_sq_holm", "RMSE relative to the seasonal benchmark"), list("rel_mae", "dm_ab_holm", "MAE relative to the seasonal benchmark"))) {
    lines <- c(lines, sprintf("\\multicolumn{%d}{l}{%s} \\\\", n_col + 1L, blk[[3]]))
    for (me in meth) {
      cells <- character(0)
      for (h in hs) for (s in c("own", "all")) {
        z <- q[q$method == me & q$h == h & q$set == s, ]
        if (!nrow(z)) { cells <- c(cells, ""); next }
        v <- fm(z[[blk[[1]]]]); st <- if (me != "kn" && is.finite(z[[blk[[2]]]]) && z[[blk[[2]]]] < 0.05) "$^*$" else ""
        cells <- c(cells, paste0(v, st))
      }
      lines <- c(lines, paste0(paste(c(lab[me], cells), collapse = " & "), " \\\\"))
    }
    if (blk[[1]] == "rel_rmse") lines <- c(lines, "\\midrule")
  }
  c(lines, "\\bottomrule", "\\end{tabular}", "\\end{table}", "")
}
writeLines(panel(55L, label = "tab:emp", cap = "Weekly ozone forecasts for Beijing, rolling window of 260 weeks, $J=55$, 338 target weeks from April 2019 to September 2025. The two columns at each horizon use daily O$_3$ alone and daily O$_3$, NO$_2$ and PM$_{2.5}$. The RMSE and MAE of the seasonal benchmark are in the text. A star marks a method that differs from KN at 5 percent by the Diebold-Mariano test with the correction of Harvey et al., with a Holm adjustment across methods within each column. KN$^0$ is KN without the one-standard-error rule."),
           file.path(tabs, "tab_emp_26_11_05.tex"))
writeLines(panel(27L, hs = 1L, label = "tab:emp27", cap = "Sensitivity of the Beijing application to the lag window, $J=27$, $h=1$. Entries as in Table 11 of the main paper."),
           file.path(tabs, "tab_emp27_26_11_05.tex"))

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
  mtext(xlab, 1, 1.6, cex = 0.72, col = ink2); mtext(ylab, 2, 2.3, cex = 0.72, col = ink2); mtext(main, 3, 0.2, cex = 0.8, col = ink, adj = 0)
}
## Figure: cumulative fall in squared error against the seasonal benchmark, h = 1
get_E <- function(set, h, J) R[[which(cfg$set == set & cfg$h == h & cfg$J == J)]]$E
pdf(file.path(figs, "fig_emp_errors_26_11_05.pdf"), width = 7.2, height = 3.2, family = "Helvetica")
par(mfrow = c(1, 2), mar = c(2.7, 3.6, 1.6, 2.6))
for (s in c("own", "all")) {
  E <- get_E(s, 1L, 55L); dts <- B$wk_end[E$target_week]
  ms <- c("kn", "fnp", "nl", "np"); cols <- c(kn = blue, fnp = orange, nl = aqua, np = yellow); labs <- c(kn = "KN", fnp = "FNP", nl = "NL", np = "NP")
  cu <- lapply(ms, function(me) cumsum(E$seasonal^2 - E[[me]]^2)); names(cu) <- ms
  yl <- range(unlist(cu), 0)
  yrs <- as.Date(paste0(2020:2025, "-01-01"))
  frame_plot(as.numeric(range(dts)), yl, xlab = "", ylab = "Cumulative fall in squared error", main = if (s == "own") "Daily O3 alone" else "Daily O3, NO2 and PM2.5", xat = as.numeric(yrs), xlabs = 2020:2025)
  abline(h = 0, col = axis_col, lwd = 0.75)
  for (me in rev(ms)) lines(as.numeric(dts), cu[[me]], col = cols[me], lwd = 2)
  par(xpd = NA)
  ends <- sapply(cu, function(v) tail(v, 1L)); ord <- order(ends); gap <- diff(yl) * 0.07; yy <- ends[ord]
  for (k in seq_along(yy)[-1L]) if (yy[k] - yy[k - 1L] < gap) yy[k] <- yy[k - 1L] + gap
  text(as.numeric(max(dts)) + 40, yy, labs[ms[ord]], adj = c(0, 0.5), cex = 0.72, col = ink2)
  points(rep(as.numeric(max(dts)) + 15, length(yy)), yy, pch = 15, col = cols[ms[ord]], cex = 0.55)
  par(xpd = FALSE)
}
dev.off()
## Figure: fitted functions and weights across origins, set all, h = 1
cc <- R[[which(cfg$set == "all" & cfg$h == 1L & cfg$J == 55L)]]$cc
kn <- Filter(function(k) !is.null(k) && k$origin + 1L >= FIRST_COMMON, cc$kn); PHI_GRID <- seq(-1.5, 1.5, by = 0.05)
nm <- c("O3", "NO2", "PM2.5")
# the range of anomalies actually seen, to limit the plotted range for each regressor
pdf(file.path(figs, "fig_emp_fit_26_11_05.pdf"), width = 7.2, height = 4.6, family = "Helvetica")
layout(matrix(1:6, 2, 3, byrow = TRUE)); par(mar = c(2.8, 3.4, 1.6, 0.8))
for (i in 1:3) {
  Ph <- do.call(rbind, lapply(kn, function(k) { v <- k$phi[[i]]; v - v[PHI_GRID == 0] }))
  qs <- apply(Ph, 2, quantile, c(.05, .5, .95))
  use <- abs(PHI_GRID) <= 1.2
  frame_plot(range(PHI_GRID[use]), range(qs[, use]), xlab = "Anomaly of the daily log", ylab = if (i == 1) "Fitted function, zero at x = 0" else "", main = nm[i])
  polygon(c(PHI_GRID[use], rev(PHI_GRID[use])), c(qs[1, use], rev(qs[3, use])), col = add_alpha(blue, 0.18), border = NA)
  lines(PHI_GRID[use], qs[2, use], col = blue, lwd = 2)
}
lags <- 0:55
for (i in 1:3) {
  Bt <- do.call(rbind, lapply(kn, function(k) k$beta[[i]]))
  qs <- apply(Bt, 2, quantile, c(.05, .5, .95))
  frame_plot(range(lags), c(0, max(qs[3, ]) * 1.05), xlab = "Lag in days", ylab = if (i == 1) "Lag weight" else "", main = "")
  polygon(c(lags, rev(lags)), c(qs[1, ], rev(qs[3, ])), col = add_alpha(blue, 0.18), border = NA)
  lines(lags, qs[2, ], col = blue, lwd = 2)
}
dev.off()
## extra numbers for the text
cat("\nData: days", nrow(B$lx), "weeks", length(B$y), "missing", B$missing, "weeks with fewer than four observed days", sum(B$ndays < 4L), "\n")
for (s in c("own", "all")) for (h in c(1L, 2L, 4L)) { z <- TAB[TAB$set == s & TAB$h == h & TAB$J == 55L & TAB$method == "seasonal", ]; cat(s, h, "seasonal rmse", round(z$rmse, 3), "mae", round(z$mae, 3), "\n") }
ex <- function(set, h) {
  E <- get_E(set, h, 55L); dts <- B$wk_end[E$target_week]; keep <- format(dts, "%Y") != "2020"
  c(all = mean(E$kn^2) / mean(E$seasonal^2), ex2020 = mean(E$kn[keep]^2) / mean(E$seasonal[keep]^2), nl_ex = mean(E$nl[keep]^2) / mean(E$seasonal[keep]^2))
}
print(round(rbind(own1 = ex("own", 1L), all1 = ex("all", 1L)), 3))
cat("\nBy season, h = 1, RMSE relative to seasonal, set all:\n")
E <- get_E("all", 1L, 55L); mo <- as.numeric(format(B$wk_end[E$target_week], "%m")); sn <- ifelse(mo %in% 5:9, "May-Sep", "Oct-Apr")
print(round(sapply(split(E[, c("seasonal", "ar1", "nl", "np", "krr", "fnp", "kn", "kn0")], sn), function(q) sqrt(colMeans(q^2)) / sqrt(mean(q$seasonal^2))), 3))
print(table(sn))
cat("figures and tables written\n")

## further numbers quoted in the text, all computed from the same stored forecasts
cat("\nPairwise Diebold-Mariano p values, h = 1, J = 55, squared and absolute loss, no multiplicity adjustment:\n")
pw <- function(set, a, b, h = 1L, J = 55L) { E <- get_E(set, h, J); c(sq = dm_test(E[[a]], E[[b]], h, function(z) z^2)[["p"]], ab = dm_test(E[[a]], E[[b]], h, abs)[["p"]]) }
for (s in c("own", "all")) for (pr in list(c("kn0", "nl"), c("kn0", "ar1"), c("nl", "ar1"), c("kn", "ar1"), c("kn0", "seasonal"), c("nl", "seasonal"))) cat(s, pr[1], "vs", pr[2], round(pw(s, pr[1], pr[2]), 3), "\n")
cat("\nStandard deviation of the forecast anomaly, forecast minus the seasonal mean of the target week, h = 1, J = 55:\n")
fa <- function(set, h = 1L, J = 55L) { r <- R[[which(cfg$set == set & cfg$h == h & cfg$J == J)]]$cc$res; r <- r[r$target_week >= FIRST_COMMON, ]; tapply(r$forecast - r$seasonal_mean, r$method, sd) }
print(round(rbind(own = fa("own")[c("ar1", "nl", "np", "krr", "fnp", "kn", "kn0")], all = fa("all")[c("ar1", "nl", "np", "krr", "fnp", "kn", "kn0")]), 3))
cat("sd of the actual anomaly:", round(sd({ r <- R[[1]]$cc$res; r <- r[r$target_week >= FIRST_COMMON & r$method == "kn", ]; r$actual - r$seasonal_mean }), 3), "\n")
cat("\nShare of the fitted weight on lags 0 to 6, and mean lag, median over origins, h = 1, J = 55, set all:\n")
lagw <- function(z, i) { lst <- Filter(function(k) !is.null(k) && k$origin + 1L >= FIRST_COMMON, z); c(share06 = median(vapply(lst, function(k) sum(k$beta[[i]][1:7]), 0)), meanlag = median(vapply(lst, function(k) sum(k$beta[[i]] * (0:55)), 0))) }
cc <- R[[which(cfg$set == "all" & cfg$h == 1L & cfg$J == 55L)]]$cc
print(round(rbind(kn_o3 = lagw(cc$kn, 1), kn_no2 = lagw(cc$kn, 2), kn_pm = lagw(cc$kn, 3), kn0_o3 = lagw(cc$kn0, 1), kn0_no2 = lagw(cc$kn0, 2), kn0_pm = lagw(cc$kn0, 3)), 3))
cat("\nSelected lambda2 and lambda1 at h = 1, J = 55, set all: share of origins by value\n")
kk <- Filter(function(k) !is.null(k) && k$origin + 1L >= FIRST_COMMON, cc$kn); print(round(table(vapply(kk, function(k) k$lam2, 0)) / length(kk), 3)); print(round(table(vapply(kk, function(k) k$lam1, 0)) / length(kk), 3))
kk0 <- Filter(function(k) !is.null(k) && k$origin + 1L >= FIRST_COMMON, cc$kn0); print(round(table(vapply(kk0, function(k) k$lam2, 0)) / length(kk0), 3))
cat("\nFitted amplitude, 95th minus 5th percentile of the phi value on the plotted grid, median over origins, KN and KN0, set all, h = 1:\n")
amp <- function(z, i) { lst <- Filter(function(k) !is.null(k) && k$origin + 1L >= FIRST_COMMON, z); median(vapply(lst, function(k) { v <- k$phi[[i]][abs(PHI_GRID) <= 1.2]; max(v) - min(v) }, 0)) }
print(round(rbind(kn = sapply(1:3, function(i) amp(cc$kn, i)), kn0 = sapply(1:3, function(i) amp(cc$kn0, i))), 3))
cat("KN flag and fail shares by config:\n"); print(aggregate(cbind(flag, failed) ~ method, TAB, max))
cat("mean seconds per origin, set all and own, J = 55:\n"); print(round(tapply(TAB$seconds[TAB$J == 55L & TAB$set == "all"], TAB$method[TAB$J == 55L & TAB$set == "all"], mean), 2)); print(round(tapply(TAB$seconds[TAB$J == 55L & TAB$set == "own"], TAB$method[TAB$J == 55L & TAB$set == "own"], mean), 2))
cat("\nConcentration of the gain, h = 1, J = 55: share of the total fall in squared error from the five best weeks, and their dates\n")
for (pr in list(c("own", "nl"), c("all", "nl"), c("own", "kn0"), c("all", "kn0"), c("own", "kn"), c("all", "kn"))) {
  E <- get_E(pr[1], 1L, 55L); d <- E$seasonal^2 - E[[pr[2]]]^2; o <- order(d, decreasing = TRUE)[1:5]
  cat(pr[1], pr[2], "total", round(sum(d), 3), "share of five best", round(sum(d[o]) / sum(d), 3), "weeks", format(B$wk_end[E$target_week[o]]), "\n")
}
cat("\nRMSE ratios to seasonal with and without 2020, h = 1, J = 55\n")
for (s in c("own", "all")) { E <- get_E(s, 1L, 55L); keep <- format(B$wk_end[E$target_week], "%Y") != "2020"
  for (me in c("ar1", "nl", "kn", "kn0")) cat(s, me, "all", round(sqrt(mean(E[[me]]^2) / mean(E$seasonal^2)), 3), "ex2020", round(sqrt(mean(E[[me]][keep]^2) / mean(E$seasonal[keep]^2)), 3), "\n") }
cat("first and last target dates:", format(B$wk_end[FIRST_COMMON]), format(tail(B$wk_end, 1L)), "\n")

## Table of selected tuning values, for the Supplementary Material
source(file.path(this, "table_emp_tuning_26_11_05.R"), local = TRUE)
