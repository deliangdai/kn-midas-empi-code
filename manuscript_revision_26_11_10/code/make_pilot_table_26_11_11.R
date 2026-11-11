# Table of all ten cells of the pilot behind Proposition 2 (major concern M8(ii) of the report of 2026-11-10).
# Reads the stored results of rebuild_26_11_04/pilot4_26_11_04.R and writes tables/tab_pilot_all_26_11_11.tex.
# No new simulation is run. Usage, from manuscript_revision_26_11_10/code: Rscript make_pilot_table_26_11_11.R
src <- file.path("..", "..", "rebuild_26_11_04", "results", "pilot4_26_11_04.rds")
stopifnot(file.exists(src))
O <- readRDS(src)
cells <- c("A1", "A2", "A3", "B2", "B3", "C2", "D2", "E2", "F2", "G3")
stopifnot(setequal(unique(O$cell), cells))
design <- data.frame(
  cell = cells,
  T = c(200, 200, 200, 100, 100, 100, 200, 200, 100, 200),
  J = c(100, 100, 100, 100, 100, 50, 100, 100, 8, 16),
  phi = c(1, 2, 3, 2, 3, 2, 2, 2, 2, 3),
  th = c("slow", "slow", "slow", "slow", "slow", "slow", "fast", "flat", "slow", "flat"),
  s2 = c("0.01", "0.01", "0.01", "0.125", "0.125", "0.01", "0.01", "0.01", "0.125", "0.125"),
  stringsAsFactors = FALSE)
cols <- c("mae", "phi_mse", "beta_l1", "phi_scale", "b2")
get <- function(method, cell) {
  d <- O[O$method == method & O$cell == cell, ]
  stopifnot(nrow(d) == 40L, !any(d$failed), all(is.finite(as.matrix(d[, cols]))))
  d
}
fmt_b2 <- function(v) {
  if (v >= 1e4) {
    e <- floor(log10(v)); m <- round(v / 10^e, 1)
    if (m >= 10) { m <- m / 10; e <- e + 1 }
    sprintf("$%.1f\\times10^{%d}$", m, e)
  } else if (v >= 10) sprintf("%.0f", v) else if (v >= 1) sprintf("%.2f", v) else sprintf("%.3f", v)
}
rows <- character(0)
S <- NULL
for (i in seq_along(cells)) {
  h <- get("base", cells[i]); s <- get("simp", cells[i])
  S <- rbind(S, data.frame(cell = cells[i],
    mae_h = mean(h$mae), mae_s = mean(s$mae), phi_h = mean(h$phi_mse), phi_s = mean(s$phi_mse),
    beta_h = mean(h$beta_l1), beta_s = mean(s$beta_l1), sc_h = mean(h$phi_scale), sc_s = mean(s$phi_scale),
    b2_h = mean(h$b2), b2med_h = median(h$b2), b2_s = mean(s$b2), b2med_s = median(s$b2),
    share_h_above1 = mean(h$b2 > 1), share_s_above1 = mean(s$b2 > 1), b2max_s = max(s$b2)))
  z <- S[i, ]
  rows <- c(rows, sprintf("%s & %d & %d & $\\phi_%d$ & %s & %s & %.3f & %.3f & %.3f & %.3f & %.2f & %.2f & %.2f & %.2f & %s & %s & %s \\\\",
    cells[i], design$T[i], design$J[i], design$phi[i], design$th[i], design$s2[i],
    z$mae_h, z$mae_s, z$phi_h, z$phi_s, z$beta_h, z$beta_s, z$sc_h, z$sc_s,
    fmt_b2(z$b2_h), fmt_b2(z$b2med_h), fmt_b2(z$b2_s)))
}
tex <- c(
  "\\begin{table}[htbp]",
  "\\centering",
  "\\scriptsize",
  "\\setlength{\\tabcolsep}{3pt}",
  "\\caption{All ten cells of the pilot, 40 replications per cell, for KN-MIDAS on the hyperplane (H) and on the simplex (S). The regressor is i.i.d.\\ except in cell C2, where it is the AR(1) regressor, and $m=7$ at $J=100$, $m=3$ at $J=50$ and $m=J$ otherwise. All entries are means over the replications except the column headed median. Scale and $\\|\\tilde{\\boldsymbol{\\beta}}\\|_2^2$ are as in Table \\ref{tab:pilot4}.}\\label{tab:pilot_all}",
  "\\begin{tabular}{@{}lccccccccccccccccc@{}}",
  "\\toprule",
  " & & & & & & \\multicolumn{2}{c}{Forecast MAE} & \\multicolumn{2}{c}{$\\phi$ MSE} & \\multicolumn{2}{c}{$\\boldsymbol{\\beta}$ error} & \\multicolumn{2}{c}{Scale} & \\multicolumn{3}{c}{$\\|\\tilde{\\boldsymbol{\\beta}}\\|_2^2$} \\\\",
  "\\cmidrule(lr){7-8}\\cmidrule(lr){9-10}\\cmidrule(lr){11-12}\\cmidrule(lr){13-14}\\cmidrule(l){15-17}",
  "Cell & $T$ & $J$ & $\\phi$ & Weights & $\\sigma^2$ & H & S & H & S & H & S & H & S & H & H, median & S \\\\",
  "\\midrule",
  rows,
  "\\bottomrule",
  "\\end{tabular}",
  "\\end{table}")
out <- file.path("..", "tables", "tab_pilot_all_26_11_11.tex")
writeLines(tex, out)
cat("wrote", out, "\n\n")
options(width = 200)
print(cbind(cell = S$cell, signif(S[, -1], 4)), row.names = FALSE)
cat("\ncells with mean b2 on the hyperplane above 1e4:", paste(S$cell[S$b2_h > 1e4], collapse = " "), "\n")
cat("cells with mean b2 on the hyperplane above 1:", paste(S$cell[S$b2_h > 1], collapse = " "), "\n")
cat("cells with median b2 on the hyperplane above 1:", paste(S$cell[S$b2med_h > 1], collapse = " "), "\n")
cat("range of mean b2 on the simplex:", signif(range(S$b2_s), 3), " largest single value:", signif(max(S$b2max_s), 3), "\n")
cat("cell with the largest mean b2 on the hyperplane:", S$cell[which.max(S$b2_h)], "\n")
cat("simplex has lower mean MAE in:", paste(S$cell[S$mae_s < S$mae_h], collapse = " "), "\n")
cat("simplex has lower mean phi MSE in:", paste(S$cell[S$phi_s < S$phi_h], collapse = " "), "\n")
cat("simplex has lower mean beta error in:", paste(S$cell[S$beta_s < S$beta_h], collapse = " "), "\n")
cat("simplex has scale closer to one in:", paste(S$cell[abs(S$sc_s - 1) < abs(S$sc_h - 1)], collapse = " "), "\n")
cat("largest MAE gap in favour of the hyperplane:", signif(max(S$mae_s - S$mae_h), 3), "\n")
# Paired comparison of the forecast MAE, simplex minus hyperplane, by cell (t statistic over 40 replications).
for (cl in cells) {
  h <- get("base", cl); s <- get("simp", cl); stopifnot(identical(h$rep, s$rep))
  d <- s$mae - h$mae
  cat(sprintf("%s: mean MAE difference %+.4f, t = %+.2f\n", cl, mean(d), mean(d) / (sd(d) / sqrt(length(d)))))
}
