# Carries the tables of the rerun into the manuscript. Numbers are not touched. Only the noise labels, the type size and
# the captions change, so that the manuscript names the two noise levels by their values.
# This is manuscript_revision_26_11_05/code/convert_tables_26_11_05.R, reading from the given folder of tables. The table files keep the date of the original script, because the tables of the
# first revision had the same names and the main paper reads them by these names.
# Usage: Rscript convert_tables_final_26_11_05.R <src_tables> <dst_tables> <dst_figures>
args <- commandArgs(FALSE)
this <- dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
root <- dirname(dirname(this))
ca <- commandArgs(TRUE)
src <- ca[1]; dst <- ca[2]; fig <- ca[3]
dir.create(dst, showWarnings = FALSE); dir.create(fig, showWarnings = FALSE)
new_caption <- function(lines, cap) {
  i <- grep("^\\\\caption\\{", lines)[1L]
  lab <- regmatches(lines[i], regexpr("\\\\label\\{[^}]*\\}", lines[i]))
  if (!length(lab)) { lab <- trimws(lines[i + 1L]); if (grepl("^\\\\label", lab)) lines[i + 1L] <- "" else lab <- "" }
  lines[i] <- paste0("\\caption{", cap, "}", lab)
  lines
}
relabel <- function(lines) {
  lines <- gsub("Stated noise, $\\sigma^2=0.125$", "$\\sigma^2=0.125$", lines, fixed = TRUE)
  lines <- gsub("Coded noise, $\\sigma=0.1$", "$\\sigma=0.1$", lines, fixed = TRUE)
  lines <- sub("^stated &", "0.354 &", lines); lines <- sub("^coded &", "0.1 &", lines)
  lines <- gsub(" & stated & ", " & 0.354 & ", lines, fixed = TRUE); lines <- gsub(" & coded & ", " & 0.1 & ", lines, fixed = TRUE)
  lines <- sub("^Noise & ", "$\\\\sigma$ & ", lines)
  lines <- gsub("& Noise & ", "& $\\sigma$ & ", lines, fixed = TRUE)
  lines
}
size <- function(lines, s) { lines[lines == "\\small" | lines == "\\footnotesize"] <- paste0("\\", s); lines }
io <- function(file, out, cap = NULL, s = NULL, drop_lines = NULL) {
  l <- relabel(readLines(file.path(src, file)))
  if (!is.null(cap)) l <- new_caption(l, cap)
  if (!is.null(s)) l <- size(l, s)
  writeLines(l[nzchar(l)], file.path(dst, out))
}
io("tab_overall_26_11_04.tex", "tab_overall_26_11_05.tex", "Median over cells of the forecast MAE relative to the oracle, by grid, noise level $\\sigma$ and function. FNP-MIDAS runs on a subset of grid A, so its entries there come from 36 of the 216 cells. In grids A and B, FNP-MIDAS uses the first 200 replications of each cell and the other methods all 1000. The lowest value among the feasible methods is in bold.", "footnotesize")
io("tab_counts_26_11_04.tex", "tab_counts_26_11_05.tex", "KN-MIDAS against each benchmark in grids A and B. Each entry gives the number of cells where KN-MIDAS is significantly better, not significantly different, or significantly worse, using paired $t$ tests on the replication MAE with a Holm adjustment across cells for each benchmark. The tests use 1000 replications per cell, except against FNP-MIDAS, which runs on the first 200 replications of the 60 cells with $J=100$ and $m=7$.", "footnotesize")
io("tab_counts_c_26_11_04.tex", "tab_counts_c_26_11_05.tex", "KN-MIDAS against each benchmark in grid C, the design of Wei and Nason. Entries as in Table \\ref{tab:counts}, with the Holm adjustment across the 243 cells of this grid.", "footnotesize")
io("tab_estimation_26_11_04.tex", "tab_estimation_26_11_05.tex", "Error in the lag weights and in the component function, with $J=100$, $m=7$ and an i.i.d.\\ regressor, over 1000 replications per cell and 200 for FNP-MIDAS. The weights error is $\\sum_j|\\tilde\\beta_j-c_j|$ after scaling to unit $L_1$ norm. The function error is the centred MSE against $1.5\\phi$ on 400 fresh draws of $x$.", "footnotesize")
io("tab_factors_26_11_04.tex", "tab_factors_26_11_05.tex", "KN-MIDAS in grid A by design factor. Each entry is the median over the cells at that level, for that $\\phi$.", "footnotesize")
io("tab_kn_fnp_26_11_04.tex", "tab_kn_fnp_26_11_05.tex", "KN-MIDAS against FNP-MIDAS in grid C. Ratio is the median over cells of KN divided by FNP, and KN lower counts the cells where KN-MIDAS has the lower value. Ratios below one favour KN-MIDAS.", "footnotesize")
io("tab_grid_d_26_11_04.tex", "tab_grid_d_26_11_05.tex", "Grid D, a lag profile that changes sign at lag 10, with negative mass 0.40 against total 1, at $J=100$, $m=7$ and an i.i.d.\\ regressor. KN$^*$ is KN-MIDAS with the non-negativity constraint removed. The $\\beta$ error is computed after scaling both vectors to unit $L_1$ norm.", "footnotesize")
io("tab_sens_se_26_11_04.tex", "tab_sens_se_26_11_05.tex", NULL, "footnotesize")
io("tab_sens_fnp_26_11_04.tex", "tab_sens_fnp_26_11_05.tex", NULL, "scriptsize")
io("tab_comparators_26_11_04.tex", "tab_comparators_26_11_05.tex", NULL, "footnotesize")
io("tables_for_manuscript_26_11_04.tex", "tab_kn_layout_26_11_05.tex", NULL, "footnotesize")
io("tab_grid_c_26_11_04.tex", "tab_grid_c_26_11_05.tex", NULL, "scriptsize")
# two captions inside multi-table files
f <- file.path(dst, "tab_comparators_26_11_05.tex"); l <- readLines(f)
l <- gsub("noise as stated in the manuscript ($\\sigma^2=0.125$)", "$\\sigma^2=0.125$", l, fixed = TRUE)
l <- gsub("noise as in the earlier code ($\\sigma=0.1$)", "$\\sigma=0.1$", l, fixed = TRUE)
l <- gsub("The lowest value among feasible methods is in bold.", "FNP-MIDAS uses 200 replications per cell and the other methods 1000. The lowest value among feasible methods is in bold.", l, fixed = TRUE)
stopifnot(sum(grepl("FNP-MIDAS uses 200 replications per cell", l, fixed = TRUE)) == 2L); writeLines(l, f)
file.copy(file.path(src, "fig_ratio_26_11_04.pdf"), file.path(fig, "fig_ratio_26_11_05.pdf"), overwrite = TRUE)
file.copy(file.path(src, "fig_curves_26_11_04.pdf"), file.path(fig, "fig_curves_26_11_05.pdf"), overwrite = TRUE)

# Figure of the block cross-validation scheme, from block_folds() with the settings of the method
pdf(file.path(fig, "fig_block_cv_26_11_05.pdf"), width = 6.4, height = 2.5, family = "Helvetica")
source(file.path(root, "rebuild_26_11_04", "kn_midas_core_26_11_04.R"), local = TRUE)
n <- 100L; K <- 5L; gap <- 8L
folds <- block_folds(n, K, gap)
tr_col <- "#2a78d6"; va_col <- "#eb6834"; gp_col <- "#e1e0d9"; ink2 <- "#52514e"
par(mar = c(2.6, 3.6, 2.2, 0.8))
plot.new(); plot.window(c(0.5, n + 0.5), c(0.4, K + 0.6))
for (k in seq_len(K)) {
  y0 <- K + 1L - k
  st <- rep("gap", n); st[folds[[k]]$train] <- "train"; st[folds[[k]]$val] <- "val"
  cols <- c(train = tr_col, val = va_col, gap = gp_col)[st]
  rect(seq_len(n) - 0.5, y0 - 0.32, seq_len(n) + 0.5, y0 + 0.32, col = cols, border = cols, lwd = 0.2)
}
axis(1, at = pretty(c(1, n), 5), col = "#c3c2b7", col.axis = ink2, tcl = -0.25, cex.axis = 0.8, mgp = c(2, 0.45, 0))
axis(2, at = K:1, labels = paste("Fold", 1:K), las = 1, tick = FALSE, col.axis = ink2, cex.axis = 0.8, mgp = c(2, 0.3, 0))
mtext("Training row", 1, 1.6, cex = 0.75, col = ink2)
par(xpd = NA)
ly <- K + 1.05; xs <- c(1, 31, 66)
labs <- c("Fitted on these rows", "Validation block", "Gap, not used")
for (i in 1:3) {
  rect(xs[i], ly - 0.13, xs[i] + 3.5, ly + 0.13, col = c(tr_col, va_col, gp_col)[i], border = NA)
  text(xs[i] + 4.5, ly, labs[i], adj = c(0, 0.5), cex = 0.8, col = ink2)
}
dev.off()
cat("tables and figures written\n")
