## Summariser for the revision of 2026-11-10, written on 2026-11-11.
##
## Reads the four result files of the revision
##   results/check_theory_26_11_10.csv      (check_theory_26_11_10.R)
##   results/sim_long_window_26_11_10.csv   (sim_long_window_26_11_10.R)
##   results/sim_extension_26_11_10.csv     (sim_extension_26_11_10.R, the held-out design)
##   results/sim_ablation_26_11_11.csv      (sim_ablation_26_11_11.R)
## and writes the LaTeX tables that the main paper and the supplement input:
##   tables/tab_descent_26_11_11.tex, tab_bound_check_26_11_11.tex, tab_long_window_26_11_11.tex,
##   tab_heldout_26_11_11.tex, tab_heldout_counts_26_11_11.tex, tab_heldout_est_26_11_11.tex,
##   tab_heldout_cells_26_11_11.tex, tab_ablation_26_11_11.tex, tab_lambda1_26_11_11.tex
## It also prints every number that the text of the revision quotes from these runs.
##
## Usage:  Rscript make_tables_26_11_11.R

args_all <- commandArgs(FALSE)
f_arg <- sub("^--file=", "", args_all[grep("^--file=", args_all)])
here <- if (length(f_arg)) dirname(normalizePath(f_arg)) else getwd()
res_dir <- file.path(here, "..", "results")
tab_dir <- file.path(here, "..", "tables")
dir.create(tab_dir, showWarnings = FALSE, recursive = TRUE)
options(width = 200)

fd <- function(x, k = 3) formatC(x, format = "f", digits = k)
sg <- function(x, k = 3) sub("\\.$", "", formatC(signif(x, k), format = "fg", digits = k, flag = "#"))
sci <- function(x) {
  if (!is.finite(x) || x == 0) return("0")
  e <- floor(log10(abs(x))); m <- round(x / 10^e, 1)
  if (abs(m) >= 10) { m <- m / 10; e <- e + 1 }
  paste0("$", formatC(m, format = "f", digits = 1), "\\times10^{", e, "}$")
}
bold_low <- function(v, k = 3) {
  s <- fd(v, k); r <- round(v, k); s[is.na(v)] <- "--"
  hit <- which(!is.na(r) & r == min(r, na.rm = TRUE))
  s[hit] <- paste0("\\textbf{", s[hit], "}")
  s
}
row <- function(...) paste0(paste(c(...), collapse = " & "), " \\\\")
wr <- function(lines, name) {
  con <- file(file.path(tab_dir, name), open = "wb")
  writeLines(lines, con, sep = "\n")
  close(con)
  cat("wrote", name, "\n")
}
head_tab <- function(caption, label, spec, size = "\\footnotesize", sep = "4pt") {
  c("\\begin{table}[htbp]", "\\centering", size, paste0("\\setlength{\\tabcolsep}{", sep, "}"),
    paste0("\\caption{", caption, "}\\label{", label, "}"), paste0("\\begin{tabular}{", spec, "}"), "\\toprule")
}
foot_tab <- c("\\bottomrule", "\\end{tabular}", "\\end{table}")
wide <- function(dat, v, m) { z <- dat[dat$method == m, ]; tapply(z[[v]], list(z$cell_id, z$rep), mean) }
pt <- function(a, b) {
  dd <- a - b; dd <- dd[!is.na(dd)]
  if (length(dd) < 2L || sd(dd) == 0) return(c(0, 1))
  c(mean(dd), t.test(dd)$p.value)
}
## paired t tests of method ref against method m on variable v, one test per cell, Holm over the cells in keep
pair_tests <- function(dat, ref, m, v = "mae", keep = NULL) {
  A <- wide(dat, v, ref); B <- wide(dat, v, m)
  if (!is.null(keep)) { A <- A[as.character(keep), , drop = FALSE]; B <- B[as.character(keep), , drop = FALSE] }
  cols <- intersect(colnames(A)[colSums(!is.na(A)) > 0], colnames(B)[colSums(!is.na(B)) > 0])
  r <- t(sapply(seq_len(nrow(A)), function(i) pt(A[i, cols], B[i, cols])))
  padj <- p.adjust(r[, 2], "holm")
  data.frame(cell_id = as.integer(rownames(A)), diff = r[, 1], padj = padj,
             lower = padj < 0.05 & r[, 1] < 0, higher = padj < 0.05 & r[, 1] > 0, n = length(cols))
}
cmean <- function(dat, v, m) { z <- dat[dat$method == m, ]; tapply(z[[v]], z$cell_id, mean) }
## ratio of the cell mean of a method to the cell mean of the oracle over the replications that the method has
ratio_cell <- function(dat, m, v = "mae") {
  z <- dat[dat$method == m, c("cell_id", "rep", v)]
  o <- dat[dat$method == "oracle", c("cell_id", "rep", v)]
  zz <- merge(z, o, by = c("cell_id", "rep"), suffixes = c("", ".o"))
  tapply(zz[[v]], zz$cell_id, mean) / tapply(zz[[paste0(v, ".o")]], zz$cell_id, mean)
}

## ------------------------------------------------------------------------------------------------------
## 1. Check of the theory: descent diagnostics and the two sides of the bound of Corollary 1
## ------------------------------------------------------------------------------------------------------
th <- read.csv(file.path(res_dir, "check_theory_26_11_10.csv"), stringsAsFactors = FALSE)
th$rel <- abs(th$Q_decay - th$Q_flat) / pmin(th$Q_decay, th$Q_flat)
th$gap <- (th$Q_hat - th$Q_best) / th$Q_best
th$sw <- pmax(th$it_decay, th$it_flat)
th$rhs_flat <- th$approx_flat + th$ridge_flat + th$pen_flat + th$noise_term
th$rhs_decay <- th$approx_decay + th$ridge_decay + th$pen_decay + th$noise_term
th$rhs_true <- th$approx_true + th$ridge_true + th$pen_true + th$noise_term + th$sy^2 * th$r_s / th$T
th$rhs_min <- pmin(th$rhs_flat, th$rhs_decay, th$rhs_true)
cs <- split(th, th$cell_id)

cat("\n== 1. THEORY CHECK ==\n")
cat("replications:", nrow(th), " cells:", length(cs), " per cell:", paste(sapply(cs, nrow), collapse = " "), "\n")
cat("r_s > 0 in", sum(th$r_s > 0), "replications,  Q_hat <= Q_true in", sum(th$Q_hat <= th$Q_true), "\n")
cat("runs stopped at the cap: two starts", sum(!th$conv_decay | !th$conv_flat), ", any of the 13 runs", sum(th$n_cap > 0), "\n")
cat("largest relative rise of the objective between sweeps:", signif(max(th$mono), 3), "\n")
cat("largest difference between the kept weights and those of kn_fit_cv:", signif(max(th$same_fit), 3), "\n")
cat("inequality holds, share of replications (flat, decaying, true weights):",
    mean(th$lhs <= th$rhs_flat), mean(th$lhs <= th$rhs_decay), mean(th$lhs <= th$rhs_true), "\n")
cat("right side below v, number of replications: flat", sum(th$rhs_flat < th$sigvar), " decaying", sum(th$rhs_decay < th$sigvar),
    " true", sum(th$rhs_true < th$sigvar), " smallest of the three", sum(th$rhs_min < th$sigvar), "\n")
cat("smallest ratio of the smallest right side to v:", signif(min(th$rhs_min / th$sigvar), 4), "\n")
cat("left side below v, share of replications:", signif(mean(th$lhs < th$sigvar), 4), "\n")
cat("two starts differ by more than 1e-6 (relative), all cells:", signif(mean(th$rel > 1e-6), 4),
    "  by more than 1e-3:", signif(mean(th$rel > 1e-3), 4), "\n")
cat("kept fit above the best of 13 by more than 1e-6:", signif(mean(th$gap > 1e-6), 4), "  by more than 1e-3:",
    signif(mean(th$gap > 1e-3), 4), "  largest:", signif(max(th$gap), 4), "\n")
sm <- sapply(cs, function(z) c(
  T = z$T[1], J = z$J[1], m = z$m[1], s2 = z$s2[1],
  d6 = mean(z$rel > 1e-6), d3 = mean(z$rel > 1e-3), dmax = max(z$rel),
  sw_med = median(z$sw), sw_max = max(z$sw),
  g6 = mean(z$gap > 1e-6), g3 = mean(z$gap > 1e-3), gmax = max(z$gap),
  v = median(z$sigvar), ins = median(z$ins), lhs = median(z$lhs),
  rhs = median(z$rhs_flat), rhs_decay = median(z$rhs_decay), rhs_true = median(z$rhs_true), noise = median(z$noise_term),
  min_rl = min(z$rhs_flat / z$lhs), min_rv = min(z$rhs_flat / z$sigvar), min_rv_any = min(z$rhs_min / z$sigvar),
  W_med = median(z$W_ratio), W_max = max(z$W_ratio), rho = z$rho[1],
  kept_decay = mean(z$kept == "decay"), lam2_med = median(z$lam2), lam1_med = median(z$lam1),
  ins_below_v = mean(z$ins < z$sigvar), oos_med = median(z$oos)))
print(signif(sm, 4))
cat("selected lambda_2 by cell\n"); print(table(th$cell_id, th$lam2))
prof <- sapply(cs, function(z) z$profile[1])

cap1 <- paste0(
  "Descent diagnostics for Algorithm \\ref{alg:kn-midas} at the tuning values selected by cross-validation, with 500 replications per cell, ",
  "one i.i.d.\\ standard normal regressor and $\\phi_2$. ",
  "The columns under Two starts give the percentage of replications in which the final values of $\\check Q$ from the decaying and the flat start ",
  "differ by more than $10^{-6}$ and by more than $10^{-3}$ in relative terms, and the largest relative difference. ",
  "Sweeps are counted for the longer of the two runs. ",
  "The last three columns compare the kept fit in the same way with the lowest final value among 13 runs, ",
  "namely the two starts, a start at the true weights and ten starts drawn uniformly on the simplex. ",
  "No run reached $K_{\\max}=50$.")
lines <- c(head_tab(cap1, "tab:descent", "cccclccccccccc", sep = "2.2pt"),
  " & & & & & & \\multicolumn{3}{c}{Two starts} & \\multicolumn{2}{c}{Sweeps} & \\multicolumn{3}{c}{Kept fit against best of 13} \\\\",
  "\\cmidrule(lr){7-9}\\cmidrule(lr){10-11}\\cmidrule(lr){12-14}",
  "Cell & $T$ & $J$ & $m$ & Weights & $\\sigma$ & $>10^{-6}$ & $>10^{-3}$ & largest & median & largest & $>10^{-6}$ & $>10^{-3}$ & largest \\\\",
  "\\midrule")
for (i in seq_along(cs)) {
  s <- sm[, i]
  lines <- c(lines, row(i, s["T"], s["J"], s["m"], prof[i], fd(sqrt(s["s2"]), 3),
    fd(100 * s["d6"], 1), fd(100 * s["d3"], 1), sci(s["dmax"]), fd(s["sw_med"], 0), fd(s["sw_max"], 0),
    fd(100 * s["g6"], 1), fd(100 * s["g3"], 1), sci(s["gmax"])))
}
wr(c(lines, foot_tab), "tab_descent_26_11_11.tex")

cap2 <- paste0(
  "The two sides of the inequality of Corollary \\ref{cor:algorithm} in the six cells of Table \\ref{tab:descent}, with $\\delta=0.05$ and $b=3$. ",
  "Entries in columns 2 to 6 are medians over 500 replications. ",
  "Error is $T^{-1}\\|\\mathbf{C}(\\boldsymbol{\\mu}-\\hat{\\mathbf{g}})\\|_2^2$, Left is the left side, ",
  "and Right is the right side with the flat start as $\\boldsymbol{\\beta}^{(0)}$ and with the $\\phi^\\circ\\in\\mathcal{S}$ that minimises the sum of its first two terms. ",
  "Last term is $2\\sigma^2\\rho^2/\\lambda_2$ at the selected $\\lambda_2$. ",
  "The two ratios are the smallest values over the replications. ",
  "The last three columns give the median and the largest value of $W/(\\sigma T^{1/2})$, with $W$ as in the proof of Proposition \\ref{prop:bound}, and the value $\\rho$ that bounds it on the event of that proposition.")
lines <- c(head_tab(cap2, "tab:bound_check", "ccccccccccc"),
  " & & & & & & \\multicolumn{2}{c}{Smallest ratio} & \\multicolumn{3}{c}{$W/(\\sigma T^{1/2})$} \\\\",
  "\\cmidrule(lr){7-8}\\cmidrule(lr){9-11}",
  "Cell & $v$ & Error & Left & Right & Last term & Right/Left & Right/$v$ & median & largest & $\\rho$ \\\\",
  "\\midrule")
for (i in seq_along(cs)) {
  s <- sm[, i]
  lines <- c(lines, row(i, sg(s["v"]), sg(s["ins"]), sg(s["lhs"]), sg(s["rhs"]), sg(s["noise"]),
    sg(s["min_rl"]), sg(s["min_rv"]), fd(s["W_med"], 2), fd(s["W_max"], 2), fd(s["rho"], 2)))
}
wr(c(lines, foot_tab), "tab_bound_check_26_11_11.tex")

## ------------------------------------------------------------------------------------------------------
## 2. Long windows with T fixed
## ------------------------------------------------------------------------------------------------------
lw <- read.csv(file.path(res_dir, "sim_long_window_26_11_10.csv"), stringsAsFactors = FALSE)
cat("\n== 2. LONG WINDOWS ==\n")
cat("rows", nrow(lw), " replications per noise level:", tapply(lw$rep, lw$noise, function(z) length(unique(z))), "\n")
Js <- c(50, 100, 200, 400, 800)
noises <- c(0.125, 0.01)
ag <- function(z) c(ins = mean(z$ins), ins_se = sd(z$ins) / sqrt(nrow(z)), oos = mean(z$oos), oos_se = sd(z$oos) / sqrt(nrow(z)),
                    b = mean(z$beta_l1), tail = mean(z$tail_mass), secs = mean(z$secs), n = nrow(z),
                    lam1_top = mean(z$lam1 == 1e6))
lw_get <- function(nz, mth, J = NA) {
  z <- lw[lw$noise == nz & lw$method == mth, ]
  if (!is.na(J)) z <- z[z$J == J, ]
  ag(z)
}
relse <- list()
for (nz in noises) {
  cat("\nnoise variance", nz, ": v (mean)", signif(mean(lw$sigvar[lw$noise == nz & lw$method == "mean"]), 4), "\n")
  tb <- rbind(t(sapply(Js, function(J) lw_get(nz, "kn", J))), t(sapply(Js, function(J) lw_get(nz, "kn0", J))),
              lw_get(nz, "known"), lw_get(nz, "mean"))
  rownames(tb) <- c(paste("kn", Js), paste("kn0", Js), "known", "mean")
  print(signif(tb, 3))
  relse[[as.character(nz)]] <- max(c(tb[1:10, "ins_se"] / tb[1:10, "ins"], tb[1:10, "oos_se"] / tb[1:10, "oos"]))
  for (mth in c("kn", "kn0")) {
    z <- lw[lw$noise == nz & lw$method == mth, ]
    w <- reshape(z[, c("rep", "J", "oos")], idvar = "rep", timevar = "J", direction = "wide")
    w <- w[, c("rep", paste0("oos.", Js))]
    cat(mth, ": ratio of the mean error on new rows to that at J = 50:", signif(colMeans(w[, -1]) / mean(w[, 2]), 3), "\n")
    pv <- sapply(3:6, function(k) t.test(w[, k] - w[, 2])$p.value)
    cat(mth, ": paired t tests against J = 50 (J = 100, 200, 400, 800), p values:", signif(pv, 3), "\n")
    w2 <- reshape(z[, c("rep", "J", "ins")], idvar = "rep", timevar = "J", direction = "wide")
    w2 <- w2[, c("rep", paste0("ins.", Js))]
    cat(mth, ": ratio of the mean in-sample error to that at J = 50:", signif(colMeans(w2[, -1]) / mean(w2[, 2]), 3), "\n")
  }
  z <- lw[lw$noise == nz & lw$method == "kn", ]
  cat("kn, selected lambda_1 by window\n"); print(table(z$J, z$lam1))
}
cat("largest relative standard error of an error entry: ", paste(names(relse), signif(unlist(relse), 3), collapse = ",  "), "\n")

cap3 <- paste0(
  "Errors when $T=200$ is fixed and the window grows, with $m=7$, an i.i.d.\\ standard normal regressor, $\\phi_2$, ",
  "and true weights that follow the slow profile on lags 0 to 50 and are zero beyond. Means over 100 replications. ",
  "In-sample is $T^{-1}\\|\\mathbf{C}(\\boldsymbol{\\mu}-\\hat{\\mathbf{g}})\\|_2^2$ and New rows is the mean squared error against the conditional mean on 200 new rows, ",
  "both in units of $10^{-3}$. The $\\boldsymbol{\\beta}$ error is $\\sum_j|\\hat\\beta_j-\\beta_j^*|$, and Beyond 50 is the estimated weight on lags above 50, where the true weight is zero. ",
  "Known is a kernel ridge regression on the lags weighted by the true weights, tuned by the same cross-validation, and Mean is the sample mean. ",
  "The Monte Carlo standard error of an error entry of KN or KN$^0$ is at most ", fd(100 * relse[["0.125"]], 0), " percent of the entry at $\\sigma^2=0.125$ and at most ",
  fd(100 * relse[["0.01"]], 0), " percent at $\\sigma=0.1$.")
lines <- c(head_tab(cap3, "tab:long_window", "lccccccccc"),
  " & & \\multicolumn{4}{c}{$\\sigma^2=0.125$} & \\multicolumn{4}{c}{$\\sigma=0.1$} \\\\",
  "\\cmidrule(lr){3-6}\\cmidrule(lr){7-10}",
  "Method & $J$ & In-sample & New rows & $\\boldsymbol{\\beta}$ error & Beyond 50 & In-sample & New rows & $\\boldsymbol{\\beta}$ error & Beyond 50 \\\\",
  "\\midrule")
for (mth in c("kn", "kn0")) {
  for (J in Js) {
    a <- lw_get(0.125, mth, J); b <- lw_get(0.01, mth, J)
    lab <- if (J == 50) c(kn = "KN", kn0 = "KN$^0$")[[mth]] else ""
    lines <- c(lines, row(lab, J, sg(1000 * a["ins"]), sg(1000 * a["oos"]), fd(a["b"], 3), fd(a["tail"], 3),
                          sg(1000 * b["ins"]), sg(1000 * b["oos"]), fd(b["b"], 3), fd(b["tail"], 3)))
  }
  lines <- c(lines, "\\midrule")
}
for (mth in c("known", "mean")) {
  a <- lw_get(0.125, mth); b <- lw_get(0.01, mth)
  lab <- c(known = "Known", mean = "Mean")[[mth]]
  lines <- c(lines, row(lab, "--", sg(1000 * a["ins"]), sg(1000 * a["oos"]), "--", "--", sg(1000 * b["ins"]), sg(1000 * b["oos"]), "--", "--"))
}
wr(c(lines, foot_tab), "tab_long_window_26_11_11.tex")

## ------------------------------------------------------------------------------------------------------
## 3. Held-out design
## ------------------------------------------------------------------------------------------------------
ex <- read.csv(file.path(res_dir, "sim_extension_26_11_10.csv"), stringsAsFactors = FALSE)
cat("\n== 3. HELD-OUT DESIGN ==\n")
cat("rows", nrow(ex), " failed:", sum(ex$failed), "\n")
cat("forecasts flagged by the filter, by method:\n"); print(tapply(ex$flagged, ex$method, sum))
cat("replications by method:\n"); print(tapply(ex$rep, ex$method, function(z) length(unique(z))))
ecell <- unique(ex[, c("cell_id", "noise", "profile", "xlaw", "phi")]); ecell <- ecell[order(ecell$cell_id), ]
meths <- c("mean", "nl", "np", "si", "krr", "fnp", "fnpcv", "gam", "clip", "kn", "kn0", "kns")
mlab <- c(mean = "Mean", nl = "NL", np = "NP", si = "SI", krr = "KRR", fnp = "FNP", fnpcv = "FNP$_{\\mathrm{cv}}$",
          gam = "Surface", clip = "Clipped", kn = "KN", kn0 = "KN$^0$", kns = "KN$^*$")
phi_lab <- c(abs = "$|x|$", step = "$\\mathbf{1}\\{x>0\\}$", sine = "$\\sin(2x)$")
x_lab <- c(normal = "normal", chisq = "$\\chi^2_3$")
prof_lab <- c(hump = "hump", two = "two-part")
R <- sapply(meths, function(m) ratio_cell(ex, m))          # 24 x 12, MAE relative to the oracle
rownames(R) <- ecell$cell_id
cat("\nMAE relative to the oracle by cell\n"); print(cbind(ecell[, -1], round(R, 3)), row.names = FALSE)
cat("\nmean MAE of the oracle by noise level:\n"); print(tapply(ex$mae[ex$method == "oracle"], ex$noise[ex$method == "oracle"], mean))
se_kn <- tapply(ex$mae[ex$method == "kn"], ex$cell_id[ex$method == "kn"], function(z) sd(z) / sqrt(length(z)))
cat("Monte Carlo standard error of a KN cell mean of the MAE, median by noise level:\n"); print(tapply(se_kn, ecell$noise, median))
cat("\nnumber of cells in which each method has the lowest mean MAE (ties by the unrounded value), by noise level\n")
best <- meths[apply(R, 1, which.min)]
print(table(factor(best, levels = meths), ecell$noise))
cat("rank of KN among the 12 methods by cell (1 is best), by noise level\n")
rk <- apply(R, 1, function(v) rank(v)["kn"]); print(table(rk, ecell$noise))
cat("rank of KN0\n"); rk0 <- apply(R, 1, function(v) rank(v)["kn0"]); print(table(rk0, ecell$noise))

grp_rows <- expand.grid(phi = c("abs", "step", "sine"), noise = noises, stringsAsFactors = FALSE)
med_by <- function(M) t(sapply(seq_len(nrow(grp_rows)), function(k) {
  sel <- ecell$noise == grp_rows$noise[k] & ecell$phi == grp_rows$phi[k]
  apply(M[sel, , drop = FALSE], 2, median)
}))
Rm <- med_by(R)
cat("\nmedian over the four cells of the MAE relative to the oracle\n"); print(cbind(grp_rows, round(Rm, 3)), row.names = FALSE)

cap4 <- paste0(
  "Held-out design: MAE relative to the oracle, median over the four cells that share a noise level and a function ",
  "(two regressor laws and two lag profiles), with 100 replications per cell. FNP and FNP$_{\\mathrm{cv}}$ use the first 30 replications and are relative to the oracle on the same replications. ",
  "Surface is the penalised surface model, Clipped is the clipped linear profile with a kernel ridge fit of the function, ",
  "and FNP$_{\\mathrm{cv}}$ is FNP-MIDAS with its damping weight chosen by block cross-validation. The lowest value in a row is in bold.")
lines <- c(head_tab(cap4, "tab:heldout", "cccccccccccccc", size = "\\scriptsize", sep = "3pt"),
  row("$\\sigma$", "$\\phi$", mlab[meths]), "\\midrule")
for (k in seq_len(nrow(grp_rows))) {
  lines <- c(lines, row(fd(sqrt(grp_rows$noise[k]), 3), phi_lab[[grp_rows$phi[k]]], bold_low(Rm[k, ])))
  if (k == 3) lines <- c(lines, "\\midrule")
}
wr(c(lines, foot_tab), "tab_heldout_26_11_11.tex")

cap5 <- paste0(
  "Held-out design: MAE relative to the oracle in each of the 24 cells, with 100 replications per cell. ",
  "The regressor $x$ is standard normal or a standardised $\\chi^2_3$ variable, and the lag profile is the hump profile or the two-part profile (two). ",
  "FNP and FNP$_{\\mathrm{cv}}$ use the first 30 replications and are relative to the oracle on the same replications. The lowest value in a row is in bold.")
lines <- c(head_tab(cap5, "tab:heldout_cells", "@{}ccccccccccccccc@{}", size = "\\scriptsize", sep = "1.7pt"),
  row("$\\phi$", "$x$", "Weights", mlab[meths]), "\\midrule")
ord <- order(-ecell$noise, match(ecell$phi, c("abs", "step", "sine")), match(ecell$xlaw, c("normal", "chisq")), match(ecell$profile, c("hump", "two")))
prof_lab5 <- c(hump = "hump", two = "two")
for (k in seq_along(ord)) {
  i <- ord[k]
  if (k == 1) lines <- c(lines, "\\multicolumn{15}{@{}l}{$\\sigma^2=0.125$} \\\\")
  if (k == 13) lines <- c(lines, "\\multicolumn{15}{@{}l}{$\\sigma=0.1$} \\\\")
  lines <- c(lines, row(phi_lab[[ecell$phi[i]]], x_lab[[ecell$xlaw[i]]], prof_lab5[[ecell$profile[i]]], bold_low(R[i, ])))
  if (k == 12) lines <- c(lines, "\\midrule")
}
wr(c(lines, foot_tab), "tab_heldout_cells_26_11_11.tex")

## counts of significant differences, Holm over the 24 cells for each pair
hi <- ecell$cell_id[ecell$noise == 0.125]; lo <- ecell$cell_id[ecell$noise == 0.01]
cnt <- function(ref, m) {
  r <- pair_tests(ex, ref, m)
  c(sum(r$lower[r$cell_id %in% hi]), sum(r$higher[r$cell_id %in% hi]), sum(r$lower[r$cell_id %in% lo]), sum(r$higher[r$cell_id %in% lo]))
}
cat("\npaired t tests on the replication MAE, Holm over 24 cells, 5 percent: (lower, higher) at noise 0.125, then at noise 0.01\n")
comp <- c("mean", "nl", "np", "si", "krr", "fnp", "fnpcv", "gam", "clip")
C_kn <- t(sapply(c(comp, "kn0", "kns"), function(m) cnt("kn", m)))
C_kn0 <- t(sapply(c(comp, "kn", "kns"), function(m) cnt("kn0", m)))
cat("KN against:\n"); print(C_kn); cat("KN0 against:\n"); print(C_kn0)
cap6 <- paste0(
  "Held-out design: number of cells, out of 12 at each noise level, in which KN-MIDAS has a significantly lower or a significantly higher MAE than the method in the row, ",
  "and the same for KN$^0$. Paired $t$ tests on the replication MAE at the 5 percent level with a Holm adjustment across the 24 cells for each pair. ",
  "Tests against FNP and FNP$_{\\mathrm{cv}}$ use 30 replications, all others 100. In the last but one row the other variant is KN$^0$ for KN and KN for KN$^0$.")
lines <- c(head_tab(cap6, "tab:heldout_counts", "lcccccccc"),
  " & \\multicolumn{4}{c}{KN} & \\multicolumn{4}{c}{KN$^0$} \\\\",
  "\\cmidrule(lr){2-5}\\cmidrule(lr){6-9}",
  " & \\multicolumn{2}{c}{$\\sigma^2=0.125$} & \\multicolumn{2}{c}{$\\sigma=0.1$} & \\multicolumn{2}{c}{$\\sigma^2=0.125$} & \\multicolumn{2}{c}{$\\sigma=0.1$} \\\\",
  "\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}\\cmidrule(lr){6-7}\\cmidrule(lr){8-9}",
  "Against & lower & higher & lower & higher & lower & higher & lower & higher \\\\", "\\midrule")
for (m in comp) lines <- c(lines, row(mlab[[m]], C_kn[m, ], C_kn0[m, ]))
lines <- c(lines, row("Other variant", C_kn["kn0", ], C_kn0["kn", ]), row(mlab[["kns"]], C_kn["kns", ], C_kn0["kns", ]))
wr(c(lines, foot_tab), "tab_heldout_counts_26_11_11.tex")

## weights and function
est_m <- c("nl", "np", "si", "fnp", "fnpcv", "clip", "kn", "kn0", "kns")
B <- sapply(est_m, function(m) cmean(ex, "beta_l1", m)); P <- sapply(est_m, function(m) cmean(ex, "phi_mse", m))
Bm <- med_by(B); Pm <- med_by(P)
cat("\nbeta error, median over the four cells\n"); print(cbind(grp_rows, round(Bm, 3)), row.names = FALSE)
cat("\nphi MSE, median over the four cells\n"); print(cbind(grp_rows, round(Pm, 3)), row.names = FALSE)
for (v in c("beta_l1", "phi_mse")) for (m in c("clip", "fnpcv", "kn0", "kns")) {
  r <- pair_tests(ex, "kn", m, v)
  cat(sprintf("%-8s KN against %-6s: lower %2d, higher %2d at noise 0.125,  lower %2d, higher %2d at noise 0.01\n", v, m,
              sum(r$lower[r$cell_id %in% hi]), sum(r$higher[r$cell_id %in% hi]), sum(r$lower[r$cell_id %in% lo]), sum(r$higher[r$cell_id %in% lo])))
}
cap7 <- paste0(
  "Held-out design: $\\boldsymbol{\\beta}$ error and $\\phi$ MSE, median over the four cells that share a noise level and a function. ",
  "Definitions and conventions as in Table \\ref{tab:estimation}. The lowest value in a row is in bold.")
lines <- c(head_tab(cap7, "tab:heldout_est", "ccccccccccc"),
  row("$\\sigma$", "$\\phi$", mlab[est_m]), "\\midrule",
  "\\multicolumn{11}{l}{$\\boldsymbol{\\beta}$ error} \\\\")
for (k in seq_len(nrow(grp_rows))) lines <- c(lines, row(fd(sqrt(grp_rows$noise[k]), 3), phi_lab[[grp_rows$phi[k]]], bold_low(Bm[k, ])))
lines <- c(lines, "\\midrule", "\\multicolumn{11}{l}{$\\phi$ MSE} \\\\")
for (k in seq_len(nrow(grp_rows))) lines <- c(lines, row(fd(sqrt(grp_rows$noise[k]), 3), phi_lab[[grp_rows$phi[k]]], bold_low(Pm[k, ])))
wr(c(lines, foot_tab), "tab_heldout_est_26_11_11.tex")

cat("\ntuning choices in the held-out design\n")
z <- ex[ex$method == "clip", ]; cat("clipped profile, selected end point by noise level\n"); print(table(z$noise, z$tune))
z <- ex[ex$method == "fnpcv", ]; cat("FNP-cv, selected damping by noise level\n"); print(table(z$noise, z$tune))
z <- ex[ex$method == "gam", ]; cat("surface model, mean effective degrees of freedom by noise level\n"); print(tapply(z$tune, z$noise, mean))
z <- ex[ex$method == "kn", ]; cat("KN, selected lambda_1 by noise level\n"); print(table(z$noise, z$lam1))
cat("KN, selected lambda_2 by noise level\n"); print(table(z$noise, z$lam2))
cat("KN0, selected lambda_2 by noise level\n"); z0 <- ex[ex$method == "kn0", ]; print(table(z0$noise, z0$lam2))
cat("share of runs that met the stopping rule before the cap\n"); print(round(tapply(ex$conv, ex$method, mean)[c("kn", "kn0", "kns", "fnp", "fnpcv")], 4))
cat("mean seconds per fit\n"); print(round(tapply(ex$seconds, ex$method, mean), 2))
cat("share of KN* fits with a negative weight: not stored in this run (see the ablation)\n")

## ------------------------------------------------------------------------------------------------------
## 4. Ablation: grid of lambda_1 and simplex against hyperplane
## ------------------------------------------------------------------------------------------------------
ab <- read.csv(file.path(res_dir, "sim_ablation_26_11_11.csv"), stringsAsFactors = FALSE)
cat("\n== 4. ABLATION ==\n")
cat("rows", nrow(ab), " failed:", sum(ab$failed), " flagged:", sum(ab$flagged), "\n")
ab$grp <- ifelse(ab$kind == "AB", ifelse(ab$sigma > 0.2, "g1", "g2"), ifelse(ab$J == 4, "g3", "g4"))
grp_lab <- c(g1 = "$J=100$, $\\sigma^2=0.125$", g2 = "$J=100$, $\\sigma=0.1$",
             g3 = "$J=m=4$", g4 = "$J=m=16$")
acell <- unique(ab[, c("cell_id", "grp", "phi", "profile", "kind", "T")]); acell <- acell[order(acell$cell_id), ]
am <- c("kn", "knw", "kns")
A_mae <- sapply(am, function(m) ratio_cell(ab, m))
A_b <- sapply(am, function(m) cmean(ab, "beta_l1", m)); A_p <- sapply(am, function(m) cmean(ab, "phi_mse", m))
arows <- expand.grid(phi = 1:3, grp = names(grp_lab), stringsAsFactors = FALSE)
amed <- function(M) t(sapply(seq_len(nrow(arows)), function(k) {
  sel <- acell$grp == arows$grp[k] & acell$phi == arows$phi[k]
  apply(M[sel, , drop = FALSE], 2, median)
}))
Am <- amed(A_mae); Ab <- amed(A_b); Ap <- amed(A_p)
cat("medians over cells: MAE relative to the oracle, beta error, phi MSE (kn, knw, kns)\n")
print(cbind(arows, round(Am, 3), round(Ab, 3), round(Ap, 3)), row.names = FALSE)
cat("number of cells per row:", sapply(seq_len(nrow(arows)), function(k) sum(acell$grp == arows$grp[k] & acell$phi == arows$phi[k])), "\n")
cap8 <- paste0(
  "Ablation on 54 cells of the kind in grids A to C with new seeds and 100 replications per cell: KN-MIDAS as in the paper (KN), ",
  "with the grid of $\\lambda_1$ widened to $10^{0},\\dots,10^{8}$ (Wide), and with the sign constraint removed (KN$^*$). ",
  "The cells with $J=100$ have $m=7$, and the cells with $J=m$ have $\\sigma^2=0.125$. ",
  "Medians over the cells of a row, six cells per row in the first two blocks and three in the last two. The lowest value in each group of three columns is in bold.")
lines <- c(head_tab(cap8, "tab:ablation", "lcccccccccc", sep = "3pt"),
  " & & \\multicolumn{3}{c}{MAE relative to oracle} & \\multicolumn{3}{c}{$\\boldsymbol{\\beta}$ error} & \\multicolumn{3}{c}{$\\phi$ MSE} \\\\",
  "\\cmidrule(lr){3-5}\\cmidrule(lr){6-8}\\cmidrule(lr){9-11}",
  "Cells & $\\phi$ & KN & Wide & KN$^*$ & KN & Wide & KN$^*$ & KN & Wide & KN$^*$ \\\\", "\\midrule")
for (k in seq_len(nrow(arows))) {
  lab <- if (arows$phi[k] == 1) grp_lab[[arows$grp[k]]] else ""
  lines <- c(lines, row(lab, paste0("$\\phi_", arows$phi[k], "$"), bold_low(Am[k, ]), bold_low(Ab[k, ]), bold_low(Ap[k, ])))
  if (arows$phi[k] == 3 && k < nrow(arows)) lines <- c(lines, "\\midrule")
}
wr(c(lines, foot_tab), "tab_ablation_26_11_11.tex")

ids_ab <- acell$cell_id[acell$kind == "AB"]; ids_c <- acell$cell_id[acell$kind == "C"]
cat("\npaired t tests of KN against the wide grid and against KN*, Holm within the 36 and within the 18 cells, 5 percent\n")
for (v in c("mae", "beta_l1", "phi_mse")) for (m in c("knw", "kns")) {
  r1 <- pair_tests(ab, "kn", m, v, keep = ids_ab); r2 <- pair_tests(ab, "kn", m, v, keep = ids_c)
  cat(sprintf("%-8s KN against %-3s: 36 cells: KN lower %2d, higher %2d, largest |mean difference| %.4f.  18 cells: lower %2d, higher %2d, largest %.4f\n",
              v, m, sum(r1$lower), sum(r1$higher), max(abs(r1$diff)), sum(r2$lower), sum(r2$higher), max(abs(r2$diff))))
  pr <- acell$profile[match(r1$cell_id, acell$cell_id)]
  cat("         36 cells by profile (lower / higher):", paste(sapply(c("fast", "slow", "flat"), function(p)
    sprintf("%s %d/%d", p, sum(r1$lower[pr == p]), sum(r1$higher[pr == p]))), collapse = ",  "), "\n")
}
cat("\nmedian over the 36 cells of the ratio wide / paper grid, MAE:", signif(median(A_mae[acell$kind == "AB", "knw"] / A_mae[acell$kind == "AB", "kn"]), 4),
    "  range:", signif(range(A_mae[acell$kind == "AB", "knw"] / A_mae[acell$kind == "AB", "kn"]), 4), "\n")
cat("beta error by profile, 36 cells, medians (kn, knw):\n")
print(round(t(sapply(c("fast", "slow", "flat"), function(p) apply(A_b[acell$kind == "AB" & acell$profile == p, c("kn", "knw")], 2, median))), 3))

kn_a <- ab[ab$method == "kn", ]; kw_a <- ab[ab$method == "knw", ]; ks_a <- ab[ab$method == "kns", ]
lam_row <- function(sel_kn, sel_kw) {
  p1 <- 100 * table(factor(kn_a$lam1[sel_kn], levels = 10^(2:6))) / sum(sel_kn)
  p2 <- 100 * table(factor(kw_a$lam1[sel_kw], levels = 10^(0:8))) / sum(sel_kw)
  c(sum(sel_kn), fd(as.numeric(p1), 0), fd(as.numeric(p2), 0))
}
cap9 <- paste0(
  "Ablation: percentage of fits in which cross-validation with the one-standard-error rule selects each value of $\\lambda_1$, ",
  "on the grid of the paper and on the wide grid. The first three rows are the 36 cells with $J=100$ by lag profile, the last two the 18 cells with $J=m$. ",
  "Fits is the number of fits behind a row. The search starts at $10^{4}$ on both grids.")
lines <- c(head_tab(cap9, "tab:lambda1", "lccccccccccccccc", sep = "3pt"),
  " & & \\multicolumn{5}{c}{Grid of the paper} & \\multicolumn{9}{c}{Wide grid} \\\\",
  "\\cmidrule(lr){3-7}\\cmidrule(lr){8-16}",
  row("Cells", "Fits", paste0("$10^{", 2:6, "}$"), paste0("$10^{", 0:8, "}$")), "\\midrule")
for (p in c("fast", "slow", "flat"))
  lines <- c(lines, row(paste0(toupper(substr(p, 1, 1)), substr(p, 2, 9), " weights"), lam_row(kn_a$kind == "AB" & kn_a$profile == p, kw_a$kind == "AB" & kw_a$profile == p)))
lines <- c(lines, "\\midrule")
for (J in c(4, 16)) lines <- c(lines, row(paste0("$J=m=", J, "$"), lam_row(kn_a$kind == "C" & kn_a$J == J, kw_a$kind == "C" & kw_a$J == J)))
wr(c(lines, foot_tab), "tab_lambda1_26_11_11.tex")

mm <- merge(kn_a[, c("cell_id", "rep", "lam1", "lam2", "hm", "kind")], kw_a[, c("cell_id", "rep", "lam1", "lam2", "hm")],
            by = c("cell_id", "rep"), suffixes = c("", ".w"))
cat("\nselected lambda_1, paper grid, all 5400 fits (percent):\n"); print(round(100 * table(mm$lam1) / nrow(mm), 1))
cat("selected lambda_1, wide grid, all 5400 fits (percent):\n"); print(round(100 * table(mm$lam1.w) / nrow(mm), 1))
cat("same lambda_1 on both grids:", signif(mean(mm$lam1 == mm$lam1.w), 4), "  same three tuning values:",
    signif(mean(mm$lam1 == mm$lam1.w & mm$lam2 == mm$lam2.w & mm$hm == mm$hm.w), 4), "\n")
cat("paper grid at its top value:", signif(mean(mm$lam1 == 1e6), 4), "  of those, the wide grid went above:", signif(mean(mm$lam1.w[mm$lam1 == 1e6] > 1e6), 4), "\n")
cat("paper grid at its bottom value:", signif(mean(mm$lam1 == 1e2), 4), "  of those, the wide grid went below:", signif(mean(mm$lam1.w[mm$lam1 == 1e2] < 1e2), 4), "\n")
cat("wide grid above 1e6:", signif(mean(mm$lam1.w > 1e6), 4), "  below 1e2:", signif(mean(mm$lam1.w < 1e2), 4), "\n")
cat("KN*: share of fits with a negative weight:", signif(mean(ks_a$beta_min < -1e-8), 4), "  median of the smallest weight:", signif(median(ks_a$beta_min), 3),
    "  smallest:", signif(min(ks_a$beta_min), 4), "\n")
cat("sum of squared weights, median and mean: KN", signif(median(kn_a$beta_sq), 3), signif(mean(kn_a$beta_sq), 3),
    "  KN*", signif(median(ks_a$beta_sq), 3), signif(mean(ks_a$beta_sq), 3), "\n")
cat("sum of squared weights by group, median (KN, KN*):\n")
print(signif(cbind(kn = tapply(kn_a$beta_sq, kn_a$grp, median), kns = tapply(ks_a$beta_sq, ks_a$grp, median),
                   kns_q90 = tapply(ks_a$beta_sq, ks_a$grp, quantile, 0.9), kns_mean = tapply(ks_a$beta_sq, ks_a$grp, mean)), 3))
cat("share of runs that met the stopping rule before the cap:\n"); print(round(tapply(ab$conv, ab$method, mean)[am], 4))
cat("mean seconds per fit by kind:\n"); print(round(tapply(ab$seconds, list(ab$method, ab$kind), mean)[am, ], 2))

## ------------------------------------------------------------------------------------------------------
## 5. Constants quoted in the theory section
## ------------------------------------------------------------------------------------------------------
cat("\n== 5. CONSTANTS ==\n")
w <- exp(-5 * (0:100) / 100); w <- w / sum(w)
d2 <- sum(diff(w, differences = 2)^2)
cat("decaying start, J = 100: squared norm of the second differences", signif(d2, 4), ",  times the largest lambda_1 (1e6):", signif(1e6 * d2, 4), "\n")
cat("flat start, J = 100: eps_0 / (J + 1) =", signif(1e-6 / 101, 4), "\n")
cat("decaying start, J = 100: eps_0 * sum of squares =", signif(1e-6 * sum(w^2), 4), "\n")
cat("rho and rho^2 at p = 101, b = 3, delta = 0.05:", signif(1 + sqrt(2 * log(3 * 101 / 0.05)), 4), signif((1 + sqrt(2 * log(3 * 101 / 0.05)))^2, 4), "\n")
cat("rho at p = 201:", signif(1 + sqrt(2 * log(3 * 201 / 0.05)), 4), "\n")
cat("finished\n")
