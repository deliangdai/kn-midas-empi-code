# Paired comparison of the sensitivity runs with the main run, and two LaTeX tables. This is rebuild_26_11_04/summarise_sensitivity_26_11_04.R with three changes: the FNP rows of the 93 ARCH cells
# come from the run with the scaled regressor, the output goes to the folders given, and the caption of the first table states the replications.
# The sensitivity runs use replications 1 to 100 of grids A and B and 1 to 200 of grid C, so <raw_main> stays rebuild_26_11_04/results/raw_26_11_04 and all comparisons stay on those replications.
# Usage: Rscript summarise_sensitivity_final_26_11_05.R <raw_main> <raw_fnp> <raw_se> <raw_fnp_scaled> <summary_dir> <out_dir>
args <- commandArgs(TRUE)
raw_main <- args[1]; raw_fnp <- args[2]; raw_se <- args[3]; raw_scaled <- args[4]; sum_dir <- args[5]; out <- args[6]
dir.create(sum_dir, showWarnings = FALSE, recursive = TRUE); dir.create(out, showWarnings = FALSE, recursive = TRUE)
root <- local({ f <- grep("^--file=", commandArgs(FALSE), value = TRUE); here <- if (length(f)) dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", f[1L]), fixed = TRUE), winslash = "/")) else getwd(); file.path(dirname(dirname(here)), "rebuild_26_11_04") })
D <- read.csv(file.path(root, "design_26_11_04.csv"), stringsAsFactors = FALSE)
D$noise <- ifelse(D$sigma > 0.2, "stated", "coded")
rd <- function(dir) { do.call(rbind, lapply(list.files(dir, pattern = "^cell_.*rds$", full.names = TRUE), readRDS)) }
M <- rd(raw_main); Fs <- rd(raw_fnp); Ss <- rd(raw_se)
cat("error rows:", sum(M$method == "ERROR"), sum(Fs$method == "ERROR"), sum(Ss$method == "ERROR"), "\n")
if (dir.exists(raw_scaled) && length(list.files(raw_scaled))) {
  Sc <- rd(raw_scaled); Sc <- Sc[Sc$method == "fnp", names(M)]
  M <- rbind(M[!(M$method == "fnp" & M$cell_id %in% unique(Sc$cell_id)), ], Sc)
  cat("cells with the scaled FNP:", length(unique(Sc$cell_id)), "\n")
} else cat("no scaled FNP yet, so the first run is used\n")
fm <- function(z, d = 3) ifelse(is.finite(z), formatC(z, format = "f", digits = d), "")
phi_lab <- c("$\\phi_1$", "$\\phi_2$", "$\\phi_3$")
key <- c("cell_id", "rep")
vars <- c("mae", "phi_mse", "beta_l1", "beta_mse")

## ------------------------------------------------------------------ part 1: KN with and without the one-standard-error rule
wd <- function(tag, src, v = vars) { z <- src[src$method == tag, c(key, v)]; names(z)[-(1:2)] <- paste0(v, ".", tag); z }
A <- merge(wd("kn0", Ss), wd("kn", M), by = key)
A <- merge(A, wd("oracle", M, "mae"), by = key)
A <- merge(A, wd("mean", M, "mae"), by = key)
A <- merge(A, wd("fnp", M), by = key, all.x = TRUE)
A <- merge(A, D[, c("cell_id", "grid", "T", "J", "m", "x", "phi", "theta", "noise")], by = "cell_id")
A$group <- ifelse(A$grid == "C", "Grid C",
           ifelse(A$J == 100 & A$m == 7, ifelse(A$noise == "stated", "J100 stated", "J100 coded"),
           ifelse(A$noise == "stated", "Other stated", "Other coded")))
cell <- do.call(rbind, lapply(split(A, A$cell_id), function(z) {
  d <- z$mae.kn0 - z$mae.kn; n <- nrow(z)
  dm0 <- z$mae.kn0 - z$mae.mean; dm <- z$mae.kn - z$mae.mean
  pf <- function(v) 2 * pt(-abs(mean(v) / (sd(v) / sqrt(n))), n - 1L)
  data.frame(cell_id = z$cell_id[1L], group = z$group[1L], grid = z$grid[1L], T = z$T[1L], J = z$J[1L], m = z$m[1L], x = z$x[1L], phi = z$phi[1L], theta = z$theta[1L], noise = z$noise[1L], n = n,
             mae_kn = mean(z$mae.kn), mae_kn0 = mean(z$mae.kn0), mae_fnp = mean(z$mae.fnp), mae_or = mean(z$mae.oracle), mae_mean = mean(z$mae.mean),
             phi_kn = mean(z$phi_mse.kn), phi_kn0 = mean(z$phi_mse.kn0), phi_fnp = mean(z$phi_mse.fnp),
             beta_kn = mean(z$beta_l1.kn), beta_kn0 = mean(z$beta_l1.kn0), beta_fnp = mean(z$beta_l1.fnp),
             p = pf(d), diff = mean(d), p_m0 = pf(dm0), d_m0 = mean(dm0), p_m = pf(dm), d_m = mean(dm))
}))
cell$p_holm <- ave(cell$p, cell$group, FUN = function(z) p.adjust(z, "holm"))
cell$verdict <- factor(ifelse(cell$p_holm >= 0.05, "ns", ifelse(cell$diff < 0, "kn0 lower", "kn0 higher")), levels = c("kn0 lower", "ns", "kn0 higher"))
write.csv(cell, file.path(sum_dir, "sensitivity_se_rule_cells_26_11_04.csv"), row.names = FALSE)
glab <- c("J100 stated" = "$J=100$, $m=7$, variance 0.125", "J100 coded" = "$J=100$, $m=7$, s.d. 0.1", "Grid C" = "Grid C",
          "Other stated" = "Rest of grid A, variance 0.125", "Other coded" = "Rest of grid A, s.d. 0.1")
lines <- c("\\begin{table}[htbp]", "\\centering", "\\small", "\\setlength{\\tabcolsep}{3.5pt}",
           "\\caption{KN-MIDAS with the one-standard-error rule (KN) and with the best validation error (KN$^0$), on the same data, against FNP-MIDAS where it ran. The table uses the first 100 replications in grids A and B and all 200 in grid C. MAE is relative to the oracle, and entries are medians over cells. The last column counts cells where KN$^0$ has significantly lower, not different, or significantly higher MAE than KN, by paired tests with a Holm adjustment within each block.}\\label{tab:sens_se}",
           "\\begin{tabular}{c ccc ccc ccc c}", "\\toprule",
           " & \\multicolumn{3}{c}{MAE relative to oracle} & \\multicolumn{3}{c}{$\\phi$ MSE} & \\multicolumn{3}{c}{$\\beta$ error} & \\\\",
           "\\cmidrule(lr){2-4}\\cmidrule(lr){5-7}\\cmidrule(lr){8-10}",
           "$\\phi$ & KN & KN$^0$ & FNP & KN & KN$^0$ & FNP & KN & KN$^0$ & FNP & KN$^0$ against KN \\\\", "\\midrule")
for (g in names(glab)) {
  lines <- c(lines, sprintf("\\multicolumn{11}{l}{%s} \\\\", glab[g]))
  for (ph in 1:3) {
    q <- cell[cell$group == g & cell$phi == ph, ]
    ct <- sprintf("%d / %d / %d", sum(q$verdict == "kn0 lower"), sum(q$verdict == "ns"), sum(q$verdict == "kn0 higher"))
    med <- function(v) if (all(is.na(v))) NA_real_ else median(v, na.rm = TRUE)
    lines <- c(lines, paste0(paste(c(phi_lab[ph],
      fm(med(q$mae_kn / q$mae_or)), fm(med(q$mae_kn0 / q$mae_or)), fm(med(q$mae_fnp / q$mae_or)),
      fm(med(q$phi_kn)), fm(med(q$phi_kn0)), fm(med(q$phi_fnp)),
      fm(med(q$beta_kn), 2), fm(med(q$beta_kn0), 2), fm(med(q$beta_fnp), 2), ct), collapse = " & "), " \\\\"))
  }
}
lines <- c(lines, "\\bottomrule", "\\end{tabular}", "\\end{table}", "")
writeLines(lines, file.path(out, "tab_sens_se_26_11_04.tex"))
cat("\nCells:", nrow(cell), "\n")
cat("\nKN0 against KN by group and phi:\n"); print(ftable(with(cell, table(group, phi, verdict))))
cat("\nGrid A by J, medians:\n")
ga <- cell[cell$grid == "A", ]
print(aggregate(cbind(kn = mae_kn / mae_or, kn0 = mae_kn0 / mae_or, phi_kn, phi_kn0, beta_kn, beta_kn0) ~ J + noise, ga, function(z) round(median(z), 3)))
cat("\nGrid A by J and phi, medians:\n")
print(aggregate(cbind(kn = mae_kn / mae_or, kn0 = mae_kn0 / mae_or, phi_kn, phi_kn0, beta_kn, beta_kn0) ~ J + noise + phi, ga, function(z) round(median(z), 3)))
cat("\nGrid A verdicts by J and noise:\n"); print(ftable(with(ga, table(J, noise, verdict))))
cell$r0 <- cell$mae_kn0 / cell$mae_mean; cell$r <- cell$mae_kn / cell$mae_mean
cat("\nKN0 relative to the mean, worst cells:\n")
print(head(cell[order(-cell$r0), c("grid", "T", "J", "m", "x", "phi", "theta", "noise", "mae_kn0", "mae_kn", "mae_mean", "r0", "r")], 8), row.names = FALSE, digits = 3)
cat("share of cells with KN0 above the mean by more than 1 percent:", round(mean(cell$r0 > 1.01), 3), " KN:", round(mean(cell$r > 1.01), 3), "\n")
cat("largest KN0/mean:", round(max(cell$r0), 3), " largest KN/mean:", round(max(cell$r), 3), "\n")
cat("significantly above the mean, Holm within grid. KN0:", sum(ave(cell$p_m0, cell$grid, FUN = function(z) p.adjust(z, "holm")) < 0.05 & cell$d_m0 > 0),
    " KN:", sum(ave(cell$p_m, cell$grid, FUN = function(z) p.adjust(z, "holm")) < 0.05 & cell$d_m > 0), "\n")
fc <- cell[cell$grid == "C", ]
cat("\nGrid C verdict by phi against FNP, Holm over the 243 cells, KN and KN0:\n")
for (tag in c("kn", "kn0")) {
  zz <- do.call(rbind, lapply(split(A[A$grid == "C", ], A$cell_id[A$grid == "C"]), function(z) { d <- z[[paste0("mae.", tag)]] - z$mae.fnp; n <- nrow(z); data.frame(phi = z$phi[1L], d = mean(d), p = 2 * pt(-abs(mean(d) / (sd(d) / sqrt(n))), n - 1L)) }))
  zz$h <- p.adjust(zz$p, "holm")
  cat(tag, "\n"); print(with(zz, table(phi, factor(ifelse(h >= 0.05, "ns", ifelse(d < 0, "better", "worse")), levels = c("better", "ns", "worse")))))
}
cat("\nFlat weights at J = 100, m = 7, i.i.d. x:\n")
print(cell[cell$J == 100 & cell$m == 7 & cell$x == 1 & cell$theta == "flat", c("T", "phi", "noise", "mae_kn", "mae_kn0", "mae_fnp", "phi_kn", "phi_kn0", "phi_fnp", "beta_kn", "beta_kn0", "beta_fnp")], row.names = FALSE, digits = 3)

## ------------------------------------------------------------------ part 2: FNP with larger damping
wide <- function(tag, src) { z <- src[src$method == tag, c(key, vars, "iters", "conv", "seconds")]; names(z)[-(1:2)] <- paste0(names(z)[-(1:2)], ".", tag); z }
B <- Reduce(function(a, b) merge(a, b, by = key), list(wide("fnp10", Fs), wide("fnp50", Fs), wide("fnp", M), wide("kn", M), wide("oracle", M)))
B <- merge(B, D[, c("cell_id", "grid", "T", "J", "m", "x", "phi", "theta", "noise")], by = "cell_id")
sm <- do.call(rbind, lapply(split(B, B$cell_id), function(z) {
  n <- nrow(z); pf <- function(v) 2 * pt(-abs(mean(v) / (sd(v) / sqrt(n))), n - 1L)
  data.frame(cell_id = z$cell_id[1L], T = z$T[1L], J = z$J[1L], m = z$m[1L], phi = z$phi[1L], theta = z$theta[1L], noise = z$noise[1L], reps = n,
    mae_or = mean(z$mae.oracle), mae_f01 = mean(z$mae.fnp), mae_f10 = mean(z$mae.fnp10), mae_f50 = mean(z$mae.fnp50), mae_kn = mean(z$mae.kn),
    phi_f01 = mean(z$phi_mse.fnp), phi_f10 = mean(z$phi_mse.fnp10), phi_f50 = mean(z$phi_mse.fnp50), phi_kn = mean(z$phi_mse.kn),
    beta_f01 = mean(z$beta_l1.fnp), beta_f10 = mean(z$beta_l1.fnp10), beta_f50 = mean(z$beta_l1.fnp50), beta_kn = mean(z$beta_l1.kn),
    it_f01 = mean(z$iters.fnp), it_f10 = mean(z$iters.fnp10), it_f50 = mean(z$iters.fnp50),
    p_kn_f10 = pf(z$mae.kn - z$mae.fnp10), p_kn_f50 = pf(z$mae.kn - z$mae.fnp50))
}))
sm <- sm[order(sm$J, sm$T, sm$m, sm$noise, sm$phi), ]
cat("\nFNP damping:\n"); print(cbind(sm[, 2:8], round(sm[, 9:26], 3)), row.names = FALSE)
lines <- c("\\begin{table}[htbp]", "\\centering", "\\footnotesize", "\\setlength{\\tabcolsep}{3.5pt}",
           "\\caption{FNP-MIDAS with damping weights 0.01, 0.1 and 0.5 on the new estimate, against KN-MIDAS, on the same data, over 100 replications with i.i.d.\\ $x$. The value 0.01 is the setting of Wei and Nason. Iterations are means of the final fit, with limit 100.}\\label{tab:sens_fnp}",
           "\\begin{tabular}{ccccc cccc cccc ccc}", "\\toprule",
           " & & & & & \\multicolumn{4}{c}{Forecast MAE} & \\multicolumn{4}{c}{$\\phi$ MSE} & \\multicolumn{3}{c}{Iterations} \\\\",
           "\\cmidrule(lr){6-9}\\cmidrule(lr){10-13}\\cmidrule(lr){14-16}",
           "$T$ & $J$ & Weights & Noise & $\\phi$ & 0.01 & 0.1 & 0.5 & KN & 0.01 & 0.1 & 0.5 & KN & 0.01 & 0.1 & 0.5 \\\\", "\\midrule")
prev <- ""
for (i in seq_len(nrow(sm))) {
  r <- sm[i, ]
  k <- paste(r$T, r$J, r$theta, r$noise)
  if (prev != "" && prev != k) lines <- c(lines, "\\addlinespace")
  prev <- k
  lines <- c(lines, paste0(paste(c(r$T, r$J, as.character(r$theta), as.character(r$noise), phi_lab[r$phi],
    fm(c(r$mae_f01, r$mae_f10, r$mae_f50, r$mae_kn)), fm(c(r$phi_f01, r$phi_f10, r$phi_f50, r$phi_kn)),
    fm(c(r$it_f01, r$it_f10, r$it_f50), 0)), collapse = " & "), " \\\\"))
}
lines <- c(lines, "\\bottomrule", "\\end{tabular}", "\\end{table}", "")
writeLines(lines, file.path(out, "tab_sens_fnp_26_11_04.tex"))
cat("tables written\n")
