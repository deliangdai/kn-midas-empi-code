# Table for grid E and the numerical checks of the theory. Usage: Rscript summarise_grid_e_26_11_05.R
args <- commandArgs(FALSE)
this <- dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
base <- dirname(this)
raw <- file.path(base, "results", "raw_grid_e_26_11_05"); tabs <- file.path(base, "tables")
D <- read.csv(file.path(base, "results", "design_grid_e_26_11_05.csv"), stringsAsFactors = FALSE)
O <- do.call(rbind, lapply(list.files(raw, pattern = "^cell_.*rds$", full.names = TRUE), readRDS))
cat("error rows:", sum(O$method == "ERROR"), " rows:", nrow(O), "\n")
O <- O[O$method != "ERROR", ]
S <- aggregate(cbind(mae, mse, beta_l1, phi_mse, sd_irrelevant, seconds, flagged) ~ cell_id + method, O, mean, na.action = na.pass)
S$mae_se <- aggregate(mae ~ cell_id + method, O, function(z) sd(z) / sqrt(length(z)))$mae
S <- merge(S, D, by = "cell_id"); S$noise <- ifelse(S$sigma > 0.2, "0.354", "0.1")
write.csv(S, file.path(base, "results", "grid_e_summary_26_11_05.csv"), row.names = FALSE)
W <- reshape(O[, c("cell_id", "rep", "method", "mae")], idvar = c("cell_id", "rep"), timevar = "method", direction = "wide"); names(W) <- sub("mae.", "", names(W), fixed = TRUE)
pv <- do.call(rbind, lapply(split(W, W$cell_id), function(z) do.call(rbind, lapply(c("mean", "nl", "np", "krr", "fnp"), function(b) {
  d <- z$kn - z[[b]]; data.frame(cell_id = z$cell_id[1L], b = b, diff = mean(d), p = 2 * pt(-abs(mean(d) / (sd(d) / sqrt(length(d)))), length(d) - 1L))
}))))
pv$h <- ave(pv$p, pv$b, FUN = function(z) p.adjust(z, "holm"))
pv$v <- ifelse(pv$h >= 0.05, "n", ifelse(pv$diff < 0, "b", "w"))
print(table(pv$b, pv$v))
pv <- merge(pv, D, by = "cell_id")
print(ftable(with(pv, table(b, phis, v))))
fm <- function(v, d = 3) ifelse(is.finite(v), formatC(v, format = "f", digits = d), "")
pl <- c("2+1" = "$\\phi_2,\\phi_1$", "2+2" = "$\\phi_2,\\phi_2$", "1+0" = "$\\phi_1,0$", "2+0" = "$\\phi_2,0$")
meth <- c("oracle", "mean", "nl", "np", "krr", "fnp", "kn")
lines <- c("\\begin{table}[htbp]", "\\centering", "\\footnotesize", "\\setlength{\\tabcolsep}{3.5pt}",
  "\\caption{Grid E, two independent regressors, $J=50$, $m=7$, slow weights, 100 replications. Forecast MAE of all methods, and for the relevant regressors the mean $\\beta$ error and the mean $\\phi$ MSE. With an irrelevant regressor, the last column gives the mean standard deviation of its fitted function under KN-MIDAS. The lowest feasible MAE is in bold.}\\label{tab:grid_e}",
  "\\begin{tabular}{ccc ccccccc cc cc c}", "\\toprule",
  " & & & \\multicolumn{7}{c}{Forecast MAE} & \\multicolumn{2}{c}{$\\beta$ error} & \\multicolumn{2}{c}{$\\phi$ MSE} \\\\",
  "\\cmidrule(lr){4-10}\\cmidrule(lr){11-12}\\cmidrule(lr){13-14}",
  "$\\sigma$ & $\\phi$ & $T$ & Oracle & Mean & NL & NP & KRR & FNP & KN & FNP & KN & FNP & KN & $\\mathrm{sd}(\\hat\\phi_2)$ \\\\", "\\midrule")
lines[6] <- "\\begin{tabular}{ccccccccccccccc}"
for (nz in c("0.354", "0.1")) {
  for (ph in c("2+1", "2+2", "1+0", "2+0")) for (tt in c(100L, 200L)) {
    z <- S[S$noise == nz & S$phis == ph & S$T == tt, ]
    g <- function(me, col) z[[col]][z$method == me]
    vals <- sapply(meth, g, col = "mae"); feas <- setdiff(meth, "oracle"); best <- feas[which.min(vals[feas])]
    tx <- fm(vals); tx[meth == best] <- paste0("\\textbf{", tx[meth == best], "}")
    lines <- c(lines, paste0(paste(c(nz, pl[ph], tt, tx, fm(g("fnp", "beta_l1"), 2), fm(g("kn", "beta_l1"), 2), fm(g("fnp", "phi_mse")), fm(g("kn", "phi_mse")), fm(g("kn", "sd_irrelevant"))), collapse = " & "), " \\\\"))
  }
  if (nz == "0.354") lines <- c(lines, "\\midrule")
}
lines <- c(lines, "\\bottomrule", "\\end{tabular}", "\\end{table}", "")
writeLines(lines, file.path(tabs, "tab_grid_e_26_11_05.tex"))
options(width = 170)
wd <- reshape(S[, c("cell_id", "method", "mae")], idvar = "cell_id", timevar = "method", direction = "wide"); names(wd) <- sub("mae.", "", names(wd), fixed = TRUE)
wd <- merge(unique(S[, c("cell_id", "phis", "T", "noise")]), wd, by = "cell_id")
print(aggregate(cbind(mean, nl, np, krr, fnp, kn) / wd$oracle ~ phis + noise, wd, function(z) round(median(z), 3)))
cat("KN lowest:", sum(apply(wd[, c("mean", "nl", "np", "krr", "fnp", "kn")], 1, which.min) == 6), "of", nrow(wd), "\n")
print(round(tapply(S$seconds, S$method, mean), 2)); print(round(tapply(S$flagged, S$method, max), 3))
print(round(tapply(S$mae_se[S$method == "kn"], S$noise[S$method == "kn"], median), 4))
kc <- O[O$method == "kn", ]; cat("KN converged share:", round(mean(as.logical(kc$conv)), 4), " modal lam2 by cell at top:", sum(tapply(kc$lam2, kc$cell_id, function(z) as.numeric(names(sort(table(z), decreasing = TRUE))[1L])) == 1e3), "\n")

## theory checks, if finished
fA <- file.path(base, "results", "theory_check_A_26_11_05.csv"); fB <- file.path(base, "results", "theory_check_B_26_11_05.csv")
if (file.exists(fA) && file.exists(fB)) {
  A <- read.csv(fA); Bc <- read.csv(fB)
  xl <- c("1" = "i.i.d.", "3" = "AR")
  sci <- function(v) formatC(v, format = "g", digits = 3)
  L <- c("\\begin{table}[htbp]", "\\centering", "\\small", "\\setlength{\\tabcolsep}{4pt}",
    "\\caption{Numerical check of Proposition 5 of the main paper, 100 replications, $\\sigma^2=0.125$, $\\phi^*(x)=2k(x,0)$, bandwidth 1, slow weights, $(\\beta^\\circ,\\phi^\\circ)$ with the true weights and the projection of $\\phi^*$ on 25 landmarks, $\\lambda_1=100$, $\\delta=0.05$ and $\\lambda_2=\\sigma\\rho T^{1/2}/R$. Share below bound is the share of replications with $W\\le\\sigma T^{1/2}\\rho$. Share at $Q^\\circ$ is the share with $Q(\\hat\\beta,\\hat\\phi)\\le Q(\\beta^\\circ,\\phi^\\circ)$. Inequality holds is the share of replications in which the first inequality holds with $W$ at its upper bound. LHS is the mean of $T^{-1}\\|C(\\mu-\\hat G)\\|_2^2$, and RHS the mean of the right side of the first inequality with $W$ at its upper bound.}\\label{tab:check_a}",
    "\\begin{tabular}{cccccccccc}", "\\toprule",
    " & & & & Mean & Share & Share & Inequality & & \\\\",
    "$T$ & $J$ & $x$ & $\\rho$ & $W/(\\sigma T^{1/2})$ & below bound & at $Q^\\circ$ & holds & LHS & RHS \\\\", "\\midrule")
  A <- A[order(A$T, A$J, A$x), ]
  for (i in seq_len(nrow(A))) { r <- A[i, ]; L <- c(L, paste0(paste(c(r$T, r$J, xl[as.character(r$x)], fm(r$rho, 2), fm(r$W_rel, 2), fm(r$W_ok, 2), fm(r$Q_ok, 2), fm(r$ineq_bound, 2), fm(r$lhs, 3), fm(r$rhs_bound, 3)), collapse = " & "), " \\\\")) }
  L <- c(L, "\\bottomrule", "\\end{tabular}", "\\end{table}", "")
  Bx <- read.csv(file.path(base, "results", "theory_check_B_ext_26_11_05.csv"))
  Bc$pow <- 0.75; Bc$n <- 100L
  keep <- c("pow", "T", "x", "Q_ok", "lhs", "beta_l1", "phi_mse", "norm_fit", "n")
  BB <- rbind(Bc[, keep], Bx[, keep])
  stopifnot(all(BB$Q_ok == 1))
  M <- c("\\begin{table}[htbp]", "\\centering", "\\small", "\\setlength{\\tabcolsep}{4pt}",
    "\\caption{Numerical check of Proposition 6 of the main paper on two schedules for $\\lambda_{2,T}$, $\\sigma^2=0.125$, $J=20$, $m=7$, $\\phi^*(x)=2k(x,0)$ with $\\|\\phi^*\\|_{\\mathcal{H}}=2$, bandwidth 1, slow weights, $\\lambda_{1,T}=T^{1/2}$, with the better of two starting values by objective value. There are 100 replications per row, and 40 at $T=102400$. Prediction error is $T^{-1}\\|C(\\mu-\\hat G)\\|_2^2$, and the $\\phi$ MSE is centred, on 400 fresh draws. The fit had $Q(\\hat\\beta,\\hat\\phi)\\le Q(\\beta^*,\\phi^\\circ)$ in all replications, where $\\phi^\\circ$ is the projection of $\\phi^*$ on 25 landmarks.}\\label{tab:check_b}",
    "\\begin{tabular}{cccccccccc}", "\\toprule",
    " & & \\multicolumn{4}{c}{$\\lambda_{2,T}=T^{3/4}$} & \\multicolumn{4}{c}{$\\lambda_{2,T}=T^{3/5}$} \\\\", "\\cmidrule(lr){3-6}\\cmidrule(lr){7-10}",
    "$x$ & $T$ & Prediction error & $\\beta$ error & $\\phi$ MSE & $\\|\\hat a\\|_2$ & Prediction error & $\\beta$ error & $\\phi$ MSE & $\\|\\hat a\\|_2$ \\\\", "\\midrule")
  for (xx in c(1L, 3L)) {
    for (tt in sort(unique(BB$T))) {
      a <- BB[BB$x == xx & BB$T == tt & BB$pow == 0.75, ]; d <- BB[BB$x == xx & BB$T == tt & BB$pow == 0.6, ]
      M <- c(M, paste0(paste(c(xl[as.character(xx)], tt, fm(a$lhs, 4), fm(a$beta_l1, 3), fm(a$phi_mse, 3), fm(a$norm_fit, 2), fm(d$lhs, 4), fm(d$beta_l1, 3), fm(d$phi_mse, 3), fm(d$norm_fit, 2)), collapse = " & "), " \\\\"))
    }
    if (xx == 1L) M <- c(M, "\\midrule")
  }
  M <- c(M, "\\bottomrule", "\\end{tabular}", "\\end{table}", "")
  writeLines(c(L, M), file.path(tabs, "tab_checks_26_11_05.tex"))
  print(A, digits = 3); print(Bc, digits = 3)
}
