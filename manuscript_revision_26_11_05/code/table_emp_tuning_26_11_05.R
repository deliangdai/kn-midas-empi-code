# Table of selected tuning values for the Supplementary Material. Sourced at the end of summarise_empirical_26_11_05.R, which defines TUN, fm and tabs.
tl <- c("\\begin{table}[htbp]", "\\centering", "\\small",
        "\\caption{Selected tuning values of KN-MIDAS in the Beijing application, share of the 338 evaluated origins. The bandwidth multiplier is $c$ in $h_i=c\\,\\mathrm{sd}(x_i)$. No origin failed, and the alternation met the tolerance at every origin.}\\label{tab:emp_tun}",
        "\\begin{tabular}{lccccccc}", "\\toprule",
        "Regressors & $h$ & $J$ & $\\lambda_2=10^3$ & $\\lambda_1=10^6$ & $c=1$ & $c=2$ & $c=4$ \\\\", "\\midrule")
for (i in seq_len(nrow(TUN))) {
  r <- TUN[i, ]
  tl <- c(tl, paste0(paste(c(if (r$set == "own") "O$_3$" else "O$_3$, NO$_2$, PM$_{2.5}$", r$h, r$J, fm(r$lam2_top, 2), fm(r$lam1_top, 2), fm(r$hm1, 2), fm(r$hm2, 2), fm(r$hm4, 2)), collapse = " & "), " \\\\"))
}
tl <- c(tl, "\\bottomrule", "\\end{tabular}", "\\end{table}", "")
writeLines(tl, file.path(tabs, "tab_emp_tuning_26_11_05.tex"))
