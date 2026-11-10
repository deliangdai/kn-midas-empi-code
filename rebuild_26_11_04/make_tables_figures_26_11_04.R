# LaTeX tables and PDF figures from the summaries. Usage: Rscript make_tables_figures_26_11_04.R <summary_dir> <out_dir>
args <- commandArgs(TRUE)
sdir <- args[1]; out <- args[2]
root <- local({ f <- grep("^--file=", commandArgs(FALSE), value = TRUE); if (length(f)) dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", f[1L]), fixed = TRUE), winslash = "/")) else getwd() })
dir.create(out, showWarnings = FALSE, recursive = TRUE)
S <- read.csv(file.path(sdir, "cell_method_summary_26_11_04.csv"), stringsAsFactors = FALSE)
P <- read.csv(file.path(sdir, "pairwise_kn_26_11_04.csv"), stringsAsFactors = FALSE)
meth <- c("oracle", "mean", "ar1", "nl", "np", "si", "krr", "fnp", "kn")
lab <- c(oracle = "Oracle", mean = "Mean", ar1 = "AR(1)", nl = "NL", np = "NP", si = "SI", krr = "KRR", fnp = "FNP", kn = "KN")
phi_lab <- c("$\\phi_1$", "$\\phi_2$", "$\\phi_3$")
fm <- function(z, d = 3) ifelse(is.finite(z), formatC(z, format = "f", digits = d), "")

## ------------------------------------------------------------------ comparator table
comp_table <- function(noise, caption, label) {
  d <- S[S$grid %in% c("A", "B") & S$J == 100 & S$m == 7 & S$x == 1 & S$noise == noise, ]
  w <- reshape(d[, c("phi", "theta", "T", "method", "mae")], idvar = c("phi", "theta", "T"), timevar = "method", direction = "wide")
  names(w) <- sub("mae.", "", names(w), fixed = TRUE)
  w$theta <- factor(w$theta, levels = c("fast", "slow", "flat"))
  w <- w[order(w$phi, w$theta, w$T), ]
  lines <- c("\\begin{table}[htbp]", "\\centering", "\\small", "\\setlength{\\tabcolsep}{4pt}", sprintf("\\caption{%s}\\label{%s}", caption, label),
             "\\begin{tabular}{cccccccccccc}", "\\toprule",
             paste(c("$\\phi$", "Weights", "$T$", lab[meth]), collapse = " & "), "\\\\", "\\midrule")
  prev <- 0L
  feas <- setdiff(meth, "oracle")
  for (i in seq_len(nrow(w))) {
    r <- w[i, ]
    if (r$phi != prev && prev != 0L) lines <- c(lines, "\\midrule")
    prev <- r$phi
    vals <- unlist(r[meth])
    best <- feas[which.min(vals[feas])]
    txt <- fm(vals)
    txt[meth == best] <- paste0("\\textbf{", txt[meth == best], "}")
    lines <- c(lines, paste0(paste(c(phi_lab[r$phi], as.character(r$theta), r$T, txt), collapse = " & "), " \\\\"))
  }
  c(lines, "\\bottomrule", "\\end{tabular}", "\\end{table}", "")
}

## ------------------------------------------------------------------ estimation accuracy table
est_table <- function(caption, label) {
  d <- S[S$grid %in% c("A", "B") & S$J == 100 & S$m == 7 & S$x == 1 & S$method %in% c("nl", "np", "fnp", "kn"), ]
  d$theta <- factor(d$theta, levels = c("fast", "slow", "flat"))
  d <- d[order(d$noise, d$phi, d$theta, d$T), ]
  key <- unique(d[, c("noise", "phi", "theta", "T")])
  lines <- c("\\begin{table}[htbp]", "\\centering", "\\small", "\\setlength{\\tabcolsep}{5pt}", sprintf("\\caption{%s}\\label{%s}", caption, label),
             "\\begin{tabular}{ccccccccccc}", "\\toprule",
             " & & & \\multicolumn{4}{c}{$\\beta$ error, $\\sum_j|\\tilde\\beta_j-c_j|$} & \\multicolumn{4}{c}{$\\phi$ MSE on a fresh grid} \\\\",
             "\\cmidrule(lr){4-7}\\cmidrule(lr){8-11}",
             "Noise & $\\phi$ & Weights, $T$ & NL & NP & FNP & KN & NL & NP & FNP & KN \\\\", "\\midrule")
  prev <- ""
  for (i in seq_len(nrow(key))) {
    k <- key[i, ]
    z <- d[d$noise == k$noise & d$phi == k$phi & d$theta == k$theta & d$T == k$T, ]
    g <- function(me, col) z[[col]][z$method == me]
    if (prev != "" && prev != k$noise) lines <- c(lines, "\\midrule")
    prev <- k$noise
    lines <- c(lines, paste0(paste(c(k$noise, phi_lab[k$phi], paste0(as.character(k$theta), ", ", k$T),
      fm(sapply(c("nl", "np", "fnp", "kn"), g, col = "beta_l1"), 2), fm(sapply(c("nl", "np", "fnp", "kn"), g, col = "phi_mse"), 3)), collapse = " & "), " \\\\"))
  }
  c(lines, "\\bottomrule", "\\end{tabular}", "\\end{table}", "")
}

## ------------------------------------------------------------------ significance counts
count_table <- function(caption, label) {
  P$verdict <- ifelse(P$p_holm >= 0.05, "n", ifelse(P$diff < 0, "b", "w"))
  bs <- c("mean", "ar1", "nl", "np", "si", "krr", "fnp")
  P <- P[P$benchmark %in% bs & P$grid %in% c("A", "B"), ]
  lines <- c("\\begin{table}[htbp]", "\\centering", "\\small", sprintf("\\caption{%s}\\label{%s}", caption, label),
             "\\begin{tabular}{lcccccc}", "\\toprule",
             " & \\multicolumn{3}{c}{Stated noise, $\\sigma^2=0.125$} & \\multicolumn{3}{c}{Coded noise, $\\sigma=0.1$} \\\\", "\\cmidrule(lr){2-4}\\cmidrule(lr){5-7}",
             "Benchmark & $\\phi_1$ & $\\phi_2$ & $\\phi_3$ & $\\phi_1$ & $\\phi_2$ & $\\phi_3$ \\\\", "\\midrule")
  for (b in bs) {
    cells <- character(0)
    for (nz in c("stated", "coded")) for (ph in 1:3) {
      q <- P[P$benchmark == b & P$noise == nz & P$phi == ph, ]
      cells <- c(cells, sprintf("%d / %d / %d", sum(q$verdict == "b"), sum(q$verdict == "n"), sum(q$verdict == "w")))
    }
    lines <- c(lines, paste0(paste(c(lab[b], cells), collapse = " & "), " \\\\"))
  }
  c(lines, "\\bottomrule", "\\end{tabular}", "\\end{table}", "")
}

count_table_C <- function(caption, label) {
  P$verdict <- ifelse(P$p_holm >= 0.05, "n", ifelse(P$diff < 0, "b", "w"))
  bs <- c("mean", "ar1", "nl", "np", "si", "krr", "fnp")
  P <- P[P$benchmark %in% bs & P$grid == "C", ]
  if (!nrow(P)) return(character(0))
  lines <- c("\\begin{table}[htbp]", "\\centering", "\\small", sprintf("\\caption{%s}\\label{%s}", caption, label),
             "\\begin{tabular}{lcccccc}", "\\toprule",
             "Benchmark & $\\phi_1$ & $\\phi_2$ & $\\phi_3$ & $m=4$ & $m=8$ & $m=16$ \\\\", "\\midrule")
  ct <- function(q) sprintf("%d / %d / %d", sum(q$verdict == "b"), sum(q$verdict == "n"), sum(q$verdict == "w"))
  for (b in bs) {
    q <- P[P$benchmark == b, ]
    lines <- c(lines, paste0(paste(c(lab[b], sapply(1:3, function(ph) ct(q[q$phi == ph, ])), sapply(c(4, 8, 16), function(mm) ct(q[q$m == mm, ]))), collapse = " & "), " \\\\"))
  }
  c(lines, "\\bottomrule", "\\end{tabular}", "\\end{table}", "")
}

## ------------------------------------------------------------------ grid D, the sign-changing lag profile
signed_table <- function(caption, label) {
  d <- S[S$grid == "D", ]
  if (!nrow(d)) return(character(0))
  ms <- c("oracle", "nl", "np", "fnp", "kn", "kns")
  lb <- c(oracle = "Oracle", nl = "NL", np = "NP", fnp = "FNP", kn = "KN", kns = "KN, no sign constraint")
  key <- unique(d[, c("noise", "phi", "T")])
  key <- key[order(-(key$noise == "stated"), key$phi, key$T), ]
  lines <- c("\\begin{table}[htbp]", "\\centering", "\\small", "\\setlength{\\tabcolsep}{4pt}", sprintf("\\caption{%s}\\label{%s}", caption, label),
             "\\begin{tabular}{cccccccccccc}", "\\toprule",
             " & & & \\multicolumn{5}{c}{Forecast MAE} & \\multicolumn{4}{c}{$\\beta$ error} \\\\", "\\cmidrule(lr){4-8}\\cmidrule(lr){9-12}",
             "Noise & $\\phi$ & $T$ & NL & NP & FNP & KN & KN$^*$ & NP & FNP & KN & KN$^*$ \\\\", "\\midrule")
  prev <- ""
  for (i in seq_len(nrow(key))) {
    k <- key[i, ]
    z <- d[d$noise == k$noise & d$phi == k$phi & d$T == k$T, ]
    g <- function(me, col) { v <- z[[col]][z$method == me]; if (length(v)) v else NA_real_ }
    if (prev != "" && prev != k$noise) lines <- c(lines, "\\midrule")
    prev <- k$noise
    lines <- c(lines, paste0(paste(c(k$noise, phi_lab[k$phi], k$T, fm(sapply(c("nl", "np", "fnp", "kn", "kns"), g, col = "mae")),
                                     fm(sapply(c("np", "fnp", "kn", "kns"), g, col = "beta_l1"), 2)), collapse = " & "), " \\\\"))
  }
  c(lines, "\\bottomrule", "\\end{tabular}", "\\end{table}", "")
}

## ------------------------------------------------------------------ effect of each design factor in grid A
factor_table <- function(caption, label) {
  d <- S[S$grid == "A" & S$method == "kn", ]
  if (!nrow(d)) return(character(0))
  orc <- S[S$grid == "A" & S$method == "oracle", c("cell_id", "mae")]
  names(orc)[2] <- "orc"
  d <- merge(d, orc, by = "cell_id")
  d$ratio <- d$mae / d$orc
  xlab <- c("i.i.d.", "ARCH", "AR")
  levs <- list(list("$T=100$", d$T == 100), list("$T=200$", d$T == 200),
               list("$J=50$", d$J == 50), list("$J=100$", d$J == 100), list("$J=200$", d$J == 200),
               list("$m=3$", d$m == 3), list("$m=7$", d$m == 7),
               list(paste0("$x$ ", xlab[1]), d$x == 1), list(paste0("$x$ ", xlab[2]), d$x == 2), list(paste0("$x$ ", xlab[3]), d$x == 3))
  lines <- c("\\begin{table}[htbp]", "\\centering", "\\small", "\\setlength{\\tabcolsep}{4pt}", sprintf("\\caption{%s}\\label{%s}", caption, label),
             "\\begin{tabular}{lccccccccc}", "\\toprule",
             " & \\multicolumn{3}{c}{MAE relative to oracle} & \\multicolumn{3}{c}{$\\phi$ MSE} & \\multicolumn{3}{c}{$\\beta$ error} \\\\",
             "\\cmidrule(lr){2-4}\\cmidrule(lr){5-7}\\cmidrule(lr){8-10}",
             " & $\\phi_1$ & $\\phi_2$ & $\\phi_3$ & $\\phi_1$ & $\\phi_2$ & $\\phi_3$ & $\\phi_1$ & $\\phi_2$ & $\\phi_3$ \\\\", "\\midrule")
  for (nz in c("stated", "coded")) {
    lines <- c(lines, sprintf("\\multicolumn{10}{l}{%s} \\\\", if (nz == "stated") "Noise variance 0.125" else "Noise standard deviation 0.1"))
    for (lv in levs) {
      v <- character(0)
      for (col in c("ratio", "phi_mse", "beta_l1")) for (ph in 1:3) {
        q <- d[lv[[2]] & d$noise == nz & d$phi == ph, col]
        v <- c(v, fm(median(q, na.rm = TRUE), if (col == "ratio") 3 else if (col == "phi_mse") 3 else 2))
      }
      lines <- c(lines, paste0(paste(c(lv[[1]], v), collapse = " & "), " \\\\"))
    }
    if (nz == "stated") lines <- c(lines, "\\midrule")
  }
  c(lines, "\\bottomrule", "\\end{tabular}", "\\end{table}", "")
}

## ------------------------------------------------------------------ KN against FNP on grid C
kn_fnp_table <- function(caption, label) {
  d <- S[S$grid == "C" & S$method %in% c("kn", "fnp"), ]
  if (!nrow(d)) return(character(0))
  w <- reshape(d[, c("cell_id", "method", "mae", "phi_mse", "beta_mse")], idvar = "cell_id", timevar = "method", direction = "wide")
  w <- merge(unique(S[S$grid == "C", c("cell_id", "T", "m", "x", "phi", "theta")]), w, by = "cell_id")
  groups <- list(list("All 243 cells", rep(TRUE, nrow(w))),
                 list("$\\phi_1$", w$phi == 1), list("$\\phi_2$", w$phi == 2), list("$\\phi_3$", w$phi == 3),
                 list("Fast weights", w$theta == "fast"), list("Slow weights", w$theta == "slow"), list("Near-flat weights", w$theta == "flat"),
                 list("$m=4$", w$m == 4), list("$m=8$", w$m == 8), list("$m=16$", w$m == 16),
                 list("$T=50$", w$T == 50), list("$T=100$", w$T == 100), list("$T=200$", w$T == 200),
                 list("$x$ i.i.d.", w$x == 1), list("$x$ ARCH", w$x == 2), list("$x$ AR", w$x == 3))
  lines <- c("\\begin{table}[htbp]", "\\centering", "\\small", sprintf("\\caption{%s}\\label{%s}", caption, label),
             "\\begin{tabular}{lcccccc}", "\\toprule",
             " & \\multicolumn{2}{c}{Forecast MAE} & \\multicolumn{2}{c}{$\\phi$ MSE} & \\multicolumn{2}{c}{$\\beta$ MSE} \\\\", "\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}\\cmidrule(lr){6-7}",
             "Cells & ratio & KN lower & ratio & KN lower & ratio & KN lower \\\\", "\\midrule")
  for (g in groups) {
    q <- w[g[[2]], ]
    v <- character(0)
    for (col in c("mae", "phi_mse", "beta_mse")) {
      a <- q[[paste0(col, ".kn")]]; b <- q[[paste0(col, ".fnp")]]
      v <- c(v, fm(median(a / b, na.rm = TRUE), 3), sprintf("%d/%d", sum(a < b, na.rm = TRUE), sum(is.finite(a) & is.finite(b))))
    }
    lines <- c(lines, paste0(paste(c(g[[1]], v), collapse = " & "), " \\\\"))
  }
  c(lines, "\\bottomrule", "\\end{tabular}", "\\end{table}", "")
}

## ------------------------------------------------------------------ overall summary by grid
overall_table <- function(caption, label) {
  ms <- c("mean", "ar1", "nl", "np", "si", "krr", "fnp", "kn")
  w <- reshape(S[, c("cell_id", "method", "mae")], idvar = "cell_id", timevar = "method", direction = "wide")
  names(w) <- sub("mae.", "", names(w), fixed = TRUE)
  w <- merge(unique(S[, c("cell_id", "grid", "phi", "noise")]), w, by = "cell_id")
  rows <- list()
  for (g in c("A", "B", "C", "D")) for (nz in c("stated", "coded")) for (ph in 1:3) {
    q <- w[w$grid == g & w$noise == nz & w$phi == ph, ]
    if (!nrow(q)) next
    rows[[length(rows) + 1L]] <- list(g = g, nz = nz, ph = ph, n = nrow(q), v = sapply(ms, function(me) if (me %in% names(q)) median(q[[me]] / q$oracle, na.rm = TRUE) else NA_real_))
  }
  lines <- c("\\begin{table}[htbp]", "\\centering", "\\small", "\\setlength{\\tabcolsep}{4pt}", sprintf("\\caption{%s}\\label{%s}", caption, label),
             "\\begin{tabular}{cccrcccccccc}", "\\toprule",
             paste(c("Grid", "Noise", "$\\phi$", "Cells", lab[ms]), collapse = " & "), "\\\\", "\\midrule")
  prev <- ""
  for (r in rows) {
    if (prev != "" && prev != r$g) lines <- c(lines, "\\midrule")
    prev <- r$g
    txt <- fm(r$v)
    fin <- which(is.finite(r$v))
    if (length(fin)) { b <- fin[which.min(r$v[fin])]; txt[b] <- paste0("\\textbf{", txt[b], "}") }
    lines <- c(lines, paste0(paste(c(r$g, r$nz, phi_lab[r$ph], r$n, txt), collapse = " & "), " \\\\"))
  }
  c(lines, "\\bottomrule", "\\end{tabular}", "\\end{table}", "")
}

## ------------------------------------------------------------------ grid C in the layout of Wei and Nason (2025), Tables 1 and 2
wn_table <- function(method, col, caption, label, sci = TRUE) {
  d <- S[S$grid == "C" & S$method == method, ]
  if (!nrow(d)) return(character(0))
  fz <- function(z) {
    if (!length(z) || !is.finite(z)) return("")
    if (sci) gsub("e-0", "e-", formatC(z, format = "e", digits = 2), fixed = TRUE) else formatC(z, format = "f", digits = 3)
  }
  xlab <- c("IID", "ARCH(1)", "AR(1)")
  tlab <- c(fast = "Rapidly decaying weights", slow = "Slowly decaying weights", flat = "Near-flat weights")
  lines <- c("\\begin{table}[htbp]", "\\centering", "\\footnotesize", "\\setlength{\\tabcolsep}{3pt}", sprintf("\\caption{%s}\\label{%s}", caption, label),
             "\\begin{tabular}{llccccccccc}", "\\toprule",
             " & & \\multicolumn{3}{c}{$m=4$} & \\multicolumn{3}{c}{$m=8$} & \\multicolumn{3}{c}{$m=16$} \\\\",
             "\\cmidrule(lr){3-5}\\cmidrule(lr){6-8}\\cmidrule(lr){9-11}",
             paste0("$x$ & $T$ & ", paste(rep(phi_lab, 3), collapse = " & "), " \\\\"), "\\midrule")
  for (th in c("fast", "slow", "flat")) {
    lines <- c(lines, sprintf("\\multicolumn{11}{l}{%s} \\\\", tlab[th]))
    for (xx in 1:3) for (tt in c(50, 100, 200)) {
      v <- character(0)
      for (mm in c(4, 8, 16)) for (ph in 1:3) {
        z <- d[d$theta == th & d$x == xx & d$T == tt & d$m == mm & d$phi == ph, col]
        v <- c(v, fz(z))
      }
      lines <- c(lines, paste0(paste(c(if (tt == 50) xlab[xx] else "", tt, v), collapse = " & "), " \\\\"))
    }
    if (th != "flat") lines <- c(lines, "\\midrule")
  }
  c(lines, "\\bottomrule", "\\end{tabular}", "\\end{table}", "")
}

## ------------------------------------------------------------------ KN tables in the layout of Tables 1 to 6
kn_tables <- function() {
  out_l <- character(0)
  xlab <- c("i.i.d.", "ARCH", "AR")
  for (mm in c(3, 7)) for (nz in c("stated", "coded")) {
    d <- S[S$method == "kn" & S$m == mm & S$noise == nz & S$theta == "slow", ]
    orc <- S[S$method == "oracle" & S$m == mm & S$noise == nz & S$theta == "slow", ]
    nzt <- if (nz == "stated") "$\\sigma^2=0.125$" else "$\\sigma=0.1$"
    out_l <- c(out_l, "\\begin{table}[htbp]", "\\centering", "\\small", "\\setlength{\\tabcolsep}{4pt}",
      sprintf("\\caption{KN-MIDAS with $m=%d$, slow-decay weights and noise %s. Forecast MAE over the test rows, MAE of $\\hat\\phi$, and $L_1$ error of the normalised $\\hat\\beta$. Oracle forecast MAE is about %s.}", mm, nzt, formatC(mean(orc$mae), format = "f", digits = 3)),
      sprintf("\\label{tab:kn_m%d_%s}", mm, nz),
      "\\begin{tabular}{cccccccccccc}", "\\toprule",
      " & & & \\multicolumn{3}{c}{Forecast MAE} & \\multicolumn{3}{c}{$\\phi$ MAE} & \\multicolumn{3}{c}{$\\beta$ error} \\\\",
      "\\cmidrule(lr){4-6}\\cmidrule(lr){7-9}\\cmidrule(lr){10-12}",
      "$T$ & $J$ & $x$ & $\\phi_1$ & $\\phi_2$ & $\\phi_3$ & $\\phi_1$ & $\\phi_2$ & $\\phi_3$ & $\\phi_1$ & $\\phi_2$ & $\\phi_3$ \\\\", "\\midrule")
    first <- TRUE
    for (tt in c(100, 200)) {
      if (!first) out_l <- c(out_l, "\\midrule"); first <- FALSE
      for (jj in c(50, 100, 200)) for (xx in 1:3) {
        z <- d[d$T == tt & d$J == jj & d$x == xx, ]; z <- z[order(z$phi), ]
        out_l <- c(out_l, paste0(paste(c(tt, jj, xlab[xx], fm(z$mae), fm(z$phi_mae), fm(z$beta_l1, 2)), collapse = " & "), " \\\\"))
      }
    }
    out_l <- c(out_l, "\\bottomrule", "\\end{tabular}", "\\end{table}", "")
  }
  out_l
}

writeLines(c(comp_table("stated", "Forecast MAE over the test rows, noise as stated in the manuscript ($\\sigma^2=0.125$). $J=100$, $m=7$, i.i.d.\\ regressor. The lowest value among feasible methods is in bold.", "tab:comp_stated"),
             comp_table("coded", "Forecast MAE over the test rows, noise as in the earlier code ($\\sigma=0.1$). $J=100$, $m=7$, i.i.d.\\ regressor. The lowest value among feasible methods is in bold.", "tab:comp_coded")),
           file.path(out, "tab_comparators_26_11_04.tex"))
writeLines(est_table("Estimation error for the lag weights and the component function. $J=100$, $m=7$, i.i.d.\\ regressor.", "tab:estimation"), file.path(out, "tab_estimation_26_11_04.tex"))
writeLines(count_table("KN-MIDAS against each benchmark over all available cells. Entries count cells where KN-MIDAS is significantly better, not significantly different, or significantly worse, using paired tests on the test-block MAE with a Holm adjustment across cells for each benchmark. FNP runs on the 60 cells with $J=100$, $m=7$.", "tab:counts"), file.path(out, "tab_counts_26_11_04.tex"))
writeLines(kn_tables(), file.path(out, "tables_for_manuscript_26_11_04.tex"))
writeLines(factor_table("KN-MIDAS in grid A by design factor. Each entry is the median over the cells at that level, for that $\\phi$.", "tab:factors"), file.path(out, "tab_factors_26_11_04.tex"))
writeLines(kn_fnp_table("KN-MIDAS against FNP-MIDAS in grid C. Ratio is the median over cells of KN divided by FNP, and KN lower counts the cells where KN-MIDAS has the lower value. Ratios below one favour KN-MIDAS.", "tab:kn_fnp"), file.path(out, "tab_kn_fnp_26_11_04.tex"))
writeLines(overall_table("Median over cells of forecast MAE relative to the oracle, by grid, noise and function. FNP-MIDAS runs on a subset of grid A, so its entries there come from 36 of the 216 cells. The lowest value among the feasible methods is in bold.", "tab:overall"), file.path(out, "tab_overall_26_11_04.tex"))
writeLines(signed_table("Grid D, a lag profile that changes sign at lag 10, with negative mass 0.40 against total 1. $J=100$, $m=7$, i.i.d.\\ regressor. KN$^*$ is the same estimator with the non-negativity constraint removed. The $\\beta$ error is computed after scaling both vectors to unit $L_1$ norm.", "tab:signed"), file.path(out, "tab_grid_d_26_11_04.tex"))
writeLines(count_table_C("KN-MIDAS against each benchmark in grid C, the design of Wei and Nason. Entries count cells where KN-MIDAS is significantly better, not significantly different, or significantly worse, using the same tests with a Holm adjustment across the cells of this grid for each benchmark.", "tab:counts_c"), file.path(out, "tab_counts_c_26_11_04.tex"))
writeLines(c(wn_table("kn", "beta_mse", "Grid C, KN-MIDAS. Coefficient estimation average mean squared error, with $\\hat\\beta$ normalised, in the layout of Wei and Nason, Table 1.", "tab:wn_beta_kn"),
             wn_table("fnp", "beta_mse", "Grid C, FNP-MIDAS as implemented here. Coefficient estimation average mean squared error, with $\\hat\\beta$ normalised, in the layout of Wei and Nason, Table 1.", "tab:wn_beta_fnp"),
             wn_table("kn", "phi_mse", "Grid C, KN-MIDAS. Component function mean squared error on a fresh grid, centred and with target $1.5\\phi$, in the layout of Wei and Nason, Table 2.", "tab:wn_phi_kn"),
             wn_table("fnp", "phi_mse", "Grid C, FNP-MIDAS as implemented here. Component function mean squared error on a fresh grid, centred and with target $1.5\\phi$, in the layout of Wei and Nason, Table 2.", "tab:wn_phi_fnp"),
             wn_table("kn", "mae", "Grid C, KN-MIDAS. Forecast MAE over the 20 test rows.", "tab:wn_mae_kn", sci = FALSE),
             wn_table("fnp", "mae", "Grid C, FNP-MIDAS as implemented here. Forecast MAE over the 20 test rows.", "tab:wn_mae_fnp", sci = FALSE)),
           file.path(out, "tab_grid_c_26_11_04.tex"))

## ------------------------------------------------------------------ figures
ink <- "#0b0b0b"; ink2 <- "#52514e"; muted <- "#898781"; grid_col <- "#e1e0d9"; axis_col <- "#c3c2b7"
blue <- "#2a78d6"; orange <- "#eb6834"
add_alpha <- function(col, a) { v <- col2rgb(col) / 255; rgb(v[1], v[2], v[3], a) }
frame_plot <- function(xlim, ylim, xlab = "", ylab = "", main = "") {
  plot.new(); plot.window(xlim, ylim)
  xt <- pretty(xlim, 5); yt <- pretty(ylim, 4)
  abline(h = yt[yt >= ylim[1] & yt <= ylim[2]], v = NULL, col = grid_col, lwd = 0.75)
  axis(1, at = xt, col = axis_col, col.axis = muted, col.ticks = axis_col, lwd = 0.75, tcl = -0.25, cex.axis = 0.8, mgp = c(2, 0.45, 0))
  axis(2, at = yt, col = axis_col, col.axis = muted, col.ticks = axis_col, lwd = 0.75, tcl = -0.25, cex.axis = 0.8, las = 1, mgp = c(2, 0.5, 0))
  mtext(xlab, 1, 1.6, cex = 0.72, col = ink2); mtext(ylab, 2, 2.1, cex = 0.72, col = ink2)
  mtext(main, 3, 0.2, cex = 0.8, col = ink, adj = 0)
}
cv_file <- file.path(root, "results", "curves_26_11_04.rds")
if (file.exists(cv_file)) {
  cv <- readRDS(cv_file); gx <- cv$grid_x; w <- cv$w; res <- cv$res
  phis <- list(function(x) x, function(x) exp(-x^2), function(x) 1 / (1 + exp(-x)))
  ptitle <- c("phi(x) = x", "phi(x) = exp(-x^2)", "phi(x) = 1 / (1 + exp(-x))")
  pdf(file.path(out, "fig_curves_26_11_04.pdf"), width = 7.2, height = 4.9, family = "Helvetica")
  layout(rbind(c(1, 1, 1), 2:4, 5:7), heights = c(0.13, 1, 1))
  par(mar = c(0, 0, 0, 0)); plot.new(); plot.window(c(0, 1), c(0, 1))
  leg_lab <- c("Truth", "KN-MIDAS median and 5 to 95 percent range", "FNP-MIDAS median and 5 to 95 percent range")
  leg_col <- c(ink, blue, orange)
  leg_w <- strwidth(leg_lab, cex = 0.8)
  x0 <- (1 - sum(leg_w) - 3 * (0.03 + 0.01) - 2 * 0.04) / 2
  for (i in 1:3) {
    segments(x0, 0.5, x0 + 0.03, 0.5, col = leg_col[i], lwd = 2, lend = 1)
    text(x0 + 0.04, 0.5, leg_lab[i], adj = c(0, 0.5), cex = 0.8, col = ink2)
    x0 <- x0 + 0.04 + leg_w[i] + 0.04
  }
  par(mar = c(2.9, 3.3, 1.5, 0.8))
  for (ph in 1:3) {
    rr <- Filter(function(z) z$phi == ph, res)
    K <- do.call(rbind, lapply(rr, `[[`, "phi_k")); Fn <- do.call(rbind, lapply(rr, `[[`, "phi_f"))
    tr <- 1.5 * phis[[ph]](gx); tr <- tr - mean(tr)
    qk <- apply(K, 2, quantile, c(.05, .5, .95)); qf <- apply(Fn, 2, quantile, c(.05, .5, .95))
    frame_plot(range(gx), range(c(tr, qk, qf)), xlab = "x", ylab = if (ph == 1) "Centred component function" else "", main = ptitle[ph])
    polygon(c(gx, rev(gx)), c(qf[1, ], rev(qf[3, ])), col = add_alpha(orange, 0.14), border = NA)
    polygon(c(gx, rev(gx)), c(qk[1, ], rev(qk[3, ])), col = add_alpha(blue, 0.16), border = NA)
    lines(gx, qf[2, ], col = orange, lwd = 2); lines(gx, qk[2, ], col = blue, lwd = 2); lines(gx, tr, col = ink, lwd = 2)
  }
  lags <- 0:40
  for (ph in 1:3) {
    rr <- Filter(function(z) z$phi == ph, res)
    K <- do.call(rbind, lapply(rr, `[[`, "beta_k")); Fn <- do.call(rbind, lapply(rr, `[[`, "beta_f"))
    qk <- apply(K, 2, quantile, c(.05, .5, .95))[, lags + 1L]; qf <- apply(Fn, 2, quantile, c(.05, .5, .95))[, lags + 1L]
    tr <- w[lags + 1L]
    yl <- range(c(tr, qk)); yl[1] <- min(yl[1], 0); yl[2] <- max(yl[2], 0.1)
    fy <- pmin(pmax(qf, yl[1]), yl[2])
    frame_plot(range(lags), yl, xlab = "Lag j", ylab = if (ph == 1) "Lag weight, normalised to sum 1" else "", main = "")
    polygon(c(lags, rev(lags)), c(fy[1, ], rev(fy[3, ])), col = add_alpha(orange, 0.14), border = NA)
    polygon(c(lags, rev(lags)), c(qk[1, ], rev(qk[3, ])), col = add_alpha(blue, 0.16), border = NA)
    lines(lags, fy[2, ], col = orange, lwd = 2); lines(lags, qk[2, ], col = blue, lwd = 2); lines(lags, tr, col = ink, lwd = 2)
  }
  dev.off()
}

# median MAE relative to the oracle on the 60 cells where every method ran
d <- S[S$J == 100 & S$m == 7 & S$grid %in% c("A", "B"), ]
w <- reshape(d[, c("cell_id", "method", "mae")], idvar = "cell_id", timevar = "method", direction = "wide"); names(w) <- sub("mae.", "", names(w), fixed = TRUE)
w <- merge(unique(d[, c("cell_id", "phi", "noise")]), w, by = "cell_id")
feas <- c("kn", "fnp", "krr", "si", "np", "nl", "ar1", "mean")
ptitle <- c("phi = x", "phi = exp(-x^2)", "phi = 1 / (1 + exp(-x))")
ntitle <- c(stated = "noise var 0.125", coded = "noise sd 0.1")
pdf(file.path(out, "fig_ratio_26_11_04.pdf"), width = 7.2, height = 3.9, family = "Helvetica")
par(mfrow = c(2, 3), mar = c(2.7, 3.6, 1.6, 0.8))
for (nz in c("stated", "coded")) for (ph in 1:3) {
  q <- w[w$phi == ph & w$noise == nz, ]
  if (!nrow(q)) { plot.new(); next }
  v <- sapply(feas, function(me) median(q[[me]] / q$oracle, na.rm = TRUE))
  rg <- range(c(1, v)); rg[2] <- rg[2] + 0.12 * diff(rg)
  plot.new(); plot.window(rg, c(0.5, length(feas) + 0.5))
  xt <- pretty(rg, 4)
  abline(v = xt[xt >= rg[1] & xt <= rg[2]], col = grid_col, lwd = 0.75)
  axis(1, at = xt, col = axis_col, col.axis = muted, col.ticks = axis_col, lwd = 0.75, tcl = -0.25, cex.axis = 0.8, mgp = c(2, 0.45, 0))
  axis(2, at = length(feas):1, labels = lab[feas], las = 1, col = NA, col.axis = ink2, cex.axis = 0.8, mgp = c(2, 0.4, 0), tick = FALSE)
  segments(1, length(feas):1, v, length(feas):1, col = grid_col, lwd = 1)
  points(v, length(feas):1, pch = 21, bg = ifelse(feas == "kn", blue, muted), col = "white", cex = 1.25, lwd = 1)
  text(v["kn"], length(feas), labels = formatC(v["kn"], format = "f", digits = 2), pos = 4, cex = 0.75, col = ink, offset = 0.4)
  mtext(paste0(ptitle[ph], ", ", ntitle[nz]), 3, 0.25, cex = 0.62, col = ink, adj = 0)
  if (nz == "coded") mtext("MAE relative to the oracle", 1, 1.55, cex = 0.62, col = ink2)
}
dev.off()
cat("tables and figures written to", out, "\n")
