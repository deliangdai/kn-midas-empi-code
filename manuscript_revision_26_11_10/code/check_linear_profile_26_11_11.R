## Side check for the revision of 2026-11-10, written on 2026-11-11 (concern M7(iv)).
##
## Question: what does a KN-MIDAS fit look like when cross-validation selects the top of the grid of lambda_1?
## Cells of the kind in grid C: T = 100, J = m in {4, 16}, phi_2, three lag profiles, noise variance 0.125,
## 30 replications each, with seeds of their own. For every fit the script records the selected lambda_1,
## the largest absolute second difference of the fitted weights, the L1 distance of the fitted weights from
## their least-squares line in the lag, the value of the smoothness penalty at the fit and the L1 error of
## the weights. It also prints the penalty at the true profiles and the scaling of the penalty with the
## window for a profile of fixed shape.
##
## Usage:  Rscript check_linear_profile_26_11_11.R

args_all <- commandArgs(FALSE)
f_arg <- sub("^--file=", "", args_all[grep("^--file=", args_all)])
here <- if (length(f_arg)) dirname(normalizePath(f_arg)) else getwd()
core <- normalizePath(file.path(here, "..", "..", "rebuild_26_11_04", "kn_midas_core_26_11_04.R"))
source(core)

THETA <- list(fast = c(0.0007, -0.05), slow = c(0.0007, -0.006), flat = c(0, -0.0005))

res <- NULL
for (pr in names(THETA)) for (JJ in c(4L, 16L)) for (r in 1:30) {
  set.seed(990000L + 1000L * JJ + r + 100000L * match(pr, names(THETA)))
  d <- sim_data(100L, 20L, JJ, JJ, 1L, 2L, THETA[[pr]], sqrt(0.125))
  tr <- seq_len(d$T_train)
  fi <- kn_fit_cv(d$y, d$x, d$idx, tr, d$m)
  b <- fi$beta
  d2 <- diff(b, differences = 2)
  lin <- fitted(lm(b ~ seq_along(b)))
  res <- rbind(res, data.frame(profile = pr, J = JJ, lam1 = fi$lam1, max_d2 = max(abs(d2)),
                               dev_lin = sum(abs(b - lin)), pen_fit = fi$lam1 * sum(d2^2),
                               b_err = sum(abs(b - d$w))))
}
res$top <- res$lam1 == 1e6

cat("Fits by profile, window and whether lambda_1 = 10^6 was selected\n")
print(table(profile = res$profile, J = res$J, top = res$top))
cat("\nMedians by profile, window and top\n")
print(aggregate(cbind(max_d2, dev_lin, pen_fit, b_err) ~ profile + J + top, data = res,
                FUN = function(z) signif(median(z), 3)))
cat("\nLargest values over the fits at the top of the grid, by window\n")
print(aggregate(cbind(max_d2, dev_lin, pen_fit) ~ J, data = res[res$top, ], FUN = function(z) signif(max(z), 3)))

cat("\nSmoothness penalty at the true profiles\n")
for (nm in names(THETA)) for (JJ in c(4, 16, 100)) {
  jj <- 0:JJ
  cc <- exp(THETA[[nm]][1] * jj + THETA[[nm]][2] * jj^2); cc <- cc / sum(cc)
  p <- sum(diff(cc, differences = 2)^2)
  cat(sprintf("%-4s J = %3d   ||D c||^2 = %.3e   at 10^6: %.3g   at 10^8: %.3g\n", nm, JJ, p, 1e6 * p, 1e8 * p))
}

cat("\nScaling of the penalty with the window for the profile beta_j = g(j / J) / sum, g(u) = exp(-3 u^2)\n")
for (JJ in c(25, 50, 100, 200, 400, 800)) {
  b <- exp(-3 * ((0:JJ) / JJ)^2); b <- b / sum(b)
  p <- sum(diff(b, differences = 2)^2)
  cat(sprintf("J = %4d   ||D beta||^2 = %.4e   times J^5 = %.3f\n", JJ, p, p * JJ^5))
}
