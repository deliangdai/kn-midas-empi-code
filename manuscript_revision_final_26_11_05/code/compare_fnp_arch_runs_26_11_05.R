# Compares FNP-MIDAS of the first run with FNP-MIDAS on the scaled regressor in the 93 ARCH cells with this method, on the same 200 replications, for Section 5.8
# of the main paper and Section S7 of the Supplementary Material. Usage: Rscript compare_fnp_arch_runs_26_11_05.R [partial]
#
# First run: results/raw_merged_first_26_11_05 (written by build_results_final_26_11_05.sh). Scaled run: manuscript_revision_weather_26_11_05/results/raw_fnp_arch_scaled_26_11_05.
# The scaled run also holds NP-MIDAS on the scaled regressor, under the name np_scaled, which the paper does not use and which is compared here with NP-MIDAS of the first run.
# When NP-MIDAS chooses the same penalty on both scales, FNP-MIDAS gives the same fit in exact arithmetic, because it standardises its input, so the stored values can
# differ only through rounding, which the iterations of the backfitting can amplify. The script reports the size of these differences and the number of those replications
# in which the iterations or the degrees of freedom differ. The paired tests use all differences as they are. Setting the differences of these replications to zero gives the
# same verdicts after the Holm adjustment, which was checked once. The argument partial allows missing cells.
# The last part compares the verdicts of the tests of KN-MIDAS against FNP-MIDAS in the summaries of the two versions, which need the full build.
args <- commandArgs(FALSE)
this <- dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
base <- dirname(this); root <- dirname(base)
partial <- length(commandArgs(TRUE)) >= 1L && commandArgs(TRUE)[1] == "partial"
reb <- file.path(root, "rebuild_26_11_04"); sc_dir <- file.path(root, "manuscript_revision_weather_26_11_05", "results", "raw_fnp_arch_scaled_26_11_05")
first_dir <- file.path(base, "results", "raw_merged_first_26_11_05")
D <- read.csv(file.path(reb, "design_26_11_04.csv"), stringsAsFactors = FALSE)
arch <- D[grepl("fnp", D$methods) & D$x == 2L, ]
stopifnot(nrow(arch) == 93L)
pf <- function(v) { n <- length(v); if (all(v == 0)) return(1); 2 * pt(-abs(mean(v) / (sd(v) / sqrt(n))), n - 1L) }
per_cell <- lapply(seq_len(nrow(arch)), function(i) {
  id <- arch$cell_id[i]
  f <- list.files(sc_dir, pattern = sprintf("^cell_%05d_", id), full.names = TRUE)
  if (!length(f)) { if (partial) return(NULL) else stop("no scaled run for cell ", id) }
  s <- do.call(rbind, lapply(f, readRDS)); z <- readRDS(file.path(first_dir, sprintf("cell_%05d_merged.rds", id)))
  stopifnot(!any(s$method == "ERROR"))
  fs <- s[s$method == "fnp", ]; ns <- s[s$method == "np_scaled", ]; fs <- fs[order(fs$rep), ]; ns <- ns[order(ns$rep), ]
  r <- fs$rep
  if (!partial) stopifnot(identical(r, 1:200), identical(ns$rep, 1:200))
  pick <- function(me) { q <- z[z$method == me, ]; q <- q[match(r, q$rep), ]; stopifnot(!anyNA(q$rep)); q }
  fo <- pick("fnp"); kn <- pick("kn"); np <- pick("np")
  kn_all <- z[z$method == "kn", ]
  d <- fs$mae - fo$mae; same_lam <- fs$lam1 == np$lam1
  same_path <- same_lam & fs$iters == fo$iters & fs$hm == fo$hm
  gap_same <- if (any(same_lam)) max(abs(d[same_lam])) else NA_real_
  gap_path <- if (any(same_path)) max(abs(d[same_path])) else NA_real_
  n_same_gt6 <- sum(same_lam & abs(d) > 1e-6); n_same_gt4 <- sum(same_lam & abs(d) > 1e-4); n_same_gt3 <- sum(same_lam & abs(d) > 1e-3)
  dn <- ns$mae - np$mae
  data.frame(cell_id = id, grid = arch$grid[i], T = arch$T[i], J = arch$J[i], phi = arch$phi[i], theta = arch$theta[i], sigma = arch$sigma[i], n = length(r),
             s_mean = mean(fs$s), lam_changed = sum(!same_lam), gap_same_lam = gap_same, gap_same_path = gap_path,
             same_lam_other_iters = sum(same_lam & fs$iters != fo$iters), same_lam_other_df = sum(same_lam & fs$hm != fo$hm),
             n_same_gt6 = n_same_gt6, n_same_gt4 = n_same_gt4, n_same_gt3 = n_same_gt3,
             mae_first = mean(fo$mae), mae_scaled = mean(fs$mae), rel = mean(fs$mae) / mean(fo$mae) - 1, p = pf(d),
             mae_kn = mean(kn$mae), mae_kn_all = mean(kn_all$mae), reps_kn_all = nrow(kn_all),
             beta_first = mean(fo$beta_l1), beta_scaled = mean(fs$beta_l1), beta_kn = mean(kn$beta_l1),
             phi_first = mean(fo$phi_mse), phi_scaled = mean(fs$phi_mse), phi_kn = mean(kn$phi_mse),
             iters_first = mean(fo$iters), iters_scaled = mean(fs$iters), conv_first = mean(as.logical(fo$conv)), conv_scaled = mean(as.logical(fs$conv)),
             sec_first = mean(fo$seconds), sec_scaled = mean(fs$seconds),
             np_rel = mean(ns$mae) / mean(np$mae) - 1, np_p = pf(dn), np_beta_first = mean(np$beta_l1), np_beta_scaled = mean(ns$beta_l1))
})
R <- do.call(rbind, per_cell)
cat("cells compared:", nrow(R), "of 93, replications per cell", paste(range(R$n), collapse = " to "), "\n")
R$p_holm_grid <- ave(R$p, R$grid, FUN = function(v) p.adjust(v, "holm")); R$p_holm_all <- p.adjust(R$p, "holm")
R$np_p_holm <- p.adjust(R$np_p, "holm")
R$kn_lower_first <- R$mae_kn < R$mae_first; R$kn_lower_scaled <- R$mae_kn < R$mae_scaled
options(width = 200)
print(cbind(R[, c("cell_id", "grid", "T", "J", "phi", "theta")], round(R[, c("sigma", "s_mean", "lam_changed", "mae_first", "mae_scaled", "rel", "p_holm_grid", "mae_kn", "beta_first", "beta_scaled", "phi_first", "phi_scaled", "iters_first", "iters_scaled", "np_rel")], 4)), row.names = FALSE)
write.csv(R, file.path(base, "results", "compare_fnp_arch_runs_26_11_05.csv"), row.names = FALSE)

cat("\n== by grid, on the same replications ==\n")
for (g in c("A", "C", "all")) {
  q <- if (g == "all") R else R[R$grid == g, ]
  if (!nrow(q)) next
  cat(sprintf("grid %s: %d cells. mean sd of the regressor %.3f. Penalty changed in %d of %d replications (%.1f percent).\n", g, nrow(q), mean(q$s_mean), sum(q$lam_changed), sum(q$n), 100 * sum(q$lam_changed) / sum(q$n)))
  cat(sprintf("  FNP MAE: largest relative change %.4f, mean relative change %.4f, falls in %d cells (%.0f percent), rises in %d.\n", max(abs(q$rel)), mean(q$rel), sum(q$rel < 0), 100 * mean(q$rel < 0), sum(q$rel > 0)))
  cat(sprintf("  paired tests, Holm within grid: smallest adjusted p %.3f, significant at 5 percent %d. Holm over all 93: smallest %.3f.\n", min(q$p_holm_grid), sum(q$p_holm_grid < 0.05), min(q$p_holm_all)))
  cat(sprintf("  same penalty in %d replications: largest gap of FNP MAE %.1e, and %.1e where the iterations and degrees of freedom also agree. Other iterations in %d, other degrees of freedom in %d of them.\n",
              sum(q$n) - sum(q$lam_changed), max(q$gap_same_lam, na.rm = TRUE), max(q$gap_same_path, na.rm = TRUE), sum(q$same_lam_other_iters), sum(q$same_lam_other_df)))
  cat(sprintf("  of these, gaps above 1e-6 in %d, above 1e-4 in %d, above 1e-3 in %d\n", sum(q$n_same_gt6), sum(q$n_same_gt4), sum(q$n_same_gt3)))
  cat(sprintf("  KN lower MAE on these replications: %d before, %d after. Swaps %d, of which towards FNP %d. Largest |KN - FNP| in a swapped cell: %.4f\n",
              sum(q$kn_lower_first), sum(q$kn_lower_scaled), sum(q$kn_lower_first != q$kn_lower_scaled), sum(q$kn_lower_first & !q$kn_lower_scaled),
              if (any(q$kn_lower_first != q$kn_lower_scaled)) max(abs(q$mae_kn - q$mae_scaled)[q$kn_lower_first != q$kn_lower_scaled]) else NA))
  cat(sprintf("  median beta error of FNP %.3f before, %.3f after (KN %.3f). KN lower beta error %d before, %d after.\n", median(q$beta_first), median(q$beta_scaled), median(q$beta_kn), sum(q$beta_kn < q$beta_first), sum(q$beta_kn < q$beta_scaled)))
  cat(sprintf("  median phi MSE of FNP %.4f before, %.4f after (KN %.4f). FNP lower phi MSE %d before, %d after.\n", median(q$phi_first), median(q$phi_scaled), median(q$phi_kn), sum(q$phi_first < q$phi_kn), sum(q$phi_scaled < q$phi_kn)))
  cat(sprintf("  mean iterations %.1f before, %.1f after. Convergence share %.4f before, %.4f after. Mean seconds %.2f before, %.2f after.\n", mean(q$iters_first), mean(q$iters_scaled), mean(q$conv_first), mean(q$conv_scaled), mean(q$sec_first), mean(q$sec_scaled)))
  cat(sprintf("  NP on the scaled regressor, not used: largest relative change in MAE %.4f, mean %.4f, smallest Holm-adjusted p over the cells compared %.3f, median beta error %.3f before, %.3f after.\n", max(abs(q$np_rel)), mean(q$np_rel), min(q$np_p_holm), median(q$np_beta_first), median(q$np_beta_scaled)))
}
for (ph in 1:3) { q <- R[R$grid == "C" & R$phi == ph, ]; if (nrow(q)) cat(sprintf("grid C phi%d: %d cells, median rel change %.4f, KN lower %d before %d after, mean iterations %.1f before %.1f after\n", ph, nrow(q), median(q$rel), sum(q$kn_lower_first), sum(q$kn_lower_scaled), mean(q$iters_first), mean(q$iters_scaled))) }

## verdicts of the tests in the summaries of the two versions
f1 <- file.path(base, "results", "summary_first_26_11_05", "pairwise_kn_26_11_04.csv"); f2 <- file.path(base, "results", "summary_final_26_11_05", "pairwise_kn_26_11_04.csv")
if (file.exists(f1) && file.exists(f2) && !partial) {
  P1 <- read.csv(f1, stringsAsFactors = FALSE); P2 <- read.csv(f2, stringsAsFactors = FALSE)
  v <- function(P) ifelse(P$p_holm >= 0.05, "n", ifelse(P$diff < 0, "b", "w"))
  P1$v <- v(P1); P2$v <- v(P2)
  key <- c("cell_id", "benchmark")
  M <- merge(P1[, c(key, "grid", "phi", "x", "v", "p_holm", "dm_p_holm", "diff")], P2[, c(key, "v", "p_holm", "dm_p_holm", "diff")], by = key, suffixes = c("_first", "_final"))
  stopifnot(nrow(M) == nrow(P1), nrow(M) == nrow(P2))
  ch <- M[M$v_first != M$v_final, ]
  cat("\n== verdicts of KN-MIDAS against each benchmark that differ between the two versions ==\n")
  if (nrow(ch)) print(ch[order(ch$grid, ch$benchmark, ch$cell_id), ], row.names = FALSE) else cat("none\n")
  cat("rows with a changed verdict, by benchmark:\n"); print(table(factor(ch$benchmark, levels = unique(M$benchmark))))
  cat("rows with a changed DM verdict at 5 percent after Holm:", sum((M$dm_p_holm_first < 0.05) != (M$dm_p_holm_final < 0.05)), "\n")
  for (g in c("A", "B", "C", "D")) {
    q <- M[M$benchmark == "fnp" & M$grid == g, ]
    if (!nrow(q)) next
    cat(sprintf("grid %s, KN against FNP, wins / not different / losses by phi, first then final:\n", g))
    for (ph in 1:3) { a <- q[q$phi == ph, ]; cat(sprintf("  phi%d: %d / %d / %d  ->  %d / %d / %d\n", ph, sum(a$v_first == "b"), sum(a$v_first == "n"), sum(a$v_first == "w"), sum(a$v_final == "b"), sum(a$v_final == "n"), sum(a$v_final == "w"))) }
  }
} else cat("\nverdicts not compared: run build_results_final_26_11_05.sh first, and do not pass partial\n")
