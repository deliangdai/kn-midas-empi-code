# Recomputes the numbers quoted in the paragraph on the damping of FNP-MIDAS in the simulation section, from the raw results of the main
# run and of the sensitivity run. These cells have an i.i.d. regressor and the analysis uses the first 100 replications, so the rerun of FNP-MIDAS and the extra replications do not enter.
# The spot check at the end compares the new summary with the merged raw results. Usage: Rscript verify_damping_final_26_11_05.R [summary_dir] [merged_raw_dir]
args <- commandArgs(FALSE)
this <- dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
root <- dirname(dirname(this)); res <- file.path(root, "rebuild_26_11_04", "results")
ca <- commandArgs(TRUE)
sdir <- if (length(ca) >= 1L) ca[1] else file.path(dirname(this), "results", "summary_final_26_11_05")
mdir <- if (length(ca) >= 2L) ca[2] else file.path(dirname(this), "results", "raw_merged_final_26_11_05")
D <- read.csv(file.path(root, "rebuild_26_11_04", "design_sens_fnp_26_11_04.csv"), stringsAsFactors = FALSE)
n_bad <- 0L; n_ok <- 0L
chk <- function(desc, quoted, computed, d = 3) {
  same <- isTRUE(abs(round(computed, d) - quoted) < 0.5 * 10^(-d))   # absolute comparison after rounding; a relative tolerance let counts above 100 pass when off by one
  if (same) n_ok <<- n_ok + 1L else n_bad <<- n_bad + 1L
  cat(sprintf("%-4s %-74s quoted %-9s computed %.5g\n", if (same) "ok" else "DIFF", substr(desc, 1, 74), format(quoted), computed))
}
rd <- function(dir, id) do.call(rbind, lapply(list.files(file.path(res, dir), pattern = sprintf("^cell_%05d_", id), full.names = TRUE), readRDS))
pf <- function(v) 2 * pt(-abs(mean(v) / (sd(v) / sqrt(length(v)))), length(v) - 1L)
S <- do.call(rbind, lapply(D$cell_id, function(id) {
  a <- rd("raw_sens_fnp_26_11_04", id); b <- rd("raw_26_11_04", id)
  b <- b[b$rep %in% a$rep, ]   # grid C has 200 replications in the main run, and the sensitivity run uses the first 100
  v <- function(z, me, col) { q <- z[z$method == me, ]; q[[col]][order(q$rep)] }
  data.frame(cell_id = id, T = D$T[D$cell_id == id], J = D$J[D$cell_id == id], phi = D$phi[D$cell_id == id], theta = D$theta[D$cell_id == id], sigma = D$sigma[D$cell_id == id],
             m01 = mean(v(b, "fnp", "mae")), m10 = mean(v(a, "fnp10", "mae")), m50 = mean(v(a, "fnp50", "mae")), mk = mean(v(b, "kn", "mae")),
             p01 = mean(v(b, "fnp", "phi_mse")), p10 = mean(v(a, "fnp10", "phi_mse")), p50 = mean(v(a, "fnp50", "phi_mse")), pk = mean(v(b, "kn", "phi_mse")),
             i01 = mean(v(b, "fnp", "iters")), i50 = mean(v(a, "fnp50", "iters")),
             d10 = mean(v(b, "kn", "mae") - v(a, "fnp10", "mae")), d50 = mean(v(b, "kn", "mae") - v(a, "fnp50", "mae")),
             t10 = pf(v(b, "kn", "mae") - v(a, "fnp10", "mae")), t50 = pf(v(b, "kn", "mae") - v(a, "fnp50", "mae")), reps = nrow(a) / 3)
}))
print(S[, c("T", "J", "phi", "theta", "sigma", "m01", "m10", "m50", "mk", "d10", "t10", "d50", "t50")], digits = 3, row.names = FALSE)
chk("cells", 15, nrow(S), 0); chk("replications per cell", 100, min(S$reps), 0)
p2 <- S[S$phi == 2L, ]
chk("mean iterations phi2 at 0.01, about 90", 90, round(mean(p2$i01), -1), 0); chk("mean iterations phi2 at 0.5, about 10", 10, round(mean(p2$i50), -1), 0)
z <- S[S$T == 200L & S$J == 100L & S$theta == "slow" & S$sigma < 0.2 & S$phi == 2L, ]
chk("MAE 0.01", 0.113, z$m01); chk("MAE 0.1", 0.092, z$m10); chk("MAE 0.5", 0.089, z$m50); chk("MAE KN", 0.083, z$mk); chk("phi MSE 0.01", 0.170, z$p01); chk("phi MSE 0.1", 0.043, z$p10); chk("phi MSE 0.5", 0.035, z$p50); chk("phi MSE KN", 0.019, z$pk)
z <- S[S$J == 8L & S$phi == 2L, ]; chk("J = 8 MAE 0.1", 0.301, z$m10); chk("J = 8 MAE KN", 0.302, z$mk); chk("J = 8 phi MSE 0.1", 0.097, z$p10); chk("J = 8 phi MSE KN", 0.133, z$pk)
ahead <- function(pcol, dcol) p2$J == 100L & p2$sigma < 0.2 & p2[[pcol]] < 0.05 & p2[[dcol]] < 0
others <- function(pcol, dcol) sum(!(p2$J == 100L & p2$sigma < 0.2) & p2[[pcol]] < 0.05 & p2[[dcol]] < 0)
chk("KN ahead at 0.1 in the two cells with J = 100 and sigma = 0.1", 2, sum(ahead("t10", "d10")), 0); chk("KN ahead at 0.5 in the two cells with J = 100 and sigma = 0.1", 2, sum(ahead("t50", "d50")), 0)
chk("KN ahead at 0.1 in no other phi2 cell", 0, others("t10", "d10"), 0); chk("KN ahead at 0.5 in no other phi2 cell", 0, others("t50", "d50"), 0)
z <- S[S$T == 100L & S$J == 100L & S$theta == "fast" & S$sigma < 0.2 & S$phi == 3L, ]; chk("phi3 fast MAE 0.01", 0.090, z$m01); chk("phi3 fast MAE 0.5", 0.113, z$m50)
z <- S[S$T == 200L & S$J == 100L & S$theta == "slow" & S$sigma > 0.2 & S$phi == 3L, ]; chk("phi3 slow MAE 0.01", 0.293, z$m01); chk("phi3 slow MAE 0.5", 0.307, z$m50)
cat(sprintf("\n%d values agree, %d differ\n", n_ok, n_bad))

## Spot check of the summary file against the raw results: 40 random pairs of cell and method from grids A to D
Sm <- read.csv(file.path(sdir, "cell_method_summary_26_11_04.csv"), stringsAsFactors = FALSE)
set.seed(20261105L); pk <- Sm[sample(nrow(Sm), 40L), c("cell_id", "method", "mae", "phi_mse", "beta_l1")]
gaps <- vapply(seq_len(nrow(pk)), function(k) {
  z <- readRDS(file.path(mdir, sprintf("cell_%05d_merged.rds", pk$cell_id[k]))); z <- z[z$method == pk$method[k], ]
  max(abs(mean(z$mae) - pk$mae[k]), abs(mean(z$phi_mse) - pk$phi_mse[k]), abs(mean(z$beta_l1) - pk$beta_l1[k]), na.rm = TRUE)
}, 0)
cat(sprintf("Summary file against raw results, 40 random pairs: largest gap %.1e\n", max(gaps)))
