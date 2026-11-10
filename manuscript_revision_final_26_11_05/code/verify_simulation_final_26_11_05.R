# Recomputes the numbers quoted in the simulation section of the main paper from the stored results, and compares them
# with the quoted values after rounding. Usage: Rscript verify_simulation_final_26_11_05.R [summary_dir] [merged_raw_dir]
# The comparisons with KN0 in grid C are recomputed from the raw results, the merged ones of this version and those of the sensitivity run.
args <- commandArgs(FALSE)
this <- dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
root <- dirname(dirname(this))
ca <- commandArgs(TRUE)
sdir <- if (length(ca)) ca[1] else file.path(dirname(this), "results", "summary_final_26_11_05")
mdir <- if (length(ca) >= 2L) ca[2] else file.path(dirname(this), "results", "raw_merged_final_26_11_05")
S <- read.csv(file.path(sdir, "cell_method_summary_26_11_04.csv"), stringsAsFactors = FALSE)
P <- read.csv(file.path(sdir, "pairwise_kn_26_11_04.csv"), stringsAsFactors = FALSE)
Z <- read.csv(file.path(sdir, "sensitivity_se_rule_cells_26_11_04.csv"), stringsAsFactors = FALSE)
n_bad <- 0L; n_ok <- 0L
chk <- function(desc, quoted, computed, d = 2) {
  same <- isTRUE(abs(round(computed, d) - quoted) < 0.5 * 10^(-d))   # absolute comparison after rounding; a relative tolerance let counts above 100 pass when off by one
  if (same) n_ok <<- n_ok + 1L else n_bad <<- n_bad + 1L
  cat(sprintf("%-4s %-70s quoted %-9s computed %.5g\n", if (same) "ok" else "DIFF", substr(desc, 1, 70), format(quoted), computed))
}
W <- reshape(S[, c("cell_id", "method", "mae")], idvar = "cell_id", timevar = "method", direction = "wide"); names(W) <- sub("mae.", "", names(W), fixed = TRUE)
W <- merge(unique(S[, c("cell_id", "grid", "T", "J", "m", "x", "phi", "theta", "noise")]), W, by = "cell_id")
feas <- c("mean", "ar1", "nl", "np", "si", "krr", "fnp", "kn")
ABC <- W
low <- function(ph, me) { q <- ABC[ABC$phi == ph, ]; sum(apply(q[, feas], 1, function(r) names(which.min(r))) == me) }
rel <- function(g, nz, ph, me) { q <- W[W$grid == g & W$noise == nz & W$phi == ph, ]; median(q[[me]] / q$oracle, na.rm = TRUE) }

## design
vs <- function(f) { x <- seq(-8, 8, length.out = 200001); w <- dnorm(x) / sum(dnorm(x)); m <- sum(w * f(x)); sum(w * (f(x) - m)^2) }
cs <- 0:100; c_s <- exp(0.0007 * cs - 0.006 * cs^2); c_s <- c_s / sum(c_s); sc <- sum(c_s^2)
fs <- list(function(x) x, function(x) exp(-x^2), function(x) 1 / (1 + exp(-x)))
sig <- sapply(fs, function(f) 2.25 * vs(f) * sc)
chk("signal variance phi1", 0.135, sig[1], 3); chk("signal variance phi2", 0.015, sig[2], 3); chk("signal variance phi3", 0.006, sig[3], 3)
for (i in 1:3) { chk(paste("R2 stated phi", i), c(0.52, 0.11, 0.04)[i], sig[i] / (sig[i] + 0.125), 2); chk(paste("R2 coded phi", i), c(0.93, 0.61, 0.37)[i], sig[i] / (sig[i] + 0.01), 2) }
K <- S[S$method == "kn", ]
AB <- K$grid %in% c("A", "B")
chk("KN replications per cell in grids A and B", 1000, unique(K$reps[AB]), 0); chk("KN replications per cell in grid C", 200, unique(K$reps[K$grid == "C"]), 0)
chk("MC SE stated, grids A and B", 0.0016, median(K$mae_se[K$noise == "stated" & AB]), 4)
chk("MC SE coded, grids A and B", 0.0005, median(K$mae_se[K$noise == "coded" & AB]), 4)
chk("MC SE grid C", 0.0036, median(K$mae_se[K$grid == "C"]), 4)
FA <- S[S$method == "fnp" & S$grid %in% c("A", "B"), ]
chk("FNP replications per cell in grids A and B", 200, unique(FA$reps), 0)
chk("MC SE FNP stated, grids A and B", 0.0035, median(FA$mae_se[FA$noise == "stated"]), 4)
chk("MC SE FNP coded, grids A and B", 0.0011, median(FA$mae_se[FA$noise == "coded"]), 4)
chk("failed rows", 0, sum(S$failed), 0)
chk("cells in grids A to D", 495, length(unique(S$cell_id)), 0)

## forecasts
chk("phi2 KN lowest", 146, low(2, "kn"), 0); chk("phi2 cells", 165, sum(ABC$phi == 2), 0)
chk("phi1 NL lowest", 128, low(1, "nl"), 0); chk("phi1 KN lowest", 0, low(1, "kn"), 0)
chk("phi3 NL lowest", 110, low(3, "nl"), 0); chk("phi3 KN lowest", 20, low(3, "kn"), 0)
chk("A coded phi2 KN", 1.05, rel("A", "coded", 2, "kn")); chk("A coded phi2 FNP", 1.30, rel("A", "coded", 2, "fnp")); chk("A coded phi2 NL", 1.51, rel("A", "coded", 2, "nl"))
## lowest median relative MAE for phi2 in every grid and at both noise levels, among the feasible methods
gm <- do.call(rbind, lapply(split(W[W$phi == 2, ], list(W$grid[W$phi == 2], W$noise[W$phi == 2]), drop = TRUE), function(q) { v <- sapply(feas, function(me) median(q[[me]] / q$oracle, na.rm = TRUE)); data.frame(best = names(which.min(v))) }))
chk("phi2: KN has the lowest median relative MAE in every grid and noise level", nrow(gm), sum(gm$best == "kn"), 0)
q <- W[W$grid == "A" & W$noise == "coded" & W$phi == 2 & W$x %in% 1:2, ]
chk("linear index against mean, iid and ARCH, coded", 1.02, median(c(q$nl / q$mean, q$np / q$mean)), 2)
q3 <- W[W$grid == "A" & W$noise == "coded" & W$phi == 2 & W$x == 3, ]
chk("AR x: NL gain lower end", 0.12, min(1 - median(q3$nl / q3$mean), 1 - median(q3$np / q3$mean)), 2)
chk("AR x: NP gain upper end", 0.15, max(1 - median(q3$nl / q3$mean), 1 - median(q3$np / q3$mean)), 2)
chk("AR x: KN gain", 0.39, 1 - median(q3$kn / q3$mean), 2)
chk("A coded phi1 KN", 1.09, rel("A", "coded", 1, "kn")); chk("A coded phi1 NL", 1.02, rel("A", "coded", 1, "nl"))
chk("A stated phi1 KN", 1.04, rel("A", "stated", 1, "kn")); chk("A stated phi1 NL", 1.02, rel("A", "stated", 1, "nl"))
chk("A stated phi3 KN", 1.02, rel("A", "stated", 3, "kn")); chk("A stated phi3 NL", 1.02, rel("A", "stated", 3, "nl"))
chk("A coded phi3 KN", 1.04, rel("A", "coded", 3, "kn")); chk("A coded phi3 NL", 1.02, rel("A", "coded", 3, "nl"))
P$v <- ifelse(P$p_holm >= 0.05, "n", ifelse(P$diff < 0, "b", "w"))
ct <- function(b, nz, ph, v) sum(P$benchmark == b & P$grid %in% c("A", "B") & P$noise == nz & P$phi == ph & P$v == v)
chk("NL phi2 coded wins", 40, ct("nl", "coded", 2, "b"), 0); chk("NL phi2 stated wins", 39, ct("nl", "stated", 2, "b"), 0); chk("NL phi2 losses", 0, ct("nl", "coded", 2, "w") + ct("nl", "stated", 2, "w"), 0)
chk("NL phi1 coded losses", 40, ct("nl", "coded", 1, "w"), 0); chk("NL phi1 stated losses", 40, ct("nl", "stated", 1, "w"), 0); chk("NL phi1 wins", 0, ct("nl", "coded", 1, "b") + ct("nl", "stated", 1, "b"), 0)
chk("NL phi3 coded losses", 33, ct("nl", "coded", 3, "w"), 0); chk("NL phi3 coded wins", 0, ct("nl", "coded", 3, "b"), 0); chk("NL phi3 stated losses", 16, ct("nl", "stated", 3, "w"), 0); chk("NL phi3 stated wins", 6, ct("nl", "stated", 3, "b"), 0)
l3 <- P$cell_id[P$benchmark == "nl" & P$grid %in% c("A", "B") & P$phi == 3 & P$v == "w"]; Wl <- W[W$cell_id %in% l3, ]
chk("smallest significant loss to NL for phi3, in MAE relative to the oracle", 0.007, min((Wl$kn - Wl$nl) / Wl$oracle), 3)
## the claims of the introduction and the conclusion on phi2 with long lag windows, grids A and B
for (b in c("nl", "np", "si")) chk(paste("phi2, grids A and B: losses against", b), 0, ct(b, "coded", 2, "w") + ct(b, "stated", 2, "w"), 0)
chk("phi2, grids A and B: losses against FNP", 0, ct("fnp", "coded", 2, "w") + ct("fnp", "stated", 2, "w"), 0)
chk("phi2, grids A and B: wins against FNP", 18, ct("fnp", "coded", 2, "b") + ct("fnp", "stated", 2, "b"), 0)
qf <- W[W$grid %in% c("A", "B") & W$phi == 2 & !is.na(W$fnp), ]; chk("phi2, grids A and B: cells where KN has the lower MAE than FNP", 20, sum(qf$kn < qf$fnp), 0)
pm <- P[P$benchmark %in% c("mean", "ar1"), ]
chk("worse than mean or AR1, unadjusted 5 percent", 0, sum(pm$p < 0.05 & pm$diff > 0), 0)
chk("largest ratio to mean", 1.003, max(W$kn / W$mean), 3)
A_nl <- P[P$grid == "A" & P$benchmark == "nl", ]
chk("DM significant against NL grid A", 87, sum(A_nl$dm_p_holm < 0.05), 0); chk("paired significant against NL grid A", 191, sum(A_nl$p_holm < 0.05), 0)
both <- P[P$p_holm < 0.05 & P$dm_p_holm < 0.05, ]
chk("both significant", 1091, nrow(both), 0); chk("both significant with opposite sign", 0, sum(sign(both$diff) != sign(both$dm)), 0)

## recovery, J = 100, m = 7, i.i.d. x
g <- function(me, col, ph, th, tt, nz) S[S$grid %in% c("A", "B") & S$J == 100 & S$m == 7 & S$x == 1 & S$method == me & S$phi == ph & S$theta == th & S$T == tt & S$noise == nz, col]
rec <- function(me, ph, b, p) { chk(paste("rec beta", me, ph), b, g(me, "beta_l1", ph, "slow", 200, "coded"), 2); chk(paste("rec phi", me, ph), p, g(me, "phi_mse", ph, "slow", 200, "coded"), 3) }
rec("kn", 2, 0.21, 0.019); rec("fnp", 2, 0.92, 0.164); rec("nl", 2, 1.12, 0.278); rec("kn", 3, 0.16, 0.006); rec("nl", 3, 0.16, 0.004); rec("fnp", 3, 0.55, 0.008)
rec("nl", 1, 0.03, 0.001); rec("kn", 1, 0.09, 0.014); rec("fnp", 1, 0.18, 0.007)
fl <- c(0, -0.0005); j <- 0:100; cf <- exp(fl[2] * j^2); cf <- cf / sum(cf)
chk("near flat sum c^2", 0.018, sum(cf^2), 3); chk("slow sum c^2", 0.060, sc, 3); chk("near flat effective lags", 56, 1 / sum(cf^2), 0); chk("slow inverse", 17, 1 / sc, 0)
chk("flat phi1 stated T100 KN", 1.002, g("kn", "phi_mse", 1, "flat", 100, "stated"), 3); chk("flat phi1 stated T100 NL", 0.138, g("nl", "phi_mse", 1, "flat", 100, "stated"), 3); chk("flat phi1 stated T100 FNP", 0.197, g("fnp", "phi_mse", 1, "flat", 100, "stated"), 3)
chk("flat phi3 coded T200 KN beta", 0.60, g("kn", "beta_l1", 3, "flat", 200, "coded"), 2); chk("flat phi3 coded T200 NP beta", 0.31, g("np", "beta_l1", 3, "flat", 200, "coded"), 2); chk("flat phi3 coded T200 FNP beta", 0.31, g("fnp", "beta_l1", 3, "flat", 200, "coded"), 2)
chk("MAE flat phi1 stated T100 KN", 0.307, g("kn", "mae", 1, "flat", 100, "stated"), 3); chk("MAE flat phi1 stated T100 FNP", 0.294, g("fnp", "mae", 1, "flat", 100, "stated"), 3)
chk("MAE flat phi3 coded T200 KN", 0.084, g("kn", "mae", 3, "flat", 200, "coded"), 3); chk("MAE flat phi3 coded T200 FNP", 0.080, g("fnp", "mae", 3, "flat", 200, "coded"), 3)
d <- S[S$grid %in% c("A", "B") & S$J == 100 & S$m == 7 & S$x == 1 & S$method == "kn" & S$phi == 3 & S$noise == "stated", ]
cat("phi3 stated KN phi MSE range:", range(d$phi_mse), " beta error range:", range(d$beta_l1), "\n")
chk("phi3 phi MSE lower", 0.05, min(d$phi_mse), 2); chk("phi3 phi MSE upper", 0.10, max(d$phi_mse), 2)
chk("phi3 beta error lower", 0.5, min(d$beta_l1), 1); chk("phi3 beta error upper", 0.9, max(d$beta_l1), 1)
chk("variance of target 1.5 phi3", 0.098, 2.25 * vs(fs[[3]]), 3)
e3 <- function(me) { q <- S[S$grid %in% c("A", "B") & S$J == 100 & S$m == 7 & S$x == 1 & S$method == me & S$phi == 3 & S$noise == "stated", c("cell_id", "T", "phi_mse")]; q[order(q$cell_id), ] }
k3 <- e3("kn"); n3 <- e3("nl"); f3 <- e3("fnp"); stopifnot(identical(k3$cell_id, n3$cell_id), identical(k3$cell_id, f3$cell_id))
chk("phi3 stated: cells", 6, nrow(k3), 0); chk("phi3 stated: NL lower phi MSE than KN", 4, sum(n3$phi_mse < k3$phi_mse), 0); chk("phi3 stated: FNP higher phi MSE than KN", 6, sum(f3$phi_mse > k3$phi_mse), 0)
chk("phi3 stated T100: FNP at least three times KN", 1, as.numeric(all(f3$phi_mse[k3$T == 100] >= 3 * k3$phi_mse[k3$T == 100])), 0)

## factors, grid A
KA <- merge(S[S$grid == "A" & S$method == "kn", ], setNames(S[S$grid == "A" & S$method == "oracle", c("cell_id", "mae")], c("cell_id", "orc")), by = "cell_id")
KA$r <- KA$mae / KA$orc
med <- function(col, nz, ph, cond) median(KA[[col]][KA$noise == nz & KA$phi == ph & cond])
chk("T100 coded phi1", 1.10, med("r", "coded", 1, KA$T == 100)); chk("T200 coded phi1", 1.06, med("r", "coded", 1, KA$T == 200))
chk("T100 stated phi2 beta", 0.74, med("beta_l1", "stated", 2, KA$T == 100)); chk("T200 stated phi2 beta", 0.41, med("beta_l1", "stated", 2, KA$T == 200))
chk("J50 coded phi1", 1.05, med("r", "coded", 1, KA$J == 50)); chk("J200 coded phi1", 1.16, med("r", "coded", 1, KA$J == 200))
chk("J50 coded phi1 phi MSE", 0.011, med("phi_mse", "coded", 1, KA$J == 50), 3); chk("J200 coded phi1 phi MSE", 0.052, med("phi_mse", "coded", 1, KA$J == 200), 3)
chk("ARCH variance", 0.29, 0.25 / 0.85, 2)
mx <- function(ph, xx) med("phi_mse", "stated", ph, KA$x == xx)
chk("ARCH phi MSE stated higher for phi1 than with i.i.d. and AR", 1, as.numeric(mx(1, 2) > max(mx(1, 1), mx(1, 3))), 0)
chk("ARCH phi MSE stated lower for phi2 and phi3 than with i.i.d. and AR", 1, as.numeric(all(sapply(2:3, function(ph) mx(ph, 2) < min(mx(ph, 1), mx(ph, 3))))), 0)
chk("ARCH beta error above i.i.d. in 5 of the 6 columns", 5, sum(sapply(c("stated", "coded"), function(nz) sapply(1:3, function(ph) med("beta_l1", nz, ph, KA$x == 2) > med("beta_l1", nz, ph, KA$x == 1)))), 0)
chk("T = 200 lowers every column of the factor table", 1, as.numeric(all(sapply(c("stated", "coded"), function(nz) sapply(1:3, function(ph) sapply(c("r", "phi_mse", "beta_l1"), function(col) med(col, nz, ph, KA$T == 200) < med(col, nz, ph, KA$T == 100)))))), 0)

## grid C
wc <- reshape(S[S$grid == "C" & S$method %in% c("kn", "fnp"), c("cell_id", "method", "mae", "phi_mse", "beta_mse", "iters")], idvar = "cell_id", timevar = "method", direction = "wide")
wc <- merge(unique(S[S$grid == "C", c("cell_id", "phi")]), wc, by = "cell_id")
chk("C ratio all", 1.007, median(wc$mae.kn / wc$mae.fnp), 3); chk("C KN lower all", 94, sum(wc$mae.kn < wc$mae.fnp), 0)
p2 <- wc$phi == 2; p1 <- wc$phi == 1; p3 <- wc$phi == 3
chk("C ratio phi2", 0.980, median((wc$mae.kn / wc$mae.fnp)[p2]), 3); chk("C KN lower phi2", 65, sum((wc$mae.kn < wc$mae.fnp)[p2]), 0); chk("C ratio phi1", 1.015, median((wc$mae.kn / wc$mae.fnp)[p1]), 3)
PC <- P[P$grid == "C" & P$benchmark == "fnp", ]
chk("C phi2 wins", 36, sum(PC$phi == 2 & PC$v == "b"), 0); chk("C phi2 losses", 1, sum(PC$phi == 2 & PC$v == "w"), 0); chk("C phi1 losses", 26, sum(PC$phi == 1 & PC$v == "w"), 0)
chk("C phi3 wins", 10, sum(PC$phi == 3 & PC$v == "b"), 0); chk("C phi3 losses", 13, sum(PC$phi == 3 & PC$v == "w"), 0)
chk("C beta MSE KN lower", 167, sum(wc$beta_mse.kn < wc$beta_mse.fnp), 0); chk("C phi MSE FNP lower", 168, sum(wc$phi_mse.fnp < wc$phi_mse.kn), 0)
chk("C phi ratio phi1", 3.2, median((wc$phi_mse.kn / wc$phi_mse.fnp)[p1]), 1); chk("C phi ratio phi3", 2.4, median((wc$phi_mse.kn / wc$phi_mse.fnp)[p3]), 1); chk("C phi ratio phi2", 0.76, median((wc$phi_mse.kn / wc$phi_mse.fnp)[p2]), 2)
chk("C mean FNP iterations phi2", 93, mean(wc$iters.fnp[p2]), 0); chk("0.99^100", 0.37, 0.99^100, 2)

## grid D
gd <- function(me, ph, tt, nz) S$mae[S$grid == "D" & S$method == me & S$phi == ph & S$T == tt & S$noise == nz]
for (a in list(list("kn", 1, "coded", 0.169), list("np", 1, "coded", 0.091), list("fnp", 1, "coded", 0.091), list("kns", 1, "coded", 0.113), list("kn", 1, "stated", 0.325), list("np", 1, "stated", 0.296), list("fnp", 1, "stated", 0.297), list("kns", 1, "stated", 0.304),
               list("kn", 2, "coded", 0.101), list("kns", 2, "coded", 0.095), list("fnp", 2, "coded", 0.213), list("nl", 2, "coded", 0.229)))
  chk(paste("grid D", a[[1]], a[[2]], a[[3]]), a[[4]], gd(a[[1]], a[[2]], 100, a[[3]]), 3)
j <- 0:100; sw <- exp(-0.006 * j^2) * (1 - j / 10); sw <- sw / sum(sw); chk("negative mass", 0.40, -sum(sw[sw < 0]), 2)

## sensitivity to the rule
chk("sensitivity cells", 483, nrow(Z), 0)
chk("KN0 worse", 0, sum(Z$verdict == "kn0 higher"), 0); chk("KN0 better", 55, sum(Z$verdict == "kn0 lower"), 0); chk("KN0 better in C", 49, sum(Z$verdict == "kn0 lower" & Z$grid == "C"), 0)
zc <- Z[Z$grid == "C" & Z$phi == 2, ]
chk("C phi2 KN rel", 1.063, median(zc$mae_kn / zc$mae_or), 3); chk("C phi2 KN0 rel", 1.043, median(zc$mae_kn0 / zc$mae_or), 3); chk("C phi2 phi KN", 0.088, median(zc$phi_kn), 3); chk("C phi2 phi KN0", 0.056, median(zc$phi_kn0), 3)
chk("C phi2 beta KN", 0.34, median(zc$beta_kn), 2); chk("C phi2 beta KN0", 0.26, median(zc$beta_kn0), 2)
za <- Z[Z$grid == "A" & Z$J == 200, ]
mz <- function(col, nz) median(za[[col]][za$noise == nz])
chk("J200 beta KN coded", 0.21, mz("beta_kn", "coded")); chk("J200 beta KN0 coded", 0.33, mz("beta_kn0", "coded")); chk("J200 beta KN stated", 0.54, mz("beta_kn", "stated")); chk("J200 beta KN0 stated", 0.80, mz("beta_kn0", "stated"))
chk("J200 phi KN coded", 0.023, mz("phi_kn", "coded"), 3); chk("J200 phi KN0 coded", 0.036, mz("phi_kn0", "coded"), 3); chk("J200 phi KN stated", 0.096, mz("phi_kn", "stated"), 3); chk("J200 phi KN0 stated", 0.173, mz("phi_kn0", "stated"), 3)
chk("KN0 above mean", 2, sum(ave(Z$p_m0, Z$grid, FUN = function(v) p.adjust(v, "holm")) < 0.05 & Z$d_m0 > 0), 0); chk("KN above mean", 0, sum(ave(Z$p_m, Z$grid, FUN = function(v) p.adjust(v, "holm")) < 0.05 & Z$d_m > 0), 0)
chk("KN0 largest ratio", 1.022, max(Z$mae_kn0 / Z$mae_mean), 3)
zf <- Z[Z$J == 100 & Z$m == 7 & Z$x == 1 & Z$theta == "flat", ]
chk("flat phi1 stated T100 KN0 phi", 0.495, zf$phi_kn0[zf$phi == 1 & zf$noise == "stated" & zf$T == 100], 3)
chk("flat phi3 coded T200 KN phi", 0.050, zf$phi_kn[zf$phi == 3 & zf$noise == "coded" & zf$T == 200], 3); chk("flat phi3 coded T200 KN0 phi", 0.014, zf$phi_kn0[zf$phi == 3 & zf$noise == "coded" & zf$T == 200], 3); chk("flat phi3 coded T200 FNP phi", 0.008, zf$phi_fnp[zf$phi == 3 & zf$noise == "coded" & zf$T == 200], 3)
z1 <- zf[zf$phi == 1 & zf$noise == "stated" & zf$T == 100, ]
chk("first 100 replications: flat phi1 stated T100 KN phi", 0.940, z1$phi_kn, 3); chk("first 100 replications: flat phi1 stated T100 FNP phi", 0.203, z1$phi_fnp, 3)
chk("first 100 replications: replications per cell in grids A and B", 100, unique(Z$n[Z$grid %in% c("A", "B")]), 0); chk("all 200 replications in grid C", 200, unique(Z$n[Z$grid == "C"]), 0)
chk("first 100 replications: KN largest ratio to mean", 1.003, max(Z$mae_kn / Z$mae_mean), 3)
## KN-MIDAS and KN0 against FNP-MIDAS in grid C, recomputed from the raw results over all 200 replications, with a Holm adjustment over the 243 cells
DC <- read.csv(file.path(root, "rebuild_26_11_04", "design_26_11_04.csv"), stringsAsFactors = FALSE); DC <- DC[DC$grid == "C", ]
se_dir <- file.path(root, "rebuild_26_11_04", "results", "raw_sens_se_26_11_04")
GC <- do.call(rbind, lapply(DC$cell_id, function(id) {
  z <- readRDS(file.path(mdir, sprintf("cell_%05d_merged.rds", id)))
  k0 <- do.call(rbind, lapply(list.files(se_dir, pattern = sprintf("^cell_%05d_", id), full.names = TRUE), readRDS)); k0 <- k0[k0$method == "kn0", ]
  fn <- z[z$method == "fnp", ]; kn <- z[z$method == "kn", ]
  stopifnot(identical(sort(fn$rep), 1:200), identical(sort(kn$rep), 1:200), identical(sort(k0$rep), 1:200))
  v <- function(q) q$mae[order(q$rep)]
  pf <- function(d) 2 * pt(-abs(mean(d) / (sd(d) / sqrt(length(d)))), length(d) - 1L)
  data.frame(cell_id = id, phi = DC$phi[DC$cell_id == id], d_kn = mean(v(kn) - v(fn)), p_kn = pf(v(kn) - v(fn)), d_kn0 = mean(v(k0) - v(fn)), p_kn0 = pf(v(k0) - v(fn)))
}))
GC$h_kn <- p.adjust(GC$p_kn, "holm"); GC$h_kn0 <- p.adjust(GC$p_kn0, "holm")
cnt <- function(h, d, ph, w) sum(GC$phi == ph & h < 0.05 & (if (w == "b") d < 0 else d > 0))
for (ph in 1:3) {
  chk(sprintf("grid C from raw, KN wins against FNP for phi%d, as in the summary", ph), sum(PC$phi == ph & PC$v == "b"), cnt(GC$h_kn, GC$d_kn, ph, "b"), 0)
  chk(sprintf("grid C from raw, KN losses against FNP for phi%d, as in the summary", ph), sum(PC$phi == ph & PC$v == "w"), cnt(GC$h_kn, GC$d_kn, ph, "w"), 0)
}
chk("KN0 against FNP in grid C, phi2 wins", 62, cnt(GC$h_kn0, GC$d_kn0, 2, "b"), 0); chk("KN0 against FNP in grid C, phi2 losses", 0, cnt(GC$h_kn0, GC$d_kn0, 2, "w"), 0)
chk("KN0 against FNP in grid C, phi1 wins", 0, cnt(GC$h_kn0, GC$d_kn0, 1, "b"), 0); chk("KN0 against FNP in grid C, phi1 losses", 12, cnt(GC$h_kn0, GC$d_kn0, 1, "w"), 0)
chk("KN0 against FNP in grid C, phi3 wins", 6, cnt(GC$h_kn0, GC$d_kn0, 3, "b"), 0); chk("KN0 against FNP in grid C, phi3 losses", 0, cnt(GC$h_kn0, GC$d_kn0, 3, "w"), 0)
chk("KN against FNP in grid C, phi1 wins", 0, sum(PC$phi == 1 & PC$v == "b"), 0)

## computation
chk("largest filter share KN, percent", 0.03, max(K$flagged) / 20 * 100, 2)
chk("cells with all replications converged", 482, sum(K$conv == 1), 0); chk("cells with a replication not converged, outside grids A and B", 0, sum(K$conv < 1 & !K$grid %in% c("A", "B")), 0); chk("lowest convergence share at least 0.99", 1, as.numeric(min(K$conv) >= 0.99), 0)
SI <- S[S$method == "si", ]; chk("largest filter share SI, percent", 0.45, max(SI$flagged) / 20 * 100, 2)
tot <- function(me) sum(S$flagged[S$method == me] * S$reps[S$method == me])
chk("NL forecasts replaced by the filter, in all", 4, tot("nl"), 0); chk("KRR forecasts replaced by the filter, in all", 0, tot("krr"), 0)
chk("SI has the highest filter share of any method", 1, as.numeric(max(SI$flagged) > max(S$flagged[S$method != "si"])), 0)
sec <- function(me, cond) mean(S$seconds[S$method == me & cond])
A <- S$grid == "A"
chk("KN seconds J50", 0.51, sec("kn", A & S$J == 50)); chk("KN seconds J100", 1.01, sec("kn", S$grid %in% c("A", "B", "D") & S$J == 100)); chk("KN seconds J200", 3.04, sec("kn", A & S$J == 200)); chk("KN seconds grid C", 0.2, sec("kn", S$grid == "C"), 1)
chk("FNP seconds J100", 5.6, sec("fnp", A & S$J == 100), 1); chk("FNP seconds grid C", 1.1, sec("fnp", S$grid == "C"), 1); chk("NL seconds", 0.01, mean(S$seconds[S$method == "nl"]), 2)
chk("modal lam1 at top", 262, sum(K$lam1 == 1e6), 0); chk("modal lam2 at top", 145, sum(K$lam2 == 1e3), 0)
chk("modal lam2 at top: all with the larger noise and phi2 or phi3", sum(K$lam2 == 1e3), sum(K$lam2 == 1e3 & K$noise == "stated" & K$phi %in% 2:3), 0)
## Section 5.8: FNP-MIDAS with the scaled regressor in the 93 ARCH cells against the first run
R7 <- read.csv(file.path(dirname(this), "results", "compare_fnp_arch_runs_26_11_05.csv"), stringsAsFactors = FALSE)
chk("ARCH cells compared", 93, nrow(R7), 0); chk("replications per cell", 200, unique(R7$n), 0)
chk("penalty changed, percent of replications", 26, 100 * sum(R7$lam_changed) / sum(R7$n), 0)
chk("cells where the MAE of FNP falls", 91, sum(R7$rel < 0), 0); chk("mean fall, percent", 0.4, -100 * mean(R7$rel), 1); chk("largest change, percent, a fall", 1.1, -100 * min(R7$rel), 1)
chk("largest change is a fall", 1, as.numeric(-min(R7$rel) > max(R7$rel)), 0)
chk("significant after Holm within grid, all falls", 9, sum(R7$p_holm_grid < 0.05 & R7$rel < 0), 0); chk("significant rises", 0, sum(R7$p_holm_grid < 0.05 & R7$rel > 0), 0)
P1 <- read.csv(file.path(dirname(sdir), "summary_first_26_11_05", "pairwise_kn_26_11_04.csv"), stringsAsFactors = FALSE); P1$v <- ifelse(P1$p_holm >= 0.05, "n", ifelse(P1$diff < 0, "b", "w"))
Mv <- merge(P1[, c("cell_id", "benchmark", "grid", "v")], P[, c("cell_id", "benchmark", "v")], by = c("cell_id", "benchmark"), suffixes = c("_f", "_s")); chg <- Mv[Mv$v_f != Mv$v_s, ]
chk("verdicts that change, all in grid C against FNP", nrow(chg), sum(chg$grid == "C" & chg$benchmark == "fnp"), 0)
chk("wins of KN that become insignificant", 6, sum(chg$v_f == "b" & chg$v_s == "n"), 0); chk("insignificant differences that become losses", 1, sum(chg$v_f == "n" & chg$v_s == "w"), 0); chk("verdicts that change", 7, nrow(chg), 0)
cat(sprintf("\n%d values agree, %d differ\n", n_ok, n_bad))
