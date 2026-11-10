# Recomputes the numbers quoted in the subsection on grid E, in the application section and in Section S3 of the Supplementary
# Material from the stored results, and compares them with the quoted values after rounding.
# Usage: Rscript verify_application_numbers_26_11_05.R
args <- commandArgs(FALSE)
this <- dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
base <- dirname(this); root <- dirname(base)
source(file.path(root, "rebuild_26_11_04", "kn_midas_core_26_11_04.R"))
source(file.path(this, "empirical_data_26_11_05.R"))
n_bad <- 0L; n_ok <- 0L
chk <- function(desc, quoted, computed, d = 3) {
  same <- isTRUE(all.equal(round(computed, d), quoted, tolerance = 10^(-d - 2)))
  if (same) n_ok <<- n_ok + 1L else n_bad <<- n_bad + 1L
  cat(sprintf("%-4s %-74s quoted %-9s computed %.5g\n", if (same) "ok" else "DIFF", substr(desc, 1, 74), format(quoted), computed))
}
below <- function(desc, limit, computed) {
  same <- isTRUE(computed < limit)
  if (same) n_ok <<- n_ok + 1L else n_bad <<- n_bad + 1L
  cat(sprintf("%-4s %-74s limit  %-9s computed %.5g\n", if (same) "ok" else "DIFF", substr(desc, 1, 74), format(limit), computed))
}
## ------------------------------------------------------------------ data
B <- load_beijing(file.path(root, "beijing-air-quality.csv"))
cat("\nData\n")
chk("days", 4289, nrow(B$lx), 0); chk("weeks", 612, length(B$y), 0)
chk("missing O3", 25, unname(B$missing["o3"]), 0); chk("missing NO2", 14, unname(B$missing["no2"]), 0); chk("missing PM2.5", 14, unname(B$missing["pm25"]), 0)
chk("non-positive values", 0, sum(B$nonpositive), 0)
chk("weeks with seven days", 596, sum(B$ndays == 7L), 0); chk("weeks with fewer than four days", 2, sum(B$ndays < 4L), 0)
cat("first day", format(B$date[1L]), "last day", format(tail(B$date, 1L)), "\n")
w260 <- 1:260; X <- season_design(B$wk_end[w260] - 3L, B$wk_end[1L] - 3L); fit <- lm(B$y[w260] ~ X - 1); ano <- residuals(fit)
chk("seasonal R2 on the first 260 weeks", 0.88, 1 - sum(ano^2) / sum((B$y[w260] - mean(B$y[w260]))^2), 2)
chk("sd of anomaly", 0.249, sd(ano), 3)
ac <- acf(ano, lag.max = 4L, plot = FALSE)$acf[-1L]
for (k in 1:4) chk(paste("anomaly acf lag", k), c(0.24, 0.13, 0.07, 0.03)[k], ac[k], 2)
## ------------------------------------------------------------------ application
cat("\nApplication\n")
S <- read.csv(file.path(base, "results", "empirical_summary_26_11_05.csv"), stringsAsFactors = FALSE)
TU <- read.csv(file.path(base, "results", "empirical_tuning_26_11_05.csv"), stringsAsFactors = FALSE)
g <- function(set, h, me, col, J = 55L) S[[col]][S$set == set & S$h == h & S$J == J & S$method == me]
for (i in 1:3) { h <- c(1L, 2L, 4L)[i]; chk(paste("seasonal RMSE h", h), c(0.242, 0.244, 0.246)[i], g("own", h, "seasonal", "rmse")); chk(paste("seasonal MAE h", h), c(0.188, 0.189, 0.191)[i], g("own", h, "seasonal", "mae")) }
chk("target weeks", 338, g("own", 1L, "kn", "n"), 0)
chk("NL own h1", 0.947, g("own", 1L, "nl", "rel_rmse")); chk("KN0 all h1", 0.957, g("all", 1L, "kn0", "rel_rmse")); chk("KN0 own h1", 0.961, g("own", 1L, "kn0", "rel_rmse"))
chk("KN own h1", 0.987, g("own", 1L, "kn", "rel_rmse")); chk("KN all h1", 0.988, g("all", 1L, "kn", "rel_rmse")); chk("AR1 h1", 0.975, g("own", 1L, "ar1", "rel_rmse"))
chk("adjusted p KN vs seasonal, all, h1", 0.003, g("all", 1L, "seasonal", "dm_sq_holm"))
chk("adjusted p KN vs NL, own, h1, squared", 0.013, g("own", 1L, "nl", "dm_sq_holm")); chk("adjusted p KN vs NL, own, h1, absolute", 0.16, g("own", 1L, "nl", "dm_ab_holm"), 2)
sig_all <- S$method[S$set == "all" & S$h == 1L & S$J == 55L & !is.na(S$dm_sq_holm) & S$dm_sq_holm < 0.05 & !is.na(S$d_sq) & S$d_sq > 0]
chk("only KN0 is significantly better than KN, all, h1, squared", 1, as.numeric(identical(sig_all, "kn0")), 0)
h2 <- S[S$h == 2L & S$J == 55L, ]; chk("lowest ratio h2", 0.985, min(h2$rel_rmse)); chk("highest ratio h2", 1.052, max(h2$rel_rmse))
chk("no method significantly better than KN at h2, squared", 0, sum(h2$dm_sq_holm < 0.05 & h2$d_sq > 0, na.rm = TRUE), 0)
chk("FNP all h2 significantly worse, squared", 1, as.numeric(g("all", 2L, "fnp", "dm_sq_holm") < 0.05 && g("all", 2L, "fnp", "d_sq") < 0), 0)
h4 <- S[S$h == 4L & S$J == 55L, ]; below("best ratio h4 is above 0.998 minus rounding", 0.0025, 1 - min(h4$rel_rmse))
chk("KN own h4", 1.000, g("own", 4L, "kn", "rel_rmse")); chk("KN all h4", 1.001, g("all", 4L, "kn", "rel_rmse")); chk("FNP all h4", 1.082, g("all", 4L, "fnp", "rel_rmse")); chk("NP all h4", 1.039, g("all", 4L, "np", "rel_rmse")); chk("NL all h4", 1.023, g("all", 4L, "nl", "rel_rmse"))
for (i in 1:2) { s <- c("own", "all")[i]; chk(paste("AR1 lower than KN at all horizons", s), 3, sum(sapply(c(1L, 2L, 4L), function(h) g(s, h, "ar1", "rmse") < g(s, h, "kn", "rmse"))), 0) }
chk("KN0 significantly better than KN own h1 squared", 1, as.numeric(g("own", 1L, "kn0", "dm_sq_holm") < 0.05 && g("own", 1L, "kn0", "d_sq") > 0), 0)
chk("KN0 significantly better than KN all h1 squared", 1, as.numeric(g("all", 1L, "kn0", "dm_sq_holm") < 0.05 && g("all", 1L, "kn0", "d_sq") > 0), 0)
tv <- function(set, h, col) TU[[col]][TU$set == set & TU$h == h & TU$J == 55L]
for (z in list(list("own", 1L, 0.17), list("all", 1L, 0.43), list("own", 2L, 0.64), list("all", 2L, 0.91), list("own", 4L, 0.95), list("all", 4L, 0.79))) chk(paste("lambda2 at top", z[[1]], z[[2]]), z[[3]], tv(z[[1]], z[[2]], "lam2_top"), 2)
chk("KN converged everywhere", 1, min(TU$conv), 0)
chk("KN own h1 J27", 0.987, g("own", 1L, "kn", "rel_rmse", 27L)); chk("KN all h1 J27", 0.982, g("all", 1L, "kn", "rel_rmse", 27L)); chk("KN0 own h1 J27", 0.963, g("own", 1L, "kn0", "rel_rmse", 27L)); chk("KN0 all h1 J27", 0.952, g("all", 1L, "kn0", "rel_rmse", 27L)); chk("NL own h1 J27", 0.947, g("own", 1L, "nl", "rel_rmse", 27L)); chk("NL all h1 J27", 0.963, g("all", 1L, "nl", "rel_rmse", 27L))
sec <- function(set, me) mean(S$seconds[S$set == set & S$J == 55L & S$method == me])
chk("KN seconds one regressor", 0.7, sec("own", "kn"), 1); chk("KN seconds three regressors", 2.1, sec("all", "kn"), 1); chk("FNP seconds one regressor", 7.3, sec("own", "fnp"), 1); chk("FNP seconds three regressors", 28, sec("all", "fnp"), 0)
chk("only SI was filtered", 1, as.numeric(all(S$flag[S$method != "si"] == 0)), 0); chk("SI largest filter share", 0.006, max(S$flag[S$method == "si"]), 3)
chk("no failed forecast", 0, max(S$failed), 0)
## quantities that need the stored forecasts
raw <- file.path(base, "results", "raw_empirical_26_11_05")
rd <- function(set, h, J = 55L) readRDS(file.path(raw, sprintf("emp_%s_h%d_J%d.rds", set, h, J)))
FIRST_COMMON <- which(B$end_pos - 55L >= 1L)[1L] + 2L * 4L + 260L - 1L
get <- function(set, h = 1L, J = 55L) {
  z <- rd(set, h, J); r <- do.call(rbind, lapply(z$answers, `[[`, "res")); r <- r[r$target_week >= FIRST_COMMON, ]; r$e <- r$forecast - r$actual
  list(r = r, z = z)
}
O <- get("own"); A <- get("all")
chk("first target date is 14 April 2019", 1, as.numeric(format(B$wk_end[FIRST_COMMON]) == "2019-04-14"), 0); chk("last target date is 28 September 2025", 1, as.numeric(format(tail(B$wk_end, 1L)) == "2025-09-28"), 0)
fsd <- function(x, me) sd((x$r$forecast - x$r$seasonal_mean)[x$r$method == me])
chk("sd anomaly KN own", 0.027, fsd(O, "kn")); chk("sd anomaly KN all", 0.015, fsd(A, "kn")); chk("sd anomaly KN0 own", 0.054, fsd(O, "kn0")); chk("sd anomaly KN0 all", 0.056, fsd(A, "kn0")); chk("sd anomaly NL own", 0.066, fsd(O, "nl")); chk("sd anomaly NL all", 0.077, fsd(A, "nl"))
chk("sd realised anomaly", 0.242, sd((O$r$actual - O$r$seasonal_mean)[O$r$method == "kn"]))
dm <- function(e1, e2, h, loss) { d <- loss(e1) - loss(e2); n <- length(d); db <- mean(d); dc <- d - db; gg <- vapply(0:(h - 1L), function(k) sum(dc[(k + 1L):n] * dc[1L:(n - k)]) / n, 0); v <- gg[1L] + if (h > 1L) 2 * sum(gg[-1L]) else 0; if (v <= 0) v <- gg[1L]; st <- db / sqrt(v / n) * sqrt((n + 1 - 2 * h + h * (h - 1) / n) / n); 2 * pt(-abs(st), n - 1L) }
ee <- function(x, me) { q <- x$r[x$r$method == me, ]; q$e[order(q$target_week)] }
sq <- function(z) z^2
chk("p KN0 vs NL own squared", 0.03, dm(ee(O, "kn0"), ee(O, "nl"), 1L, sq), 2); chk("p KN0 vs NL all squared", 0.60, dm(ee(A, "kn0"), ee(A, "nl"), 1L, sq), 2)
chk("KN not significantly different from AR1 own", 1, as.numeric(dm(ee(O, "kn"), ee(O, "ar1"), 1L, sq) > 0.05), 0); chk("KN not significantly different from AR1 all", 1, as.numeric(dm(ee(A, "kn"), ee(A, "ar1"), 1L, sq) > 0.05), 0)
tgt <- sort(unique(O$r$target_week)); dts <- B$wk_end[tgt]; ex <- format(dts, "%Y") != "2020"
rat <- function(x, me, keep) sqrt(mean(ee(x, me)[keep]^2) / mean(ee(x, "seasonal")[keep]^2))
mv <- max(abs(unlist(lapply(list(O, A), function(x) sapply(c("nl", "kn", "kn0"), function(me) rat(x, me, rep(TRUE, length(tgt))) - rat(x, me, ex))))))
below("excluding 2020 moves ratios by less than 0.01", 0.01, mv)
mo <- as.numeric(format(dts, "%m")); su <- mo %in% 5:9
for (z in list(list("kn", 0.989, 0.986), list("nl", 0.961, 0.963), list("kn0", 0.965, 0.946))) { chk(paste(z[[1]], "May to September, all"), z[[2]], rat(A, z[[1]], su)); chk(paste(z[[1]], "October to April, all"), z[[3]], rat(A, z[[1]], !su)) }
top5 <- function(x, me) { d <- ee(x, "seasonal")^2 - ee(x, me)^2; sum(sort(d, decreasing = TRUE)[1:5]) / sum(d) }
sh <- c(top5(O, "nl"), top5(A, "nl"), top5(O, "kn0"), top5(A, "kn0"), top5(O, "kn"), top5(A, "kn"))
chk("smallest share of five best weeks", 0.41, min(sh), 2); chk("largest share of five best weeks", 0.60, max(sh), 2)
ka <- Filter(function(k) !is.null(k) && k$origin + 1L >= FIRST_COMMON, lapply(A$z$answers, `[[`, "kn")); ka0 <- Filter(function(k) !is.null(k) && k$origin + 1L >= FIRST_COMMON, lapply(A$z$answers, `[[`, "kn0"))
chk("origins in the figure", 338, length(ka), 0)
sh06 <- function(i) median(vapply(ka, function(k) sum(k$beta[[i]][1:7]), 0)); ml <- function(i) median(vapply(ka, function(k) sum(k$beta[[i]] * (0:55)), 0))
chk("share lags 0 to 6, O3", 0.86, sh06(1L), 2); chk("share lags 0 to 6, PM2.5", 0.75, sh06(3L), 2); chk("mean lag O3", 3.2, ml(1L), 1); chk("mean lag PM2.5", 5.7, ml(3L), 1); chk("mean lag NO2", 29, ml(2L), 0)
PG <- seq(-1.5, 1.5, by = 0.05); amp <- function(lst, i) median(vapply(lst, function(k) { v <- k$phi[[i]][abs(PG) <= 1.2]; max(v) - min(v) }, 0))
for (i in 1:3) { chk(paste("range KN", i), c(0.043, 0.011, 0.027)[i], amp(ka, i)); chk(paste("range KN0", i), c(0.238, 0.130, 0.163)[i], amp(ka0, i)) }
## ------------------------------------------------------------------ grid E
cat("\nGrid E\n")
E <- read.csv(file.path(base, "results", "grid_e_summary_26_11_05.csv"), stringsAsFactors = FALSE)
R0 <- do.call(rbind, lapply(list.files(file.path(base, "results", "raw_grid_e_26_11_05"), pattern = "^cell_.*rds$", full.names = TRUE), readRDS))
chk("cells", 16, length(unique(E$cell_id)), 0); chk("error rows", 0, sum(R0$method == "ERROR"), 0); chk("rows per cell and method", 100, unique(table(R0$cell_id, R0$method)), 0)
W <- reshape(R0[, c("cell_id", "rep", "method", "mae")], idvar = c("cell_id", "rep"), timevar = "method", direction = "wide"); names(W) <- sub("mae.", "", names(W), fixed = TRUE)
D <- unique(E[, c("cell_id", "phis", "T", "noise")])
pv <- do.call(rbind, lapply(split(W, W$cell_id), function(z) do.call(rbind, lapply(c("mean", "nl", "np", "krr", "fnp"), function(b) { d <- z$kn - z[[b]]; data.frame(cell_id = z$cell_id[1L], b = b, diff = mean(d), p = 2 * pt(-abs(mean(d) / (sd(d) / sqrt(length(d)))), length(d) - 1L)) }))))
pv$h <- ave(pv$p, pv$b, FUN = function(z) p.adjust(z, "holm")); pv <- merge(pv, D, by = "cell_id"); pv$has2 <- grepl("2", pv$phis)
cnt <- function(b, sign, has2) sum(pv$b == b & pv$has2 == has2 & pv$h < 0.05 & (if (sign > 0) pv$diff < 0 else pv$diff > 0))
wide <- reshape(E[, c("cell_id", "method", "mae")], idvar = "cell_id", timevar = "method", direction = "wide"); names(wide) <- sub("mae.", "", names(wide), fixed = TRUE); wide <- merge(D, wide, by = "cell_id")
feas <- c("mean", "nl", "np", "krr", "fnp", "kn"); best <- apply(wide[, feas], 1, function(r) feas[which.min(r)])
chk("KN lowest", 12, sum(best == "kn"), 0); chk("all KN lowest have phi2", 1, as.numeric(all(grepl("2", wide$phis[best == "kn"]))), 0); chk("NL lowest in the others", 4, sum(best == "nl"), 0)
chk("KN better than NP, phi2 cells", 12, cnt("np", 1, TRUE), 0); chk("KN better than FNP, phi2 cells", 12, cnt("fnp", 1, TRUE), 0); chk("KN better than NL, phi2 cells", 11, cnt("nl", 1, TRUE), 0)
chk("KN worse than NL, phi1 cells", 3, cnt("nl", -1, FALSE), 0); chk("KN vs NP no difference, phi1 cells", 0, cnt("np", 1, FALSE) + cnt("np", -1, FALSE), 0); chk("KN vs FNP no difference, phi1 cells", 0, cnt("fnp", 1, FALSE) + cnt("fnp", -1, FALSE), 0)
chk("KN better than KRR", 16, cnt("krr", 1, TRUE) + cnt("krr", 1, FALSE), 0); chk("KN better than mean", 15, cnt("mean", 1, TRUE) + cnt("mean", 1, FALSE), 0)
ev <- function(ph, T_, nz, me, col) E[[col]][E$phis == ph & E$T == T_ & E$noise == nz & E$method == me]
chk("NL (2,1) s0.1 T200", 0.127, ev("2+1", 200L, "0.1", "nl", "mae")); chk("KN (2,1) s0.1 T200", 0.091, ev("2+1", 200L, "0.1", "kn", "mae")); chk("oracle (2,1) s0.1 T200", 0.081, ev("2+1", 200L, "0.1", "oracle", "mae"))
chk("KN beta (2,2)", 0.15, ev("2+2", 200L, "0.1", "kn", "beta_l1"), 2); chk("KN phi (2,2)", 0.009, ev("2+2", 200L, "0.1", "kn", "phi_mse")); chk("FNP beta (2,2)", 0.64, ev("2+2", 200L, "0.1", "fnp", "beta_l1"), 2); chk("FNP phi (2,2)", 0.150, ev("2+2", 200L, "0.1", "fnp", "phi_mse"))
chk("FNP phi (1,0)", 0.004, ev("1+0", 200L, "0.1", "fnp", "phi_mse")); chk("KN phi (1,0)", 0.010, ev("1+0", 200L, "0.1", "kn", "phi_mse"))
ir <- E$sd_irrelevant[E$method == "kn" & E$phis %in% c("1+0", "2+0")]; chk("smallest sd irrelevant", 0.06, min(ir), 2); chk("largest sd irrelevant", 0.26, max(ir), 2); chk("largest is phi1, T 100, larger noise", 1, as.numeric(E$phis[E$method == "kn" & E$phis %in% c("1+0", "2+0")][which.max(ir)] == "1+0" && E$T[E$method == "kn" & E$phis %in% c("1+0", "2+0")][which.max(ir)] == 100L && E$noise[E$method == "kn" & E$phis %in% c("1+0", "2+0")][which.max(ir)] == "0.354"), 0)
x <- seq(-8, 8, length.out = 200001); wgt <- dnorm(x) / sum(dnorm(x)); vs <- function(f) { m <- sum(wgt * f(x)); sum(wgt * (f(x) - m)^2) }
chk("sd of 1.5 phi2", 0.51, 1.5 * sqrt(vs(function(v) exp(-v^2))), 2); chk("sd of 1.5 phi1", 1.50, 1.5 * sqrt(vs(function(v) v)), 2)
chk("no forecast filtered", 0, max(E$flagged), 0); kc <- R0[R0$method == "kn", ]; chk("KN converged share", 1, mean(as.logical(kc$conv)), 0)
chk("KN seconds", 1.1, mean(E$seconds[E$method == "kn"]), 1); chk("FNP seconds", 15, mean(E$seconds[E$method == "fnp"]), 0)
## ------------------------------------------------------------------ Section S3
cat("\nSection S3\n")
CA <- read.csv(file.path(base, "results", "theory_check_A_26_11_05.csv")); CB <- read.csv(file.path(base, "results", "theory_check_B_26_11_05.csv")); CX <- read.csv(file.path(base, "results", "theory_check_B_ext_26_11_05.csv"))
chk("W event in all replications", 1, min(CA$W_ok), 0); chk("inequality in all replications", 1, min(CA$ineq_bound), 0); chk("objective at comparator, A", 1, min(CA$Q_ok), 0); chk("objective at comparator, B", 1, min(CB$Q_ok), 0); chk("objective at comparator, extended", 1, min(CX$Q_ok), 0)
chk("smallest W ratio", 1.05, min(CA$W_rel), 2); chk("largest W ratio", 1.74, max(CA$W_rel), 2); chk("smallest rho", 4.28, min(CA$rho), 2); chk("largest rho", 5.45, max(CA$rho), 2)
rr <- CA$rhs_bound / CA$lhs; cat(sprintf("     ratio RHS to prediction error ranges from %.1f to %.1f (quoted between 30 and 100)\n", min(rr), max(rr))); chk("ratio in 30 to 100", 1, as.numeric(min(rr) > 30 && max(rr) < 100), 0)
chk("mean W ratio J=10", 1.06, mean(CA$W_rel[CA$J == 10L]), 2); chk("mean W ratio J=1000", 1.72, mean(CA$W_rel[CA$J == 1000L]), 2)
cx <- function(p, T_, col, xx = 1L) CX[[col]][CX$pow == p & CX$T == T_ & CX$x == xx]
chk("norm, 3/4, largest T", 0.21, cx(0.75, 102400L, "norm_fit"), 2); chk("phi MSE, 3/4, largest T", 0.228, cx(0.75, 102400L, "phi_mse")); chk("variance of phi*", 0.309, 4 * (1 / sqrt(3) - 1 / 2))
chk("pred err 3/5 T=100", 0.0161, cx(0.6, 100L, "lhs"), 4); chk("pred err 3/5 largest T", 0.0055, cx(0.6, 102400L, "lhs"), 4); chk("beta err 3/5 T=100", 1.06, cx(0.6, 100L, "beta_l1"), 2); chk("beta err 3/5 largest T", 0.43, cx(0.6, 102400L, "beta_l1"), 2)
chk("phi MSE 3/5 T=100", 0.270, cx(0.6, 100L, "phi_mse")); chk("phi MSE 3/5 largest T", 0.103, cx(0.6, 102400L, "phi_mse")); chk("norm 3/5 largest T", 0.66, cx(0.6, 102400L, "norm_fit"), 2)
w20 <- almon_weights(20L, c(0.0007, -0.006)); s_ <- sum(w20^2) * 4 * (1 / sqrt(3) - 1 / 2) / 4
chk("s", 0.0049, s_, 4); T_ <- 102400; chk("predicted norm 3/4", 0.16, 2 * T_ * s_ / (T_ * s_ + T_^0.75), 2); chk("predicted norm 3/5", 0.66, 2 * T_ * s_ / (T_ * s_ + T_^0.6), 2)
chk("T for coefficient 0.9 under 3/5 is above 1e8", 1, as.numeric((9 / s_)^(5 / 2) > 1e8), 0)
cat(sprintf("\n%d values agree, %d differ\n", n_ok, n_bad))
