# Summaries of the Monte Carlo output. Usage: Rscript summarise_simulation_26_11_04.R <results_dir> <design_csv> <out_dir>
args <- commandArgs(TRUE)
res_dir <- args[1]; design_file <- args[2]; out_dir <- args[3]
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
design <- read.csv(design_file, stringsAsFactors = FALSE)
files <- list.files(res_dir, pattern = "^cell_.*rds$", full.names = TRUE)
cat("result files:", length(files), "\n")
O <- do.call(rbind, lapply(files, readRDS))
errs <- O[O$method == "ERROR", ]
cat("error rows:", nrow(errs), "\n"); if (nrow(errs)) print(head(table(errs$msg)))
O <- O[O$method != "ERROR", ]
O$conv <- as.logical(O$conv)
meth_order <- c("oracle", "mean", "ar1", "nl", "np", "si", "krr", "fnp", "kn", "kns")

se <- function(z) { z <- z[is.finite(z)]; if (length(z) < 2L) NA_real_ else sd(z) / sqrt(length(z)) }
mode1 <- function(z) { z <- z[is.finite(z)]; if (!length(z)) NA_real_ else as.numeric(names(sort(table(z), decreasing = TRUE))[1L]) }
sp <- split(O, list(O$cell_id, O$method), drop = TRUE)
S <- do.call(rbind, lapply(sp, function(z) data.frame(
  cell_id = z$cell_id[1L], method = z$method[1L], reps = nrow(z), mae = mean(z$mae), mae_se = se(z$mae),
  rmse = sqrt(mean(z$mse)), mae1 = mean(abs(z$e1)), mae1_se = se(abs(z$e1)), mae_raw = mean(z$mae_raw),
  beta_l1 = mean(z$beta_l1), beta_l1_se = se(z$beta_l1), phi_mae = mean(z$phi_mae), phi_mae_se = se(z$phi_mae),
  beta_mse = mean(z$beta_mse), phi_mse = mean(z$phi_mse),
  flagged = mean(z$flagged), failed = mean(z$failed), seconds = mean(z$seconds), conv = mean(z$conv, na.rm = TRUE),
  iters = mean(z$iters, na.rm = TRUE), lam1 = mode1(z$lam1), lam2 = mode1(z$lam2), hm = mode1(z$hm))))
rownames(S) <- NULL
S <- merge(design[, setdiff(names(design), c("methods", "R", "R_heavy"))], S, by = "cell_id")
S$noise <- ifelse(S$sigma > 0.2, "stated", "coded")
S$method <- factor(S$method, levels = meth_order)
S <- S[order(S$cell_id, S$method), ]
write.csv(S, file.path(out_dir, "cell_method_summary_26_11_04.csv"), row.names = FALSE)

# paired comparison of KN-MIDAS with each benchmark, replication by replication
pair <- function(cellrows) {
  kn <- cellrows[cellrows$method == "kn", ]
  res <- list()
  for (b in setdiff(unique(cellrows$method), c("kn", "oracle", "kns"))) {
    br <- cellrows[cellrows$method == b, ]
    m <- merge(kn[, c("rep", "mae", "e1", "mse")], br[, c("rep", "mae", "e1", "mse")], by = "rep", suffixes = c("_k", "_b"))
    if (nrow(m) < 5L) next
    d <- m$mae_k - m$mae_b
    n <- length(d); tt <- mean(d) / (sd(d) / sqrt(n))
    # Diebold-Mariano on the one-step errors with squared loss and the small-sample correction for h = 1
    dm <- (m$e1_k^2 - m$e1_b^2)
    dms <- mean(dm) / sqrt(var(dm) / n) * sqrt((n - 1) / n)
    res[[b]] <- data.frame(cell_id = kn$cell_id[1L], benchmark = b, reps = n, diff = mean(d), se = sd(d) / sqrt(n), t = tt,
                           p = 2 * pt(-abs(tt), n - 1L), dm = dms, dm_p = 2 * pt(-abs(dms), n - 1L),
                           ratio = mean(m$mae_k) / mean(m$mae_b))
  }
  do.call(rbind, res)
}
P <- do.call(rbind, lapply(split(O, O$cell_id), pair))
rownames(P) <- NULL
P <- merge(design[, setdiff(names(design), c("methods", "R", "R_heavy"))], P, by = "cell_id")
P$noise <- ifelse(P$sigma > 0.2, "stated", "coded")
P$p_holm <- ave(P$p, P$benchmark, P$grid, FUN = function(z) p.adjust(z, "holm"))
P$dm_p_holm <- ave(P$dm_p, P$benchmark, P$grid, FUN = function(z) p.adjust(z, "holm"))
write.csv(P, file.path(out_dir, "pairwise_kn_26_11_04.csv"), row.names = FALSE)

cat("\nReplications by method:\n"); print(tapply(S$reps, S$method, range))
cat("\nMedian MAE relative to oracle, by phi and noise:\n")
Wd <- reshape(S[, c("cell_id", "method", "mae")], idvar = "cell_id", timevar = "method", direction = "wide")
names(Wd) <- sub("mae\\.", "", names(Wd))
Wd <- merge(design[, c("cell_id", "grid", "phi", "sigma", "theta", "T", "J", "m", "x")], Wd, by = "cell_id")
Wd$noise <- ifelse(Wd$sigma > 0.2, "stated", "coded")
ms <- intersect(meth_order, names(Wd))
ag <- aggregate(Wd[, ms] / Wd$oracle, by = list(grid = Wd$grid, phi = Wd$phi, noise = Wd$noise), median, na.rm = TRUE)
ag[ms] <- round(ag[ms], 3)
print(ag, row.names = FALSE)
cat("\nKN against each benchmark, Holm-adjusted 5 percent within grid, by grid and phi (better, not different, worse):\n")
P$verdict <- factor(ifelse(P$p_holm >= 0.05, "ns", ifelse(P$diff < 0, "better", "worse")), levels = c("better", "ns", "worse"))
print(ftable(with(P, table(grid, benchmark, phi, verdict))))
cat("\nDiagnostics for KN: convergence share, iterations, seconds, flagged, failed (medians over cells):\n")
K <- S[S$method == "kn", ]
print(round(sapply(K[, c("conv", "iters", "seconds", "flagged", "failed", "beta_l1", "phi_mae")], median, na.rm = TRUE), 3))
cat("\nFlagged share and failure share by method:\n")
print(round(cbind(flag_rate = tapply(S$flagged, S$method, mean) / design$H[1L], failed = tapply(S$failed, S$method, mean), seconds = tapply(S$seconds, S$method, mean)), 4))
cat("\nMedian Monte Carlo SE of the MAE by noise:\n"); print(round(tapply(S$mae_se[S$method == "kn"], S$noise[S$method == "kn"], median), 5))
cat("\nmodal KN tuning across cells: lam1, lam2, hm\n"); print(table(K$lam1)); print(table(K$lam2)); print(table(K$hm))
