## Ablation for the revision of 2026-11-10, written on 2026-11-11 (concerns M7(iv) and M8(i)).
##
## The cells come from the original design and use the original data-generating code:
##   36 cells of the kind in grids A and B: phi in {1, 2, 3}, profile in {fast, slow, flat}, T in {100, 200},
##      J = 100, m = 7, i.i.d. regressor, sigma in {sqrt(0.125), 0.1}
##   18 cells of the kind in grid C: phi in {1, 2, 3}, profile in {fast, slow, flat}, T = 100,
##      J = m in {4, 16}, i.i.d. regressor, sigma = sqrt(0.125)
## Three fits per replication on the same data:
##   kn    KN-MIDAS as in the paper (simplex, lambda_1 in 10^2, ..., 10^6)
##   knw   the same with the grid of lambda_1 widened to 10^0, ..., 10^8 (the search starts at 10^4 in both)
##   kns   the hyperplane variant (weights sum to one, no sign constraint), grids as in the paper
## No setting of KN-MIDAS was changed. The seeds are new, so the data differ from those of the main run.
## The list of cells, the three variants and the number of replications were fixed before the run.
##
## Usage:  Rscript sim_ablation_26_11_11.R          full run (KN_WORKERS, KN_REPS)
##         Rscript sim_ablation_26_11_11.R time     replication 0 of three cells, sequential, with timings

args_all <- commandArgs(FALSE)
f_arg <- sub("^--file=", "", args_all[grep("^--file=", args_all)])
here <- if (length(f_arg)) dirname(normalizePath(f_arg)) else getwd()
core <- normalizePath(file.path(here, "..", "..", "rebuild_26_11_04", "kn_midas_core_26_11_04.R"))
out_dir <- file.path(here, "..", "results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
source(core)

BASE_SEED <- 20261111L + 3000000L
H_EVAL <- 20L
THETA <- list(fast = c(0.0007, -0.05), slow = c(0.0007, -0.006), flat = c(0, -0.0005))
WIDE_GRID <- list(lam1 = 10^(0:8), lam2 = KN_GRID$lam2, hm = KN_GRID$hm)

cells_ab <- expand.grid(sigma = c(sqrt(0.125), 0.1), T = c(100L, 200L), profile = c("fast", "slow", "flat"),
                        phi = 1:3, stringsAsFactors = FALSE)
cells_ab$J <- 100L; cells_ab$m <- 7L; cells_ab$kind <- "AB"
cells_c <- expand.grid(sigma = sqrt(0.125), T = 100L, profile = c("fast", "slow", "flat"), phi = 1:3,
                       J = c(4L, 16L), stringsAsFactors = FALSE)
cells_c$m <- cells_c$J; cells_c$kind <- "C"
cells <- rbind(cells_ab, cells_c[, names(cells_ab)])
cells$cell_id <- seq_len(nrow(cells))

one_rep <- function(cell, rep_id) {
  set.seed(BASE_SEED + 100000L * cell$cell_id + rep_id)
  d <- sim_data(cell$T, H_EVAL, cell$J, cell$m, 1L, cell$phi, THETA[[cell$profile]], cell$sigma)
  tr <- seq_len(d$T_train); te <- (d$T_train + 1L):(d$T_train + d$H)
  y_tr <- d$y[tr]
  sc <- function(method, f, secs, beta = NA, phi_hat = NULL, extra = list()) {
    z <- score_row(method, f, d, y_tr, secs, beta = beta, phi_hat = phi_hat, extra = extra)
    z$mse_mu <- mean((insanity_filter(f, y_tr)$f - d$mu[te])^2)
    z$beta_sq <- if (length(beta) > 1L) sum(beta^2) else NA_real_
    z$beta_min <- if (length(beta) > 1L) min(beta) else NA_real_
    z
  }
  kn_run <- function(tag, ...) {
    t0 <- proc.time()[["elapsed"]]
    fi <- kn_fit_cv(d$y, d$x, d$idx, tr, d$m, ...)
    secs <- proc.time()[["elapsed"]] - t0
    sc(tag, kn_predict(fi, d$idx[te, , drop = FALSE]), secs, beta = fi$beta, phi_hat = kn_phi(fi, d$grid_x),
       extra = list(lam1 = fi$lam1, lam2 = fi$lam2, hm = fi$hm, iters = fi$iters, conv = fi$conv))
  }
  out <- list(
    oracle = sc("oracle", d$mu[te], 0, beta = d$w, phi_hat = d$phi_star),
    mean = sc("mean", rep(mean(y_tr), d$H), 0),
    kn = kn_run("kn"),
    knw = kn_run("knw", grid = WIDE_GRID),
    kns = kn_run("kns", constraint = "sum")
  )
  z <- do.call(rbind, out)
  z$rep <- rep_id; z$cell_id <- cell$cell_id
  rownames(z) <- NULL
  z
}

mode <- commandArgs(TRUE)
if (length(mode) && mode[1L] == "time") {
  for (i in c(1L, 20L, 40L)) {
    z <- one_rep(cells[i, ], 0L)
    cat(sprintf("cell %d: T %d J %d m %d phi %d %s sigma %.3f\n", i, cells$T[i], cells$J[i], cells$m[i], cells$phi[i],
                cells$profile[i], cells$sigma[i]))
    print(z[, c("method", "mae", "mse_mu", "beta_l1", "beta_sq", "beta_min", "seconds", "lam1", "lam2", "hm")], digits = 3)
  }
  quit(save = "no")
}

suppressPackageStartupMessages(library(parallel))
n_workers <- as.integer(Sys.getenv("KN_WORKERS", "14"))
n_reps <- as.integer(Sys.getenv("KN_REPS", "100"))
cl <- makeCluster(n_workers)
clusterExport(cl, c("core", "BASE_SEED", "H_EVAL", "THETA", "WIDE_GRID", "one_rep"))
invisible(clusterEvalQ(cl, source(core)))
res <- list()
for (i in seq_len(nrow(cells))) {
  t0 <- proc.time()[["elapsed"]]
  cell <- cells[i, ]
  rr <- clusterApplyLB(cl, seq_len(n_reps), function(rep_id, cell) {
    tryCatch(one_rep(cell, rep_id), error = function(e) data.frame(cell_id = cell$cell_id, rep = rep_id, error = conditionMessage(e)))
  }, cell = cell)
  ok <- vapply(rr, function(z) is.null(z$error), logical(1L))
  res[[i]] <- do.call(rbind, rr[ok])
  cat(sprintf("cell %d done: %d of %d replications, %.0f s\n", i, sum(ok), n_reps, proc.time()[["elapsed"]] - t0))
  if (any(!ok)) print(do.call(rbind, rr[!ok]))
  saveRDS(list(cells = cells, res = do.call(rbind, res)), file.path(out_dir, "sim_ablation_26_11_11.rds"))
}
stopCluster(cl)
write.csv(merge(cells, do.call(rbind, res), by = "cell_id"), file.path(out_dir, "sim_ablation_26_11_11.csv"), row.names = FALSE)
cat("finished\n")
