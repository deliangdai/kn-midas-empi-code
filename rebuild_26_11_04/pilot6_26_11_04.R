# Pilot 6: does capping the inner solver during cross-validation change what is selected or the forecasts?
# The final fit is exact in both arms. Usage: Rscript pilot6_26_11_04.R <out_rds> <workers> <R>
args <- commandArgs(TRUE)
out_rds <- args[1]; n_workers <- as.integer(args[2]); R <- as.integer(args[3])
suppressMessages(library(parallel))
root <- local({ f <- grep("^--file=", commandArgs(FALSE), value = TRUE); if (length(f)) dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", f[1L]), fixed = TRUE), winslash = "/")) else getwd() })
core <- file.path(root, "kn_midas_core_26_11_04.R")
source(core)
st <- sqrt(0.125)
CELLS <- list(
  R1 = list(T = 100L, J = 200L, m = 3L, x = 1L, phi = 3L, th = "slow", s = st),
  R3 = list(T = 100L, J = 200L, m = 3L, x = 2L, phi = 2L, th = "slow", s = st),
  R8 = list(T = 100L, J = 200L, m = 7L, x = 3L, phi = 1L, th = "slow", s = st),
  H1 = list(T = 200L, J = 200L, m = 7L, x = 1L, phi = 2L, th = "slow", s = 0.1),
  H2 = list(T = 200L, J = 200L, m = 3L, x = 2L, phi = 3L, th = "slow", s = st),
  A2 = list(T = 200L, J = 100L, m = 7L, x = 1L, phi = 2L, th = "slow", s = 0.1),
  A3 = list(T = 200L, J = 100L, m = 7L, x = 1L, phi = 3L, th = "slow", s = 0.1),
  B2 = list(T = 100L, J = 100L, m = 7L, x = 1L, phi = 2L, th = "slow", s = st),
  C2 = list(T = 100L, J = 50L, m = 3L, x = 3L, phi = 2L, th = "slow", s = 0.1),
  E2 = list(T = 200L, J = 100L, m = 7L, x = 1L, phi = 2L, th = "flat", s = 0.1)
)
THETA <- list(fast = c(0.0007, -0.05), slow = c(0.0007, -0.006), flat = c(0, -0.0005))
job <- function(name, r) {
  cl <- CELLS[[name]]
  set.seed(9000000L + 100000L * match(name, names(CELLS)) + r)
  d <- sim_data(cl$T, 20L, cl$J, cl$m, cl$x, cl$phi, THETA[[cl$th]], cl$s)
  tr <- seq_len(d$T_train); te <- (d$T_train + 1L):(d$T_train + d$H)
  y_tr <- d$y[tr]
  one <- function(ex) {
    t0 <- proc.time()[["elapsed"]]
    fi <- kn_fit_cv(d$y, d$x, d$idx, tr, d$m, cv_exact = ex)
    secs <- proc.time()[["elapsed"]] - t0
    rw <- score_row(if (ex) "exact" else "capped", kn_predict(fi, d$idx[te, , drop = FALSE]), d, y_tr, secs, beta = fi$beta, phi_hat = kn_phi(fi, d$grid_x),
                    extra = list(lam1 = fi$lam1, lam2 = fi$lam2, hm = fi$hm, iters = fi$iters, conv = fi$conv))
    rw$tune <- paste(fi$lam1, fi$lam2, fi$hm)
    rw
  }
  res <- rbind(one(TRUE), one(FALSE))
  res$cell <- name; res$rep <- r
  res
}
jobs <- expand.grid(name = names(CELLS), r = seq_len(R), stringsAsFactors = FALSE)
cl <- makeCluster(n_workers)
invisible(clusterExport(cl, c("core", "job", "CELLS", "THETA")))
invisible(clusterEvalQ(cl, { source(core); NULL }))
res <- parLapplyLB(cl, seq_len(nrow(jobs)), function(i, jobs) tryCatch(job(jobs$name[i], jobs$r[i]), error = function(e) conditionMessage(e)), jobs = jobs, chunk.size = 1L)
stopCluster(cl)
bad <- vapply(res, is.character, logical(1L))
cat("failed jobs:", sum(bad), "\n"); if (any(bad)) print(table(unlist(res[bad])))
O <- do.call(rbind, res[!bad])
saveRDS(O, out_rds)
E <- O[O$method == "exact", ]; C <- O[O$method == "capped", ]
stopifnot(identical(E$cell, C$cell), identical(E$rep, C$rep))
cat("share of replications with identical tuning:", round(mean(E$tune == C$tune), 3), "\n")
tb <- do.call(rbind, lapply(names(CELLS), function(n) {
  i <- E$cell == n
  dm <- C$mae[i] - E$mae[i]
  data.frame(cell = n, same_tuning = round(mean(E$tune[i] == C$tune[i]), 2), mae_exact = round(mean(E$mae[i]), 4), mae_capped = round(mean(C$mae[i]), 4),
             diff = round(mean(dm), 5), t = round(mean(dm) / (sd(dm) / sqrt(sum(i)) + 1e-12), 2),
             phi_exact = round(mean(E$phi_mse[i]), 3), phi_capped = round(mean(C$phi_mse[i]), 3),
             beta_exact = round(mean(E$beta_l1[i]), 3), beta_capped = round(mean(C$beta_l1[i]), 3),
             sec_exact = round(mean(E$seconds[i]), 2), sec_capped = round(mean(C$seconds[i]), 2))
}))
print(tb, row.names = FALSE)
