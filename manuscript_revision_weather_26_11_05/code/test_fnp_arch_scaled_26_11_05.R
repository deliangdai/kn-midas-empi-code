# Tests of the job in fnp_scaled_job_26_11_05.R against the stored main run and the earlier check on 30 replications. Usage: Rscript test_fnp_arch_scaled_26_11_05.R <n_workers>
suppressMessages(library(parallel))
args <- commandArgs(FALSE)
this <- dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
base <- dirname(this); root <- dirname(base)
nw <- as.integer(commandArgs(TRUE)[1])
reb <- file.path(root, "rebuild_26_11_04"); core <- file.path(reb, "kn_midas_core_26_11_04.R"); job <- file.path(this, "fnp_scaled_job_26_11_05.R")
D <- read.csv(file.path(reb, "design_26_11_04.csv"), stringsAsFactors = FALSE)
cells <- D[grepl("fnp", D$methods) & D$x == 2L, ]
cat("ARCH cells with FNP:", nrow(cells), " grid A:", sum(cells$grid == "A"), " grid C:", sum(cells$grid == "C"), "\n")
stored <- function(id) { f <- list.files(file.path(reb, "results", "raw_26_11_04"), pattern = sprintf("^cell_%05d_", id), full.names = TRUE); do.call(rbind, lapply(f, readRDS)) }
get_cell <- function(id) as.list(D[D$cell_id == id, ])
cl <- makeCluster(nw); invisible(clusterExport(cl, c("core", "job"))); invisible(clusterEvalQ(cl, { source(core); source(job); NULL }))
ok <- 0L; bad <- 0L
chk <- function(label, pass, detail = "") { cat(if (pass) "PASS " else "FAIL ", label, if (nzchar(detail)) paste0("  ", detail), "\n"); if (pass) ok <<- ok + 1L else bad <<- bad + 1L }
cols <- c("e1", "e1_raw", "mae", "mse", "mae_raw", "mse_raw", "flagged", "beta_l1", "phi_mae", "beta_mse", "phi_mse", "hm", "iters")

# Without scaling, the job must give the stored FNP and NP rows of the main run, so it uses the same data and the same steps.
ids <- c(21L, 165L, cells$cell_id[cells$grid == "C"][c(1L, 40L, 81L)])
tk <- unlist(lapply(ids, function(id) lapply(1:2, function(r) list(id = id, r = r))), recursive = FALSE)
A <- parLapplyLB(cl, tk, function(a, D) { cell <- as.list(D[D$cell_id == a$id, ]); run_fnp_scaled(cell, a$r, scale = FALSE) }, D = D, chunk.size = 1L)
gap_f <- 0; gap_n <- 0; conv_same <- TRUE
for (z in A) {
  st <- stored(z$cell_id[1L]); st <- st[st$rep == z$rep[1L], ]
  sf <- st[st$method == "fnp", ]; sn <- st[st$method == "np", ]; zf <- z[z$method == "fnp", ]; zn <- z[z$method == "np_scaled", ]
  gap_f <- max(gap_f, abs(unlist(zf[cols]) - unlist(sf[cols])), na.rm = TRUE)
  gap_n <- max(gap_n, abs(unlist(zn[setdiff(cols, c("hm", "iters"))]) - unlist(sn[setdiff(cols, c("hm", "iters"))])), abs(zn$lam1 - sn$lam1), na.rm = TRUE)
  conv_same <- conv_same && identical(as.logical(zf$conv), as.logical(sf$conv))
}
chk("no scaling reproduces the stored FNP rows", gap_f < 1e-10, sprintf("largest gap %.2e over %d replications", gap_f, length(A)))
chk("no scaling reproduces the stored NP rows", gap_n < 1e-10, sprintf("largest gap %.2e", gap_n))
chk("no scaling reproduces the convergence flags", conv_same)

# With scaling, the job must give the means of the earlier check on the first 30 replications.
chkA <- read.csv(file.path(base, "results", "check_fnp_arch_scale_26_11_05.csv")); chkC <- read.csv(file.path(base, "results", "check_fnp_arch_scale_gridC_26_11_05.csv"))
ids2 <- c(22L, 165L, chkC$cell_id[c(1L, 41L, 81L)])
tk2 <- unlist(lapply(ids2, function(id) lapply(1:30, function(r) list(id = id, r = r))), recursive = FALSE)
B <- do.call(rbind, parLapplyLB(cl, tk2, function(a, D) { cell <- as.list(D[D$cell_id == a$id, ]); run_fnp_scaled(cell, a$r) }, D = D, chunk.size = 1L))
Bf <- B[B$method == "fnp", ]; Bn <- B[B$method == "np_scaled", ]
ck <- rbind(chkA[, c("cell_id", "mae_scaled", "phi_scaled", "beta_scaled")], chkC[, c("cell_id", "mae_scaled", "phi_scaled", "beta_scaled")])
gp <- 0
for (id in ids2) { q <- Bf[Bf$cell_id == id, ]; r <- ck[ck$cell_id == id, ]; gp <- max(gp, abs(mean(q$mae) - r$mae_scaled), abs(mean(q$phi_mse) - r$phi_scaled), abs(mean(q$beta_l1) - r$beta_scaled)) }
chk("scaling reproduces the means of the earlier check", gp < 1e-10, sprintf("largest gap %.2e over %d cells", gp, length(ids2)))

# The scaling reaches FNP only through the penalty. Where NP chooses the same value on both scales, FNP must equal the stored row. Where it chooses another value, FNP should move.
st <- do.call(rbind, lapply(ids2, function(id) { z <- stored(id); z[z$rep <= 30L & z$method %in% c("fnp", "np"), ] }))
m <- merge(Bf[, c("cell_id", "rep", "mae", "lam1", "s")], st[st$method == "fnp", c("cell_id", "rep", "mae")], by = c("cell_id", "rep"), suffixes = c("_s", "_o"))
m <- merge(m, setNames(st[st$method == "np", c("cell_id", "rep", "lam1")], c("cell_id", "rep", "lam_o")), by = c("cell_id", "rep"))
same <- m$lam1 == m$lam_o
cat("replications:", nrow(m), " same penalty on both scales:", sum(same), " mean s:", round(mean(m$s), 3), "\n")
print(table(raw = m$lam_o, scaled = m$lam1))
chk("same penalty gives the stored FNP result", max(abs(m$mae_s - m$mae_o)[same]) < 1e-8, sprintf("largest gap %.2e", max(abs(m$mae_s - m$mae_o)[same])))
chk("another penalty moves FNP in nearly all such replications", mean(abs(m$mae_s - m$mae_o)[!same] > 1e-8) > 0.9, sprintf("share %.3f of %d", mean(abs(m$mae_s - m$mae_o)[!same] > 1e-8), sum(!same)))

# The result must not depend on the units of the regressor. The main-run route, without scaling, must, so the test has power.
tk3 <- unlist(lapply(c(22L, chkC$cell_id[41L]), function(id) lapply(1:6, function(r) list(id = id, r = r))), recursive = FALSE)
un <- parLapplyLB(cl, tk3, function(a, D) {
  cell <- as.list(D[D$cell_id == a$id, ])
  s1 <- run_fnp_scaled(cell, a$r); s7 <- run_fnp_scaled(cell, a$r, x_mult = 7); o7 <- run_fnp_scaled(cell, a$r, scale = FALSE, x_mult = 7); o1 <- run_fnp_scaled(cell, a$r, scale = FALSE)
  c(scaled = max(abs(s7$mae - s1$mae), abs(s7$phi_mse - s1$phi_mse)), raw = abs(o7$mae[1L] - o1$mae[1L]))
}, D = D, chunk.size = 1L)
un <- do.call(rbind, un)
chk("scaled FNP and NP do not depend on units", max(un[, "scaled"]) < 1e-8, sprintf("largest gap %.2e", max(un[, "scaled"])))
chk("the main-run route does depend on units, so the test has power", max(un[, "raw"]) > 1e-4, sprintf("largest gap %.2e", max(un[, "raw"])))

# Row format: the FNP row must bind with a stored row.
z <- stored(22L); z <- z[z$method == "fnp" & z$rep == 1L, ]; mine <- Bf[Bf$cell_id == 22L & Bf$rep == 1L, setdiff(names(Bf), "s")]
chk("the row has the columns of a stored row", setequal(names(mine), names(z)), paste(setdiff(union(names(mine), names(z)), intersect(names(mine), names(z))), collapse = " "))
stopCluster(cl)
cat(ok, "passed,", bad, "failed\n")
