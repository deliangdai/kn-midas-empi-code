# Puts the replications of each of the 495 cells of grids A to D in one file, so that the unchanged scripts rebuild_26_11_04/summarise_simulation_26_11_04.R and
# rebuild_26_11_04/make_tables_figures_26_11_04.R can read them. Usage: Rscript merge_raw_final_26_11_05.R <outdir> [final|first] [partial]
#
# Sources: rebuild_26_11_04/results/raw_26_11_04 (replications 1 to 100, or 200 in grid C), manuscript_revision_weather_26_11_05/results/raw_sim1000_26_11_05 (replications 101 to 1000 of grids A and B,
# with FNP-MIDAS up to 200), and manuscript_revision_weather_26_11_05/results/raw_fnp_arch_scaled_26_11_05 (FNP-MIDAS with the scaled regressor on the 93 ARCH cells, replications 1 to 200).
# Mode final puts the scaled rows in place of the FNP rows of those cells. Mode first keeps the rows of the first run, to show what the scaling changes. The rows named np_scaled are not carried over.
# The argument partial allows missing files while the runs are still going, and is used only to test this script.
args <- commandArgs(FALSE)
this <- dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
base <- dirname(this); root <- dirname(base)
ca <- commandArgs(TRUE); outdir <- ca[1]; mode <- if (length(ca) >= 2L) ca[2] else "final"; partial <- length(ca) >= 3L && ca[3] == "partial"
stopifnot(mode %in% c("final", "first"))
reb <- file.path(root, "rebuild_26_11_04"); wth <- file.path(root, "manuscript_revision_weather_26_11_05", "results")
D <- read.csv(file.path(reb, "design_26_11_04.csv"), stringsAsFactors = FALSE)
arch <- D$cell_id[grepl("fnp", D$methods) & D$x == 2L]
stopifnot(nrow(D) == 495L, length(arch) == 93L)
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
rd <- function(dir, id) { f <- list.files(dir, pattern = sprintf("^cell_%05d_", id), full.names = TRUE); if (!length(f)) return(NULL); do.call(rbind, lapply(f, readRDS)) }
miss_sim <- 0L; miss_scaled <- 0L; n_err <- 0L; tab <- list()
for (i in seq_len(nrow(D))) {
  id <- D$cell_id[i]; g <- D$grid[i]
  z <- rd(file.path(reb, "results", "raw_26_11_04"), id)
  stopifnot(!is.null(z))
  if (g %in% c("A", "B")) {
    b <- rd(file.path(wth, "raw_sim1000_26_11_05"), id)
    if (is.null(b)) { miss_sim <- miss_sim + 1L; if (!partial) stop("no replications 101 to 1000 for cell ", id) } else { stopifnot(identical(names(z), names(b))); z <- rbind(z, b) }
  }
  if (mode == "final" && id %in% arch) {
    s <- rd(file.path(wth, "raw_fnp_arch_scaled_26_11_05"), id)
    if (is.null(s)) { miss_scaled <- miss_scaled + 1L; if (!partial) stop("no scaled FNP for cell ", id) } else {
      keep <- s$method %in% c("fnp", "ERROR")
      if (!partial) stopifnot(sum(s$method == "fnp") == 200L)
      z <- rbind(z[z$method != "fnp", ], s[keep, names(z)])
    }
  }
  stopifnot(anyDuplicated(z[, c("rep", "method")]) == 0L)
  n_err <- n_err + sum(z$method == "ERROR")
  z <- z[order(z$rep, z$method), ]; rownames(z) <- NULL
  saveRDS(z, file.path(outdir, sprintf("cell_%05d_merged.rds", id)))
  tab[[i]] <- data.frame(cell_id = id, grid = g, method = names(table(z$method)), reps = as.vector(table(z$method)))
}
tab <- do.call(rbind, tab)
cat("mode:", mode, " cells:", nrow(D), " cells without replications 101 to 1000:", miss_sim, " ARCH cells without scaled FNP:", miss_scaled, " error rows:", n_err, "\n")
cat("replications by grid and method, smallest and largest over cells:\n")
print(do.call(rbind, lapply(split(tab, list(tab$grid, tab$method), drop = TRUE), function(q) data.frame(grid = q$grid[1L], method = q$method[1L], cells = nrow(q), min_reps = min(q$reps), max_reps = max(q$reps)))), row.names = FALSE)
if (!partial) {
  q <- tab[tab$grid %in% c("A", "B"), ]
  stopifnot(all(q$reps[q$method != "fnp"] == 1000L), all(q$reps[q$method == "fnp"] == 200L))
  stopifnot(all(tab$reps[tab$grid == "C"] == 200L), all(tab$reps[tab$grid == "D"] == 100L), n_err == 0L)
  cat("the replications agree with the design\n")
}
