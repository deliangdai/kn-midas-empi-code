# Two sensitivity analyses, on the same cells, seeds and replications as the main run, so all comparisons are paired.
# Part 1: KN-MIDAS without the one-standard-error rule, on grid C and on the cells of grids A and B with J = 100, m = 7.
# Part 2: FNP-MIDAS with damping 0.1 and 0.5 in place of 0.01, on 15 cells chosen before seeing these results.
root <- local({ f <- grep("^--file=", commandArgs(FALSE), value = TRUE); if (length(f)) dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", f[1L]), fixed = TRUE), winslash = "/")) else getwd() })
D <- read.csv(file.path(root, "design_26_11_04.csv"), stringsAsFactors = FALSE)
a <- D[D$grid == "C" | (D$grid %in% c("A", "B") & D$J == 100L & D$m == 7L), ]
a$methods <- "oracle|kn0"
a$R <- ifelse(a$grid == "C", 200L, 100L)
a$R_heavy <- NA
write.csv(a, file.path(root, "design_sens_se_26_11_04.csv"), row.names = FALSE)
st <- sqrt(0.125)
pick <- with(D,
  (grid == "A" & T == 200L & J == 100L & m == 7L & x == 1L) |
  (grid == "B" & T == 100L & J == 100L & m == 7L & x == 1L & theta == "fast" & sigma == 0.1) |
  (grid == "C" & T == 100L & m == 8L & x == 1L & theta == "slow") |
  (grid == "C" & T == 100L & m == 16L & x == 1L & theta == "fast"))
b <- D[pick, ]
b$methods <- "oracle|fnp10|fnp50"
b$R <- 100L
b$R_heavy <- NA
write.csv(b, file.path(root, "design_sens_fnp_26_11_04.csv"), row.names = FALSE)
cat("cells, part 1:", nrow(a), " part 2:", nrow(b), "\n")
# Part 1, extended after the first results: the remaining cells of grid A, so that the rule is compared on all of grids A, B and C.
a2 <- D[D$grid == "A" & !(D$J == 100L & D$m == 7L), ]
a2$methods <- "oracle|kn0"
a2$R <- 100L
a2$R_heavy <- NA
write.csv(a2, file.path(root, "design_sens_se2_26_11_04.csv"), row.names = FALSE)
cat("cells, part 1 extension:", nrow(a2), "\n")
