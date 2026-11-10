# Design of the Monte Carlo study.
# Grid A: the factors of the manuscript's Tables 1 to 6 at slow-decay weights.
#         phi 3, x 3, T {100, 200}, J {50, 100, 200}, m {3, 7}, noise {stated, coded}.
# Grid B: weight profiles fast and near flat at J = 100, m = 7, i.i.d. x.
# Grid C: the design of Wei and Nason (2025), Section 5.1, with J = m as in their Eq. (36).
#         phi 3, x 3, theta 3, T {50, 100, 200}, m {4, 8, 16}, noise variance 0.125, all methods.
# Grid D: robustness to a sign-changing lag profile, outside the model of the rebuilt estimator, at J = 100, m = 7,
#         i.i.d. x, with KN-MIDAS also fitted without the non-negativity constraint.
# Noise: "stated" reads N(0, 0.125), written the same way by Wei and Nason and the manuscript, as a
#        variance, sd = sqrt(0.125). "coded" is sd = 0.1, the value in the authors' earlier code.
# In grids A and B, FNP-MIDAS is the most expensive method, so it runs on the cells with J = 100 and m = 7.
root <- local({ f <- grep("^--file=", commandArgs(FALSE), value = TRUE); if (length(f)) dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", f[1L]), fixed = TRUE), winslash = "/")) else getwd() })
noise <- c(sqrt(0.125), 0.1)
A <- expand.grid(T = c(100L, 200L), J = c(50L, 100L, 200L), m = c(3L, 7L), x = 1:3, phi = 1:3, theta = "slow", sigma = noise, stringsAsFactors = FALSE)
B <- expand.grid(T = c(100L, 200L), J = 100L, m = 7L, x = 1L, phi = 1:3, theta = c("fast", "flat"), sigma = noise, stringsAsFactors = FALSE)
C <- expand.grid(T = c(50L, 100L, 200L), m = c(4L, 8L, 16L), x = 1:3, phi = 1:3, theta = c("fast", "slow", "flat"), sigma = noise[1L], stringsAsFactors = FALSE)
C$J <- C$m
G <- expand.grid(T = c(100L, 200L), J = 100L, m = 7L, x = 1L, phi = 1:3, theta = "signed", sigma = noise, stringsAsFactors = FALSE)
A$grid <- "A"; B$grid <- "B"; C$grid <- "C"; G$grid <- "D"
D <- rbind(A, B, C[, names(A)], G)
D$H <- 20L
D$cell_id <- seq_len(nrow(D))
base <- "oracle|mean|ar1|nl|np|si|krr|kn"
has_fnp <- (D$grid %in% c("A", "B", "D") & D$J == 100L & D$m == 7L) | D$grid == "C"
D$methods <- ifelse(has_fnp, paste0(base, "|fnp"), base)
D$methods[D$grid == "D"] <- paste0(D$methods[D$grid == "D"], "|kns")
D$R <- ifelse(D$grid == "C", 200L, 1000L)
D$R_heavy <- ifelse(D$grid == "C", NA, ifelse(has_fnp, 200L, NA))
write.csv(D[D$grid %in% c("A", "B"), ], file.path(root, "design_AB_26_11_04.csv"), row.names = FALSE)
write.csv(D[D$grid == "C", ], file.path(root, "design_C_26_11_04.csv"), row.names = FALSE)
write.csv(D[D$grid == "D", ], file.path(root, "design_D_26_11_04.csv"), row.names = FALSE)
write.csv(D, file.path(root, "design_26_11_04.csv"), row.names = FALSE)
cat("cells:", nrow(D), " with FNP:", sum(has_fnp), " by grid:", table(D$grid), "\n")
