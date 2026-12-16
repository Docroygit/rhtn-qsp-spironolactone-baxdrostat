# ==================================================================================================
# IDENTIFIABILITY (plan 4.5) AND LOCAL SENSITIVITY (plan 4.1), configuration 8.0. Written 13 Nov 2026.
# A. Sensitivity matrix J of the 17 standardised residuals to the log of the 11 identified and calibrated values (central differences, 5%).
#    Rank (local structural identifiability), Fisher information J-transpose J, eigenvalues, condition number, relative SD and correlation of
#    the values, collinearity index. Also for the 8 drug-free values alone against their 8 observations.
# B. Local sensitivity of the week-12 predictions in the common patient: every value moved by 10% down and up, one at a time, nothing re-fitted.
#    Normalised coefficient = percent change of the output per percent change of the value.
#   Rscript --vanilla scripts/r_qsp_v4/v90_ident_local.R [workers]
# ==================================================================================================
setwd(Sys.getenv("RHTN_ROOT", getwd()))
suppressPackageStartupMessages({ library(rxode2); library(jsonlite); library(parallel) })
source("model/r_qsp_v3/model_v3.R"); source("model/r_qsp_v3/parameters_v3.R"); source("scripts/r_qsp_v3/common.R"); source("model/r_qsp_v4/structure_v4.R")
source("model/r_qsp_v4/harness_v4.R"); source("model/r_qsp_v4/proto_v42.R"); source("model/r_qsp_v4/config_v80.R"); source("model/r_qsp_v4/sa_v90.R")
args <- commandArgs(TRUE); NW <- if (length(args)) as.integer(args[1]) else 8L
H <- v4h_init("v90_ident_local", seed = 20261113, cfg_override = V42_CFG, note = "identifiability and local sensitivity, configuration 8.0"); cl <- sa_cluster(NW)
P0 <- SA_P0; ID <- c(SA_ID, SA_CAL); h <- 0.05
PL <- c(list(P0), unlist(lapply(ID, function(n) lapply(c(-1, 1), function(s) { p <- P0; p[[n]] <- P0[[n]]*exp(s*h); p })), recursive = FALSE)); R <- sa_map(cl, PL, "resid")
r0 <- R[[1]]; J <- sapply(seq_along(ID), function(k) (R[[2*k + 1]] - R[[2*k]])/(2*h)); dimnames(J) <- list(SA_RNAMES, ID)
cat("\n=== A. IDENTIFIABILITY ===\nresiduals at the solution (in SD): ", paste(sprintf("%+.2f", r0), collapse = " "), "\n\nsensitivity matrix (residual SD per unit log-value)\n"); print(round(J, 2))
ident <- function(J, lab) { sv <- svd(J)$d; F <- t(J) %*% J; ev <- eigen(F, symmetric = TRUE); C <- solve(F); se <- sqrt(diag(C)); cr <- C/outer(se, se); Jn <- sweep(J, 2, sqrt(colSums(J^2)), "/")
  ci <- 1/sqrt(min(eigen(t(Jn) %*% Jn, symmetric = TRUE)$values))
  cat(sprintf("\n-- %s: %d observations, %d values, rank %d (tolerance 1e-8 of the largest singular value)\n", lab, nrow(J), ncol(J), sum(sv > 1e-8*sv[1])))
  cat("   eigenvalues of the information matrix: ", paste(signif(ev$values, 3), collapse = "  "), sprintf("\n   condition number %.3g | collinearity index %.1f (above 10 to 15 = poorly separable)\n", ev$values[1]/min(ev$values), ci))
  cat("   relative SD of each value (%): ", paste(sprintf("%s %.0f", colnames(J), 100*se), collapse = ", "), "\n   direction least determined (eigenvector of the smallest eigenvalue): ",
      paste(sprintf("%s %+.2f", colnames(J), ev$vectors[, ncol(J)]), collapse = ", "), "\n   correlations above 0.8 in size: ")
  w <- which(abs(cr) > 0.8 & upper.tri(cr), arr.ind = TRUE); cat(if (nrow(w)) paste(sprintf("%s-%s %+.2f", colnames(J)[w[, 1]], colnames(J)[w[, 2]], cr[w]), collapse = ", ") else "none", "\n")
  list(singular = sv, eigenvalues = ev$values, eigenvectors = ev$vectors, rel_sd = se, correlation = cr, collinearity = ci, covariance = C) }
I11 <- ident(J, "all 11 values, 17 observations"); I8 <- ident(J[1:8, SA_ID], "8 drug-free values, their 8 observations")
mdf <- function(M) data.frame(name = rownames(M), M, check.names = FALSE); dimnames(I11$correlation) <- dimnames(I11$covariance) <- list(ID, ID)
v4h_save(H, mdf(J), "sensitivity_matrix.csv"); v4h_save(H, mdf(I11$correlation), "correlation_11.csv"); v4h_save(H, mdf(I11$covariance), "covariance_log_11.csv")
v4h_save(H, data.frame(value = ID, rel_sd_pct = 100*I11$rel_sd), "relative_sd_11.csv"); v4h_save(H, data.frame(eigenvalue = I11$eigenvalues, I11$eigenvectors), "eigen_11.csv")

cat("\n=== B. LOCAL SENSITIVITY, common patient, week 12 (percent change of output per percent change of value; mean of the 10% down and up steps) ===\n")
PN <- names(P0); PL2 <- c(list(P0), unlist(lapply(PN, function(n) lapply(c(0.9, 1.1), function(s) { p <- P0; p[[n]] <- P0[[n]]*s; p })), recursive = FALSE)); O <- sa_map(cl, PL2, "out"); stopCluster(cl)
o0 <- O[[1]]; dz <- function(o) c(o[c("sp50.S", "bx2.S", "sp50.K", "bx2.K", "sp25.S", "bx1.S")], dS = o[["bx2.S"]] - o[["sp50.S"]], dK = o[["bx2.K"]] - o[["sp50.K"]]); z0 <- dz(o0)
cat(sprintf("base: sp50 %+.2f mmHg, K %+.3f | bx2 %+.2f, K %+.3f | sp25 %+.2f | bx1 %+.2f | bx2 minus sp50: %+.3f mmHg, K %+.3f\n", z0[1], z0[3], z0[2], z0[4], z0[5], z0[6], z0[7], z0[8]))
S <- t(sapply(seq_along(PN), function(k) { lo <- O[[2*k]]; hi <- O[[2*k + 1]]; if (is.null(lo) || is.null(hi) || anyNA(c(lo, hi))) return(rep(NA, 8)); a <- dz(lo); b <- dz(hi)
  c(((b - a)/0.2/z0)[1:6], (b - a)[7:8]/0.2) })); dimnames(S) <- list(PN, c("sp50 systolic", "bx2 systolic", "sp50 K", "bx2 K", "sp25 systolic", "bx1 systolic", "difference mmHg per 100%", "difference K per 100%"))
cls <- c(rep("identified", 8), rep("calibrated", 3), "assumed", "assumed", "identified (amiloride sodium)", "assumed", rep("patient", 4), "patient", "patient"); print(data.frame(class = cls, round(S, 2), check.names = FALSE))
v4h_save(H, data.frame(value = PN, class = cls, S, check.names = FALSE), "local_sensitivity.csv")
v4h_finish(H, list(rank11 = sum(I11$singular > 1e-8*I11$singular[1]), condition11 = I11$eigenvalues[1]/min(I11$eigenvalues), condition8 = I8$eigenvalues[1]/min(I8$eigenvalues), collinearity11 = I11$collinearity,
                   rel_sd = setNames(as.list(100*I11$rel_sd), ID), base = as.list(z0)))
cat("\ndone\n")
