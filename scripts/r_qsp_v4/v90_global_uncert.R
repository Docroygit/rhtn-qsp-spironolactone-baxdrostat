# ==================================================================================================
# GLOBAL SENSITIVITY (plan 4.2) AND UNCERTAINTY (plan 4.3), configuration 8.0, common patient, week 12. Written 13 Nov 2026.
# A. UNCERTAINTY. The 11 identified and calibrated values are drawn from a lognormal with the covariance given by the information matrix of
#    v90_ident_local.R (so each draw is as compatible with the source data as their standard errors allow), 300 draws, predictions repeated.
#    DEVIATION FROM THE PLAN, stated: the plan named a full parametric bootstrap (re-identify and re-fit at every draw, about 30 h of computing);
#    this is its linear approximation. Assumed values are NOT varied here; they are in B and in the robustness runs.
# B. GLOBAL SENSITIVITY over all 21 values at once. Ranges: identified and calibrated, 2 relative SD either side (log scale); assumed and patient
#    values, the ranges below. Morris screening (20 trajectories, 4 levels) and partial rank correlation on a Latin hypercube of 600.
#    Note: share (f) and rise are varied independently here, although potassium in BrigHTN ties them together; see the robustness runs.
#   Rscript --vanilla scripts/r_qsp_v4/v90_global_uncert.R [workers]
# ==================================================================================================
setwd(Sys.getenv("RHTN_ROOT", getwd()))
suppressPackageStartupMessages({ library(rxode2); library(jsonlite); library(parallel) })
source("model/r_qsp_v3/model_v3.R"); source("model/r_qsp_v3/parameters_v3.R"); source("scripts/r_qsp_v3/common.R"); source("model/r_qsp_v4/structure_v4.R")
source("model/r_qsp_v4/harness_v4.R"); source("model/r_qsp_v4/proto_v42.R"); source("model/r_qsp_v4/config_v80.R"); source("model/r_qsp_v4/sa_v90.R")
args <- commandArgs(TRUE); NW <- if (length(args)) as.integer(args[1]) else 8L
H <- v4h_init("v90_global_uncert", seed = 20261113, cfg_override = V42_CFG, note = "uncertainty and global sensitivity, configuration 8.0"); cl <- sa_cluster(NW); set.seed(20261113)
ir <- fromJSON("reports/r_qsp_v4/v90_ident_local_pointer.json")$run; CV <- read.csv(file.path(ir, "covariance_log_11.csv"), check.names = FALSE); ID <- CV$name; C <- as.matrix(CV[, -1]); sdl <- sqrt(diag(C)); names(sdl) <- ID
P0 <- SA_P0
zf <- function(o) c(sp25.S = o[["sp25.S"]], sp50.S = o[["sp50.S"]], bx1.S = o[["bx1.S"]], bx2.S = o[["bx2.S"]], sp50.K = o[["sp50.K"]], bx2.K = o[["bx2.K"]], sp25.K = o[["sp25.K"]], bx1.K = o[["bx1.K"]],
  dS.high = o[["bx2.S"]] - o[["sp50.S"]], dS.low = o[["bx1.S"]] - o[["sp25.S"]], dK.high = o[["bx2.K"]] - o[["sp50.K"]], step.sp = o[["sp50.S"]] - o[["sp25.S"]], step.bx = o[["bx2.S"]] - o[["bx1.S"]])
ZN <- names(zf(setNames(rep(0, 14), SA_ONAMES)))
run <- function(PL) { O <- sa_map(cl, PL, "out"); U <- t(sapply(O, function(o) if (is.null(o) || anyNA(o)) rep(NA, 13) else zf(o))); colnames(U) <- ZN; U }

cat("\n=== A. UNCERTAINTY from the data that set the 11 values (300 draws; median and 95% interval) ===\n"); NA_ <- 300; Lc <- chol(C); Z <- matrix(rnorm(NA_*length(ID)), NA_) %*% Lc; colnames(Z) <- ID
PLa <- lapply(seq_len(NA_), function(i) { p <- P0; p[ID] <- P0[ID]*exp(Z[i, ]); p }); Ua <- run(PLa); okA <- complete.cases(Ua)
cat(sprintf("  draws completed: %d of %d\n", sum(okA), NA_)); QA <- t(apply(Ua[okA, ], 2, quantile, c(.5, .025, .975)))
lab <- c("spironolactone 25 mg, systolic", "spironolactone 50 mg, systolic", "baxdrostat 1 mg, systolic", "baxdrostat 2 mg, systolic", "spironolactone 50 mg, potassium", "baxdrostat 2 mg, potassium", "spironolactone 25 mg, potassium",
  "baxdrostat 1 mg, potassium", "baxdrostat 2 mg minus spironolactone 50 mg, systolic", "baxdrostat 1 mg minus spironolactone 25 mg, systolic", "baxdrostat 2 mg minus spironolactone 50 mg, potassium", "dose step spironolactone", "dose step baxdrostat")
for (k in seq_along(lab)) cat(sprintf("  %-55s %+7.2f [%+.2f, %+.2f]\n", lab[k], QA[k, 1], QA[k, 2], QA[k, 3]))
cat(sprintf("  share of draws in which baxdrostat 2 mg is within 4.4 mmHg of spironolactone 50 mg: %.0f%%; lowers more: %.0f%%\n", 100*mean(Ua[okA, "dS.high"] < 4.4), 100*mean(Ua[okA, "dS.high"] < 0)))
v4h_save(H, data.frame(draw = seq_len(NA_), exp(Z), Ua, check.names = FALSE), "uncertainty_draws.csv"); v4h_save(H, data.frame(output = lab, median = QA[, 1], lo = QA[, 2], hi = QA[, 3]), "uncertainty_intervals.csv")

RNG <- rbind(t(sapply(ID, function(n) P0[[n]]*exp(c(-2, 2)*sdl[[n]]))), rise = c(1.25, 3.0), half = c(6, 24), kvp = P0[["kvp"]]*c(0.7, 1.3), fbb = c(0.2, 0.6), na = c(80, 250), kin = c(40, 110), neph = c(0.7, 1.4),
             ukm = c(0.6, 1.6), exs = c(0.55, 1.8), exb = c(0.55, 1.8)); PN <- rownames(RNG); K <- length(PN); tr <- function(u) setNames(exp(log(RNG[, 1]) + u*(log(RNG[, 2]) - log(RNG[, 1]))), PN)
cat("\n=== B1. MORRIS SCREENING (20 trajectories; mu* = mean absolute effect of moving a value across two thirds of its range) ===\n"); R <- 20; dl <- 2/3; PLm <- list(); IDX <- list()
for (r in seq_len(R)) { u <- sample(c(0, 1/3), K, replace = TRUE); ord <- sample(K); PLm[[length(PLm) + 1]] <- tr(u)
  for (j in ord) { u[j] <- u[j] + dl; PLm[[length(PLm) + 1]] <- tr(u); IDX[[length(IDX) + 1]] <- c(r = r, par = j, from = length(PLm) - 1, to = length(PLm)) } }
Um <- run(PLm); IDX <- do.call(rbind, IDX); EE <- (Um[IDX[, "to"], ] - Um[IDX[, "from"], ]); OUTS <- c("sp50.S", "bx2.S", "dS.high", "dS.low", "sp50.K", "bx2.K", "dK.high"); oc <- match(OUTS, ZN)
MU <- sapply(oc, function(c) tapply(abs(EE[, c]), factor(IDX[, "par"], levels = seq_len(K)), mean, na.rm = TRUE)); SG <- sapply(oc, function(c) tapply(EE[, c], factor(IDX[, "par"], levels = seq_len(K)), sd, na.rm = TRUE))
dimnames(MU) <- dimnames(SG) <- list(PN, OUTS); print(round(MU, 2)); v4h_save(H, data.frame(value = PN, lo = RNG[, 1], hi = RNG[, 2], mu = MU, sigma = SG, check.names = FALSE), "morris.csv")

cat("\n=== B2. PARTIAL RANK CORRELATION (Latin hypercube, 600) ===\n"); NL <- 600; Uh <- sapply(seq_len(K), function(j) (sample(NL) - runif(NL))/NL); colnames(Uh) <- PN
PLh <- lapply(seq_len(NL), function(i) tr(Uh[i, ])); Ul <- run(PLh); okL <- complete.cases(Ul); cat(sprintf("  runs completed: %d of %d\n", sum(okL), NL))
X <- apply(Uh[okL, ], 2, rank); prcc <- function(y) { y <- rank(y); sapply(seq_len(K), function(j) cor(resid(lm(X[, j] ~ X[, -j])), resid(lm(y ~ X[, -j])))) }
PR <- sapply(oc, function(c) prcc(Ul[okL, c])); dimnames(PR) <- list(PN, OUTS); print(round(PR, 2))
QL <- t(apply(Ul[okL, oc], 2, quantile, c(.5, .025, .975))); cat("  spread of the outputs over the whole hypercube (median, 2.5%, 97.5%):\n"); print(round(QL, 2))
v4h_save(H, data.frame(value = PN, PR, check.names = FALSE), "prcc.csv"); v4h_save(H, data.frame(Uh, Ul, check.names = FALSE), "lhs_runs.csv"); stopCluster(cl)
v4h_finish(H, list(uncertainty = lapply(setNames(seq_along(lab), lab), function(k) as.list(QA[k, ])), completed = c(uncertainty = sum(okA), lhs = sum(okL))))
cat("\ndone\n")
