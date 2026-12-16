# ==================================================================================================
# UNCERTAINTY OF THE TRAJECTORY (added 13 Nov 2026, after the main results, for the figures only).
# The 300 parameter sets of v90_global_uncert.R are read back from its saved file (no new draw) and the common patient is simulated
# again on the four fixed regimens, recording the change of systolic pressure and of potassium at weeks 4, 6, 8 and 12.
# Check built in: the week-12 values must equal those saved by v90_global_uncert.R.
# Nothing is fitted and no parameter is changed. Output: uncertainty_trajectory_draws.csv, uncertainty_trajectory_intervals.csv
#   Rscript --vanilla scripts/r_qsp_v4/v90_uncert_trajectory.R [workers]
# ==================================================================================================
setwd(Sys.getenv("RHTN_ROOT", getwd()))
suppressPackageStartupMessages({ library(rxode2); library(jsonlite); library(parallel) })
source("model/r_qsp_v3/model_v3.R"); source("model/r_qsp_v3/parameters_v3.R"); source("scripts/r_qsp_v3/common.R"); source("model/r_qsp_v4/structure_v4.R")
source("model/r_qsp_v4/harness_v4.R"); source("model/r_qsp_v4/proto_v42.R"); source("model/r_qsp_v4/config_v80.R"); source("model/r_qsp_v4/sa_v90.R")
args <- commandArgs(TRUE); NW <- if (length(args)) as.integer(args[1]) else 8L
H <- v4h_init("v90_uncert_trajectory", seed = 20261113, cfg_override = V42_CFG, note = "uncertainty of the trajectory: the saved 300 parameter sets, weeks 4, 6, 8, 12")
cl <- sa_cluster(NW)
ur <- fromJSON("reports/r_qsp_v4/v90_global_uncert_pointer.json")$run; DR <- read.csv(file.path(ur, "uncertainty_draws.csv"), check.names = FALSE)
ID <- c(SA_ID, SA_CAL); stopifnot(all(ID %in% names(DR))); P0 <- SA_P0
PL <- lapply(seq_len(nrow(DR)), function(i) { p <- P0; p[ID] <- P0[ID]*as.numeric(DR[i, ID]); p })
traj <- function(p) tryCatch({ sa_set(p); th <- p[SA_ID]; hv <- v50_healthy(HW, AW, th)
  B <- sa_patient(HW, th, hv, SA_PAT[["sbp"]], SA_PAT[["pp"]], SA_PAT[["bb"]], p[["na"]], p[["kin"]], p[["neph"]], p[["ukm"]]); if (is.null(B)) return(NULL)
  ARM <- list(sp25 = list("spiro", 25, sa_sp(p)), sp50 = list("spiro", 50, sa_sp(p)), bx1 = list("bax", 1, sa_bx(p)), bx2 = list("bax", 2, sa_bx(p))); o <- c()
  for (a in names(ARM)) for (d in c(28, 42, 56, 84)) { r <- sa_arm(HW, B, ARM[[a]][[1]], ARM[[a]][[2]], d, ARM[[a]][[3]])
    o[[paste0(a, ".w", d/7, ".S")]] <- r[["S"]]; o[[paste0(a, ".w", d/7, ".K")]] <- r[["K"]] }
  o }, error = function(e) NULL)
environment(traj) <- globalenv()
t0 <- Sys.time(); O <- parLapplyLB(cl, PL, traj); stopCluster(cl); ok <- !sapply(O, is.null)
cat(sprintf("parameter sets completed: %d of %d in %.1f min\n", sum(ok), length(PL), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
nm <- names(O[[which(ok)[1]]]); U <- t(sapply(O, function(o) if (is.null(o)) rep(NA_real_, length(nm)) else unlist(o)[nm])); colnames(U) <- nm
chk <- sapply(c("sp25", "sp50", "bx1", "bx2"), function(a) max(abs(U[, paste0(a, ".w12.S")] - DR[[paste0(a, ".S")]]), na.rm = TRUE))
cat("largest difference of the week-12 systolic change from the saved uncertainty draws, by regimen:\n"); print(signif(chk, 3))
# differences between the drugs at every week
for (w in c(4, 6, 8, 12)) { U <- cbind(U, U[, sprintf("bx2.w%d.S", w)] - U[, sprintf("sp50.w%d.S", w)], U[, sprintf("bx1.w%d.S", w)] - U[, sprintf("sp25.w%d.S", w)])
  colnames(U)[ncol(U) - 1:0] <- sprintf(c("dhigh.w%d.S", "dlow.w%d.S"), w) }
okc <- complete.cases(U); Q <- t(apply(U[okc, ], 2, quantile, c(.5, .025, .975)))
INT <- data.frame(output = rownames(Q), regimen = sub("\\..*", "", rownames(Q)), week = as.integer(sub(".*\\.w([0-9]+)\\..*", "\\1", rownames(Q))), quantity = sub(".*\\.", "", rownames(Q)),
                  median = Q[, 1], lo = Q[, 2], hi = Q[, 3], row.names = NULL)
print(format(INT[INT$quantity == "S", ], digits = 3), row.names = FALSE)
v4h_save(H, data.frame(draw = seq_len(nrow(U)), U, check.names = FALSE), "uncertainty_trajectory_draws.csv"); v4h_save(H, INT, "uncertainty_trajectory_intervals.csv")
v4h_finish(H, list(completed = sum(okc), week12_check_max_abs_diff = as.list(chk)))
cat("\ndone\n")
