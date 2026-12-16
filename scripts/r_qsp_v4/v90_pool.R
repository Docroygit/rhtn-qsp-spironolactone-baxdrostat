# ==================================================================================================
# WORKFLOW STEP 9: common pool for the trial simulation, six arms per patient (configuration 8.0, arm set config_v90.R).
#   Rscript --vanilla scripts/r_qsp_v4/v90_pool.R <n sampled> <workers> <tag> [base|all] [SD log aut] [SD log rd]      base = baselines only, no drug arm
# ==================================================================================================

setwd(Sys.getenv("RHTN_ROOT", getwd()))
suppressPackageStartupMessages({ library(rxode2); library(jsonlite); library(parallel) })
source("model/r_qsp_v3/model_v3.R"); source("model/r_qsp_v3/parameters_v3.R")
source("scripts/r_qsp_v3/common.R"); source("model/r_qsp_v4/structure_v4.R")
source("model/r_qsp_v4/harness_v4.R"); source("model/r_qsp_v4/proto_v42.R")
source("model/r_qsp_v4/config_v90.R")

args <- commandArgs(TRUE); N <- if (length(args) > 0) as.integer(args[1]) else 28L; NW <- if (length(args) > 1) as.integer(args[2]) else 14L
TAG <- if (length(args) > 2) args[3] else "test"; SEED <- as.integer(Sys.getenv("V80_SEED", "20261112"))
ARMSEL <- if (length(args) > 3 && args[4] == "base") character(0) else names(V80_ARMS)
if (length(args) > 5) V80_SPREAD[c("aut", "rd")] <- as.numeric(args[5:6])   # pilot runs only: trial spreads of the two disease mechanisms
H <- v4h_init(paste0("v90_pool_", TAG), seed = SEED, cfg_override = V42_CFG, note = sprintf("common virtual population, %d sampled, five arms each, no placebo arm", N))
VP <- v80_sample(N, SEED)
cl <- makeCluster(NW); clusterExport(cl, c("SEED", "ARMSEL"))
invisible(clusterEvalQ(cl, { setwd(Sys.getenv("RHTN_ROOT", getwd()))
  suppressPackageStartupMessages({ library(rxode2); library(jsonlite) })
  source("model/r_qsp_v3/model_v3.R"); source("model/r_qsp_v3/parameters_v3.R"); source("scripts/r_qsp_v3/common.R"); source("model/r_qsp_v4/structure_v4.R")
  source("model/r_qsp_v4/harness_v4.R"); source("model/r_qsp_v4/proto_v42.R"); source("model/r_qsp_v4/config_v90.R")
  HW <- list(cfg = .v4h_merge(v4h_cfg(), V42_CFG)); AW <- v4h_anchors(HW); hvW <- v50_healthy(HW, AW, V50_TH); NULL }))
t0 <- proc.time()[["elapsed"]]
RES <- parLapplyLB(cl, split(VP, VP$id), function(v) tryCatch(v80_sim(v, HW, hvW, SEED, ARMSEL), error = function(e) NULL)); stopCluster(cl)
el <- proc.time()[["elapsed"]] - t0; ok <- Filter(Negate(is.null), RES)
BASE <- merge(do.call(rbind, lapply(ok, `[[`, "base")), VP, by = "id"); ARMS <- do.call(rbind, Filter(Negate(is.null), lapply(ok, `[[`, "arms")))
if (is.null(ARMS)) ARMS <- data.frame()
v4h_save(H, BASE, "pool_baseline.csv"); if (nrow(ARMS)) v4h_save(H, ARMS, "pool_arms.csv")
cat(sprintf("\npool %s: %d sampled, %d built, %d arm rows, %.0f s\n", TAG, N, nrow(BASE), nrow(ARMS), el))
cat(sprintf("  whole population: systolic %.1f (SD %.1f) / %.1f | K %.2f (SD %.2f) | aldosterone median %.0f [%.0f-%.0f] | renin median %.1f mU/L [%.1f-%.1f] | eGFR %.1f (SD %.1f) | Na %.1f\n",
  mean(BASE$SBP0), sd(BASE$SBP0), mean(BASE$DBP0), mean(BASE$K0), sd(BASE$K0), median(BASE$aldo0), quantile(BASE$aldo0, .25), quantile(BASE$aldo0, .75), median(BASE$renin0),
  quantile(BASE$renin0, .25), quantile(BASE$renin0, .75), mean(BASE$eGFR0), sd(BASE$eGFR0), mean(BASE$Na0)))
v4h_finish(H, list(tag = TAG, n_sampled = N, n_built = nrow(BASE), elapsed_s = el))
cat("\ndone\n")
