# ==================================================================================================
# STEP 9 (trial simulation) arm set on configuration 8.0. The model is unchanged; only the list of arms differs.
# Plan: docs/CTS_PLAN_STEP9.md. No placebo arm. The titration arms raise the dose in EVERY patient at week 4; who would actually
# have been titrated is decided per patient at analysis time, taking the fixed low-dose arm for those not titrated.
# ==================================================================================================
source("model/r_qsp_v4/config_v80.R")
V80_ARMS <- list(sp25 = list(agent = "spiro", sched = data.frame(day = 0, dose = 25)), sp50 = list(agent = "spiro", sched = data.frame(day = 0, dose = 50)),
                 bx1 = list(agent = "bax", sched = data.frame(day = 0, dose = 1)), bx2 = list(agent = "bax", sched = data.frame(day = 0, dose = 2)),
                 sp25t50 = list(agent = "spiro", sched = data.frame(day = c(0, 28), dose = c(25, 50))),
                 bx1t2 = list(agent = "bax", sched = data.frame(day = c(0, 28), dose = c(1, 2))))
cat("config_v90 loaded: step 9 arms", paste(names(V80_ARMS), collapse = ", "), "\n")
