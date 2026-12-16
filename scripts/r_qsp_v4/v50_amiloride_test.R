# ==================================================================================================
# WORKFLOW STEP 5d: the disease model tested with a pharmacological probe that is NOT a study drug.
# Amiloride blocks the collecting-duct sodium channel directly. PATHWAY-2 run-out, 143 patients, week 6,
# against the placebo period of the same patients (Williams 2018, Appendix Table 3):
#   systolic -10.3, diastolic -3.9, potassium +0.48, eGFR -6.5, serum sodium -1.7.
# The disease model (5.0 candidate) was identified without any of these numbers. The block is chosen to
# give the observed potassium change; everything else is a prediction.
#
#   Rscript --vanilla scripts/r_qsp_v4/v50_amiloride_test.R
# ==================================================================================================

setwd(Sys.getenv("RHTN_ROOT", getwd()))
suppressPackageStartupMessages({ library(rxode2); library(jsonlite) })
source("model/r_qsp_v3/model_v3.R"); source("model/r_qsp_v3/parameters_v3.R")
source("scripts/r_qsp_v3/common.R"); source("model/r_qsp_v4/structure_v4.R")
source("model/r_qsp_v4/harness_v4.R"); source("model/r_qsp_v4/proto_v42.R")
source("model/r_qsp_v4/config_v50.R")

H <- v4h_init("v50_amiloride_test", seed = 20261111, cfg_override = V42_CFG, note = "disease model 5.0 against amiloride (not a study drug), nothing fitted")
A <- v4h_anchors(H); TH <- V50_TH; hv <- v50_healthy(H, A, TH)
B <- v50_patient(H, TH, hv, SBP = 147.6, PP = 63.4, diet = V50_DIET$uk, PR0 = 3.1, bb = V50_BB[["pathway2"]]); b0 <- v50_row(B$b$last)
run <- function(am, days = 42) v50_row(v42_step(H, B, c(AMIL_cd = am), days = days))
g <- as.data.frame(do.call(rbind, lapply(seq(0.95, 0.15, by = -0.05), function(am) c(block = am, run(am) - b0, renin_x = unname(run(am)[["renin"]]/b0[["renin"]]),
                                                                                     aldo_x = unname(run(am)[["aldo"]]/b0[["aldo"]])))))
at <- function(col, x = -10.3) approx(g$SBP, g[[col]], xout = x)$y    # block chosen to give the observed SYSTOLIC change
T3 <- read.csv("model/r_qsp_v4/obs/pathway2_mechanisms_appendix_table3.csv", comment.char = "#")
ob <- function(v) { r <- T3[T3$panel == "6wk_abs" & T3$variable == v, ]; d <- r$amiloride - r$placebo
  h <- sqrt(((r$amiloride_hi - r$amiloride_lo)/2)^2 + ((r$placebo_hi - r$placebo_lo)/2)^2); c(d = d, lo = d - h, hi = d + h) }
cat(sprintf("\nPATHWAY-2 patient (predicted baseline): %.1f/%.1f, K %.2f, aldosterone %.0f, renin %.1f mU/L, eGFR %.1f\n", b0[["SBP"]], b0[["DBP"]], b0[["K"]], b0[["aldo"]],
            b0[["renin"]], b0[["GFR"]]))
cat(sprintf("collecting-duct reabsorption needed for systolic -10.3: %.3f of normal
", at("block")))
cat("\n  not fitted          |    model | observed against placebo (95% CI)\n"); RES <- list()
for (v in list(c("DBP", "DBP"), c("eGFR", "GFR"), c("Na", "Na"), c("K", "K"))) { o <- ob(v[1]); m <- at(v[2]); RES[[v[1]]] <- list(model = m, obs = as.list(o), inside = isTRUE(m >= o[["lo"]] && m <= o[["hi"]]))
  cat(sprintf("  %-19s | %+8.2f | %+6.1f [%+.1f, %+.1f]  %s\n", v[1], m, o[["d"]], o[["lo"]], o[["hi"]], if (RES[[v[1]]]$inside) "inside" else "OUTSIDE")) }
cat("  systolic -10.3 is set by the choice of block. Potassium: the model has no link from channel block to potassium secretion, so that row is NOT a test of the disease model.
")
cat(sprintf("\n  also predicted at that block: renin x%.2f, aldosterone x%.2f, fluid %+.2f L (blood %+.1f%%), cardiac output %+.1f%%, resistance %+.1f%%, mean pressure %+.1f\n",
            at("renin_x"), at("aldo_x"), at("BV") + at("ISF"), 100*at("BV")/b0[["BV"]], 100*at("CO")/b0[["CO"]], 100*at("SVR")/b0[["SVR"]], at("MAP")))
cat("  sweep: ", paste(sprintf("%.2f: %+.1f/%+.1f K%+.2f", g$block, g$SBP, g$DBP, g$K), collapse = " | "), "\n")
v4h_finish(H, list(theta = as.list(TH), sweep = g, at_obs_dK = RES, renin_x = at("renin_x"), aldo_x = at("aldo_x")))
cat("\ndone\n")
