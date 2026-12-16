# ==================================================================================================
# WORKFLOW STEPS 5b AND 5c REPEATED AT CONFIGURATION 8.0 (disease model re-identified at the calibrated
# non-aldosterone share). No study drug anywhere. Original header follows.
# WORKFLOW STEP 5c: THE BASELINE TEST. The disease model (5.0 candidate, identified only on Pimenta 2009,
# Young 1983 and Hannon 2017) predicts the baseline of the trial populations. Per patient only systolic
# pressure and pulse pressure are set (option B). Aldosterone, renin, potassium, sodium, eGFR and
# creatinine are predictions and are compared with what each trial reports at baseline.
# Also: the healthy person (sanity of the salt response) and the patient with the background drugs
# removed. No study drug and no amiloride anywhere.
#
#   Rscript --vanilla scripts/r_qsp_v4/v80_drugfree_tests.R
# ==================================================================================================

setwd(Sys.getenv("RHTN_ROOT", getwd()))
suppressPackageStartupMessages({ library(rxode2); library(jsonlite) })
source("model/r_qsp_v3/model_v3.R"); source("model/r_qsp_v3/parameters_v3.R")
source("scripts/r_qsp_v3/common.R"); source("model/r_qsp_v4/structure_v4.R")
source("model/r_qsp_v4/harness_v4.R"); source("model/r_qsp_v4/proto_v42.R")
source("model/r_qsp_v4/config_v80.R")

H <- v4h_init("v80_drugfree_tests", seed = 20261111, cfg_override = V42_CFG, note = "configuration 8.0: drug-free tests and predicted baselines repeated at the calibrated share")
A <- v4h_anchors(H); TH <- V50_TH; hv <- v50_healthy(H, A, TH)
cat(sprintf("\ndisease model at configuration 8.0, re-identified at the calibrated share: %s | eA %.3f\n", paste(sprintf("%s %.3g", names(TH), TH), collapse = ", "), max(0, hv$eA)))

TR <- list(
  `PATHWAY-2 (no beta-blocker at baseline)` = list(SBP = 147.6, PP = 63.4, diet = V50_DIET$uk, bb = V50_BB[["pathway2"]],
     obs = "aldosterone 250-262 (immunoassay) | renin 34 mU/L (IQR 14-77) | K 4.1 (SD 0.5) | eGFR 91.6 | creatinine 0.96 mg/dL"),
  `Bax24 (beta-blocker 45%)` = list(SBP = 140.5, PP = 60.8, diet = V50_DIET$uk, bb = V50_BB[["bax24"]],
     obs = "aldosterone 211 (IQR 144-366, LC-MS/MS) | renin activity 1.2 ng/mL/h (0.7-3.5) = 0.53 of normal (0.31-1.54) | K 4.14 (0.42) | Na 140.2 (2.6) | eGFR 86.3 (18.1)"),
  `BaxHTN (beta-blocker 34%)` = list(SBP = 149.1, PP = 63.3, diet = V50_DIET$uk, bb = V50_BB[["baxhtn"]], obs = "eGFR 85 | K eligible 3.5 to <5.0"),
  `Pimenta cohort (beta-blocker as the clinic, 71%)` = list(SBP = 145.8, PP = 61.9, diet = V50_DIET$base, bb = V50_BB[["uab"]],
     obs = "aldosterone 283 (same assay as the clinic: x1.36 the model scale) | renin activity 1.1 | K 3.8 (0.4) | creatinine 1.0"))
OUT <- list(); PR0 <- 2.8
cat(sprintf("\n  %-48s | %5s %6s %7s %6s %6s %6s %6s | %s\n", "population (pressure set, rest predicted)", "K", "aldo", "renin", "x norm", "Na", "eGFR", "creat", "observed at baseline"))
for (nm in names(TR)) { x <- TR[[nm]]; B <- v50_patient(H, TH, hv, SBP = x$SBP, PP = x$PP, diet = x$diet, PR0 = PR0, bb = x$bb)
  if (is.null(B)) { cat(sprintf("  %-48s | build failed\n", nm)); next }; PR0 <- B$PR; b <- v50_row(B$b$last); OUT[[nm]] <- c(as.list(b), PR = B$PR); TR[[nm]]$B <- B
  cat(sprintf("  %-48s | %5.2f %6.0f %7.1f %6.2f %6.1f %6.1f %6.2f | %s\n", nm, b[["K"]], b[["aldo"]], b[["renin"]], b[["renin"]]/hv$renin0, b[["Na"]], b[["GFR"]],
              b[["creat"]], x$obs)) }
B <- TR[[1]]$B; b <- v50_row(B$b$last)
cat(sprintf("\n  PATHWAY-2 patient, more detail: %.1f/%.1f | output %.2f L/min | blood %.2f L, tissue fluid %.2f L (healthy %.2f / %.2f) | AT1 signal %.2f of normal | PR %.3f\n",
            b[["SBP"]], b[["DBP"]], b[["CO"]], b[["BV"]], b[["ISF"]], hv$N$b$last$blood_volume_L, hv$N$b$last$extracellular_fluid_volume, b[["AT1"]], B$PR))
# background drugs removed (what the patient would be untreated)
off <- v50_row(v42_step(H, B, c(pct_target_inhibition_ACEi = 0, CCB_effect_on_preafferent_resistance = 1, CCB_effect_on_afferent_resistance = 1,
                               HCTZ_effect_on_DT_Na_reabs = 1), days = 300))
cat(sprintf("  the same patient with the three background drugs removed: %.1f/%.1f | K %.2f | aldosterone %.0f | renin %.1f mU/L = %.2f of normal (untreated hypertension in PATHWAY-1: median 11 mU/L)\n",
            off[["SBP"]], off[["DBP"]], off[["K"]], off[["aldo"]], off[["renin"]], off[["renin"]]/hv$renin0))
OUT[["PATHWAY-2 untreated"]] <- as.list(off)
# healthy person: salt response
N <- hv$N; n0 <- v50_row(N$b$last)
lo <- v50_row(v42_step(H, N, c(Na_intake_rate = 50/1440), days = 60)); hi <- v50_row(v42_step(H, N, c(Na_intake_rate = 250/1440), days = 60))
cat(sprintf("\n  HEALTHY person: %.1f/%.1f, K %.2f, aldosterone %.0f, renin %.1f mU/L, eGFR %.1f\n", n0[["SBP"]], n0[["DBP"]], n0[["K"]], n0[["aldo"]], n0[["renin"]], n0[["GFR"]]))
cat(sprintf("  healthy, sodium 50 -> 250 mmol/day: pressure %+.1f/%+.1f | renin x%.2f | aldosterone x%.2f | K %+.2f | weight %+.2f kg\n", hi[["SBP"]] - lo[["SBP"]],
            hi[["DBP"]] - lo[["DBP"]], hi[["renin"]]/lo[["renin"]], hi[["aldo"]]/lo[["aldo"]], hi[["K"]] - lo[["K"]], (hi[["BV"]] + hi[["ISF"]]) - (lo[["BV"]] + lo[["ISF"]])))
OUT[["healthy salt"]] <- list(dS = hi[["SBP"]] - lo[["SBP"]], dD = hi[["DBP"]] - lo[["DBP"]], renin_x = hi[["renin"]]/lo[["renin"]], aldo_x = hi[["aldo"]]/lo[["aldo"]])
cat("\n=== IDENTIFICATION TARGETS AND UNFITTED DRUG-FREE TESTS ===\n"); E <- v50_eval(H, A, TH); v50_show(E)
AM <- v50_amil(H, TH, hv); cat(sprintf("  amiloride at systolic -10.3 (not a study drug): K %+.2f (+0.48) | diastolic %+.1f (-3.9) | eGFR %+.1f (-6.5) | Na %+.2f (-1.7, identification datum)\n", AM$K, AM$DBP, AM$GFR, AM$Na))
v4h_finish(H, list(theta = as.list(TH), predictions = OUT, residuals = as.list(E$r), measures = as.list(E$m), amiloride = AM))
cat("\ndone\n")
