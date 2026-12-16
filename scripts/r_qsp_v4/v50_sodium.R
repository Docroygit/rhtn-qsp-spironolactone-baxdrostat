# ==================================================================================================
# WORKFLOW STEP 5e: the volume drive to vasopressin [V5-3], one parameter.
# Identified from amiloride (not a study drug): serum sodium -1.7 against placebo at the block that lowers
# systolic pressure by 10.3 (Williams 2018, Appendix Table 3). Then checked: does switching the term on
# disturb what the disease model was identified on (salt study, adrenalectomy)?
#
#   Rscript --vanilla scripts/r_qsp_v4/v50_sodium.R
# ==================================================================================================

setwd(Sys.getenv("RHTN_ROOT", getwd()))
suppressPackageStartupMessages({ library(rxode2); library(jsonlite) })
source("model/r_qsp_v3/model_v3.R"); source("model/r_qsp_v3/parameters_v3.R")
source("scripts/r_qsp_v3/common.R"); source("model/r_qsp_v4/structure_v4.R")
source("model/r_qsp_v4/harness_v4.R"); source("model/r_qsp_v4/proto_v42.R")
source("model/r_qsp_v4/config_v45.R"); source("model/r_qsp_v4/proto_v50.R"); source("model/r_qsp_v4/disease_v50.R")

H <- v4h_init("v50_sodium", seed = 20261111, cfg_override = V42_CFG, note = "volume drive to vasopressin identified from the amiloride sodium change")
A <- v4h_anchors(H); D <- fromJSON(file.path(fromJSON("reports/r_qsp_v4/v50_identify_split_pointer.json")$run, "disease_v50.json")); V50_KMODE <- D$mode
TH <- unlist(D$theta); hv <- v50_healthy(H, A, TH)
B <- v50_patient(H, TH, hv, SBP = 147.6, PP = 63.4, diet = V50_DIET$uk, PR0 = 3.1, bb = V50_BB[["pathway2"]]); b0 <- v50_row(B$b$last)
amil <- function(k) { Bk <- B; Bk$p[["k_vp_vol"]] <- k
  g <- as.data.frame(do.call(rbind, lapply(seq(0.97, 0.70, by = -0.03), function(am) c(block = am, v50_row(v42_step(H, Bk, c(AMIL_cd = am), days = 42)) - b0))))
  sapply(c("block", "DBP", "K", "Na", "GFR", "BV", "ISF", "MAP"), function(cn) approx(g$SBP, g[[cn]], xout = -10.3)$y) }
cat("\n  volume drive | amiloride at systolic -10.3: sodium, diastolic, eGFR, blood volume %, fluid L\n")
f <- function(k) { a <- amil(k); cat(sprintf("  %12.3f | %+6.2f  %+6.2f  %+6.2f  %+6.2f%%  %+6.2f\n", k, a[["Na"]], a[["DBP"]], a[["GFR"]], 100*a[["BV"]]/b0[["BV"]], a[["BV"]] + a[["ISF"]])); a }
k0 <- 0; a0 <- f(k0); k1 <- 4; a1 <- f(k1); TG <- -1.7
for (it in 1:6) { if (abs(a1[["Na"]] - TG) < 0.02) break
  k2 <- k1 + (TG - a1[["Na"]])*(k1 - k0)/(a1[["Na"]] - a0[["Na"]]); k2 <- min(60, max(0, k2)); k0 <- k1; a0 <- a1; k1 <- k2; a1 <- f(k1) }
KVP <- k1; V50_KVP <- KVP
cat(sprintf("\n=== k_vp_vol = %.3f ===\n", KVP))
cat("\n  the disease model's identification set with the term ON (it was identified with the term off):\n")
E <- v50_eval(H, A, TH); v50_show(E)
cat(sprintf("  serum sodium on low against high salt: %+.2f mmol/L (not reported by Pimenta)\n", E$salt$dNa))
v4h_save(H, list(k_vp_vol = KVP, amiloride = as.list(a1), drift = as.list(E$r)), "sodium_v50.json")
v4h_finish(H, list(k_vp_vol = KVP, amiloride_at_SBP = as.list(a1), identification_set_with_term_on = list(fitted = as.list(E$m), residuals = as.list(E$r))))
cat("\ndone\n")
