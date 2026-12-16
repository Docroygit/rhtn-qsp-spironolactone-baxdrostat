# ==================================================================================================
# CONFIGURATION 8.0 (candidate, NOT locked). Workflow step 8, option 1 (investigator, 11 Nov 2026).
# Sourced after harness_v4.R and proto_v42.R. Loads configuration 6.0, then replaces the provisional values by the
# calibrated ones (reports/r_qsp_v4/v80_calibrate_pointer.json): the non-aldosterone share of receptor drive from
# BrigHTN potassium, spironolactone potency from ASPIRANT potassium, and the disease model re-identified at that share.
# No OUTCOME of either study drug in PATHWAY-2, BaxHTN or Bax24 contributed to any value here. Drug-free and baseline items that did:
#   PATHWAY-2: sodium change on AMILORIDE (-1.7 at systolic -10.3) sets the volume drive to vasopressin; its baseline urinary sodium and
#   potassium (138.1, 70.8) are the reference diet; PATHWAY-2 and Bax24 baseline renin spread helped set population spread P3.
# ==================================================================================================

source("model/r_qsp_v4/config_v60.R")
V42_VERSION <- "8.0.0-candidate"
.c80 <- jsonlite::fromJSON(file.path(jsonlite::fromJSON("reports/r_qsp_v4/v80_calibrate_pointer.json")$run, "calibration_v80.json"))
V50_KMODE <- .c80$mode; V50_LEVER <- .c80$lever_form; V50_TH <- unlist(.c80$theta); V50_KVP <- .c80$k_vp_vol; V50_DOC <- c(f = .c80$f_share, rise = .c80$rise)
V60_PD <- list(KI_MR = .c80$KI_MR, k_MR = .c80$k_MR, Imax_bax = .c80$Imax_bax, IC50_bax = .c80$IC50_bax)
source("model/r_qsp_v4/cts_v80.R")
cat(sprintf("config_v80 loaded: %s | share %.3f, KI_MR %.1f nM, IC50 %.2f | %s\n", V42_VERSION, V50_DOC[["f"]], V60_PD$KI_MR, V60_PD$IC50_bax,
            paste(sprintf("%s %.3g", names(V50_TH), V50_TH), collapse = ", ")))
