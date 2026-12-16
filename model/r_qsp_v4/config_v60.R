# ==================================================================================================
# CONFIGURATION 6.0 (candidate, NOT locked): DRUG MODULES ATTACHED TO DISEASE MODEL 5.0. Workflow step 6.
# Sourced after harness_v4.R and proto_v42.R; loads config_v50.R.
# NO OUTCOME OF EITHER STUDY DRUG IN RESISTANT HYPERTENSION IS USED FOR ANY VALUE IN THIS FILE.
#
# PHARMACOKINETICS (run runs/r_qsp_v1/20261023T173957_pk_refine, checked in v60_exposure_check.R)
#   canrenone kernel re-fitted to the Gardiner 1989 day-1 profile (v60_pk_canrenone_refit.R); others unchanged.
# DRUG ACTION
#   baxdrostat      inhibition of aldosterone synthesis, Imax and IC50 from phase 1 day 1 in healthy
#                   volunteers (Freeman 2023 Figure 2; v60_bax_phase1.R writes them)
#   spironolactone  competitive blockade of the receptor by parent and three metabolites, equal weight per
#                   mole of total concentration; effect follows blockade with a 12 h half-life
# ASSUMED, to go through sensitivity analysis (WORKFLOW_TRACKER.md, D1 to D4)
#   D1  KI_MR 150 nM, PROVISIONAL. In-vitro potency (24 to 36 nM, Kolkhof 2021) and protein binding above 90%
#       (prescribing information) bound it only to about 120-1800 nM. It is the one spironolactone parameter that
#       pharmacology alone does not fix.
#   D2  the four moieties block the receptor equally per mole (weights 1)
#   D3  effect half-life 12 h (bracket 6 to 24 h)
#   D4  non-aldosterone share of receptor drive 0.10, rising 1.5-fold under full synthase inhibition, PROVISIONAL.
#       Phase 1: "a modest increase in the aldosterone precursor 11-deoxycorticosterone" (Freeman 2023); no rise
#       after single doses below 90 mg (Bogman 2017). The cell value of 3.76-fold is NOT used. It is the one
#       baxdrostat parameter that pharmacology alone does not fix.
# ==================================================================================================

source("model/r_qsp_v4/config_v50.R")
V42_VERSION <- "6.0.0-candidate"
.ck <- jsonlite::fromJSON(file.path(jsonlite::fromJSON("reports/r_qsp_v4/v60_pk_canrenone_refit_pointer.json")$run, "canrenone_kernel.json"))
V42_CFG[c("ka_cn", "alpha_cn", "f_cn", "gain_cn")] <- c(.ck$ka_cn, .ck$alpha_cn, .ck$f_cn, .ck$gain_cn)
# V50_DOC (share 0.10, rise 1.5) is set in disease_v50.R: the share is physiology and enters the disease-model identification
V60_PD <- list(KI_MR = 150, k_MR = log(2)/(12*60), Imax_bax = NA, IC50_bax = NA)
.bp <- "reports/r_qsp_v4/v60_bax_phase1_pointer.json"
if (file.exists(.bp)) { .b <- jsonlite::fromJSON(file.path(jsonlite::fromJSON(.bp)$run, "bax_pd.json")); V60_PD$Imax_bax <- .b$Imax_bax; V60_PD$IC50_bax <- .b$IC50_bax }
v60_sp <- function() c(KI_MR = V60_PD$KI_MR, k_MR = V60_PD$k_MR)
v60_bx <- function() c(Imax_bax = V60_PD$Imax_bax, IC50_bax = V60_PD$IC50_bax)
# a healthy volunteer on a stated diet, with the 5.0 physiology
v60_volunteer <- function(H, A, hv, diet) v50_vp(v42_healthy(H, A, diet, extra = v50_phys(V50_TH, hv$eA, hv$eF)))
cat(sprintf("config_v60 loaded: %s | KI_MR %.0f nM (provisional), effect half-life 12 h | baxdrostat Imax %s, IC50 %s | non-aldosterone share %.2f, rise %.2f\n", V42_VERSION,
            V60_PD$KI_MR, format(V60_PD$Imax_bax, digits = 4), format(V60_PD$IC50_bax, digits = 4), V50_DOC[["f"]], V50_DOC[["rise"]]))
