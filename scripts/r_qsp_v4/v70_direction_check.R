# ==================================================================================================
# WORKFLOW STEP 7: DIRECTIONAL CHECKS. Configuration 6.0 (disease model 5.0 with the drug modules attached).
# The disease model is the unperturbed system; each drug perturbs it. PASS = every marker, pathway and feedback
# loop moves in the direction listed below. SIZES ARE PRINTED FOR INFORMATION ONLY; they are judged at step 8.
# The two provisional drug-side values (D1 spironolactone potency, D4 rise of the non-aldosterone drive) are NOT
# calibrated; directions must hold across their range, which is tested at the end.
#
# EXPECTED DIRECTIONS, fixed before the run (source read unless marked):
#                               spironolactone   baxdrostat    source
#   systolic, diastolic, mean        down           down       PATHWAY-2; BaxHTN, Bax24
#   systolic falls more than diastolic  yes          yes       Williams 2018 App. Table 3; BaxHTN label Table 2
#   pulse pressure; arterial stiffness  down         down      same; Aryal (spironolactone lowers aortic stiffness)
#   serum potassium                   up             up        PATHWAY-2 S9; BaxHTN
#   serum sodium                      down           down      PATHWAY-2 S9; baxdrostat label 5.2
#   eGFR down, creatinine up          yes            yes       PATHWAY-2 S9; Bax24
#   plasma aldosterone                UP (class pharmacology; no read paper reports it for spironolactone in rHTN)
#                                                    DOWN      baxdrostat label 12.2; BrigHTN; Bax24
#   renin                             up (diuretic class, Williams 2018)   up   label 12.2; Bax24
#   angiotensin II signal             up             up        follows renin under ACE inhibitor or ARB
#   cardiac output, stroke volume     down           down      Williams 2018 App. Table 1 (spironolactone)
#   vascular resistance               down           down      same
#   blood volume, tissue fluid        down           down      thoracic fluid -6.8% (same table)
#   vasopressin                       up             up        mechanism of the sodium fall (not measured in the trials)
#   receptor-driven signal            down           down      mechanism of action
#   non-aldosterone receptor drive    unchanged      up        Freeman 2023; Karns 2013 (precursor rises on synthase inhibition)
#   urinary sodium, first day         up             up        mechanism (natriuresis)
#   urinary potassium, first day      down           down      mechanism (antikaliuresis)
#   urinary sodium and potassium, week 12   back to intake (within 1%)     balance
#   more drug, more effect            25 < 50 mg     0.5 < 1 < 2 mg         PATHWAY-2; BrigHTN, BaxHTN
#   effect builds over days           day 2 < week 2 <= week 12              BaxHTN Figure 1
#   effect reverses on stopping       yes            yes       BaxHTN randomised withdrawal; Bax24 (eGFR reverses)
#
#   Rscript --vanilla scripts/r_qsp_v4/v70_direction_check.R
# ==================================================================================================

setwd(Sys.getenv("RHTN_ROOT", getwd()))
suppressPackageStartupMessages({ library(rxode2); library(jsonlite) })
source("model/r_qsp_v3/model_v3.R"); source("model/r_qsp_v3/parameters_v3.R")
source("scripts/r_qsp_v3/common.R"); source("model/r_qsp_v4/structure_v4.R")
source("model/r_qsp_v4/harness_v4.R"); source("model/r_qsp_v4/proto_v42.R")
source("model/r_qsp_v4/config_v60.R")

H <- v4h_init("v70_direction_check", seed = 20261111, cfg_override = V42_CFG, note = "step 7: directional checks of both drugs on configuration 6.0; sizes for information only")
A <- v4h_anchors(H); hv <- v50_healthy(H, A, V50_TH)
PAT <- list(spiro = v50_patient(H, V50_TH, hv, SBP = 147.6, PP = 63.4, diet = V50_DIET$uk, PR0 = 3.1, bb = V50_BB[["pathway2"]]),
            bax   = v50_patient(H, V50_TH, hv, SBP = 149.1, PP = 63.3, diet = V50_DIET$uk, PR0 = 3.1, bb = V50_BB[["baxhtn"]]))
COL <- c(SBP = "SBP", DBP = "DBP", MAP = "mean_arterial_pressure_MAP", K = "plasma_K_mmol", Na = "Na_concentration", eGFR = "GFR_ml_min",
         creatinine = "serum_creatinine_concentration", aldosterone = "aldosterone_pmol_L", renin = "plasma_renin_concentration", AngII = "AT1_bound_AngII",
         output = "cardiac_output", resistance = "systemic_arterial_resistance", blood = "blood_volume_L", tissue = "extracellular_fluid_volume",
         vasopressin = "normalized_vasopressin_concentration", compliance = "arterial_compliance_eff", receptor = "Aldo_MR_normalised_effect",
         nonaldo = "DOC_mult", UNa = "Na_excretion_via_urine", UK = "urinary_K_excretion")
FINE <- c(1, 2, 14, 84)
arm <- function(agent, dose, pd, off_days = 0, days = 84) { B <- PAT[[agent]]; p <- B$p; p[names(pd)] <- pd
  tt <- sort(unique(c(seq(0, (days + off_days)*1440, by = 1440), unlist(lapply(FINE, function(d) (d - 1)*1440 + seq(0, 1440, by = 30))))))
  ev <- v3_regimen(agent, data.frame(day = 0, dose = dose), days) |> et(time = tt); y <- B$b$state; y[grep("^cum_", names(y))] <- 0
  o <- v3_solve(v4h_model(), p, y, ev, rtol = V4H_RTOL_WORK, method = V4H_METHOD); L <- B$b$last
  day <- function(d) { w <- o[o$time > (d - 1)*1440 & o$time <= d*1440, ]; sapply(COL, function(cn) mean(w[[cn]])) }
  base <- sapply(COL, function(cn) L[[cn]]); list(base = base, d1 = day(1), d2 = day(2), d14 = day(14), d84 = day(84),
       off = if (off_days > 0) sapply(COL, function(cn) o[[cn]][nrow(o)]) else NULL) }
ARMS <- list(`spiro 25` = list("spiro", 25, v60_sp()), `spiro 50` = list("spiro", 50, v60_sp()), `bax 0.5` = list("bax", 0.5, v60_bx()),
             `bax 1` = list("bax", 1, v60_bx()), `bax 2` = list("bax", 2, v60_bx()))
R <- lapply(ARMS, function(a) arm(a[[1]], a[[2]], a[[3]], off_days = 56))
PP <- function(v) v[["SBP"]] - v[["DBP"]]
chg <- function(r, k, pct) if (pct) 100*(r$d84[[k]]/r$base[[k]] - 1) else r$d84[[k]] - r$base[[k]]
# marker, percent?, expected sign for spironolactone, for baxdrostat, observed size (information)
M <- list(c("SBP", 0, -1, -1, "spiro 50: home -10.2; bax 2: office -9.8, 24-h -14.0"), c("DBP", 0, -1, -1, "spiro -3.0 to -4.8; bax 2: -3.9, 24-h -6.8"),
          c("MAP", 0, -1, -1, ""), c("K", 0, 1, 1, "spiro 50: +0.40; bax 2: +0.425; bax 1: +0.30"), c("Na", 0, -1, -1, "spiro -1.8 to -2.4; bax: labelled"),
          c("eGFR", 0, -1, -1, "spiro -3 (wk 6), -10 (wk 12); bax 2: -8.3"), c("creatinine", 1, 1, 1, "spiro +10%"), c("aldosterone", 1, 1, -1, "bax 2: -52, -59, -76%; bax 1: -56%"),
          c("renin", 1, 1, 1, "bax 2: renin activity about 2.6 times"), c("AngII", 1, 1, 1, ""), c("output", 1, -1, -1, "spiro: cardiac index -2.9%, stroke index -5.7%"),
          c("resistance", 1, -1, -1, "spiro: about -5%"), c("blood", 1, -1, -1, "spiro: thoracic fluid -6.8%"), c("tissue", 1, -1, -1, ""), c("vasopressin", 1, 1, 1, ""),
          c("compliance", 1, 1, 1, ""), c("receptor", 1, -1, -1, ""), c("nonaldo", 1, 0, 1, "bax: modest rise of the precursor"))
RES <- list(); nfail <- 0
verdict <- function(x, s, tol = 1e-3) { ok <- if (s == 0) abs(x) < 1 else sign(x) == s && abs(x) > tol; if (!ok) nfail <<- nfail + 1; if (ok) "pass" else "FAIL" }
cat(sprintf("\npatients (predicted baseline): spironolactone %.1f/%.1f, K %.2f, aldosterone %.0f | baxdrostat %.1f/%.1f, K %.2f, aldosterone %.0f\n", PAT$spiro$b$last$SBP, PAT$spiro$b$last$DBP,
            PAT$spiro$b$last$plasma_K_mmol, PAT$spiro$b$last$aldosterone_pmol_L, PAT$bax$b$last$SBP, PAT$bax$b$last$DBP, PAT$bax$b$last$plasma_K_mmol, PAT$bax$b$last$aldosterone_pmol_L))
cat(sprintf("\n=== WEEK 12, 24-hour means, change from baseline ===\n  %-13s | %8s %8s %-5s | %8s %8s %8s %-5s | %s\n", "marker", "spiro 25", "spiro 50", "", "bax 0.5", "bax 1", "bax 2", "", "seen in the trials (information only)"))
for (m in M) { k <- m[1]; pct <- m[2] == "1"; v <- sapply(R, chg, k = k, pct = pct)
  vs <- verdict(v[["spiro 50"]], as.numeric(m[3])); vb <- verdict(v[["bax 2"]], as.numeric(m[4])); RES[[k]] <- list(values = as.list(v), spiro = vs, bax = vb)
  cat(sprintf("  %-13s | %+8.2f %+8.2f %-5s | %+8.2f %+8.2f %+8.2f %-5s | %s\n", paste0(k, if (pct) " %" else ""), v[1], v[2], vs, v[3], v[4], v[5], vb, m[5])) }
pp <- sapply(R, function(r) PP(r$d84) - PP(r$base)); rat <- sapply(R, function(r) chg(r, "SBP", FALSE)/chg(r, "DBP", FALSE))
v1 <- verdict(pp[["spiro 50"]], -1); v2 <- verdict(pp[["bax 2"]], -1); RES$pulse <- list(values = as.list(pp), spiro = v1, bax = v2)
cat(sprintf("  %-13s | %+8.2f %+8.2f %-5s | %+8.2f %+8.2f %+8.2f %-5s | trials: narrows\n", "pulse press.", pp[1], pp[2], v1, pp[3], pp[4], pp[5], v2))
v1 <- verdict(rat[["spiro 50"]] - 1, 1); v2 <- verdict(rat[["bax 2"]] - 1, 1); RES$ratio <- list(values = as.list(rat), spiro = v1, bax = v2)
cat(sprintf("  %-13s | %8.2f %8.2f %-5s | %8.2f %8.2f %8.2f %-5s | trials 2.1 to 2.8 (systolic falls more)\n", "dSBP : dDBP", rat[1], rat[2], v1, rat[3], rat[4], rat[5], v2))
cat("\n=== URINE (percent of intake) ===\n")
for (u in list(c("UNa", "Na_intake_rate", "sodium", 1), c("UK", "Kin", "potassium", -1))) { d1 <- sapply(names(R), function(n) 100*(R[[n]]$d1[[u[1]]]/PAT[[ARMS[[n]][[1]]]]$p[[u[2]]] - 1))
  d84 <- sapply(names(R), function(n) 100*(R[[n]]$d84[[u[1]]]/PAT[[ARMS[[n]][[1]]]]$p[[u[2]]] - 1))
  a <- verdict(d1[["spiro 50"]], as.numeric(u[4])); b <- verdict(d1[["bax 2"]], as.numeric(u[4])); c1 <- verdict(d84[["spiro 50"]], 0); c2 <- verdict(d84[["bax 2"]], 0)
  RES[[paste(u[3], "day 1")]] <- list(values = as.list(d1), spiro = a, bax = b); RES[[paste(u[3], "week 12")]] <- list(values = as.list(d84), spiro = c1, bax = c2)
  cat(sprintf("  %-9s day 1   | %+8.2f %+8.2f %-5s | %+8.2f %+8.2f %+8.2f %-5s\n", u[3], d1[1], d1[2], a, d1[3], d1[4], d1[5], b))
  cat(sprintf("  %-9s week 12 | %+8.2f %+8.2f %-5s | %+8.2f %+8.2f %+8.2f %-5s\n", u[3], d84[1], d84[2], c1, d84[3], d84[4], d84[5], c2)) }
cat("\n=== DOSE ORDER, TIME COURSE, REVERSAL ===\n")
ord <- function(k, names_, s) { v <- sapply(R[names_], chg, k = k, pct = FALSE); all(diff(s*v) > 0) }
for (k in list(c("SBP", -1), c("K", 1), c("renin", 1))) { a <- ord(k[1], c("spiro 25", "spiro 50"), as.numeric(k[2])); b <- ord(k[1], c("bax 0.5", "bax 1", "bax 2"), as.numeric(k[2]))
  if (!a) nfail <- nfail + 1; if (!b) nfail <- nfail + 1; RES[[paste("dose order", k[1])]] <- list(spiro = a, bax = b)
  cat(sprintf("  more drug, more effect on %-6s: spironolactone %s | baxdrostat %s\n", k[1], if (a) "pass" else "FAIL", if (b) "pass" else "FAIL")) }
ad <- sapply(R[c("bax 0.5", "bax 1", "bax 2")], chg, k = "aldosterone", pct = TRUE); b <- all(diff(ad) < 0); if (!b) nfail <- nfail + 1
cat(sprintf("  more baxdrostat, lower aldosterone: %s (%s)\n", if (b) "pass" else "FAIL", paste(sprintf("%+.0f%%", ad), collapse = ", ")))
for (n in c("spiro 50", "bax 2")) { r <- R[[n]]; s <- c(r$d2[["SBP"]], r$d14[["SBP"]], r$d84[["SBP"]]) - r$base[["SBP"]]; kk <- c(r$d2[["K"]], r$d14[["K"]], r$d84[["K"]]) - r$base[["K"]]
  ok <- abs(s[1]) < abs(s[2]) && abs(s[2]) <= abs(s[3]) + 0.3; if (!ok) nfail <- nfail + 1
  rec <- function(k) 1 - (r$off[[k]] - r$base[[k]])/(r$d84[[k]] - r$base[[k]]); ok2 <- rec("SBP") > 0.8 && rec("K") > 0.8; if (!ok2) nfail <- nfail + 1
  RES[[paste("time course", n)]] <- list(SBP = s, K = kk, builds = ok, recovery_SBP = rec("SBP"), recovery_K = rec("K"), reverses = ok2)
  cat(sprintf("  %-9s systolic day 2 / week 2 / week 12: %+.1f / %+.1f / %+.1f (%s) | potassium %+.2f / %+.2f / %+.2f | 8 weeks after stopping: systolic %.0f%%, potassium %.0f%% recovered (%s)\n",
              n, s[1], s[2], s[3], if (ok) "pass" else "FAIL", kk[1], kk[2], kk[3], 100*rec("SBP"), 100*rec("K"), if (ok2) "pass" else "FAIL")) }
cat("\n=== DO THE DIRECTIONS DEPEND ON THE TWO PROVISIONAL VALUES? ===\n")
sg <- function(r) sapply(M, function(m) sign(round(chg(r, m[1], m[2] == "1"), 3)))
s0 <- sg(R[["spiro 50"]]); b0 <- sg(R[["bax 2"]]); flips <- 0
for (ki in c(75, 300)) { r <- arm("spiro", 50, c(KI_MR = ki, k_MR = V60_PD$k_MR)); f <- sum(sg(r) != s0); flips <- flips + f
  cat(sprintf("  spironolactone potency %3.0f nM: systolic %+.1f, potassium %+.2f, aldosterone %+.0f%% | directions changed: %d\n", ki, chg(r, "SBP", FALSE), chg(r, "K", FALSE), chg(r, "aldosterone", TRUE), f)) }
for (dr in c(1.0, 3.76)) { r <- arm("bax", 2, c(v60_bx(), DOC_rise = dr)); f <- sum(sg(r)[-length(M)] != b0[-length(M)]); flips <- flips + f
  cat(sprintf("  baxdrostat, non-aldosterone drive rising %.2f-fold: systolic %+.1f, potassium %+.2f, aldosterone %+.0f%% | directions changed: %d\n", dr, chg(r, "SBP", FALSE), chg(r, "K", FALSE),
              chg(r, "aldosterone", TRUE), f)) }
if (flips > 0) nfail <- nfail + 1
cat(sprintf("\nSTEP 7: %d directional checks failed\n", nfail))
v4h_finish(H, list(checks = RES, failed = nfail, sign_flips_across_provisional_range = flips))
cat("\ndone\n")
