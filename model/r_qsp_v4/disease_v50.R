# ==================================================================================================
# DISEASE MODEL, configuration 5.0 (candidate). Shared evaluation code for workflow step 5.
# Sourced after harness_v4.R, proto_v42.R, config_v45.R (which loads proto_v45.R) and proto_v50.R.
#
# NO STUDY DRUG IS SIMULATED HERE. Option B (investigator, 11 Nov 2026): per patient only systolic pressure
# and pulse pressure are set; aldosterone, renin and potassium are predicted.
#
# TWO DISEASE MECHANISMS, sized against CONTROLS measured in the same laboratory (Gaddam 2008, PMID 18541823,
# 279 patients with resistant hypertension, 53 controls; option 1 of 11 Nov 2026), not from either trial:
#   aut  renin-independent, potassium-sensitive aldosterone secretion [V5-1]
#        aldosterone, patients / controls: plasma 13.0/8.4 = 1.55, urinary 13.0/9.7 = 1.34; target 1.45
#   rd   chronically suppressed renin secretion
#        renin activity: mean 2.3 against 3.8, and below 1.0 ng/mL/h in 60% against 40%. A lognormal fitted to
#        each pair gives medians 0.67 and 1.43, ratio 0.47
#   Background therapy of that cohort: thiazide 85%, calcium-channel blocker 76%, ACE inhibitor or ARB in
#   nearly all, BETA-BLOCKER 71%. Beta-blockers lower renin (Blumenfeld 1999, PMID 10342782), so their share
#   is taken out of rd: renin secretion = rd * V50_FBB^(fraction on a beta-blocker).
# IDENTIFIED (8), each from one observation without a study drug:
#   pn, eP   Pimenta 2009, salt 252 -> 46: mean and pulse pressure        tau  Pimenta: renin 0.6 -> 2.7
#   eF       Pimenta: potassium 3.8 -> 4.1 (eA from Young and Paulsen)   cv   Pimenta: weight -1.4 kg
#   aut, rd  Gaddam 2008, ratios to controls (above)                      L    Hannon 2017 adrenalectomy, best estimate
#   ADRENALECTOMY TARGET (assumption A8, revised 11 Nov 2026). Observed 160/95 -> 130/80 with potassium 3.2 -> 4.4 while drugs fell
#   from 3 to 1. Until now the -30 mmHg was used as if no drug had been withdrawn (25 mmHg per mmol/L, a lower bound used as an
#   equality). Two drugs are worth about 11 to 15 mmHg systolic (Wang 2025 meta-analysis: one standard dose 8.7, less at lower
#   pressure), so the fall due to aldosterone is about 43 mmHg, i.e. 36 mmHg per mmol/L. Range for sensitivity: 25 to 45.
# ASSUMED: see WORKFLOW_TRACKER.md (A1 to A13). A13: a beta-blocker multiplies renin secretion by 0.35.
# ==================================================================================================

V50_OBS <- list(dS = -21.5, dD = -9.2, renin_x = 4.5, renin0 = 0.47, dK = 0.30, aldo0 = 1.45, weight = -1.4, adx = -36,
                # not fitted
                aldo_x = c(plasma = 1.33, urinary = 1.41), pwv = -8.0, crcl = -18.9, K_gaddam = c(patients = 3.9, controls = 4.3),
                pimenta_base = c(K = 3.8, aldo = 283, pra = 1.1))
V50_SIG <- c(dS = 1.0, dD = 0.6, renin_x = 0.15, renin0 = 0.15, dK = 0.03, aldo0 = 0.07, weight = 0.10, adx = 1.0)
V50_DIET <- list(base = c(Na_intake_rate = 194.7/1440, Kin = 59.6/1440), high = c(Na_intake_rate = 252.2/1440, Kin = 53.2/1440),
                 low = c(Na_intake_rate = 46.1/1440, Kin = 66.0/1440), uk = c(Na_intake_rate = 138.1/1440, Kin = 70.8/1440),
                 gaddam = c(Na_intake_rate = 187/1440, Kin = 64/1440), control = c(Na_intake_rate = 181/1440, Kin = 66/1440))
V50_FBB <- 0.35   # A13: renin secretion on a beta-blocker, as a fraction of that without
V50_BB  <- c(uab = 0.71, pathway2 = 0, bax24 = 0.45, baxhtn = 0.34)   # fraction of each cohort on a beta-blocker
V50_KVP <- 0      # [V5-3] volume drive to vasopressin; set by v50_sodium.R
V50_APA <- 8      # renin-independent secretion of the adrenalectomy phenotype (aldosterone about 850 pmol/L)
V50_DOC <- c(f = 0.10, rise = 1.5)   # A16: non-aldosterone share of receptor drive (physiology) and its rise under full synthase inhibition (drug side); provisional
V50_LEVER <- 0   # [V5-4] 0: S-shaped receptor-to-sodium curve of the source model; 1: log-dose (power-law) curve
V50_KMODE <- "split"   # "split": eF free, eA from Young. "eA0": delivery only, eF from Young (rejected, D4-29 E)

v50_phys <- function(th, eA = 0, eF = if ("eF" %in% names(th)) th[["eF"]] else NA) c(pn_slope_multiplier = th[["pn"]], eP_cmp = th[["eP"]],
  md_renin_tau = th[["tau"]], eF_distal = eF, eA_MR = eA, venous_compliance = 0.13*th[["cv"]], aldo_CD_scale = th[["L"]], aldo_ri_form = 1,
  k_starling = 0.003, lam_isf = 1, eNaCmp = 0, f_DOC = V50_DOC[["f"]], DOC_rise = V50_DOC[["rise"]], lever_form = V50_LEVER)
v50_pat <- function(th, bb = V50_BB[["uab"]]) c(HCTZ_effect_on_renin_secretion = 1, renin_drive = th[["rd"]]*V50_FBB^bb)   # patients only
v50_mU <- function(prc) 1.67*prc
v50_vp <- function(X) { X$p[["BV_vp_ref"]] <- X$b$last$blood_volume_L; X$p[["k_vp_vol"]] <- V50_KVP; X }

# Healthy reference, the Young exponents, and the control subject of Gaddam 2008 (healthy person on the diet of the controls).
v50_healthy <- function(H, A, th) {
  ph <- v50_phys(th, 0, 1); diet <- V50_DIET$uk
  N <- v42_healthy(H, A, diet, extra = c(ph, m_K_ALDO = 0, AT1_aldo_slope = 0))
  lo <- v42_step(H, N, c(aldo_autonomy = -0.5, k_clamp = 1), days = 250); hi <- v42_step(H, N, c(aldo_autonomy = 1.0, k_clamp = 1), days = 250)
  la <- log(hi$normalized_aldosterone_level_delayed/lo$normalized_aldosterone_level_delayed)
  s <- log(hi$Aldo_MR_normalised_effect/lo$Aldo_MR_normalised_effect)/la; g <- log(hi$Na_in_CD/lo$Na_in_CD)/la
  if (V50_KMODE == "eA0") { eF <- 0.76/g; eA <- 0 } else if (V50_KMODE == "free") { eF <- th[["eF"]]; eA <- th[["eA"]] } else { eF <- th[["eF"]]; eA <- max(0, (0.76 - eF*g)/s) }
  N2 <- v50_vp(v42_healthy(H, A, diet, extra = v50_phys(th, eA, eF)))
  ctl <- v50_row(v42_step(H, N2, V50_DIET$control, days = 60))
  list(N = N2, UK0 = N2$p[["UK_ref"]], renin0 = v50_mU(N2$b$last$plasma_renin_concentration), ctl = ctl, s = s, g = g, eA = eA, eF = eF,
       young_total = eA*s + eF*g)
}
v50_row <- function(x) c(SBP = x$SBP, DBP = x$DBP, MAP = x$mean_arterial_pressure_MAP, K = x$plasma_K_mmol, aldo = x$aldosterone_pmol_L,
  renin = v50_mU(x$plasma_renin_concentration), GFR = x$GFR_ml_min, creat = x$serum_creatinine_concentration, BV = x$blood_volume_L,
  ISF = x$extracellular_fluid_volume, Na = x$Na_concentration, CO = x$cardiac_output, SVR = x$systemic_arterial_resistance, C = x$arterial_compliance_eff,
  AT1 = x$AT1_bound_AngII/16.63, md = x$md_effect_on_renin_secretion)

# One patient: systolic and pulse pressure set, everything else predicted. bb = fraction of the cohort on a beta-blocker.
v50_patient <- function(H, th, hv, aut = th[["aut"]], SBP = 145.8, PP = 61.9, diet = V50_DIET$base, PR0 = 2.4, bb = V50_BB[["uab"]], extra = NULL) {
  B <- tryCatch(v4h_build(H, extra = c(v50_phys(th, hv$eA, hv$eF), v50_pat(th, bb), UK_ref = hv$UK0, aldo_autonomy = aut, diet, extra), PR = PR0,
                          PP_target = PP, SBP_target = SBP), error = function(e) NULL)
  if (is.null(B)) NULL else v50_vp(B) }

# The salt study as run: each diet for `days` days from the usual-diet baseline.
v50_salt <- function(H, B, days = 7) { hi <- v50_row(v42_step(H, B, V50_DIET$high, days = days)); lo <- v50_row(v42_step(H, B, V50_DIET$low, days = days))
  list(hi = hi, lo = lo, dS = lo[["SBP"]] - hi[["SBP"]], dD = lo[["DBP"]] - hi[["DBP"]], dK = lo[["K"]] - hi[["K"]], renin_x = lo[["renin"]]/hi[["renin"]],
       aldo_x = lo[["aldo"]]/hi[["aldo"]], weight = (lo[["BV"]] + lo[["ISF"]]) - (hi[["BV"]] + hi[["ISF"]]), dGFR = 100*(lo[["GFR"]]/hi[["GFR"]] - 1),
       pwv = 100*((lo[["C"]]/hi[["C"]])^(-0.5) - 1), dNa = lo[["Na"]] - hi[["Na"]], dBV = 100*(lo[["BV"]]/hi[["BV"]] - 1), dCO = 100*(lo[["CO"]]/hi[["CO"]] - 1)) }

# Adrenalectomy at its own size: 160 mmHg on three drugs, renin-independent secretion V50_APA, then removed.
v50_adx <- function(H, th, hv, PR0 = 2.8) {
  B <- NULL; for (p0 in c(PR0, 1.6, 1.25, 1.05)) { B <- v50_patient(H, th, hv, aut = V50_APA, SBP = 160, PP = 65, diet = V50_DIET$uk, PR0 = p0); if (!is.null(B)) break }
  if (is.null(B)) return(NULL)
  L <- B$b$last; e <- v42_step(H, B, c(aldo_autonomy = 0), days = 300); dK <- e$plasma_K_mmol - L$plasma_K_mmol
  list(K0 = L$plasma_K_mmol, K1 = e$plasma_K_mmol, aldo0 = L$aldosterone_pmol_L, aldo1 = e$aldosterone_pmol_L, dS = e$SBP - L$SBP, dD = e$DBP - L$DBP,
       ratioS = (e$SBP - L$SBP)/dK, ratioD = (e$DBP - L$DBP)/dK, renin0 = v50_mU(L$plasma_renin_concentration), PR = B$PR, GFR0 = L$GFR_ml_min, GFR1 = e$GFR_ml_min)
}

# Amiloride (not a study drug) in the PATHWAY-2 patient: potassium change at the block that lowers systolic pressure by 10.3.
v50_amil <- function(H, th, hv, PR0 = 3.1) { B <- v50_patient(H, th, hv, SBP = 147.6, PP = 63.4, diet = V50_DIET$uk, PR0 = PR0, bb = V50_BB[["pathway2"]]); if (is.null(B)) return(NULL)
  b0 <- v50_row(B$b$last); g <- as.data.frame(do.call(rbind, lapply(seq(0.97, 0.55, by = -0.06), function(am) c(block = am, v50_row(v42_step(H, B, c(AMIL_cd = am), days = 42)) - b0))))
  if (min(g$SBP) > -10.3) return(list(K = NA, DBP = NA, GFR = NA)); as.list(sapply(c("K", "DBP", "GFR", "Na", "block"), function(cn) approx(g$SBP, g[[cn]], xout = -10.3)$y)) }

# Everything for one parameter set.
v50_eval <- function(H, A, th, adx = TRUE, PR0 = 2.4) {
  hv <- tryCatch(v50_healthy(H, A, th), error = function(e) NULL); if (is.null(hv)) return(NULL)
  B <- v50_patient(H, th, hv, PR0 = PR0); if (is.null(B)) return(NULL)                                               # Pimenta patient (salt study)
  G <- v50_patient(H, th, hv, SBP = 146, PP = 60, diet = V50_DIET$gaddam, PR0 = B$PR); if (is.null(G)) return(NULL)   # Gaddam patient
  S <- tryCatch(v50_salt(H, B), error = function(e) NULL); if (is.null(S)) return(NULL)
  X <- if (adx) tryCatch(v50_adx(H, th, hv), error = function(e) NULL) else NULL
  b <- v50_row(B$b$last); gd <- v50_row(G$b$last); o <- V50_OBS
  m <- c(dS = S$dS, dD = S$dD, renin_x = S$renin_x, renin0 = gd[["renin"]]/hv$ctl[["renin"]], dK = S$dK, aldo0 = gd[["aldo"]]/hv$ctl[["aldo"]],
         weight = S$weight, adx = if (is.null(X)) NA else X$ratioS)
  if (any(!is.finite(m[setdiff(names(m), "adx")]))) return(NULL)
  r <- c(dS = (m[["dS"]] - o$dS)/V50_SIG[["dS"]], dD = (m[["dD"]] - o$dD)/V50_SIG[["dD"]], renin_x = log(max(1e-6, m[["renin_x"]])/o$renin_x)/V50_SIG[["renin_x"]],
         renin0 = log(max(1e-6, m[["renin0"]])/o$renin0)/V50_SIG[["renin0"]], dK = (m[["dK"]] - o$dK)/V50_SIG[["dK"]], aldo0 = log(m[["aldo0"]]/o$aldo0)/V50_SIG[["aldo0"]],
         weight = (m[["weight"]] - o$weight)/V50_SIG[["weight"]], adx = if (is.na(m[["adx"]])) 0 else (m[["adx"]] - o$adx)/V50_SIG[["adx"]])
  if (V50_KMODE == "eA0") r <- r[setdiff(names(r), "dK")]
  AM <- NULL
  if (V50_KMODE == "free") {   # potassium law identified on three human observations, each with its own standard error, and Young as a prior
    AM <- tryCatch(v50_amil(H, th, hv, PR0 = B$PR), error = function(e) NULL); if (is.null(AM) || !is.finite(AM$K)) return(NULL)
    m <- c(m, K_gaddam = gd[["K"]] - hv$ctl[["K"]], K_amil = AM$K, young = hv$young_total)
    r[["dK"]] <- (S$dK - o$dK)/0.12
    r <- c(r, K_gaddam = (m[["K_gaddam"]] - (-0.40))/0.07, K_amil = (AM$K - 0.48)/0.045, young = (hv$young_total - 0.76)/0.25) }
  list(th = th, hv = hv, B = B, G = G, base = b, gaddam = gd, salt = S, adx = X, amil = AM, m = m, r = r)
}
v50_show <- function(e) { if (is.null(e)) { cat("  evaluation failed\n"); return(invisible()) }
  b <- e$base; S <- e$salt; gd <- e$gaddam; ct <- e$hv$ctl
  cat(sprintf("  theta: pn %.3f eP %.3f tau %.2f rd %.3f eF %.3f (eA %.3f, Young total %.3f) aut %.3f cv %.2f L %.3f | PR %.3f\n", e$th[["pn"]], e$th[["eP"]], e$th[["tau"]],
              e$th[["rd"]], e$hv$eF, e$hv$eA, e$hv$young_total, e$th[["aut"]], e$th[["cv"]], e$th[["L"]], e$B$PR))
  cat(sprintf("  Gaddam patients against controls: aldosterone %.0f / %.0f = %.2f (1.45) | renin %.1f / %.1f mU/L = %.2f (0.47) || not fitted: K %.2f against %.2f (3.9 against 4.3) | blood volume %+.1f%%, tissue fluid %+.2f L (BNP and ANP higher)\n",
              gd[["aldo"]], ct[["aldo"]], e$m[["aldo0"]], gd[["renin"]], ct[["renin"]], e$m[["renin0"]], gd[["K"]], ct[["K"]], 100*(gd[["BV"]]/ct[["BV"]] - 1), gd[["ISF"]] - ct[["ISF"]]))
  cat(sprintf("  Pimenta patients at baseline, not fitted: K %.2f (3.8) | aldosterone %.0f (283) | renin %.2f of control (about 0.6 to 0.8) | eGFR %.1f | AT1 %.2f of normal\n",
              b[["K"]], b[["aldo"]], b[["renin"]]/ct[["renin"]], b[["GFR"]], b[["AT1"]]))
  cat(sprintf("  salt 252 -> 46, 7 days: %+.1f/%+.1f (-21.5/-9.2) | K %+.2f (+0.30) | renin x%.2f (4.5) | weight %+.2f kg (-1.4) || not fitted: aldosterone x%.2f (1.33-1.41) | GFR %+.1f%% (-19) | PWV %+.1f%% (-8) | blood %+.1f%%, output %+.1f%%, Na %+.2f\n",
              S$dS, S$dD, S$dK, S$renin_x, S$weight, S$aldo_x, S$dGFR, S$pwv, S$dBV, S$dCO, S$dNa))
  if (!is.null(e$adx)) cat(sprintf("  adrenalectomy at size: aldosterone %.0f -> %.0f, K %.2f -> %.2f, pressure %+.1f/%+.1f (observed -30/-15 with two drugs withdrawn), per mmol/L %.1f / %.1f (target -36; lower bound -25)\n",
              e$adx$aldo0, e$adx$aldo1, e$adx$K0, e$adx$K1, e$adx$dS, e$adx$dD, e$adx$ratioS, e$adx$ratioD))
  if (!is.null(e$amil)) cat(sprintf("  amiloride at systolic -10.3: K %+.2f (+0.48, SE 0.045) | diastolic %+.2f (-3.9) | eGFR %+.1f (-6.5) | Young total %.2f (0.76, prior SD 0.25)\n",
              e$amil$K, e$amil$DBP, e$amil$GFR, e$hv$young_total))
  cat(sprintf("  residuals (in SD): %s | sum of squares %.2f\n", paste(sprintf("%s %+.1f", names(e$r), e$r), collapse = ", "), sum(e$r^2)))
}
cat("disease_v50 loaded\n")

# ---- reusable solvers (used by v80_calibrate.R) --------------------------------------------------------------------
V50_LO <- c(pn = 1.0, eP = 0.2, tau = 0.5, rd = 0.01, eF = 0.05, eA = 0.005, aut = 0.05, cv = 0.8, L = 0.08)
V50_HI <- c(pn = 15, eP = 3.0, tau = 14, rd = 2.0, eF = 2.5, eA = 2.0, aut = 6.0, cv = 12, L = 1.2)
# damped Gauss-Newton on log-parameters for the disease-model identification set
v50_gn <- function(H, A, TH, maxit = 12) {
  ev <- function(th) tryCatch(v50_eval(H, A, th), error = function(e) NULL); ss <- function(e) if (is.null(e)) Inf else sum(e$r^2)
  E <- ev(TH); mu <- 0.5; h <- 0.07
  for (it in seq_len(maxit)) { if (is.null(E) || ss(E) < 0.05) break
    J <- sapply(names(TH), function(n) { t2 <- TH; t2[[n]] <- TH[[n]]*exp(h); e2 <- ev(t2); if (is.null(e2)) rep(0, length(E$r)) else (e2$r - E$r)/h })
    ok <- FALSE
    for (k in 1:6) { dp <- tryCatch(solve(t(J) %*% J + mu*diag(ncol(J)), -t(J) %*% E$r), error = function(e) NULL); if (is.null(dp)) { mu <- mu*4; next }
      dp <- pmax(pmin(as.numeric(dp), 0.6), -0.6); T2 <- pmin(V50_HI[names(TH)], pmax(V50_LO[names(TH)], TH*exp(dp))); E2 <- ev(T2)
      if (ss(E2) < ss(E)) { TH <- T2; E <- E2; mu <- max(0.02, mu/3); ok <- TRUE; break } else mu <- mu*4 }
    if (!ok) break }
  E }
# volume drive to vasopressin from the amiloride sodium change (-1.7 at systolic -10.3), PATHWAY-2 patient
v50_kvp_solve <- function(H, th, hv, target = -1.7) {
  B <- v50_patient(H, th, hv, SBP = 147.6, PP = 63.4, diet = V50_DIET$uk, PR0 = 3.1, bb = V50_BB[["pathway2"]]); if (is.null(B)) return(NA); b0 <- v50_row(B$b$last)
  na <- function(k) { Bk <- B; Bk$p[["k_vp_vol"]] <- k
    g <- as.data.frame(do.call(rbind, lapply(seq(0.97, 0.70, by = -0.03), function(am) v50_row(v42_step(H, Bk, c(AMIL_cd = am), days = 42)) - b0))); approx(g$SBP, g$Na, xout = -10.3)$y }
  k0 <- 0; a0 <- na(k0); k1 <- 4.7; a1 <- na(k1)
  for (it in 1:6) { if (abs(a1 - target) < 0.02) break; k2 <- k1 + (target - a1)*(k1 - k0)/(a1 - a0); k2 <- min(60, max(0, k2)); k0 <- k1; a0 <- a1; k1 <- k2; a1 <- na(k1) }
  k1 }
