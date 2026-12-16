# ==================================================================================================
# ROBUSTNESS COPY of v80_calibrate.R (13 Nov 2026): settings from V90_RISE, V90_ADX, V90_FBB, V90_HALF, V90_LABEL; writes its own pointer.
# WORKFLOW STEP 8a, OPTION 1 (investigator, 11 Nov 2026): the one value per drug that pharmacology cannot fix
# is set from POTASSIUM ONLY in that drug's smaller, earlier trial. PATHWAY-2, BaxHTN and Bax24 are not touched.
#
#   BAXDROSTAT      the share of receptor drive that is not aldosterone (A16; its rise under synthase inhibition
#                   stays at the "modest" 1.5). The share is physiology, so the disease model is re-identified at
#                   every trial value. Data: BrigHTN (Freeman 2023 NEJM), Table S9, serum potassium change against
#                   the placebo change at week 12: 0.5 mg +0.27, 1 mg +0.44, 2 mg +0.37 (n = 69, 69, 67; SD of
#                   change 0.38 to 0.48, so SE of each difference about 0.078).
#   SPIRONOLACTONE  potency KI_MR. Data: ASPIRANT (Vaclavik 2011), Table 2, serum potassium at 8 weeks on 25 mg:
#                   +0.3 against 0.0 on placebo.
# Each trial is represented by a patient with that trial's baseline pressure and beta-blocker use.
# Pressure, sodium, kidney function and aldosterone of the SAME two trials are printed but were not used.
#
#   Rscript --vanilla scripts/r_qsp_v4/v80_calibrate.R [IC50 to use for baxdrostat]
# ==================================================================================================

setwd(Sys.getenv("RHTN_ROOT", getwd()))
suppressPackageStartupMessages({ library(rxode2); library(jsonlite) })
source("model/r_qsp_v3/model_v3.R"); source("model/r_qsp_v3/parameters_v3.R")
source("scripts/r_qsp_v3/common.R"); source("model/r_qsp_v4/structure_v4.R")
source("model/r_qsp_v4/harness_v4.R"); source("model/r_qsp_v4/proto_v42.R")
source("model/r_qsp_v4/config_v60.R")

args <- commandArgs(TRUE); IC50 <- if (length(args)) as.numeric(args[1]) else V60_PD$IC50_bax
# ROBUSTNESS (plan 4.4): one structural assumption moved, then EVERYTHING re-identified and re-fitted as in step 8a.
RISE <- as.numeric(Sys.getenv("V90_RISE", "1.5")); ADX <- as.numeric(Sys.getenv("V90_ADX", "-36")); FBB <- as.numeric(Sys.getenv("V90_FBB", "0.35")); HALF <- as.numeric(Sys.getenv("V90_HALF", "12")); LAB <- Sys.getenv("V90_LABEL", "base")
V50_DOC[["rise"]] <- RISE; V50_OBS$adx <- ADX; V50_FBB <- FBB; V60_PD$k_MR <- log(2)/(HALF*60)
H <- v4h_init(paste0("v90_robust_", LAB), seed = 20261113, cfg_override = V42_CFG, note = sprintf("robustness: rise %g, adrenalectomy target %g, beta-blocker factor %g, effect half-life %g h", RISE, ADX, FBB, HALF))
A <- v4h_anchors(H)
BR <- data.frame(dose = c(0.5, 1, 2), dK = c(0.27, 0.44, 0.37), se = 0.078)
TR <- list(BrigHTN = list(SBP = 148.0, PP = 60.2, bb = 0.58), ASPIRANT = list(SBP = 143.1, PP = 62.0, bb = 0.745))
ST <- new.env(); ST$TH <- V50_TH; ST$PR <- 3.0
bx <- function() c(Imax_bax = 1, IC50_bax = IC50)
evalf <- function(f) { V50_DOC[["f"]] <<- f; V50_KVP <<- 0
  E <- v50_gn(H, A, ST$TH, maxit = 8); if (is.null(E)) return(NULL); ST$TH <- E$th
  V50_KVP <<- v50_kvp_solve(H, E$th, E$hv); hv <- v50_healthy(H, A, E$th)
  B <- v50_patient(H, E$th, hv, SBP = TR$BrigHTN$SBP, PP = TR$BrigHTN$PP, diet = V50_DIET$uk, PR0 = ST$PR, bb = TR$BrigHTN$bb); if (is.null(B)) return(NULL); ST$PR <- B$PR
  R <- lapply(BR$dose, function(d) v42_arm(H, B, "bax", data.frame(day = 0, dose = d), 84, extra = bx())); k <- sapply(R, function(r) r$K[["mean24"]])
  cat(sprintf("  share %.3f | identification residual %.2f | lever %.3f, eA %.3f, eF %.3f | BrigHTN potassium %+.2f %+.2f %+.2f (observed +0.27 +0.44 +0.37) | misfit %.2f\n", f, sum(E$r^2),
              E$th[["L"]], hv$eA, hv$eF, k[1], k[2], k[3], sum(((k - BR$dK)/BR$se)^2)))
  list(f = f, E = E, kvp = V50_KVP, hv = hv, B = B, R = R, K = k, ss = sum(((k - BR$dK)/BR$se)^2)) }
cat(sprintf("\n=== BAXDROSTAT: share of receptor drive that is not aldosterone (IC50 %.2f ng/mL, rise %.2f) ===\n", IC50, V50_DOC[["rise"]]))
G <- lapply(if (RISE < 1.3) c(0.30, 0.40, 0.50) else if (RISE > 1.7) c(0.05, 0.12, 0.20) else c(0.10, 0.20, 0.30), evalf); G <- Filter(Negate(is.null), G)
for (it in 1:3) { f <- sapply(G, `[[`, "f"); s <- sapply(G, `[[`, "ss"); o <- order(s)[1:3]; q <- coef(lm(s[o] ~ f[o] + I(f[o]^2)))
  fn <- if (is.finite(q[3]) && q[3] > 0) -q[2]/(2*q[3]) else f[which.min(s)] + 0.05; fn <- min(0.6, max(0.01, fn)); if (min(abs(fn - f)) < 0.008) break
  e <- evalf(fn); if (!is.null(e)) G[[length(G) + 1]] <- e }
best <- G[[which.min(sapply(G, `[[`, "ss"))]]; e <- evalf(best$f); if (!is.null(e)) best <- e   # leave the globals at the chosen value
FS <- best$f; TH <- best$E$th; hv <- best$hv
cat(sprintf("\n  chosen share %.3f (misfit %.2f on 3 doses); disease model: %s; k_vp_vol %.3f\n", FS, best$ss, paste(sprintf("%s %.3g", names(TH), TH), collapse = ", "), best$kvp))

cat("\n=== SPIRONOLACTONE: potency from ASPIRANT potassium (+0.30 at 25 mg, 8 weeks) ===\n")
BA <- v50_patient(H, TH, hv, SBP = TR$ASPIRANT$SBP, PP = TR$ASPIRANT$PP, diet = V50_DIET$uk, PR0 = best$B$PR, bb = TR$ASPIRANT$bb)
spK <- function(ki) v42_arm(H, BA, "spiro", data.frame(day = 0, dose = 25), 56, extra = c(KI_MR = ki, k_MR = V60_PD$k_MR))$K[["mean24"]] - 0.30
a <- 100; b <- 220; fa <- spK(a); fb <- spK(b); KI <- NA
for (it in 1:12) { if (fa*fb > 0) { if (fa > 0) { a <- b; fa <- fb; b <- b*1.6; fb <- spK(b) } else { b <- a; fb <- fa; a <- a/1.6; fa <- spK(a) }; next }
  KI <- exp(log(a) - fa*(log(b) - log(a))/(fb - fa)); fm <- spK(KI); if (abs(fm) < 0.002) break; if (fm > 0) { a <- KI; fa <- fm } else { b <- KI; fb <- fm } }
cat(sprintf("  KI_MR %.1f nM (provisional value was 150)\n", KI))
SP <- c(KI_MR = KI, k_MR = V60_PD$k_MR)

rd <- function(r, B) { L <- B$b$last; o <- r$out; c(St = r$SBP[["trough"]], S24 = r$SBP[["mean24"]], Sh = r$SBP[["home"]], Dt = r$DBP[["trough"]], D24 = r$DBP[["mean24"]], K = r$K[["mean24"]],
  aldo = 100*(mean(o$aldosterone_pmol_L)/L$aldosterone_pmol_L - 1), renin = mean(o$plasma_renin_concentration)/L$plasma_renin_concentration, Na = mean(o$Na_concentration) - L$Na_concentration,
  GFR = mean(o$GFR_ml_min) - L$GFR_ml_min, creat = 100*(mean(o$serum_creatinine_concentration)/L$serum_creatinine_concentration - 1)) }
pr <- function(lab, x, obs) cat(sprintf("  %-22s | office %+6.1f/%+5.1f | 24-h %+6.1f/%+5.1f | K %+.2f | aldosterone %+4.0f%% | renin x%.1f | Na %+.1f | eGFR %+5.1f | %s\n", lab, x[["St"]], x[["Dt"]],
                                x[["S24"]], x[["D24"]], x[["K"]], x[["aldo"]], x[["renin"]], x[["Na"]], x[["GFR"]], obs))
OUT <- list()
cat("\n=== THE TWO CALIBRATION TRIALS: potassium was used, everything else was not ===\n")
ob <- c("office -2.7 | Na -1.2 | eGFR -2.7", "office -8.1 | Na -1.1 | eGFR -8.0", "office -11.0 | Na -2.4 | eGFR -10.8")
for (i in 1:3) { x <- rd(best$R[[i]], best$B); OUT[[sprintf("BrigHTN bax %g", BR$dose[i])]] <- as.list(x); pr(sprintf("BrigHTN bax %g mg", BR$dose[i]), x, ob[i]) }
x <- rd(v42_arm(H, BA, "spiro", data.frame(day = 0, dose = 25), 56, extra = SP), BA); OUT[["ASPIRANT spiro 25"]] <- as.list(x)
pr("ASPIRANT spiro 25 mg", x, "office -6.5/-2.5 | 24-h -6.6 [-11.2,-2.0]/-1.0 | creatinine +7 umol/L | Na 0")

cat("\n=== HELD-OUT TRIALS, one patient matched to each trial (pressure, beta-blocker use); population version follows ===\n")
B2 <- v50_patient(H, TH, hv, SBP = 147.6, PP = 63.4, diet = V50_DIET$uk, PR0 = best$B$PR, bb = V50_BB[["pathway2"]])
x6 <- rd(v42_arm(H, B2, "spiro", data.frame(day = 0, dose = 25), 42, extra = SP), B2); x12 <- rd(v42_arm(H, B2, "spiro", data.frame(day = c(0, 42), dose = c(25, 50)), 84, extra = SP), B2)
OUT[["PATHWAY-2 wk6"]] <- as.list(x6); OUT[["PATHWAY-2 wk12"]] <- as.list(x12)
cat(sprintf("  PATHWAY-2, spironolactone 25 mg week 6 then 50 mg week 12 (home pressure = morning and evening mean)\n    home systolic: week 6 %+.1f, week 12 %+.1f, both visits %+.1f | observed about -7.0, -10.2 [-11.7,-8.74], -8.70 [-9.72,-7.69]\n", x6[["Sh"]], x12[["Sh"]], (x6[["Sh"]] + x12[["Sh"]])/2))
cat(sprintf("    clinic systolic, both visits %+.1f (observed -9.92 [-11.3,-8.59]) | diastolic 24-h week 12 %+.1f | K week 6 %+.2f, week 12 %+.2f (observed +0.33, +0.40) | Na %+.1f (-2.0) | eGFR %+.1f (-10.2) | creatinine %+.1f%% (+7.5%%) | aldosterone %+.0f%% | renin x%.1f\n",
            (x6[["St"]] + x12[["St"]])/2, x12[["D24"]], x6[["K"]], x12[["K"]], x12[["Na"]], x12[["GFR"]], x12[["creat"]], x12[["aldo"]], x12[["renin"]]))
B3 <- v50_patient(H, TH, hv, SBP = 149.1, PP = 63.3, diet = V50_DIET$uk, PR0 = best$B$PR, bb = V50_BB[["baxhtn"]])
for (d in c(1, 2)) { x <- rd(v42_arm(H, B3, "bax", data.frame(day = 0, dose = d), 84, extra = bx()), B3); OUT[[sprintf("BaxHTN bax %g", d)]] <- as.list(x)
  pr(sprintf("BaxHTN bax %g mg", d), x, if (d == 1) "office -8.7 [-11.5,-5.8] / -3.3 [-5.2,-1.4]" else "office -9.8 [-12.6,-7.0] / -3.9 [-5.7,-2.0] | K +0.425") }
B4 <- v50_patient(H, TH, hv, SBP = 140.5, PP = 60.8, diet = V50_DIET$uk, PR0 = best$B$PR, bb = V50_BB[["bax24"]])
x <- rd(v42_arm(H, B4, "bax", data.frame(day = 0, dose = 2), 84, extra = bx()), B4); OUT[["Bax24 bax 2"]] <- as.list(x)
pr("Bax24 bax 2 mg", x, "24-h -14.0 [-17.2,-10.8] / -6.8 [-8.8,-4.8] | office -10.3 [-14.9,-5.6] / -5.0 | aldosterone -76% | renin about x2.6 | eGFR -8.3")
BC <- v50_patient(H, TH, hv, SBP = 143.0, PP = 61.9, diet = V50_DIET$uk, PR0 = best$B$PR, bb = 0.225)
CM <- sapply(list(sp25 = list("spiro", 25, SP), sp50 = list("spiro", 50, SP), bx1 = list("bax", 1, bx()), bx2 = list("bax", 2, bx())), function(a) rd(v42_arm(H, BC, a[[1]], data.frame(day = 0, dose = a[[2]]), 84, extra = a[[3]]), BC)[c("S24", "K")])
cat(sprintf("ROBUST %-10s | share %.3f, misfit %.2f, KI %.0f | sp25 %+.2f sp50 %+.2f bx1 %+.2f bx2 %+.2f | bx2-sp50 %+.2f, bx1-sp25 %+.2f | K sp50 %+.2f bx2 %+.2f\n", LAB, FS, best$ss, KI, CM[1, 1], CM[1, 2], CM[1, 3], CM[1, 4], CM[1, 4] - CM[1, 2], CM[1, 3] - CM[1, 1], CM[2, 2], CM[2, 4]))
v4h_save(H, list(f_share = FS, rise = V50_DOC[["rise"]], theta = as.list(TH), eA_MR = hv$eA, eF_distal = hv$eF, k_vp_vol = best$kvp, KI_MR = KI, k_MR = V60_PD$k_MR, Imax_bax = 1,
                 IC50_bax = IC50, mode = V50_KMODE, lever_form = V50_LEVER, brightn_K = best$K, brightn_misfit = best$ss), "calibration_v80.json")
v4h_finish(H, list(share_scan = lapply(G, function(g) list(f = g$f, ss = g$ss, K = g$K)), chosen = list(f = FS, KI_MR = KI, theta = as.list(TH), kvp = best$kvp), predictions = OUT))
cat("\ndone\n")
