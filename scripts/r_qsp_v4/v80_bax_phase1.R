# ==================================================================================================
# WORKFLOW STEP 8a (repeat of step 6b at the calibrated share): baxdrostat action on aldosterone synthesis, HEALTHY VOLUNTEERS only.
# Freeman 2023 (Hypertens Res; phase 1, 10 days, normal-salt and low-salt cohorts), Figure 2: change from
# day -1 in aldosterone AUC 0-12 h, 90% CI limits digitised, each cohort corrected for its own placebo group.
#   IDENTIFIED: Imax and IC50 from DAY 1 (a single dose, before the body's counter-regulation develops).
#   TEST, not fitted: DAY 10 aldosterone (counter-regulation at steady state), potassium (Supplementary Figure 5).
# The volunteers are the healthy person of disease model 5.0 on each cohort's diet. No patient, no trial outcome.
#
#   Rscript --vanilla scripts/r_qsp_v4/v80_bax_phase1.R
# ==================================================================================================

setwd(Sys.getenv("RHTN_ROOT", getwd()))
suppressPackageStartupMessages({ library(rxode2); library(jsonlite) })
source("model/r_qsp_v3/model_v3.R"); source("model/r_qsp_v3/parameters_v3.R")
source("scripts/r_qsp_v3/common.R"); source("model/r_qsp_v4/structure_v4.R")
source("model/r_qsp_v4/harness_v4.R"); source("model/r_qsp_v4/proto_v42.R")
source("model/r_qsp_v4/config_v80.R")

H <- v4h_init("v80_bax_phase1", seed = 20261111, cfg_override = V42_CFG, note = "step 8a: baxdrostat Imax and IC50 re-fitted on phase 1 day 1 at the calibrated non-aldosterone share")
A <- v4h_anchors(H); hv <- v50_healthy(H, A, V50_TH)
lr <- function(lo, hi) c(m = (log1p(lo/100) + log1p(hi/100))/2, se = (log1p(hi/100) - log1p(lo/100))/(2*qnorm(0.95)))
RAW <- list(
  d1  = list(NS = list(pl = c(-40.1, 0.8),  `0.5` = c(-47.0, -13.6), `1.5` = c(-68.3, -49.9), `2.5` = c(-77.2, -59.8)),
             LS = list(pl = c(-15.0, 25.3), `2.5` = c(-81.3, -73.4), `5` = c(-85.7, -80.3))),
  d10 = list(NS = list(pl = c(-45.6, -4.9), `0.5` = c(-38.7, -0.6),  `1.5` = c(-74.5, -60.6), `2.5` = c(-63.2, -33.8)),
             LS = list(pl = c(-53.1, -29.4), `2.5` = c(-78.0, -68.1), `5` = c(-77.8, -68.7))))
tab <- do.call(rbind, lapply(names(RAW), function(dy) do.call(rbind, lapply(names(RAW[[dy]]), function(dt) { g <- RAW[[dy]][[dt]]; pl <- lr(g$pl[1], g$pl[2])
  do.call(rbind, lapply(setdiff(names(g), "pl"), function(ds) { a <- lr(g[[ds]][1], g[[ds]][2])
    data.frame(day = dy, diet = dt, dose = as.numeric(ds), y = a[["m"]] - pl[["m"]], se = sqrt(a[["se"]]^2 + pl[["se"]]^2)) })) }))))
tab$obs <- 100*expm1(tab$y); tab$lo <- 100*expm1(tab$y - 1.645*tab$se); tab$hi <- 100*expm1(tab$y + 1.645*tab$se)
KOBS <- c(0.06, 0.27, 0.04, -0.14, 0.08)   # Supplementary Figure 5, placebo-corrected day-10 change, cohorts in the order below
DIET <- list(NS = c(Na_intake_rate = 102/1440, Kin = 85/1440), LS = c(Na_intake_rate = 67.5/1440, Kin = 85/1440))
HV <- lapply(DIET, function(d) v60_volunteer(H, A, hv, d))
cat("\n=== HEALTHY VOLUNTEERS (5.0 physiology, each cohort diet) ===\n")
for (nm in names(HV)) with(HV[[nm]]$b$last, cat(sprintf("  %-11s %.1f/%.1f, K %.2f, aldosterone %.0f pmol/L, renin %.1f mU/L\n", if (nm == "NS") "normal salt" else "low salt", SBP, DBP,
  plasma_K_mmol, aldosterone_pmol_L, v50_mU(plasma_renin_concentration))))
GRID <- seq(0, 720, by = 30)
sim <- function(B, dose, ndose, Imax, IC50) { p <- B$p; p[["Imax_bax"]] <- Imax; p[["IC50_bax"]] <- IC50
  tt <- sort(unique(c(GRID, if (ndose > 1) (ndose - 1)*1440 + GRID, seq(0, ndose*1440, by = 1440))))
  ev <- v3_regimen("bax", data.frame(day = 0, dose = dose), ndose) |> et(time = tt); y <- B$b$state; y[grep("^cum_", names(y))] <- 0
  o <- v3_solve(v4h_model(), p, y, ev, rtol = V4H_RTOL_WORK, method = V4H_METHOD); L <- B$b$last
  w1 <- o[o$time <= 720, ]; wN <- o[o$time >= (ndose - 1)*1440 & o$time <= (ndose - 1)*1440 + 720, ]
  list(r1 = mean(w1$aldosterone_pmol_L)/L$aldosterone_pmol_L, rN = mean(wN$aldosterone_pmol_L)/L$aldosterone_pmol_L, inhN = mean(wN$bax_inh),
       dK = mean(wN$plasma_K_mmol) - L$plasma_K_mmol, renin = mean(wN$plasma_renin_concentration)/L$plasma_renin_concentration,
       dNa = mean(wN$Na_concentration) - L$Na_concentration, dS = mean(wN$SBP) - L$SBP) }
d1 <- tab[tab$day == "d1", ]
obj <- function(th) { m <- sapply(seq_len(nrow(d1)), function(i) log(sim(HV[[d1$diet[i]]], d1$dose[i], 1, plogis(th[1]), exp(th[2]))$r1)); sum(((m - d1$y)/d1$se)^2) }
fit <- optim(c(qlogis(0.97), log(5.5)), obj, method = "Nelder-Mead", control = list(maxit = 160, reltol = 1e-6)); IMAX <- plogis(fit$par[1]); IC50 <- exp(fit$par[2])
cat(sprintf("\n=== IDENTIFIED ON DAY 1 (five cohorts, two parameters): Imax %.3f, IC50 %.2f ng/mL; objective %.2f ===\n", IMAX, IC50, fit$value))
cat(sprintf("  %-5s %-11s %4s | %21s | %8s | %s\n", "day", "diet", "mg", "observed % (90% CI)", "model %", "role"))
PRED <- list(); k <- 0
for (i in seq_len(nrow(tab))) { r <- sim(HV[[tab$diet[i]]], tab$dose[i], 10, IMAX, IC50); m <- 100*((if (tab$day[i] == "d1") r$r1 else r$rN) - 1)
  ins <- m >= tab$lo[i] && m <= tab$hi[i]; PRED[[i]] <- list(day = tab$day[i], diet = tab$diet[i], dose = tab$dose[i], obs = tab$obs[i], model = m, inside = ins, dK = r$dK, renin = r$renin, inh = r$inhN, dNa = r$dNa, dS = r$dS)
  cat(sprintf("  %-5s %-11s %4.1f | %+6.1f [%+6.1f, %+6.1f] | %+8.1f | %s\n", if (tab$day[i] == "d1") "1" else "10", if (tab$diet[i] == "NS") "normal salt" else "low salt", tab$dose[i],
              tab$obs[i], tab$lo[i], tab$hi[i], m, if (tab$day[i] == "d1") "fitted" else if (ins) "TEST: inside" else "TEST: OUTSIDE")) }
cat("\n=== DAY 10, other markers (not fitted) ===\n")
cat(sprintf("  %-11s %4s | %10s | %10s %9s | %8s | %8s | %8s\n", "diet", "mg", "inhibition", "K model", "observed", "renin x", "Na", "systolic"))
for (x in PRED[sapply(PRED, function(q) q$day == "d10")]) { k <- k + 1
  cat(sprintf("  %-11s %4.1f | %9.0f%% | %+10.2f %+9.2f | %8.2f | %+8.2f | %+8.1f\n", if (x$diet == "NS") "normal salt" else "low salt", x$dose, 100*x$inh, x$dK, KOBS[k], x$renin, x$dNa, x$dS)) }
ss <- sapply(c(0.5, 1, 2), function(d) sim(HV$NS, d, 14, IMAX, IC50)$inhN)
cat(sprintf("\n  steady-state inhibition of synthesis, 0-12 h mean: 0.5 mg %.0f%%, 1 mg %.0f%%, 2 mg %.0f%%\n", 100*ss[1], 100*ss[2], 100*ss[3]))
v4h_save(H, list(Imax_bax = IMAX, IC50_bax = IC50, objective = fit$value), "bax_pd.json")
v4h_finish(H, list(Imax_bax = IMAX, IC50_bax = IC50, objective = fit$value, table = PRED, n_day10_inside = sum(sapply(PRED, function(q) q$day == "d10" && q$inside))))
cat("\ndone\n")
