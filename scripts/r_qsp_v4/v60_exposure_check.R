# ==================================================================================================
# WORKFLOW STEP 6a: EXPOSURE CHECK of the two pharmacokinetic modules, attached to disease model 5.0.
# Pharmacokinetics only; no drug effect is read here. Kinetics do not depend on the physiology in this model.
#
# ACCEPTANCE LIMITS, fixed before the run.
#   BAXDROSTAT (prescribing information, section 12.3; Freeman 2023 supplement, Table 1)
#     single 2 mg: Cmax 19 ng/mL                       accept 15.2 to 22.8 (within 20%)
#                  AUC to infinity 711 h*ng/mL (CV 32%)   accept 483 to 939 (within one CV)
#                  time of peak 2.5 h (range 1 to 5)     accept 1 to 5
#     repeated:    effective half-life 26 h (23 to 32)   accept 23 to 32
#                  accumulation 1.96 to 2.51             accept 1.96 to 2.51
#                  steady state by day 8                 accept at least 90% of the day-14 trough on day 8
#     dose-proportional between 1 and 2 mg               accept exact (the module is linear)
#   SPIRONOLACTONE and three metabolites (prescribing information, section 12.3; Gardiner 1989 day-1 profiles
#   on disk for the parent and canrenone, 100 mg)
#     half-lives: parent 1.4 h, canrenone 16.5 h, TMS 13.8 h, HTMS 15 h      accept within 25%
#     time of peak: parent 2.6 h, canrenone 4.3 h                              accept within 1 h
#     day-1 profile, parent and canrenone: model inside mean +/- 1 SD at 8 of the 10 sampling times or more
#   NOT a test (no verifiable source on disk): peak concentrations of TMS and HTMS; they are printed.
#
#   Rscript --vanilla scripts/r_qsp_v4/v60_exposure_check.R
# ==================================================================================================

setwd(Sys.getenv("RHTN_ROOT", getwd()))
suppressPackageStartupMessages({ library(rxode2); library(jsonlite) })
source("model/r_qsp_v3/model_v3.R"); source("model/r_qsp_v3/parameters_v3.R")
source("scripts/r_qsp_v3/common.R"); source("model/r_qsp_v4/structure_v4.R")
source("model/r_qsp_v4/harness_v4.R"); source("model/r_qsp_v4/proto_v42.R")
source("model/r_qsp_v4/config_v60.R")

H <- v4h_init("v60_exposure_check", seed = 20261111, cfg_override = V42_CFG, note = "step 6a: exposure check of both pharmacokinetic modules on disease model 5.0")
A <- v4h_anchors(H); hv <- v50_healthy(H, A, V50_TH); N <- hv$N
pk <- function(drug, dose, days, by = 15) { ev <- v3_regimen(drug, data.frame(day = 0, dose = dose), days) |> et(time = seq(0, (days + 10)*1440, by = by))
  y <- N$b$state; y[grep("^cum_", names(y))] <- 0; v3_solve(v4h_model(), N$p, y, ev, rtol = V4H_RTOL_WORK, method = V4H_METHOD) }
auc <- function(t, c) sum(diff(t)*(head(c, -1) + tail(c, -1))/2)
thalf <- function(t, c, lo, hi) { i <- t >= lo & t <= hi & c > 0; log(2)/(-coef(lm(log(c[i]) ~ t[i]))[[2]]) }
RES <- list(); ok <- function(x, lo, hi) if (isTRUE(x >= lo && x <= hi)) "PASS" else "FAIL"

cat("\n=== BAXDROSTAT ===\n")
o <- pk("bax", 2, 1); th <- o$time/60; c1 <- o$C_bx
cmax <- max(c1); tmax <- th[which.max(c1)]; tz <- thalf(th, c1, 96, 240); aucinf <- auc(th, c1) + tail(c1, 1)*tz/log(2)
o2 <- pk("bax", 2, 14); t2 <- o2$time/60; c2 <- o2$C_bx
a1 <- auc(t2[t2 <= 24], c2[t2 <= 24]); a14 <- auc(t2[t2 >= 312 & t2 <= 336], c2[t2 >= 312 & t2 <= 336]); R <- a14/a1
teff <- 24*log(2)/log(R/(R - 1)); tr <- function(d) c2[which.min(abs(t2 - 24*d))]; ss8 <- tr(8)/tr(14)
o1 <- pk("bax", 1, 1)
B <- list(c("single 2 mg: peak concentration, ng/mL", cmax, 15.2, 22.8, "19"), c("single 2 mg: AUC to infinity, h*ng/mL", aucinf, 483, 939, "711 (CV 32%)"),
          c("single 2 mg: time of peak, h", tmax, 1, 5, "2.5 (1 to 5)"), c("effective half-life from accumulation, h", teff, 23, 32, "26 (23 to 32)"),
          c("accumulation, AUC day 14 / day 1", R, 1.96, 2.51, "1.96 to 2.51"), c("day-8 trough as a fraction of day 14", ss8, 0.90, 1.05, "steady state by day 8"),
          c("peak, 1 mg / 2 mg", max(o1$C_bx)/cmax, 0.499, 0.501, "0.5 (dose-proportional)"))
for (b in B) { v <- as.numeric(b[2]); RES[[b[1]]] <- list(model = v, verdict = ok(v, as.numeric(b[3]), as.numeric(b[4])))
  cat(sprintf("  %-44s %9.3f   reported %-22s %s\n", b[1], v, b[5], RES[[b[1]]]$verdict)) }
cat(sprintf("  also: terminal half-life %.1f h; steady-state 2 mg peak %.1f, trough %.1f, average %.1f ng/mL; 1 mg average %.1f ng/mL\n", tz, max(c2[t2 >= 312 & t2 <= 336]),
            tr(14), a14/24, a14/48))

cat("\n=== SPIRONOLACTONE AND METABOLITES, 100 mg ===\n")
s1 <- pk("spiro", 100, 1, by = 10); ts <- s1$time/60; s15 <- pk("spiro", 100, 15, by = 10); t15 <- s15$time/60; w <- t15 >= 336 & t15 <= 360
SP <- list(c("C_sp", "parent", 1.4, 2.6, 2, 8), c("C_cn", "canrenone", 16.5, 4.3, 30, 96), c("C_tm", "TMS", 13.8, NA, 30, 96), c("C_ht", "HTMS", 15, NA, 30, 96))
MW <- c(C_sp = 416.57, C_cn = 340.46, C_tm = 388.52, C_ht = 404.52)
for (x in SP) { cc <- s1[[x[1]]]; hl <- thalf(ts, cc, as.numeric(x[5]), as.numeric(x[6])); tm <- ts[which.max(cc)]; lab <- as.numeric(x[3])
  v1 <- ok(hl, 0.75*lab, 1.25*lab); RES[[paste(x[2], "half-life")]] <- list(model = hl, verdict = v1)
  line <- sprintf("  %-10s half-life %5.1f h (label %4.1f) %s | peak day 1 %6.1f ng/mL at %.1f h", x[2], hl, lab, v1, max(cc), tm)
  if (!is.na(x[4])) { v2 <- ok(tm, as.numeric(x[4]) - 1, as.numeric(x[4]) + 1); RES[[paste(x[2], "time of peak")]] <- list(model = tm, verdict = v2)
    line <- paste0(line, sprintf(" (label %.1f h) %s", as.numeric(x[4]), v2)) }
  c15 <- s15[[x[1]]][w]; a15 <- auc(t15[w], c15); a01 <- auc(ts[ts <= 24], cc[ts <= 24])
  cat(line, sprintf("| day 15: peak %6.1f, accumulation %.2f\n", max(c15), a15/a01)) }
G <- read.csv("Evidence/Gardiner1989_spiro_PK.csv")
for (d in c("spironolactone", "canrenone")) { g <- G[G$Drug == d & G$Day == 1, ]; col <- if (d == "spironolactone") "C_sp" else "C_cn"
  m <- approx(ts*60, s1[[col]], xout = g$Time_min)$y; inside <- abs(m - g$Conc_ng_ml) <= pmax(g$SD, 1)
  v <- if (sum(inside) >= 8) "PASS" else "FAIL"; RES[[paste(d, "day-1 profile")]] <- list(inside = sum(inside), n = nrow(g), verdict = v)
  cat(sprintf("  Gardiner day-1 profile, %-14s: model inside mean +/- 1 SD at %d of %d times  %s\n      time h  %s\n      observed %s\n      model    %s\n", d, sum(inside), nrow(g), v,
              paste(sprintf("%5.1f", g$Time_min/60), collapse = " "), paste(sprintf("%5.0f", g$Conc_ng_ml), collapse = " "), paste(sprintf("%5.0f", m), collapse = " "))) }

cat("\n=== EXPOSURE AT THE TRIAL DOSES, steady state, 24-hour average (descriptive) ===\n")
for (ds in c(25, 50)) { z <- pk("spiro", ds, 15, by = 10); tz2 <- z$time/60; ww <- tz2 >= 336 & tz2 <= 360
  nm <- sapply(names(MW), function(k) mean(z[[k]][ww])/MW[[k]]*1000); RES[[sprintf("spiro %d mg nM", ds)]] <- as.list(nm)
  cat(sprintf("  spironolactone %2d mg: parent %.0f, canrenone %.0f, TMS %.0f, HTMS %.0f nM; sum %.0f nM (peak %.0f, trough %.0f)\n", ds, nm[1], nm[2], nm[3], nm[4], sum(nm),
              max(z$I_MR[ww]), tail(z$I_MR[ww], 1))) }
nf <- sum(sapply(RES, function(r) identical(r$verdict, "FAIL")))
cat(sprintf("\nSTEP 6a: %d checks, %d failed\n", sum(sapply(RES, function(r) !is.null(r$verdict))), nf))
v4h_finish(H, list(checks = RES, failed = nf))
cat("\ndone\n")
