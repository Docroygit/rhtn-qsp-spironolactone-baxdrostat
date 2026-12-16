# ==================================================================================================
# HELD-OUT SUBGROUP CHECKS (investigator, 12 Nov 2026), existing common population, configuration 8.0. Nothing fitted.
# Only DIFFERENCES BETWEEN SUBGROUPS are compared (several sources have no placebo group or use another reading method).
# A. Spironolactone, Chun 2026 (Hypertens Res 49:2892; post hoc of Lee 2025, n = 113; 12.5 mg raised to 25 mg at week 4 in most):
#    home systolic change at week 12, spironolactone arm, split at the median: higher against lower aldosterone-to-renin ratio
#    -18.8 (SD 11.6) against -9.8 (8.4); lower against higher renin activity -19.1 (11.8) against -10.1 (8.4). About 28 per half.
#    Model: sample matched to Lee 2025 baseline (24-h systolic 144.3, eGFR 95.7, beta-blocker 30%), arm 25 mg, week 12; markers with
#    single-sample noise (P11). Approximation stated: 25 mg from day 0 instead of 12.5 then 25.
# B. Baxdrostat 2 mg, BaxHTN (Flack 2025, Figure 2, office systolic against placebo): eGFR below 60 -8.4 [-17.6, 0.8], at or above 60
#    -10.1 [-13.0, -7.1]; baseline systolic below 145 -8.3 [-13.3, -3.3], at or above 145 -10.7 [-14.1, -7.3].
#    Bax24 (24-hour): baseline 24-h systolic below 140 -13.7, at or above 140 -15.4.
#    No baxdrostat trial reports response by baseline renin or aldosterone.
# ==================================================================================================
setwd(Sys.getenv("RHTN_ROOT", getwd()))
P <- read.csv("runs/r_qsp_v4/20261112_v80_pool_merged/pool_baseline.csv"); AR <- read.csv("runs/r_qsp_v4/20261112_v80_pool_merged/pool_arms.csv"); P <- P[order(P$id), ]
g <- function(arm, col) { a <- AR[AR$arm == arm, ]; a[[col]][match(P$id, a$id)] }
P$off <- P$SBP0 + P$wce + P$e_off; P$ab <- P$SBP0 + P$e_abpm; P$off0 <- P$SBP0 + P$wce
mt <- function(el, tg) { i <- which(el); X <- sapply(names(tg), function(k) (P[[k]][i] - tg[[k]])/sd(P[[k]][i])); f <- function(l) log(mean(exp(X %*% l)))
  o <- optim(rep(0, ncol(X)), f, method = "BFGS"); e <- as.numeric(exp(X %*% o$par)); w <- rep(0, nrow(P)); w[i] <- e/sum(e); w }
wm <- function(x, w) sum(x*w)/sum(w); wmed <- function(x, w) { o <- order(x); x[o][which(cumsum(w[o])/sum(w) >= .5)[1]] }
cat("A. SPIRONOLACTONE, Chun 2026\n"); w <- mt(P$off >= 130 & P$K_scr >= 3.5 & P$K_scr < 5 & P$eGFR0 >= 60, list(SBP0 = 144.3, eGFR0 = 95.7, bb = 0.30))
y <- g("sp25", "w12.Sh") - P$SBP0; set.seed(20261112); R <- replicate(400, { rm <- P$renin0*exp(rnorm(nrow(P), 0, .39)); am <- P$aldo0*exp(rnorm(nrow(P), 0, .29)); ar <- am/rm
  hi <- ar > wmed(ar[w > 0], w[w > 0]); lo <- rm <= wmed(rm[w > 0], w[w > 0])
  c(wm(y[hi], w[hi]), wm(y[!hi], w[!hi]), wm(y[lo], w[lo]), wm(y[!lo], w[!lo])) }); m <- rowMeans(R)
cat(sprintf("  matched sample: effective size %.0f, eGFR %.1f, beta-blocker %.0f%%, mean response %.1f\n", 1/sum(w^2), wm(P$eGFR0, w), 100*wm(P$bb, w), wm(y, w)))
se <- sqrt(11.6^2/28 + 8.4^2/28)
cat(sprintf("  higher minus lower aldosterone-to-renin ratio: observed %.1f [%.1f, %.1f] | model %.1f (halves %.1f and %.1f)\n", -18.8 + 9.8, -9 - 1.96*se, -9 + 1.96*se, m[1] - m[2], m[1], m[2]))
cat(sprintf("  lower minus higher renin:                      observed %.1f [%.1f, %.1f] | model %.1f (halves %.1f and %.1f)\n", -19.1 + 10.1, -9 - 1.96*se, -9 + 1.96*se, m[3] - m[4], m[3], m[4]))
cat("\nB. BAXDROSTAT 2 mg\n"); w <- mt(P$off >= 140 & P$off < 170 & P$K_scr >= 3.5 & P$K_scr < 5 & P$eGFR0 >= 45, list(off0 = 149.1, eGFR0 = 85, bb = 0.34)); y <- g("bx2", "w12.St") - P$SBP0
s <- function(k) wm(y[k], w[k]); d <- function(lo, hi) sqrt(((hi - lo)/3.92)^2)
cat(sprintf("  BaxHTN, eGFR below 60 minus at or above 60: observed %+.1f (SE %.1f) | model %+.1f (%.1f and %.1f; %.0f%% of the sample below 60)\n", -8.4 + 10.1, sqrt(d(-17.6, 0.8)^2 + d(-13.0, -7.1)^2),
  s(P$eGFR0 < 60) - s(P$eGFR0 >= 60), s(P$eGFR0 < 60), s(P$eGFR0 >= 60), 100*wm(P$eGFR0 < 60, w)))
cat(sprintf("  BaxHTN, baseline systolic at or above 145 minus below: observed %+.1f (SE %.1f) | model %+.1f (%.1f and %.1f)\n", -10.7 + 8.3, sqrt(d(-13.3, -3.3)^2 + d(-14.1, -7.3)^2),
  s(P$off >= 145) - s(P$off < 145), s(P$off >= 145), s(P$off < 145)))
w <- mt(P$off >= 140 & P$off <= 170 & P$ab >= 130 & P$K_scr >= 3.5 & P$K_scr < 5 & P$eGFR0 >= 45, list(SBP0 = 140.5, K0 = 4.11, eGFR0 = 86.3, bb = 0.45)); y <- g("bx2", "w12.S24") - P$SBP0
cat(sprintf("  Bax24, baseline 24-h systolic at or above 140 minus below: observed %+.1f | model %+.1f (%.1f and %.1f)\n", -15.4 + 13.7, wm(y[P$ab >= 140], w[P$ab >= 140]) - wm(y[P$ab < 140], w[P$ab < 140]),
  wm(y[P$ab >= 140], w[P$ab >= 140]), wm(y[P$ab < 140], w[P$ab < 140])))
