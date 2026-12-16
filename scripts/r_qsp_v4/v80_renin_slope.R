# ==================================================================================================
# WORKFLOW STEP 8b, HELD-OUT CHECK OF HETEROGENEITY (investigator, 12 Nov 2026): does the spironolactone response vary
# with baseline renin, aldosterone and their ratio as PATHWAY-2 found? Nothing in the model was set from these slopes.
# OBSERVED (Williams 2018, Lancet Diabetes Endocrinol 6:464, Figure 3, substudy 1, n = 126; home systolic response to
# spironolactone, mean of weeks 6 and 12), mmHg per 10-fold change of the baseline marker:
#   renin +6.86 (r2 0.116) | aldosterone -9.85 (r2 0.034) | aldosterone-to-renin ratio -6.87 (r2 0.138)
#   baseline: renin 33 mU/L (14-77), aldosterone 262 pmol/L (179-352)
# MODEL: the PATHWAY-2 matched sample of the common population (primary matching), arm 25 then 50 mg. Slopes are scale-free
# in the marker, so the offset of the model renin scale does not enter. The trial regressed on ONE blood sample, so the
# model markers get single-sample noise (P11: SD of log 0.29 aldosterone, 0.39 renin); slopes on true values also shown.
# r2 of the model has no pressure-measurement noise and is NOT comparable with the trial.
#   Rscript --vanilla scripts/r_qsp_v4/v80_renin_slope.R [pool tag]
# ==================================================================================================
setwd(Sys.getenv("RHTN_ROOT", getwd()))
suppressPackageStartupMessages({ library(rxode2); library(jsonlite) })
source("model/r_qsp_v3/model_v3.R"); source("model/r_qsp_v3/parameters_v3.R")
source("scripts/r_qsp_v3/common.R"); source("model/r_qsp_v4/structure_v4.R")
source("model/r_qsp_v4/harness_v4.R"); source("model/r_qsp_v4/proto_v42.R")
source("model/r_qsp_v4/config_v80.R")
args <- commandArgs(TRUE); TAG <- if (length(args)) args[1] else "merged"
H <- v4h_init(paste0("v80_renin_slope_", TAG), seed = 20261113, cfg_override = V42_CFG, note = "step 8b: spironolactone response against baseline renin, aldosterone and ratio; PATHWAY-2 substudy 1")
ptr <- fromJSON(sprintf("reports/r_qsp_v4/v80_pool_%s_pointer.json", TAG))
P <- read.csv(file.path(ptr$run, "pool_baseline.csv")); AR <- read.csv(file.path(ptr$run, "pool_arms.csv"))
ok <- names(which(table(AR$id) == length(V80_ARMS))); P <- P[P$id %in% ok, ]; P <- P[order(P$id), ]
a <- AR[AR$arm == "sp2550", ]; a <- a[match(P$id, a$id), ]
P$off_scr <- P$SBP0 + P$wce + P$e_off; P$home_scr <- P$SBP0 + P$home + P$e_home; P$home0 <- P$SBP0 + P$home
elig <- P$off_scr >= 140 & P$home_scr >= 130 & P$K_scr >= 3.5 & P$K_scr < 5.4 & P$eGFR0 >= 45 & P$bb == 0
M <- v80_match(P, elig, list(home0 = 147.6, K0 = 4.07, eGFR0 = 91.1)); w <- M$w; i <- w > 0
y <- ((a$w6.Sh + a$w12.Sh)/2 - P$SBP0)[i]; dK <- (a$w12.K - P$K0)[i]; w <- w[i]; ren <- P$renin0[i]; ald <- P$aldo0[i]
fit <- function(x, yy = y) { m <- lm(yy ~ x, weights = w); c(slope = unname(coef(m)[2]), r2 = summary(m)$r.squared) }
set.seed(20261113); NS <- 400
sim <- replicate(NS, { rm <- ren*exp(rnorm(length(ren), 0, 0.39)); am <- ald*exp(rnorm(length(ald), 0, 0.29))
  c(fit(log10(rm)), fit(log10(am)), fit(log10(am/rm)), kr = fit(log10(rm), dK)[["slope"]]) })
ms <- rowMeans(sim); tr <- c(fit(log10(ren)), fit(log10(ald)), fit(log10(ald/ren)))
cat(sprintf("\nPATHWAY-2 matched sample: eligible %d, effective size %.0f | response mean %.1f, SD between patients %.1f\n", M$n, M$ess, wmean(y, w), wsd(y, w)))
cat(sprintf("\n  %-28s | %9s | %22s | %18s\n", "mmHg per 10-fold of baseline", "observed", "model, one sample", "model, true value"))
ob <- c(6.86, -9.85, -6.87); o2 <- c(0.116, 0.034, 0.138); nm <- c("renin", "aldosterone", "aldosterone-to-renin ratio")
for (k in 1:3) cat(sprintf("  %-28s | %+9.2f | %+8.2f (r2 %.2f)       | %+8.2f (r2 %.2f)\n", nm[k], ob[k], ms[2*k - 1], ms[2*k], tr[2*k - 1], tr[2*k]))
cat(sprintf("  (trial r2: %.3f, %.3f, %.3f; these include pressure-measurement noise, the model r2 do not)\n", o2[1], o2[2], o2[3]))
q <- function(x, p) wq(x, w, p); t3 <- cut(ren, c(-Inf, q(ren, 1/3), q(ren, 2/3), Inf), labels = c("lowest", "middle", "highest"))
cat("\n  by third of baseline renin (true values): response, potassium change at week 12\n")
for (l in levels(t3)) { j <- t3 == l; cat(sprintf("    %-8s renin median %5.1f mU/L | home systolic %+6.1f | potassium %+.2f\n", l, wq(ren[j], w[j], .5), wmean(y[j], w[j]), wmean(dK[j], w[j]))) }
cat(sprintf("  potassium change per 10-fold renin (one sample): %+.3f mmol/L\n", ms[["kr"]]))
v4h_finish(H, list(pool = ptr$run, ess = M$ess, observed = list(renin = 6.86, aldo = -9.85, arr = -6.87), model_one_sample = as.list(ms), model_true = as.list(tr)))
cat("\ndone\n")
