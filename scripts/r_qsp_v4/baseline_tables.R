# Baseline characteristics of the three virtual populations (Supplementary Table S10).
# Uses the pool, the simulated readings and the weights exactly as defined in scripts/r_qsp_v4/v90_analysis.R (same lines, same
# seed); simulates nothing. Output: reports/r_qsp_v4/tables/baseline_virtual_populations.csv
#   Rscript --vanilla scripts/r_qsp_v4/baseline_tables.R        (run from the repository root)
suppressPackageStartupMessages(library(jsonlite))
L <- readLines("scripts/r_qsp_v4/v90_analysis.R")
i0 <- grep("^# ---- pool", L)[1]; i1 <- grep("^POP <- list\\(", L)[1]
eval(parse(text = paste(L[i0:i1], collapse = "\n")))
f_ms <- function(x, w, d = 1) sprintf(paste0("%.", d, "f (%.", d, "f)"), wm(x, w), wsd(x, w))
f_mi <- function(x, w, d = 0) { q <- wq(x[w > 0], w[w > 0], c(.5, .25, .75)); sprintf(paste0("%.", d, "f (%.", d, "f to %.", d, "f)"), q[1], q[2], q[3]) }
f_pc <- function(z, w) sprintf("%.1f", 100*wm(z, w))
rows <- list(
  `Patients in the pool meeting the entry criteria, n`   = function(w) sprintf("%d", sum(w > 0)),
  `Effective sample size`                                 = function(w) sprintf("%.0f", 1/sum((w/sum(w))^2)),
  `True systolic pressure, mmHg`                          = function(w) f_ms(P$SBP0, w),
  `True diastolic pressure, mmHg`                         = function(w) f_ms(P$DBP0, w),
  `True pulse pressure, mmHg`                             = function(w) f_ms(P$SBP0 - P$DBP0, w),
  `Office systolic reading, mmHg`                         = function(w) f_ms(P$off_scr, w),
  `Home systolic reading, mmHg`                           = function(w) f_ms(P$home_scr, w),
  `24 hour systolic pressure, mmHg`                       = function(w) f_ms(P$abpm_scr, w),
  `Serum potassium reading, mmol/L`                       = function(w) f_ms(P$K_scr, w, 2),
  `True plasma potassium, mmol/L`                         = function(w) f_ms(P$K0, w, 2),
  `Serum sodium, mmol/L`                                  = function(w) f_ms(P$Na0, w),
  `Serum creatinine, mg/dL`                               = function(w) f_ms(P$creat0, w, 2),
  `eGFR, mL/min/1.73 m2`                                  = function(w) f_ms(P$eGFR0, w),
  `eGFR below 60 mL/min/1.73 m2, %`                       = function(w) f_pc(P$eGFR0 < 60, w),
  `Aldosterone, pmol/L, median (IQR)`                     = function(w) f_mi(P$aldo_m, w),
  `Renin, mU/L, median (IQR)`                             = function(w) f_mi(P$renin_m, w, 1),
  `Aldosterone to renin ratio, pmol/mU, median (IQR)`     = function(w) f_mi(P$arr_m, w),
  `24 hour urinary sodium, mmol/day`                      = function(w) f_ms(P$na, w, 0),
  `24 hour urinary potassium, mmol/day`                   = function(w) f_ms(P$kin, w, 0),
  `Beta blocker, %`                                       = function(w) f_pc(P$bb == 1, w))
T <- data.frame(characteristic = names(rows), check.names = FALSE)
for (nm in names(POP)) T[[nm]] <- sapply(rows, function(f) f(POP[[nm]]))
dir.create("reports/r_qsp_v4/tables", recursive = TRUE, showWarnings = FALSE); write.csv(T, "reports/r_qsp_v4/tables/baseline_virtual_populations.csv", row.names = FALSE)
print(T, row.names = FALSE, right = FALSE)
