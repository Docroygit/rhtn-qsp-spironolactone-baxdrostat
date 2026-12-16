# How far the renin values of the virtual populations cover the values reported in PATHWAY-2 (median 34, IQR 14 to 77 mU/L),
# and how the results behave in the part of the population that lies in the reported range. Reads saved outputs only.
#   Rscript --vanilla scripts/r_qsp_v4/renin_coverage.R        (run from the repository root)
suppressPackageStartupMessages(library(jsonlite))
L <- readLines("scripts/r_qsp_v4/v90_analysis.R")
i0 <- grep("^# ---- pool", L)[1]; i1 <- grep("^POP <- list\\(", L)[1]
eval(parse(text = paste(L[i0:i1], collapse = "\n")))
D <- lapply(setNames(c("sp25", "sp50", "bx1", "bx2"), c("sp25", "sp50", "bx1", "bx2")), function(a) g(a, "w12.S24") - P$SBP0)
if (any(is.na(D$sp50))) stop("column w12.S24 not found")
out <- list()
for (nm in names(POP)) { w <- POP[[nm]]; x <- P$renin_m; q <- wq(x[w > 0], w[w > 0], c(.025, .05, .25, .5, .75, .95, .975))
  inr <- x >= 14 & x <= 77; hi <- x >= 14
  out[[nm]] <- data.frame(population = nm, p2.5 = q[1], p5 = q[2], q1 = q[3], median = q[4], q3 = q[5], p95 = q[6], p97.5 = q[7],
    pct_ge14 = 100*wm(x >= 14, w), pct_ge34 = 100*wm(x >= 34, w), pct_14_77 = 100*wm(inr, w), ess_14_77 = 1/sum((w[inr]/sum(w[inr]))^2),
    median_in_range = wq(x[inr & w > 0], w[inr & w > 0], .5),
    sp50_in_range = wm(D$sp50[inr], w[inr]), bx2_in_range = wm(D$bx2[inr], w[inr]), diff_high_in_range = wm((D$bx2 - D$sp50)[inr], w[inr]),
    sp25_in_range = wm(D$sp25[inr], w[inr]), bx1_in_range = wm(D$bx1[inr], w[inr]), diff_low_in_range = wm((D$bx1 - D$sp25)[inr], w[inr]),
    diff_high_all = wm(D$bx2 - D$sp50, w)) }
out <- do.call(rbind, out); dir.create("reports/r_qsp_v4/tables", recursive = TRUE, showWarnings = FALSE); write.csv(out, "reports/r_qsp_v4/tables/renin_coverage.csv", row.names = FALSE)
print(format(out, digits = 3), row.names = FALSE)
