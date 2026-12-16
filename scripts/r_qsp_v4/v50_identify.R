# ==================================================================================================
# WORKFLOW STEP 5: the disease model identified on drug-free physiology (configuration 5.0 candidate).
# Eight parameters, eight observations, listed in model/r_qsp_v4/disease_v50.R. Damped Gauss-Newton on
# log-parameters. No study drug and no amiloride is simulated. What is NOT fitted is printed at the end
# as the test: aldosterone response to salt, creatinine clearance, pulse-wave velocity, baseline potassium.
#
#   Rscript --vanilla scripts/r_qsp_v4/v50_identify.R [max iterations]
# ==================================================================================================

setwd(Sys.getenv("RHTN_ROOT", getwd()))
suppressPackageStartupMessages({ library(rxode2); library(jsonlite) })
source("model/r_qsp_v3/model_v3.R"); source("model/r_qsp_v3/parameters_v3.R")
source("scripts/r_qsp_v3/common.R"); source("model/r_qsp_v4/structure_v4.R")
source("model/r_qsp_v4/harness_v4.R"); source("model/r_qsp_v4/proto_v42.R")
source("model/r_qsp_v4/config_v45.R"); source("model/r_qsp_v4/proto_v50.R"); source("model/r_qsp_v4/disease_v50.R")

args <- commandArgs(TRUE); MAXIT <- if (length(args)) as.integer(args[1]) else 12L
V50_KMODE <- if (length(args) > 1) args[2] else "eA0"
V50_LEVER <- if (length(args) > 2 && args[3] == "power") 1 else 0
H <- v4h_init(paste0("v50_identify_", V50_KMODE, if (V50_LEVER == 1) "_power" else ""), seed = 20261111, cfg_override = V42_CFG,
              note = "disease model 5.0: eight parameters on eight drug-free observations (Pimenta 2009, Young 1983, Hannon 2017)")
A <- v4h_anchors(H)
TH <- c(pn = 3.62, eP = 1.16, tau = 6.3, rd = 0.056, eF = 0.45, aut = 1.09, cv = 3.7, L = 0.42)
LO <- c(pn = 1.0, eP = 0.2, tau = 0.5, rd = 0.01, eF = 0.05, aut = 0.05, cv = 0.8, L = 0.08)
HI <- c(pn = 15, eP = 3.0, tau = 14, rd = 2.0, eF = 2.5, aut = 6.0, cv = 12, L = 1.2)
if (V50_KMODE == "eA0") { k <- setdiff(names(TH), "eF"); TH <- TH[k]; LO <- LO[k]; HI <- HI[k] }
if (V50_KMODE == "free") { TH <- c(TH, eA = 0.45); TH[["eF"]] <- 0.8; LO <- c(LO, eA = 0.005); HI <- c(HI, eA = 2.0) }
cat("potassium law mode:", V50_KMODE, "
")
ev <- function(th) tryCatch(v50_eval(H, A, th), error = function(e) NULL)
ss <- function(e) if (is.null(e)) Inf else sum(e$r^2)
cat("\n=== start ===\n"); E <- ev(TH); v50_show(E); HIST <- list(list(it = 0, th = as.list(TH), ss = ss(E)))
mu <- 0.5; h <- 0.07
for (it in seq_len(MAXIT)) {
  if (is.null(E)) { cat("start point failed\n"); break }
  if (ss(E) < 0.5) break
  J <- sapply(names(TH), function(n) { t2 <- TH; t2[[n]] <- TH[[n]]*exp(h); e2 <- ev(t2); if (is.null(e2)) rep(0, length(E$r)) else (e2$r - E$r)/h })
  ok <- FALSE
  for (k in 1:6) {
    dp <- tryCatch(solve(t(J) %*% J + mu*diag(ncol(J)), -t(J) %*% E$r), error = function(e) NULL); if (is.null(dp)) { mu <- mu*4; next }
    dp <- pmax(pmin(as.numeric(dp), 0.6), -0.6); T2 <- pmin(HI, pmax(LO, TH*exp(dp))); E2 <- ev(T2)
    if (ss(E2) < ss(E)) { TH <- T2; E <- E2; mu <- max(0.02, mu/3); ok <- TRUE; break } else mu <- mu*4 }
  cat(sprintf("\n=== iteration %d (%s, damping %.3g) ===\n", it, if (ok) "accepted" else "no improvement", mu)); v50_show(E)
  HIST[[length(HIST) + 1]] <- list(it = it, th = as.list(TH), ss = ss(E)); if (!ok) break
}
cat("\n=== RESULT ===\n"); v50_show(E)
if (!is.null(E)) {
  cat(sprintf("\n  TEST, not fitted (Pimenta 2009): aldosterone on low against high salt x%.2f (observed 1.33 plasma, 1.41 urinary) | creatinine clearance %+.1f%% (observed -19) | pulse-wave velocity %+.1f%% (observed -8) | baseline potassium %.2f (observed 3.8)\n",
              E$salt$aldo_x, E$salt$dGFR, E$salt$pwv, E$base[["K"]]))
  S60 <- v50_salt(H, E$B, days = 60)
  cat(sprintf("  the same diets held for 60 days: %+.1f/%+.1f, K %+.2f, renin x%.2f, weight %+.2f kg\n", S60$dS, S60$dD, S60$dK, S60$renin_x, S60$weight))
  v4h_save(H, list(mode = V50_KMODE, lever_form = V50_LEVER, theta = as.list(E$th), eF_distal = E$hv$eF, eA_MR = E$hv$eA, young = list(s = E$hv$s, g = E$hv$g, total = E$hv$young_total), UK0 = E$hv$UK0,
                   patient_PR = E$B$PR, fitted = as.list(E$m), residuals = as.list(E$r)), "disease_v50.json")
}
v4h_finish(H, list(history = HIST, final = if (is.null(E)) NULL else list(theta = as.list(E$th), eA = E$hv$eA, fitted = as.list(E$m), residuals = as.list(E$r),
  base = as.list(E$base), salt = E$salt[c("dS", "dD", "dK", "renin_x", "aldo_x", "weight", "dGFR", "pwv", "dNa", "dBV", "dCO")], adx = E$adx)))
cat("\ndone\n")
