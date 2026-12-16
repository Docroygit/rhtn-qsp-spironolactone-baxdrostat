# ==================================================================================================
# WORKFLOW STEP 8b: QUANTITATIVE VALIDATION ON HELD-OUT TRIALS with trial-matched effective samples of ONE common
# virtual population (configuration 8.0). No placebo arm: model changes are from each patient's own true baseline
# and are compared with the PLACEBO-CORRECTED changes the trials report.
#
# HELD OUT (nothing in the model was set from them): PATHWAY-2, BaxHTN, Bax24.
# CALIBRATION TRIALS (potassium only was used, at the level of one matched patient): ASPIRANT, BrigHTN. Their other
#   results are shown separately and are not counted as held-out validation.
# For each trial: entry criteria on simulated screening measurements, then weights that reproduce its baseline table
# (pressure by its own measurement method, potassium, eGFR, beta-blocker use). Aldosterone and renin are NOT matched.
#
#   Rscript --vanilla scripts/r_qsp_v4/v80_validate.R [pool tag] [primary|renin|noegfr]
# SENSITIVITY MATCHINGS (12 Nov 2026, added AFTER the primary result was seen; never the main analysis):
#   renin   baseline renin also matched where the trial reports it: PATHWAY-2 median 34 mU/L, Bax24 0.53 of normal
#   noegfr  eGFR not weighted (entry criterion only)
# ==================================================================================================

setwd(Sys.getenv("RHTN_ROOT", getwd()))
suppressPackageStartupMessages({ library(rxode2); library(jsonlite) })
source("model/r_qsp_v3/model_v3.R"); source("model/r_qsp_v3/parameters_v3.R")
source("scripts/r_qsp_v3/common.R"); source("model/r_qsp_v4/structure_v4.R")
source("model/r_qsp_v4/harness_v4.R"); source("model/r_qsp_v4/proto_v42.R")
source("model/r_qsp_v4/config_v80.R")

args <- commandArgs(TRUE); TAG <- if (length(args)) args[1] else "full"; MODE <- if (length(args) > 1) args[2] else "primary"
H <- v4h_init(paste0("v80_validate_", TAG, if (MODE != "primary") paste0("_", MODE)), seed = 20261113, cfg_override = V42_CFG, note = "step 8b: held-out trials against trial-matched effective samples of the common population")
ptr <- fromJSON(sprintf("reports/r_qsp_v4/v80_pool_%s_pointer.json", TAG))
P <- read.csv(file.path(ptr$run, "pool_baseline.csv")); AR <- read.csv(file.path(ptr$run, "pool_arms.csv"))
ok <- names(which(table(AR$id) == length(V80_ARMS))); P <- P[P$id %in% ok, ]; P <- P[order(P$id), ]
val <- function(arm, col) { a <- AR[AR$arm == arm, ]; a[[col]][match(P$id, a$id)] }
P$off_scr <- P$SBP0 + P$wce + P$e_off; P$home_scr <- P$SBP0 + P$home + P$e_home; P$abpm_scr <- P$SBP0 + P$e_abpm
P$off0 <- P$SBP0 + P$wce; P$home0 <- P$SBP0 + P$home; A <- v4h_anchors(H); hv <- v50_healthy(H, A, V50_TH); RN <- hv$renin0
cat(sprintf("\npool '%s': %d patients with all five arms | healthy renin %.1f mU/L\n", TAG, nrow(P), RN))
kok <- function(lo, hi) P$K_scr >= lo & P$K_scr < hi
TR <- list(
  `PATHWAY-2` = list(elig = P$off_scr >= 140 & P$home_scr >= 130 & kok(3.5, 5.4) & P$eGFR0 >= 45 & P$bb == 0, tg = list(home0 = 147.6, K0 = 4.07, eGFR0 = 91.1), sbp = "home0",
     base = "home 147.6 (13.2)/84.2 | K 4.1 (0.5) | eGFR 91.6 | aldosterone about 250-262 | renin 34 mU/L [14-77] | no beta-blocker", held = TRUE),
  BaxHTN = list(elig = P$off_scr >= 140 & P$off_scr < 170 & kok(3.5, 5.0) & P$eGFR0 >= 45, tg = list(off0 = 149.1, eGFR0 = 85, bb = 0.34), sbp = "off0",
     base = "office 149.1/85.8-88.0 | eGFR 85 | beta-blocker 34%", held = TRUE),
  Bax24 = list(elig = P$off_scr >= 140 & P$off_scr <= 170 & P$abpm_scr >= 130 & kok(3.5, 5.0) & P$eGFR0 >= 45, tg = list(SBP0 = 140.5, K0 = 4.11, eGFR0 = 86.3, bb = 0.45), sbp = "SBP0",
     base = "24-h 140.5 (8.4)/79.7 | office 146.9 | K 4.14 (0.42) | eGFR 86.3 (18.1) | aldosterone 211 [144-366] | renin activity 0.53 of normal [0.31-1.54] | beta-blocker 45%", held = TRUE),
  ASPIRANT = list(elig = P$off_scr > 140 & kok(3.5, 5.4), tg = list(SBP0 = 143.1, K0 = 4.17, bb = 0.745), sbp = "SBP0",
     base = "24-h 143.1 (13.5)/81.1 | office 154.9 | K 4.2 (0.5) | beta-blocker 75%", held = FALSE),
  BrigHTN = list(elig = P$off_scr >= 130 & kok(3.5, 5.0) & P$eGFR0 >= 45, tg = list(off0 = 148.0, K0 = 4.10, eGFR0 = 83.6, bb = 0.58), sbp = "off0",
     base = "office 148/88 | K 4.04-4.25 | eGFR 81-85.5 | beta-blocker 58%", held = FALSE))
P$lren <- log(P$renin0)
if (MODE == "noegfr") for (nm in names(TR)) TR[[nm]]$tg$eGFR0 <- NULL
if (MODE == "renin") { TR[["PATHWAY-2"]]$tg$lren <- log(34); TR$Bax24$tg$lren <- log(0.53*RN) }
cat(sprintf("matching: %s\n", MODE))
RES <- list()
line <- function(lab, m, obs, lo = NA, hi = NA, fmt = "%+.1f") { v <- if (is.na(lo)) "" else if (m >= lo && m <= hi) "inside" else "OUTSIDE"
  cat(sprintf(paste0("    %-34s model ", fmt, "   observed ", fmt, "%s  %s\n"), lab, m, obs, if (is.na(lo)) "" else sprintf(paste0(" [", fmt, ", ", fmt, "]"), lo, hi), v)); list(model = m, obs = obs, lo = lo, hi = hi, verdict = v) }
for (nm in names(TR)) { t <- TR[[nm]]; M <- v80_match(P, t$elig, t$tg); w <- M$w
  cat(sprintf("\n=== %s (%s) ===\n  eligible %d of %d; effective sample size %.0f\n  trial baseline: %s\n", nm, if (t$held) "HELD OUT" else "calibration trial: potassium was used", M$n, nrow(P), M$ess, t$base))
  if (M$ess < 20) { cat("  effective sample too small\n"); next }
  aq <- wq(P$aldo0, w, c(.25, .5, .75)); rq <- wq(P$renin0, w, c(.25, .5, .75))
  cat(sprintf("  matched sample: pressure (%s) %.1f (SD %.1f); true 24-h %.1f/%.1f | K %.2f (true SD %.2f) | eGFR %.1f (%.1f) | beta-blocker %.0f%% | NOT matched: aldosterone %.0f [%.0f-%.0f], renin %.1f mU/L [%.1f-%.1f] = %.2f of normal, Na %.1f\n",
    t$sbp, wmean(P[[t$sbp]], w), wsd(P[[t$sbp]], w), wmean(P$SBP0, w), wmean(P$DBP0, w), wmean(P$K0, w), wsd(P$K0, w), wmean(P$eGFR0, w), wsd(P$eGFR0, w), 100*wmean(P$bb, w), aq[2], aq[1], aq[3],
    rq[2], rq[1], rq[3], rq[2]/RN, wmean(P$Na0, w)))
  d <- function(arm, col, b) wmean(val(arm, col) - P[[b]], w); pc <- function(arm, col, b, k = 1) 100*(wq(k*val(arm, col)/P[[b]], w, 0.5) - 1); ev <- function(arm, col) 100*wmean(as.numeric(val(arm, col)), w)
  R <- list()
  if (nm == "PATHWAY-2") { a <- "sp2550"
    R$home12 <- line("home systolic, week 12 (50 mg)", d(a, "w12.Sh", "SBP0"), -10.2, -11.7, -8.74)
    R$homeavg <- line("home systolic, weeks 6 and 12", (d(a, "w6.Sh", "SBP0") + d(a, "w12.Sh", "SBP0"))/2, -8.70, -9.72, -7.69)
    R$clinic <- line("clinic systolic, weeks 6 and 12", (d(a, "w6.St", "SBP0") + d(a, "w12.St", "SBP0"))/2, -9.92, -11.3, -8.59)
    R$dbp <- line("clinic diastolic, weeks 6 and 12", (d(a, "w6.Dt", "DBP0") + d(a, "w12.Dt", "DBP0"))/2, -4.8, -6.8, -2.8)
    R$K12 <- line("potassium, week 12", d(a, "w12.K", "K0"), 0.40, 0.30, 0.50, "%+.2f"); R$K6 <- line("potassium, week 6 (25 mg)", d(a, "w6.K", "K0"), 0.33, 0.23, 0.43, "%+.2f")
    R$Na <- line("sodium, week 12", d(a, "w12.Na", "Na0"), -2.0, -3.0, -1.1); R$gfr <- line("eGFR, week 12", d(a, "w12.GFR", "eGFR0"), -10.2, -17.6, -2.7)
    R$creat <- line("creatinine %, week 12", pc(a, "w12.creat", "creat0"), 7.5); R$aldo <- line("aldosterone %, week 12 (median)", pc(a, "w12.aldo", "aldo0"), NA); R$renin <- line("renin, fold (median)", 1 + pc(a, "w12.renin", "renin0", 1.67)/100, NA, fmt = "%.2f") }
  if (nm == "BaxHTN") { R$s1 <- line("1 mg office systolic", d("bx1", "w12.St", "SBP0"), -8.7, -11.5, -5.8); R$d1 <- line("1 mg office diastolic", d("bx1", "w12.Dt", "DBP0"), -3.3, -5.2, -1.4)
    R$s2 <- line("2 mg office systolic", d("bx2", "w12.St", "SBP0"), -9.8, -12.6, -7.0); R$d2 <- line("2 mg office diastolic", d("bx2", "w12.Dt", "DBP0"), -3.9, -5.7, -2.0)
    R$k1 <- line("1 mg potassium", d("bx1", "w12.K", "K0"), 0.30, NA, NA, "%+.2f"); R$k2 <- line("2 mg potassium", d("bx2", "w12.K", "K0"), 0.425, 0.33, 0.52, "%+.2f")
    R$a2 <- line("2 mg aldosterone % (median)", pc("bx2", "w12.aldo", "aldo0"), -59); R$e55 <- line("2 mg potassium above 5.5, %", ev("bx2", "gt55"), 11.1, fmt = "%.1f")
    R$e55b <- line("1 mg potassium above 5.5, %", ev("bx1", "gt55"), 6.1, fmt = "%.1f"); R$e60 <- line("2 mg above 6.0, %", ev("bx2", "gt60"), 3.0, fmt = "%.1f"); R$e60c <- line("2 mg above 6.0 confirmed, %", ev("bx2", "gt60c"), 1.1, fmt = "%.1f") }
  if (nm == "Bax24") { a <- "bx2"; R$s24 <- line("2 mg 24-hour systolic", d(a, "w12.S24", "SBP0"), -14.0, -17.2, -10.8); R$d24 <- line("2 mg 24-hour diastolic", d(a, "w12.D24", "DBP0"), -6.8, -8.8, -4.8)
    R$so <- line("2 mg office systolic", d(a, "w12.St", "SBP0"), -10.3, -14.9, -5.6); R$do <- line("2 mg office diastolic", d(a, "w12.Dt", "DBP0"), -5.0)
    R$aldo <- line("aldosterone % (median)", pc(a, "w12.aldo", "aldo0"), -76); R$renin <- line("renin, fold (median)", 1 + pc(a, "w12.renin", "renin0", 1.67)/100, 2.6, fmt = "%.2f")
    R$gfr <- line("eGFR", d(a, "w12.GFR", "eGFR0"), -8.3, -11.7, -4.9); R$e55 <- line("potassium above 5.5, %", ev(a, "gt55"), 12, fmt = "%.1f"); R$e60 <- line("above 6.0, %", ev(a, "gt60"), 5, fmt = "%.1f")
    R$e60c <- line("above 6.0 confirmed, %", ev(a, "gt60c"), 3, fmt = "%.1f"); R$lt35 <- line("potassium below 3.5, %", ev(a, "lt35"), 2, fmt = "%.1f"); R$K <- line("potassium", d(a, "w12.K", "K0"), NA, fmt = "%+.2f") }
  if (nm == "ASPIRANT") { a <- "sp25"; R$K <- line("potassium, week 8 (USED)", d(a, "w8.K", "K0"), 0.30, 0.13, 0.47, "%+.2f"); R$s24 <- line("24-hour systolic, week 8", d(a, "w8.S24", "SBP0"), -6.6, -11.2, -2.0)
    R$d24 <- line("24-hour diastolic", d(a, "w8.D24", "DBP0"), -1.0, -3.7, 1.7); R$so <- line("office systolic", d(a, "w8.St", "SBP0"), -6.5, -12.2, -0.8); R$do <- line("office diastolic", d(a, "w8.Dt", "DBP0"), -2.5, -5.9, 0.9)
    R$creat <- line("creatinine %", pc(a, "w8.creat", "creat0"), 8.6) }
  if (nm == "BrigHTN") { ob <- list(bx05 = c(0.27, -2.7, -1.2, -2.7), bx1 = c(0.44, -8.1, -1.1, -8.0), bx2 = c(0.37, -11.0, -2.4, -10.8))
    for (a in names(ob)) { o <- ob[[a]]; R[[paste(a, "K")]] <- line(paste(a, "potassium (USED)"), d(a, "w12.K", "K0"), o[1], o[1] - 0.15, o[1] + 0.15, "%+.2f")
      R[[paste(a, "S")]] <- line(paste(a, "office systolic"), d(a, "w12.St", "SBP0"), o[2], if (a == "bx05") NA else o[2] - 5.4, if (a == "bx05") NA else o[2] + 5.4)
      R[[paste(a, "Na")]] <- line(paste(a, "sodium"), d(a, "w12.Na", "Na0"), o[3], o[3] - 1.0, o[3] + 1.0); R[[paste(a, "gfr")]] <- line(paste(a, "eGFR"), d(a, "w12.GFR", "eGFR0"), o[4], o[4] - 4.1, o[4] + 4.1) } }
  RES[[nm]] <- list(n_eligible = M$n, ess = M$ess, held_out = t$held, results = R) }
hin <- unlist(lapply(RES[sapply(RES, `[[`, "held_out")], function(x) sapply(x$results, function(r) r$verdict))); hin <- hin[hin != ""]
cat(sprintf("\nHELD-OUT COMPARISONS WITH AN INTERVAL: %d, inside %d, outside %d\n", length(hin), sum(hin == "inside"), sum(hin == "OUTSIDE")))
v4h_finish(H, list(pool = ptr$run, n = nrow(P), trials = RES, held_out_inside = sum(hin == "inside"), held_out_total = length(hin)))
cat("\ndone\n")
