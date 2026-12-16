# ==================================================================================================
# WORKFLOW STEP 9: TRIAL SIMULATION ANALYSIS (plan: docs/CTS_PLAN_STEP9.md). Written 12 Nov 2026 BEFORE any step 9 result was seen.
# Configuration 8.0, arm set config_v90.R, pool chunks v90_pool_c*. No placebo arm. No verdict of equivalence or non-inferiority.
#
# ENDPOINT   true time-averaged systolic and diastolic pressure of the model, week 12, change from the patient's own baseline.
# POPULATIONS (entry on simulated screening readings, then weights that reproduce mean AND spread of the baseline table):
#   A "PATHWAY-2-like"  no beta-blocker; home reading 147.6 (SD 13.2); potassium reading 4.1 (0.5); eGFR 91.1
#   B "Bax24-like"      24-hour reading 140.5 (8.4); potassium reading 4.14 (0.42); eGFR 86.3; beta-blocker 45%
#   C combined          A and B in equal weight
# ARMS       sp25, sp50, bx1, bx2; titration: start low, raise at week 4 if the home reading is 130 or above and the potassium
#            reading below 5.0 (rule of Lee 2025), assembled per patient from the low-dose arm and the all-raised arm.
# POTASSIUM  readings at weeks 1, 2, 4, 8, 12 with the D4-24 measurement model; above 5.5 and above 6.0. Not reported: below 3.5.
# BAXDROSTAT SUBGROUPS BY RENIN OR ALDOSTERONE REST ON THE SHARED-PATHWAY ASSUMPTION (no trial data); labelled in the output.
# Simulation uncertainty only (SE of the weighted mean); uncertainty of the model assumptions is the separate sensitivity analysis.
#
#   Rscript --vanilla scripts/r_qsp_v4/v90_analysis.R [tag]
# ==================================================================================================

setwd(Sys.getenv("RHTN_ROOT", getwd()))
suppressPackageStartupMessages(library(jsonlite))
args <- commandArgs(TRUE); TAG <- if (length(args)) args[1] else "full"
OUT <- file.path("runs/r_qsp_v4", paste0(format(Sys.time(), "%Y%m%dT%H%M%S"), "_v90_analysis_", TAG)); dir.create(OUT, recursive = TRUE)

# ---- pool ------------------------------------------------------------------------------------------------------------
pf <- Sys.glob("reports/r_qsp_v4/v90_pool_c*_pointer.json"); PL <- list(); AL <- list()
for (f in pf) { k <- as.integer(sub(".*_c([0-9]+)_pointer.json", "\\1", f)); r <- fromJSON(f)$run; if (!file.exists(file.path(r, "pool_arms.csv"))) next
  p <- read.csv(file.path(r, "pool_baseline.csv")); a <- read.csv(file.path(r, "pool_arms.csv")); p$id <- p$id + 10000*k; a$id <- a$id + 10000*k; PL[[f]] <- p; AL[[f]] <- a }
P <- do.call(rbind, PL); AR <- do.call(rbind, AL); ARMS <- c("sp25", "sp50", "bx1", "bx2", "sp25t50", "bx1t2")
ok <- as.integer(names(which(table(AR$id[AR$arm %in% ARMS]) == length(ARMS)))); P <- P[P$id %in% ok, ]; P <- P[order(P$id), ]; N <- nrow(P)
g <- function(arm, col) { a <- AR[AR$arm == arm, ]; a[[col]][match(P$id, a$id)] }
VIS <- c(7, 14, 28, 56, 84); KM <- lapply(setNames(ARMS, ARMS), function(a) sapply(VIS, function(d) g(a, paste0("K", d))))
set.seed(20261114)
P$off_scr <- P$SBP0 + P$wce + P$e_off; P$home_scr <- P$SBP0 + P$home + P$e_home; P$abpm_scr <- P$SBP0 + P$e_abpm
P$aldo_m <- P$aldo0*exp(rnorm(N, 0, 0.29)); P$renin_m <- P$renin0*exp(rnorm(N, 0, 0.39)); P$arr_m <- P$aldo_m/P$renin_m
cat(sprintf("\npool: %d chunks, %d patients with all six arms\n", length(PL), N))

# ---- helpers ---------------------------------------------------------------------------------------------------------
wm <- function(x, w) sum(x*w)/sum(w); wse <- function(x, w) { w <- w/sum(w); sqrt(sum(w^2*(x - sum(w*x))^2)) }
wsd <- function(x, w) sqrt(wm((x - wm(x, w))^2, w)); wq <- function(x, w, p) { o <- order(x); cw <- cumsum(w[o])/sum(w); sapply(p, function(q) x[o][which(cw >= q)[1]]) }
ms <- function(x, w) sprintf("%+.2f (%.2f)", wm(x, w), wse(x, w))
match_pop <- function(el, mu, sg = list()) { i <- which(el); X <- cbind(sapply(names(mu), function(k) (P[[k]][i] - mu[[k]])/sd(P[[k]][i])),
    if (length(sg)) sapply(names(sg), function(k) ((P[[k]][i] - mu[[k]])^2 - sg[[k]]^2)/sd(P[[k]][i])^2))
  f <- function(l) log(mean(exp(X %*% l))); gr <- function(l) { e <- as.numeric(exp(X %*% l)); colSums(X*e)/sum(e) }
  o <- optim(rep(0, ncol(X)), f, gr, method = "BFGS", control = list(maxit = 1000, reltol = 1e-13)); e <- as.numeric(exp(X %*% o$par)); w <- rep(0, N); w[i] <- e/sum(e)
  list(w = w, ess = 1/sum(w^2), n = length(i), conv = o$convergence) }
kok <- function(lo, hi) P$K_scr >= lo & P$K_scr < hi
MA <- match_pop(P$off_scr >= 140 & P$home_scr >= 130 & kok(3.5, 5.4) & P$eGFR0 >= 45 & P$bb == 0, list(home_scr = 147.6, K_scr = 4.1, eGFR0 = 91.1), list(home_scr = 13.2, K_scr = 0.5))
MB <- match_pop(P$off_scr >= 140 & P$off_scr <= 170 & P$abpm_scr >= 130 & kok(3.5, 5.0) & P$eGFR0 >= 45, list(abpm_scr = 140.5, K_scr = 4.14, eGFR0 = 86.3, bb = 0.45), list(abpm_scr = 8.4, K_scr = 0.42))
POP <- list(`A PATHWAY-2-like` = MA$w, `B Bax24-like` = MB$w, `C combined` = (MA$w + MB$w)/2)
cat("\n=== 0. POPULATIONS (matched against reported baseline; unmatched markers shown) ===\n")
BT <- do.call(rbind, lapply(names(POP), function(nm) { w <- POP[[nm]]; data.frame(population = nm, ess = round(1/sum(w^2)), true_SBP = wm(P$SBP0, w), true_SBP_sd = wsd(P$SBP0, w), true_DBP = wm(P$DBP0, w),
  home_reading = wm(P$home_scr, w), home_sd = wsd(P$home_scr, w), abpm_reading = wm(P$abpm_scr, w), abpm_sd = wsd(P$abpm_scr, w), office_reading = wm(P$off_scr, w), K_reading = wm(P$K_scr, w), K_sd = wsd(P$K_scr, w),
  true_K = wm(P$K0, w), eGFR = wm(P$eGFR0, w), eGFR_sd = wsd(P$eGFR0, w), beta_blocker = 100*wm(P$bb, w), aldo_median = wq(P$aldo_m, w, .5), aldo_q1 = wq(P$aldo_m, w, .25), aldo_q3 = wq(P$aldo_m, w, .75),
  renin_median = wq(P$renin_m, w, .5), renin_q1 = wq(P$renin_m, w, .25), renin_q3 = wq(P$renin_m, w, .75), Na = wm(P$Na0, w), urinary_Na = wm(P$na, w), urinary_K = wm(P$kin, w)) }))
print(format(BT, digits = 4), row.names = FALSE); write.csv(BT, file.path(OUT, "0_populations.csv"), row.names = FALSE)
cat("  reported: PATHWAY-2 home 147.6 (13.2), K 4.1 (0.5), eGFR 91.1, aldosterone 262 [179-352], renin 34 [14-77], no beta-blocker | Bax24 24-h 140.5 (8.4), K 4.14 (0.42), eGFR 86.3, aldosterone 211 [144-366], beta-blocker 45%\n")

# ---- 1 and 3. transport and dose response -----------------------------------------------------------------------------
D <- lapply(setNames(ARMS, ARMS), function(a) data.frame(dS = g(a, "w12.S24") - P$SBP0, dD = g(a, "w12.D24") - P$DBP0, dK = g(a, "w12.K") - P$K0, dNa = g(a, "w12.Na") - P$Na0, dG = g(a, "w12.GFR") - P$eGFR0,
  aldo = g(a, "w12.aldo")/P$aldo0, renin = 1.67*g(a, "w12.renin")/P$renin0))
cat("\n=== 1 and 3. EACH DRUG AND DOSE IN EACH POPULATION (week 12, change from own baseline; simulation SE in brackets) ===\n"); T1 <- list()
for (nm in names(POP)) { w <- POP[[nm]]; cat(sprintf("  %s\n", nm))
  for (a in c("sp25", "sp50", "bx1", "bx2")) { d <- D[[a]]; T1[[paste(nm, a)]] <- data.frame(population = nm, arm = a, dSBP = wm(d$dS, w), se = wse(d$dS, w), dDBP = wm(d$dD, w), dK = wm(d$dK, w), dNa = wm(d$dNa, w), dGFR = wm(d$dG, w),
      aldo_pct = 100*(wq(d$aldo, w, .5) - 1), renin_fold = wq(d$renin, w, .5), sd_between = wsd(d$dS, w))
    cat(sprintf("    %-5s systolic %s | diastolic %+.2f | K %+.2f | Na %+.2f | eGFR %+.1f | aldosterone %+.0f%% | renin x%.2f | SD between patients %.1f\n", a, ms(d$dS, w), wm(d$dD, w), wm(d$dK, w), wm(d$dNa, w), wm(d$dG, w),
                100*(wq(d$aldo, w, .5) - 1), wq(d$renin, w, .5), wsd(d$dS, w))) }
  for (pr in list(c("bx2", "sp50"), c("bx1", "sp25"), c("sp50", "sp25"), c("bx2", "bx1"), c("bx2", "sp25"), c("bx1", "sp50"))) { x <- D[[pr[1]]]$dS - D[[pr[2]]]$dS
    cat(sprintf("    paired difference %-5s minus %-5s: systolic %s | K %+.3f\n", pr[1], pr[2], ms(x, w), wm(D[[pr[1]]]$dK - D[[pr[2]]]$dK, w))) } }
T1 <- do.call(rbind, T1); write.csv(T1, file.path(OUT, "1_transport_dose.csv"), row.names = FALSE)
cat("  the same patients, drug of the OTHER trial: spironolactone in B, baxdrostat in A (rows above). Observed in the source trials (other reading methods, placebo-corrected): PATHWAY-2 spironolactone 25-50 mg -8.70 home; Bax24 baxdrostat 2 mg -14.0 24-h, -10.3 office\n")

# ---- potassium readings: common random numbers across strategies ---------------------------------------------------------
NR <- 300; set.seed(20261115)
NOISE <- lapply(seq_len(NR), function(r) { dl <- matrix(rnorm(N*5, 0, .186) + rbinom(N*5, 1, .11)*rexp(N*5, 1/.32), N); list(a = dl + matrix(rnorm(N*5, 0, .279), N), b = dl + matrix(rnorm(N*5, 0, .279), N)) })
NOISE1 <- lapply(seq_len(NR), function(r) { dl <- matrix(rnorm(N*5, 0, .186) + rbinom(N*5, 1, .11)*rexp(N*5, 1/.32), N); list(a = dl + matrix(rexp(N*5, 1/.279), N) - .279, b = dl + matrix(rexp(N*5, 1/.279), N) - .279) })
events <- function(TK, w, NZ = NOISE) { r <- sapply(NZ, function(z) { k1 <- TK + z$a; k2 <- TK + z$b; c(gt55 = wm(rowSums(k1 > 5.5) > 0, w), gt60 = wm(rowSums(k1 > 6) > 0, w), gt60c = wm(rowSums(k1 > 6 & k2 > 6) > 0, w)) })
  m <- 100*rowMeans(r); n <- 1/sum((w/sum(w))^2); c(m, lo55 = 100*max(0, m[["gt55"]]/100 - 1.96*sqrt(m[["gt55"]]/100*(1 - m[["gt55"]]/100)/n)), hi55 = 100*(m[["gt55"]]/100 + 1.96*sqrt(m[["gt55"]]/100*(1 - m[["gt55"]]/100)/n)),
                                              lo60 = 100*max(0, m[["gt60"]]/100 - 1.96*sqrt(m[["gt60"]]/100*(1 - m[["gt60"]]/100)/n)), hi60 = 100*(m[["gt60"]]/100 + 1.96*sqrt(m[["gt60"]]/100*(1 - m[["gt60"]]/100)/n))) }

# ---- 4. titration ----------------------------------------------------------------------------------------------------
set.seed(20261116); eh <- rnorm(N, 0, 5); ek <- rnorm(N, 0, .186) + rnorm(N, 0, .279)
TIT <- list(spiro = list(lo = "sp25", hi = "sp50", up = "sp25t50"), bax = list(lo = "bx1", hi = "bx2", up = "bx1t2")); T4 <- list()
cat("\n=== 4. TITRATION (raise at week 4 if home reading >= 130 and potassium reading < 5.0) AND 5. BENEFIT AGAINST RISK ===\n")
for (nm in names(POP)) { w <- POP[[nm]]; cat(sprintf("  %s\n", nm))
  for (dn in names(TIT)) { t <- TIT[[dn]]; hr <- g(t$lo, "w4.Sh") + P$home + eh; kr <- g(t$lo, "K28") + ek; up <- hr >= 130 & kr < 5.0
    S <- list(low = list(dS = D[[t$lo]]$dS, K = KM[[t$lo]]), titrate = list(dS = ifelse(up, D[[t$up]]$dS, D[[t$lo]]$dS), K = ifelse(matrix(up, N, 5), KM[[t$up]], KM[[t$lo]])), high = list(dS = D[[t$hi]]$dS, K = KM[[t$hi]]))
    for (sn in names(S)) { s <- S[[sn]]; e <- events(s$K, w); ctl <- 100*wm((P$SBP0 + s$dS + P$home) < 130, w)
      T4[[paste(nm, dn, sn)]] <- data.frame(population = nm, drug = dn, strategy = sn, titrated_pct = if (sn == "titrate") 100*wm(up, w) else NA, dSBP = wm(s$dS, w), se = wse(s$dS, w), controlled_pct = ctl,
        gt55 = e[["gt55"]], gt55_lo = e[["lo55"]], gt55_hi = e[["hi55"]], gt60 = e[["gt60"]], gt60_lo = e[["lo60"]], gt60_hi = e[["hi60"]], gt60_confirmed = e[["gt60c"]])
      cat(sprintf("    %-5s %-8s %s systolic %s | home level below 130: %4.1f%% | K above 5.5: %4.1f%% [%.1f-%.1f] | above 6.0: %3.1f%% [%.1f-%.1f] | confirmed %.1f%%\n", dn, sn,
        if (sn == "titrate") sprintf("(%2.0f%% raised)", 100*wm(up, w)) else "             ", ms(s$dS, w), ctl, e[["gt55"]], e[["lo55"]], e[["hi55"]], e[["gt60"]], e[["lo60"]], e[["hi60"]], e[["gt60c"]])) }
    cat(sprintf("          in those raised: gain %+.2f mmHg, potassium %+.2f | titrate against start high: systolic %+.2f, K above 5.5 %+.1f points\n", wm((D[[t$up]]$dS - D[[t$lo]]$dS)[up], w[up]), wm((g(t$up, "w12.K") - g(t$lo, "w12.K"))[up], w[up]),
      wm(S$titrate$dS - S$high$dS, w), T4[[paste(nm, dn, "titrate")]]$gt55 - T4[[paste(nm, dn, "high")]]$gt55)) } }
T4 <- do.call(rbind, T4); write.csv(T4, file.path(OUT, "4_5_titration_benefit_risk.csv"), row.names = FALSE)

# ---- 6. subgroups ----------------------------------------------------------------------------------------------------
MK <- list(renin = P$renin_m, aldosterone = P$aldo_m, `aldosterone-to-renin ratio` = P$arr_m, potassium = P$K_scr, sodium = P$Na0, eGFR = P$eGFR0, creatinine = P$creat0, `urinary sodium` = P$na, `urinary potassium` = P$kin)
cat("\n=== 6. SUBGROUPS BY BASELINE MARKER (thirds; systolic change; BAXDROSTAT BY RENIN OR ALDOSTERONE = SHARED-PATHWAY ASSUMPTION) ===\n"); T6 <- list(); T6h <- list()
for (nm in names(POP)) { w <- POP[[nm]]; cat(sprintf("  %s\n    %-27s | %-22s | %-22s | %-22s | drug difference bx2 - sp50 (low, mid, high)\n", nm, "marker (low, mid, high)", "sp50", "bx2", "K rise sp50 / bx2"))
  for (mk in names(MK)) { x <- MK[[mk]]; q <- wq(x[w > 0], w[w > 0], c(1/3, 2/3)); lv <- cut(x, c(-Inf, q, Inf), labels = c("low", "mid", "high")); r <- list()
    for (l in levels(lv)) { j <- lv == l & w > 0; for (a in c("sp25", "sp50", "bx1", "bx2")) { e <- if (a %in% c("sp50", "bx2")) events(KM[[a]], w*j, NOISE[1:60]) else c(gt55 = NA)
        T6[[paste(nm, mk, l, a)]] <- data.frame(population = nm, marker = mk, level = l, arm = a, marker_median = wq(x[j], w[j], .5), dSBP = wm(D[[a]]$dS[j], w[j]), se = wse(D[[a]]$dS[j], w[j]), dK = wm(D[[a]]$dK[j], w[j]), gt55 = e[["gt55"]]) }
      r[[l]] <- c(sp = wm(D$sp50$dS[j], w[j]), bx = wm(D$bx2$dS[j], w[j]), ksp = wm(D$sp50$dK[j], w[j]), kbx = wm(D$bx2$dK[j], w[j])) }
    cat(sprintf("    %-27s | %+6.1f %+6.1f %+6.1f | %+6.1f %+6.1f %+6.1f | %.2f/%.2f %.2f/%.2f %.2f/%.2f | %+5.2f %+5.2f %+5.2f\n", mk, r$low[["sp"]], r$mid[["sp"]], r$high[["sp"]], r$low[["bx"]], r$mid[["bx"]], r$high[["bx"]],
      r$low[["ksp"]], r$low[["kbx"]], r$mid[["ksp"]], r$mid[["kbx"]], r$high[["ksp"]], r$high[["kbx"]], r$low[["bx"]] - r$low[["sp"]], r$mid[["bx"]] - r$mid[["sp"]], r$high[["bx"]] - r$high[["sp"]])) }
  bbs <- sapply(c(0, 1), function(b) { j <- P$bb == b & w > 0; if (sum(w[j]) > 0) c(wm(D$sp50$dS[j], w[j]), wm(D$bx2$dS[j], w[j])) else c(NA, NA) })
  cat(sprintf("    %-27s | no %+6.1f, yes %+6.1f     | no %+6.1f, yes %+6.1f\n", "beta-blocker", bbs[1, 1], bbs[1, 2], bbs[2, 1], bbs[2, 2]))
  # the two headline contrasts, median split on one measured sample (as Chun 2026)
  for (hc in list(list("higher minus lower aldosterone-to-renin ratio", P$arr_m, TRUE), list("lower minus higher renin", P$renin_m, FALSE))) { x <- hc[[2]]; md <- wq(x[w > 0], w[w > 0], .5); first <- if (hc[[3]]) x > md else x <= md
    for (a in c("sp25", "sp50", "bx1", "bx2")) { j1 <- first & w > 0; j2 <- !first & w > 0; d <- wm(D[[a]]$dS[j1], w[j1]) - wm(D[[a]]$dS[j2], w[j2]); se <- sqrt(wse(D[[a]]$dS[j1], w[j1])^2 + wse(D[[a]]$dS[j2], w[j2])^2)
      T6h[[paste(nm, hc[[1]], a)]] <- data.frame(population = nm, contrast = hc[[1]], arm = a, first_half = wm(D[[a]]$dS[j1], w[j1]), second_half = wm(D[[a]]$dS[j2], w[j2]), difference = d, se = se,
        dK_first = wm(D[[a]]$dK[j1], w[j1]), dK_second = wm(D[[a]]$dK[j2], w[j2])) }
    h <- do.call(rbind, T6h[grep(paste0("^", nm, " ", hc[[1]]), names(T6h))])
    cat(sprintf("    HEADLINE %-46s: %s\n", hc[[1]], paste(sprintf("%s %+.1f (%.1f)", h$arm, h$difference, h$se), collapse = " | "))) }
  cat("             observed, spironolactone only: Chun 2026 -9.0 [-14.3, -3.7] for both contrasts; no baxdrostat data\n") }
write.csv(do.call(rbind, T6), file.path(OUT, "6_subgroups.csv"), row.names = FALSE); write.csv(do.call(rbind, T6h), file.path(OUT, "6_headline_contrasts.csv"), row.names = FALSE)

# ---- 7. trial design: sample size for non-inferiority ---------------------------------------------------------------------
cat("\n=== 7. PATIENTS PER ARM FOR A HEAD-TO-HEAD TRIAL, margin 4.4 mmHg (Lee 2025). NOT A VERDICT; conditional on the model ===\n")
cat("  n = 2 (z_alpha + z_beta)^2 SD^2 / (margin - d)^2; d = predicted true difference baxdrostat minus spironolactone (positive = baxdrostat lowers less).\n")
cat("  SD of the measured change is NOT a model output: 9, 11 and 13 mmHg shown (home systolic change SD 8.4 to 11.8 within halves in Chun 2026).\n")
nn <- function(d, s, a, pw, M = 4.4) if (M - d <= 0) NA else ceiling(2*(qnorm(1 - a) + qnorm(pw))^2*s^2/(M - d)^2); T7 <- list()
for (nm in names(POP)) { w0 <- POP[[nm]]; md <- wq(P$renin_m[w0 > 0], w0[w0 > 0], .5)
  for (en in c("all", "lower-renin half", "higher-renin half")) { j <- w0 > 0 & (if (en == "all") TRUE else if (en == "lower-renin half") P$renin_m <= md else P$renin_m > md); w <- w0[j]
    for (pr in list(c("bx2", "sp50"), c("bx1", "sp25"))) { d <- wm((D[[pr[1]]]$dS - D[[pr[2]]]$dS)[j], w)
      for (s in c(9, 11, 13)) T7[[length(T7) + 1]] <- data.frame(population = nm, enrichment = en, comparison = paste(pr, collapse = " vs "), d = d, sd = s, n_80_a025 = nn(d, s, .025, .8), n_90_a025 = nn(d, s, .025, .9),
                                                                 n_80_a05 = nn(d, s, .05, .8), n_90_a05 = nn(d, s, .05, .9))
      cat(sprintf("  %-18s %-18s %-12s d %+.2f | per arm, 90%% power, one-sided 0.025: SD 9 -> %s, SD 11 -> %s, SD 13 -> %s | 80%% power: %s, %s, %s\n", nm, en, paste(pr, collapse = " vs "), d,
        nn(d, 9, .025, .9), nn(d, 11, .025, .9), nn(d, 13, .025, .9), nn(d, 9, .025, .8), nn(d, 11, .025, .8), nn(d, 13, .025, .8))) } } }
write.csv(do.call(rbind, T7), file.path(OUT, "7_sample_size.csv"), row.names = FALSE)

# ---- 8. monitoring schedule ------------------------------------------------------------------------------------------
cat("\n=== 8. WHICH POTASSIUM CHECKS FIND THE PATIENTS WHO HAVE A READING ABOVE 5.5 AT ANY OF THE FIVE VISITS (population C) ===\n")
w <- POP[["C combined"]]; SCH <- list(`week 1` = 1, `week 2` = 2, `week 4` = 3, `weeks 1 and 4` = c(1, 3), `weeks 2 and 4` = c(2, 3), `weeks 1, 2, 4` = 1:3, `weeks 1, 4, 12` = c(1, 3, 5)); T8 <- list()
for (a in c("sp25", "sp50", "bx1", "bx2")) { r <- sapply(NOISE[1:150], function(z) { k <- KM[[a]] + z$a; any5 <- rowSums(k > 5.5) > 0; c(sapply(SCH, function(s) wm((rowSums(k[, s, drop = FALSE] > 5.5) > 0)[any5], w[any5])), first = sapply(1:5, function(v) wm((max.col(k > 5.5, ties.method = "first") == v)[any5], w[any5]))) })
  m <- 100*rowMeans(r); T8[[a]] <- data.frame(arm = a, t(m)); cat(sprintf("  %-5s found by: %s | visit of the first high reading (weeks 1, 2, 4, 8, 12): %s\n", a, paste(sprintf("%s %.0f%%", names(SCH), m[seq_along(SCH)]), collapse = ", "),
    paste(sprintf("%.0f%%", m[length(SCH) + 1:5]), collapse = " "))) }
write.csv(do.call(rbind, T8), file.path(OUT, "8_monitoring.csv"), row.names = FALSE)

# ---- 9a. sensitivity that needs no new simulation ---------------------------------------------------------------------------
cat("\n=== 9a. SENSITIVITY WITHOUT NEW SIMULATION (population C; parameter sensitivity is a separate script) ===\n"); w <- POP[["C combined"]]; z <- log(P$aut/median(P$aut))
for (a in c("sp50", "bx2")) { e0 <- events(KM[[a]], w); e1 <- events(KM[[a]], w, NOISE1)
  cat(sprintf("  %-5s potassium sampling error two-sided: above 5.5 %.1f%%, above 6.0 %.1f%% | one-sided (Reuter 2024): %.1f%%, %.1f%%\n", a, e0[["gt55"]], e0[["gt60"]], e1[["gt55"]], e1[["gt60"]])) }
for (s in c(0.5, 0.7, 0.9)) { q <- w*dnorm(z, 0, s)/dnorm(z, 0, 0.9); cat(sprintf("  spread of renin-independent aldosterone %.1f (used 0.9): sp50 %+.2f, bx2 %+.2f, difference %+.2f | effective size %.0f\n", s, wm(D$sp50$dS, q), wm(D$bx2$dS, q),
  wm(D$bx2$dS - D$sp50$dS, q), 1/sum((q/sum(q))^2))) }
for (v in c("exp_sp", "exp_bx")) { a <- if (v == "exp_sp") "sp50" else "bx2"; q3 <- wq(P[[v]][w > 0], w[w > 0], c(1/3, 2/3)); lo <- P[[v]] <= q3[1] & w > 0; hi <- P[[v]] > q3[2] & w > 0
  cat(sprintf("  %-5s by drug exposure, lowest against highest third: systolic %+.1f against %+.1f | potassium %+.2f against %+.2f\n", a, wm(D[[a]]$dS[lo], w[lo]), wm(D[[a]]$dS[hi], w[hi]), wm(D[[a]]$dK[lo], w[lo]), wm(D[[a]]$dK[hi], w[hi]))) }

writeLines(toJSON(list(tag = TAG, written = "12 Nov 2026 before any step 9 result", chunks = length(PL), patients = N, ess = lapply(POP, function(w) 1/sum(w^2)), out = OUT), auto_unbox = TRUE, pretty = TRUE), file.path(OUT, "summary.json"))
writeLines(toJSON(list(run = OUT), auto_unbox = TRUE), sprintf("reports/r_qsp_v4/v90_analysis_%s_pointer.json", TAG))
cat(sprintf("\nv90_analysis recorded -> %s\ndone\n", OUT))
