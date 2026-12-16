# ==================================================================================================
# CONFIGURATION 8.0 (candidate): population layer for workflow steps 8 and 9.
# Sourced after harness_v4.R, proto_v42.R and config_v80.R.
#
# ONE COMMON VIRTUAL POPULATION of resistant hypertension on an ACE inhibitor or ARB, a calcium-channel blocker
# and a thiazide. Every patient is simulated under every arm. Each trial is then represented by an EFFECTIVE
# SAMPLE of this one population: the trial's own entry criteria are applied to simulated screening measurements,
# and patients are re-weighted so that the baseline table of the trial is reproduced (v80_match).
#
# WHAT VARIES BETWEEN PATIENTS (all spreads are assumptions P1 to P10; centres come from the disease model):
#   P1  true (24-hour) systolic pressure N(141, 12); pulse pressure 61 + 0.45*(SBP - 141) + N(0, 8)
#   P2  renin-independent aldosterone secretion: lognormal about the identified value, SD of log 0.9
#   P3  renin secretion scale: lognormal about the identified value, SD of log 1.2
#       P2 and P3 were set on BASELINE TABLES ONLY, before any drug arm was run (pilots 1 to 3 of 11 Nov 2026,
#       280 patients each, no drug): renin interquartile spread 1.18-1.25 against 1.19 (Bax24) and 1.26 (PATHWAY-2);
#       true potassium SD in eligible patients 0.31-0.33 against 0.22-0.35 implied by the trials; 18% of patients
#       above 2.5 times normal renin-independent secretion (primary aldosteronism in about 20% of resistant
#       hypertension). Measured aldosterone spread stays narrower than reported (0.40-0.49 against 0.59-0.69).
#   P4  beta-blocker: yes in 45% (the trials range from 0 to 75%); it multiplies renin secretion by 0.35 (A13)
#   P5  sodium intake lognormal, median 150 mmol/day, SD of log 0.35; potassium intake N(70, 25), at least 30
#   P6  nephron number N(1.05, 0.20) of the reference, limits 0.45 to 1.5
#   P7  potassium excretion constant: lognormal, SD of log 0.30
#   P8  pressure-natriuresis slope and receptor-to-sodium lever: lognormal, SD of log 0.25 and 0.20
#   P9  drug exposure: lognormal, SD of log 0.32 for each drug (baxdrostat AUC CV 32%, prescribing information)
#   P10 measurement: office = true + white-coat N(7, 8); home = true + N(4, 5); one screening reading adds
#       N(0, 8) office, N(0, 5) home or ambulatory. Potassium readings follow the D4-24 observation model.
#   P11 one blood sample of aldosterone or renin differs from the patient's own mean: SD of log 0.29 and 0.39
#       (within-person CV 31% for aldosterone, 45% for the ratio: Yozamp 2021, PMID 33280409; 14-30% and 30-54%:
#       Tang 2026, PMID 41627621). Used only to compare spreads with baseline tables; never for a drug effect.
# NO PLACEBO ARM. Changes are from each patient's own true baseline.
# ==================================================================================================

V80_KOBS <- list(d = 0.186, a = 0.279, pe = 0.110, me = 0.32)
k_visit <- function(n = 1) rnorm(n, 0, V80_KOBS$d) + rbinom(n, 1, V80_KOBS$pe)*rexp(n, 1/V80_KOBS$me)
k_draw  <- function(n = 1) rnorm(n, 0, V80_KOBS$a)
V80_ARMS <- list(sp25 = list(agent = "spiro", sched = data.frame(day = 0, dose = 25)), sp2550 = list(agent = "spiro", sched = data.frame(day = c(0, 42), dose = c(25, 50))),
                 bx05 = list(agent = "bax", sched = data.frame(day = 0, dose = 0.5)), bx1 = list(agent = "bax", sched = data.frame(day = 0, dose = 1)),
                 bx2 = list(agent = "bax", sched = data.frame(day = 0, dose = 2)))   # the arms the validation trials used; step 9 adds its own
V80_REC <- c(28, 42, 56, 84); V80_VIS <- c(7, 14, 28, 42, 56, 84)
V80_SPREAD <- c(aut = 0.9, rd = 1.2)   # P2, P3: SD of log of the two disease mechanisms between patients

v80_sample <- function(n, seed) { set.seed(seed); z <- function() rnorm(n)
  sbp <- pmin(190, pmax(118, 141 + 12*z())); pp <- pmax(38, 61 + 0.45*(sbp - 141) + 8*z())
  data.frame(id = seq_len(n), sbp = sbp, pp = pp, aut = V50_TH[["aut"]]*exp(V80_SPREAD[["aut"]]*z()), rd = V50_TH[["rd"]]*exp(V80_SPREAD[["rd"]]*z()), bb = as.numeric(runif(n) < 0.45),
    na = pmax(40, 150*exp(0.35*z())), kin = pmax(30, 70 + 25*z()), neph = pmin(1.5, pmax(0.45, 1.05 + 0.20*z())), ukm = exp(0.30*z()),
    pn = V50_TH[["pn"]]*exp(0.25*z()), L = V50_TH[["L"]]*exp(0.20*z()), exp_sp = exp(0.32*z()), exp_bx = exp(0.32*z()),
    wce = 7 + 8*z(), home = 4 + 5*z(), e_off = 8*z(), e_home = 5*z(), e_abpm = 5*z()) }

# one patient: systolic and pulse pressure set, everything else predicted
v80_patient <- function(H, hv, v) { th <- V50_TH; th[c("aut", "rd", "pn", "L")] <- c(v$aut, v$rd, v$pn, v$L)
  ex <- c(v50_phys(th, hv$eA, hv$eF), v50_pat(th, v$bb), aldo_autonomy = v$aut, Na_intake_rate = v$na/1440, Kin = v$kin/1440)
  ex[c("UK_ref", "nephron_fraction")] <- c(hv$UK0*v$ukm, v$neph)
  B <- NULL; for (p0 in c(3.0, 2.0, 1.4, 4.5)) { B <- tryCatch(v4h_build(H, extra = ex, PR = p0, PP_target = v$pp, SBP_target = v$sbp), error = function(e) NULL); if (!is.null(B)) break }
  if (is.null(B) || !is.finite(B$b$last$plasma_K_mmol)) NULL else v50_vp(B) }

# one arm, 84 days, no interruption rule; values on the last 24 h before each record day, potassium at every visit
v80_arm <- function(H, B, arm, v) { p <- B$p; p[c("KI_MR", "k_MR", "Imax_bax", "IC50_bax")] <- c(V60_PD$KI_MR/v$exp_sp, V60_PD$k_MR, V60_PD$Imax_bax, V60_PD$IC50_bax/v$exp_bx)
  tt <- sort(unique(c(seq(0, 84*1440, by = 1440), unlist(lapply(V80_REC, function(d) (d - 1)*1440 + seq(0, 1440, by = 120))))))
  ev <- v3_regimen(arm$agent, arm$sched, 84) |> et(time = tt); y <- B$b$state; y[grep("^cum_", names(y))] <- 0
  o <- tryCatch(v3_solve(v4h_model(), p, y, ev, rtol = V4H_RTOL_WORK, method = V4H_METHOD), error = function(e) NULL); if (is.null(o) || !is.finite(o$SBP[nrow(o)])) return(NULL)
  out <- list(); at <- function(tm, cn) o[[cn]][which.min(abs(o$time - tm))]
  for (d in V80_REC) { w <- o[o$time > (d - 1)*1440 & o$time <= d*1440, ]; e <- d*1440
    out[[paste0("w", d/7)]] <- c(St = at(e, "SBP"), S24 = mean(w$SBP), Sh = (at(e, "SBP") + at(e - 720, "SBP"))/2, Dt = at(e, "DBP"), D24 = mean(w$DBP), Dh = (at(e, "DBP") + at(e - 720, "DBP"))/2,
      K = at(e, "plasma_K_mmol"), aldo = mean(w$aldosterone_pmol_L), renin = mean(w$plasma_renin_concentration), GFR = mean(w$GFR_ml_min), Na = mean(w$Na_concentration),
      creat = mean(w$serum_creatinine_concentration)) }
  kv <- sapply(V80_VIS, function(d) at(d*1440, "plasma_K_mmol")); names(kv) <- paste0("K", V80_VIS)
  c(unlist(out), kv) }

v80_sim <- function(v, H, hv, seed, arms = names(V80_ARMS)) { set.seed(seed + v$id); B <- v80_patient(H, hv, v); if (is.null(B)) return(NULL); L <- B$b$last
  base <- data.frame(id = v$id, SBP0 = L$SBP, DBP0 = L$DBP, K0 = L$plasma_K_mmol, aldo0 = L$aldosterone_pmol_L, renin0 = v50_mU(L$plasma_renin_concentration), eGFR0 = L$GFR_ml_min,
    Na0 = L$Na_concentration, creat0 = L$serum_creatinine_concentration, PR = B$PR, K_scr = L$plasma_K_mmol + k_visit() + k_draw())
  rows <- list(); for (an in arms) { r <- v80_arm(H, B, V80_ARMS[[an]], v); if (is.null(r)) next
    # measured potassium at each visit: one visit-level and one draw-level deviation, plus a same-day repeat draw
    dl <- k_visit(length(V80_VIS)); kc <- r[paste0("K", V80_VIS)] + dl + k_draw(length(V80_VIS)); kl <- r[paste0("K", V80_VIS)] + dl + k_draw(length(V80_VIS))
    ev <- c(gt55 = any(kc > 5.5), gt60 = any(kc > 6.0), gt60c = any(kc > 6.0 & kl > 6.0), gt65 = any(kc > 6.5), lt35 = any(kc < 3.5), Kobs12 = unname(kc[length(kc)]))
    rows[[an]] <- data.frame(id = v$id, arm = an, t(r), t(ev)) }
  list(base = base, arms = if (length(rows)) do.call(rbind, rows) else NULL) }

# EFFECTIVE SAMPLE: entry criteria on screening measurements, then weights that reproduce the trial baseline means
# (entropy balancing: the weights closest to uniform that meet the targets). Returns the weights and their effective size.
v80_match <- function(P, elig, targets) { w <- rep(0, nrow(P)); i <- which(elig); if (length(i) < 30) return(list(w = w, ess = 0, n = length(i)))
  X <- sapply(names(targets), function(k) (P[[k]][i] - targets[[k]])/sd(P[[k]][i]))
  f <- function(l) log(mean(exp(X %*% l))); g <- function(l) { e <- as.numeric(exp(X %*% l)); colSums(X*e)/sum(e) }
  o <- optim(rep(0, ncol(X)), f, g, method = "BFGS", control = list(maxit = 500, reltol = 1e-12)); e <- as.numeric(exp(X %*% o$par)); w[i] <- e/sum(e)
  list(w = w, ess = 1/sum(w^2), n = length(i), lambda = o$par, conv = o$convergence) }
wmean <- function(x, w) sum(x*w)/sum(w); wsd <- function(x, w) sqrt(sum(w*(x - wmean(x, w))^2)/sum(w))
wq <- function(x, w, q) { o <- order(x); cw <- cumsum(w[o])/sum(w); sapply(q, function(p) x[o][which(cw >= p)[1]]) }
cat("cts_v80 loaded\n")
