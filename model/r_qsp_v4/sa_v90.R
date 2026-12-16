# ==================================================================================================
# Shared code for sensitivity, uncertainty and identifiability on configuration 8.0 (plan: docs/REPORTING_AND_ANALYSIS_PLAN.md, section 4).
# Sourced after config_v80.R, on the master and on every worker. The model is not changed.
#
# PARAMETER VECTOR p (named):
#   identified (8)   pn, eP, tau, rd, eF, aut, cv, L          drug-free observations (Pimenta 2009, Gaddam 2008, Hannon 2017)
#   calibrated (3)   f (non-aldosterone share), KI (spironolactone potency, nM), IC50 (baxdrostat, ng/mL)
#   other (10)       rise, half (effect half-life of spironolactone, h), kvp (volume drive to vasopressin), fbb (renin on a beta-blocker),
#                    na, kin (intake, mmol/day), neph (nephron number), ukm (potassium excretion constant), exs, exb (exposure of each drug)
# sa_resid(p)  the 17 standardised residuals that set the 11 identified and calibrated values:
#              8 drug-free targets; BrigHTN potassium at 0.5, 1, 2 mg; ASPIRANT potassium at 25 mg; phase 1 day-1 aldosterone, 5 cohorts.
# sa_out(p)    week-12 predictions in one common patient (143/81, the mean of the combined population; beta-blocker fraction 0.225).
# ==================================================================================================

SA_ID <- c("pn", "eP", "tau", "rd", "eF", "aut", "cv", "L"); SA_CAL <- c("f", "KI", "IC50")
SA_P0 <- c(V50_TH[SA_ID], f = V50_DOC[["f"]], KI = V60_PD$KI_MR, IC50 = V60_PD$IC50_bax, rise = V50_DOC[["rise"]], half = 12, kvp = V50_KVP, fbb = V50_FBB,
           na = 150, kin = 70, neph = 1, ukm = 1, exs = 1, exb = 1)
SA_PAT <- c(sbp = 143.0, pp = 61.9, bb = 0.225)
sa_set <- function(p) { V50_TH <<- p[SA_ID]; V50_DOC[["f"]] <<- p[["f"]]; V50_DOC[["rise"]] <<- p[["rise"]]; V50_KVP <<- p[["kvp"]]; V50_FBB <<- p[["fbb"]]; invisible() }
sa_patient <- function(H, th, hv, sbp, pp, bb, na = 138.1, kin = 70.8, neph = 1, ukm = 1) {
  ex <- c(v50_phys(th, hv$eA, hv$eF), v50_pat(th, bb), aldo_autonomy = th[["aut"]], Na_intake_rate = na/1440, Kin = kin/1440); ex[c("UK_ref", "nephron_fraction")] <- c(hv$UK0*ukm, neph)
  B <- NULL; for (p0 in c(3.0, 2.0, 1.4, 4.5)) { B <- tryCatch(v4h_build(H, extra = ex, PR = p0, PP_target = pp, SBP_target = sbp), error = function(e) NULL); if (!is.null(B)) break }
  if (is.null(B) || !is.finite(B$b$last$plasma_K_mmol)) NULL else v50_vp(B) }
sa_sp <- function(p) c(KI_MR = p[["KI"]]/p[["exs"]], k_MR = log(2)/(p[["half"]]*60)); sa_bx <- function(p) c(Imax_bax = 1, IC50_bax = p[["IC50"]]/p[["exb"]])
sa_arm <- function(H, B, agent, dose, days, ex) { r <- v42_arm(H, B, agent, data.frame(day = 0, dose = dose), days, extra = ex); if (is.null(r)) c(S = NA, D = NA, K = NA) else c(S = r$SBP[["mean24"]], D = r$DBP[["mean24"]], K = r$K[["mean24"]]) }

# phase 1, day 1 (Freeman 2023, Figure 2): placebo-corrected log ratio of aldosterone AUC 0-12 h, five cohorts
.lr <- function(lo, hi) c(m = (log1p(lo/100) + log1p(hi/100))/2, se = (log1p(hi/100) - log1p(lo/100))/(2*qnorm(0.95)))
.p1 <- function(pl, a) { p <- .lr(pl[1], pl[2]); x <- .lr(a[1], a[2]); c(y = x[["m"]] - p[["m"]], se = sqrt(x[["se"]]^2 + p[["se"]]^2)) }
SA_P1 <- data.frame(diet = c("NS", "NS", "NS", "LS", "LS"), dose = c(0.5, 1.5, 2.5, 2.5, 5),
  rbind(.p1(c(-40.1, 0.8), c(-47.0, -13.6)), .p1(c(-40.1, 0.8), c(-68.3, -49.9)), .p1(c(-40.1, 0.8), c(-77.2, -59.8)), .p1(c(-15.0, 25.3), c(-81.3, -73.4)), .p1(c(-15.0, 25.3), c(-85.7, -80.3))))
SA_P1DIET <- list(NS = c(Na_intake_rate = 102/1440, Kin = 85/1440), LS = c(Na_intake_rate = 67.5/1440, Kin = 85/1440))
sa_p1 <- function(H, B, dose, p) { q <- B$p; q[["Imax_bax"]] <- 1; q[["IC50_bax"]] <- p[["IC50"]]; ev <- v3_regimen("bax", data.frame(day = 0, dose = dose), 1) |> et(time = seq(0, 720, by = 30))
  y <- B$b$state; y[grep("^cum_", names(y))] <- 0; o <- v3_solve(v4h_model(), q, y, ev, rtol = V4H_RTOL_WORK, method = V4H_METHOD); mean(o$aldosterone_pmol_L[o$time <= 720])/B$b$last$aldosterone_pmol_L }

SA_RNAMES <- c("salt: systolic", "salt: diastolic", "salt: renin", "clinic: renin", "salt: potassium", "clinic: aldosterone", "salt: weight", "adrenalectomy",
               "BrigHTN K 0.5 mg", "BrigHTN K 1 mg", "BrigHTN K 2 mg", "ASPIRANT K 25 mg", paste("phase 1 day 1,", c("0.5 mg", "1.5 mg", "2.5 mg", "2.5 mg low salt", "5 mg low salt")))
sa_resid <- function(H, A, p) { sa_set(p); th <- p[SA_ID]; E <- tryCatch(v50_eval(H, A, th), error = function(e) NULL); if (is.null(E)) return(rep(NA, 17)); hv <- E$hv
  Bb <- sa_patient(H, th, hv, 148.0, 60.2, 0.58); Ba <- sa_patient(H, th, hv, 143.1, 62.0, 0.745); if (is.null(Bb) || is.null(Ba)) return(rep(NA, 17))
  kb <- sapply(c(0.5, 1, 2), function(d) sa_arm(H, Bb, "bax", d, 84, sa_bx(p))[["K"]]); ka <- sa_arm(H, Ba, "spiro", 25, 56, sa_sp(p))[["K"]]
  HV <- lapply(SA_P1DIET, function(d) v60_volunteer(H, A, hv, d)); r1 <- sapply(seq_len(nrow(SA_P1)), function(i) log(sa_p1(H, HV[[SA_P1$diet[i]]], SA_P1$dose[i], p)))
  c(E$r[c("dS", "dD", "renin_x", "renin0", "dK", "aldo0", "weight", "adx")], (kb - c(0.27, 0.44, 0.37))/0.078, (ka - 0.30)/0.087, (r1 - SA_P1$y)/SA_P1$se) }

SA_ONAMES <- c("sp25.S", "sp25.K", "sp50.S", "sp50.K", "bx1.S", "bx1.K", "bx2.S", "bx2.K", "sp50.D", "bx2.D", "base.K", "base.aldo", "base.renin", "base.GFR")
sa_out <- function(H, A, p, pat = SA_PAT) { sa_set(p); th <- p[SA_ID]; hv <- tryCatch(v50_healthy(H, A, th), error = function(e) NULL); if (is.null(hv)) return(setNames(rep(NA, 14), SA_ONAMES))
  B <- sa_patient(H, th, hv, pat[["sbp"]], pat[["pp"]], pat[["bb"]], p[["na"]], p[["kin"]], p[["neph"]], p[["ukm"]]); if (is.null(B)) return(setNames(rep(NA, 14), SA_ONAMES)); L <- B$b$last
  s25 <- sa_arm(H, B, "spiro", 25, 84, sa_sp(p)); s50 <- sa_arm(H, B, "spiro", 50, 84, sa_sp(p)); b1 <- sa_arm(H, B, "bax", 1, 84, sa_bx(p)); b2 <- sa_arm(H, B, "bax", 2, 84, sa_bx(p))
  setNames(c(s25[["S"]], s25[["K"]], s50[["S"]], s50[["K"]], b1[["S"]], b1[["K"]], b2[["S"]], b2[["K"]], s50[["D"]], b2[["D"]], L$plasma_K_mmol, L$aldosterone_pmol_L, v50_mU(L$plasma_renin_concentration), L$GFR_ml_min), SA_ONAMES) }

# a cluster whose workers hold the model; W$H and W$A exist on each worker
sa_cluster <- function(n) { cl <- parallel::makeCluster(n); parallel::clusterEvalQ(cl, { setwd(Sys.getenv("RHTN_ROOT", getwd()))
    suppressPackageStartupMessages({ library(rxode2); library(jsonlite) }); source("model/r_qsp_v3/model_v3.R"); source("model/r_qsp_v3/parameters_v3.R"); source("scripts/r_qsp_v3/common.R")
    source("model/r_qsp_v4/structure_v4.R"); source("model/r_qsp_v4/harness_v4.R"); source("model/r_qsp_v4/proto_v42.R"); source("model/r_qsp_v4/config_v80.R"); source("model/r_qsp_v4/sa_v90.R")
    HW <- list(cfg = .v4h_merge(v4h_cfg(), V42_CFG)); AW <- v4h_anchors(HW); NULL }); cl }
sa_w_out <- function(p) tryCatch(sa_out(HW, AW, p), error = function(e) NULL); sa_w_resid <- function(p) tryCatch(sa_resid(HW, AW, p), error = function(e) NULL)
sa_map <- function(cl, PL, what = "out") parallel::parLapplyLB(cl, PL, if (what == "out") sa_w_out else sa_w_resid)
cat("sa_v90 loaded\n")
