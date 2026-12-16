# ==================================================================================================
# CONFIGURATION 4.2 (candidate). Sourced AFTER harness_v4.R and proto_v42.R.
#
# Every physiological value here is set WITHOUT an observation on spironolactone or baxdrostat.
#
#   value                         source                                               role
#   kblock_form = 1               explicit potassium law [V3-11], already in the model   structure
#   eK_direct = 4.5               Young & Paulsen 1983, K load at fixed aldosterone      fixed; G1 tests it
#   eA_MR = 0.76                  Young & Paulsen 1983, aldosterone at matched K         fixed
#   eF_distal = 1                 register default                                       fixed; G2 tests it
#   aldo_DCT_scale = 0            Hallow 2017 source code                                restored
#   S_MR_SVR = 0, S_MR_CMP = 0    both were set on spironolactone data; with S_MR_CMP    removed
#                                 on, systolic pressure REVERSES under amiloride
#   aldo_CD_scale = 0.835         smallest value meeting the adrenalectomy bound G8      identified
#                                 (Hannon 2017); at this value G2 is predicted to 0.4 mmHg
#   pn_slope_multiplier, Kp_CO    Pimenta 2009 salt loading, systolic AND diastolic      identified
#
# Identification run: runs/r_qsp_v4/20261111T092029_v42_identify_final (fully anchored phenotype).
# Baseline anchors (class E) are solved per phenotype by v42_patient(); the potassium anchor UK_ref
# is a multiplicative constant in a power law and cancels from every fractional drug response.
# ==================================================================================================

PROTO_BASE <- c(kblock_form = 1)
V42_VERSION <- "4.2.0-candidate"
V42_CFG <- c(eNaCell = 0, doc_flux = 1, kblock_form = 1, eK_direct = 4.5, eA_MR = 0.76, eF_distal = 1,
             S_MR_SVR = 0, S_MR_CMP = 0, aldo_DCT_scale = 0, aldo_CD_scale = 0.835,
             pn_slope_multiplier = 5.20, Kp_CO = 0.395)

# Tier-2 baseline targets. aldo NA leaves the autonomous component at its phenotype value.
V42_TARGET <- list(
  PATHWAY2 = c(SBP = 147.6, PP = 63.4, K = 4.10, aldo = 262),     # home BP; Williams 2015, 2018
  BAX24    = c(SBP = 140.5, PP = 60.8, K = 4.14, aldo = 211))     # 24-h ambulatory; Azizi 2026

v42_step <- function(H, B, over, days = 150) {
  p <- B$p; p[names(over)] <- over
  y <- B$b$state; y[grep('^cum_', names(y))] <- 0
  o <- v3_solve(v4h_model(), p, y, et(time = seq(0, days*1440, by = 1440)), rtol = V4H_RTOL_WORK,
                method = V4H_METHOD)
  o[nrow(o), ]
}

# Patient baseline with every class-E anchor solved: pre-afferent resistance for SBP and compliance
# for PP (inside v4h_build), UK_ref for plasma K, and aldo_autonomy for aldosterone.
v42_patient <- function(H, A, extra = NULL, target = V42_TARGET$PATHWAY2, PR = 2.56, iters = 12,
                        uk = NULL, aut = NULL) {
  uk0 <- A$p0[['UK_ref']]; if (is.null(uk)) uk <- 0.446*uk0
  if (is.null(aut)) aut <- 0.352
  pu <- NULL; B <- NULL
  for (it in seq_len(iters)) {
    ex <- .v4h_merge(c(UK_ref = uk, aldo_autonomy = aut), extra)
    B <- tryCatch(v4h_build(H, extra = ex, PR = PR, PP_target = target[['PP']],
                            SBP_target = target[['SBP']]), error = function(e) NULL)
    if (is.null(B)) return(NULL)
    L <- B$b$last; PR <- B$PR
    eK <- log(L$plasma_K_mmol/target[['K']])
    eA <- if (is.na(target[['aldo']])) 0 else L$aldosterone_pmol_L - target[['aldo']]
    if (abs(eK) < 0.0008 && (abs(eA) < 1.5 || aut <= 0)) break
    # Fixed-slope updates. The two anchors interact, so a secant on either alone is not safe.
    # Plasma K scales as UK_ref^(-1/5) (law exponent plus feedback); aldosterone moves about
    # 236 pmol/L per unit of autonomy.
    uk <- uk*exp(5.0*eK)
    if (!is.na(target[['aldo']])) aut <- max(0, aut - 0.9*eA/235.8)
  }
  B$UK_ref <- uk; B$UK_mult <- uk/uk0; B$aldo_autonomy <- aut; B$target <- target
  B
}

# Drug-free healthy phenotype on a stated diet; potassium anchored the same way.
v42_healthy <- function(H, A, diet, K_target = 4.3, extra = NULL) {
  uk <- A$p0[['UK_ref']]; pu <- NULL; out <- NULL
  for (it in 1:7) {
    base <- .v4h_merge(.v4h_merge(c(A$sel, aldo_autonomy = 0, UK_ref = uk), diet), extra)
    p0c  <- v4h_pars(H, .v4h_merge(base, c(cardiac_curve = 0)), bg = 'none', anchor = A$a0)
    b    <- v4h_ss(H, p0c, v3_inits(p0c), days = 900)
    p    <- v4h_pars(H, .v4h_merge(base, v4_cardiac_anchor(b$last, p0c)), bg = 'none', anchor = A$a0)
    p[['CO_error_bias']] <- b$last$CO_error
    p[['arterial_compliance']] <- v4_compliance(b$last, p, 45)
    out <- list(p = p, b = v4h_ss(H, p, b$state, days = 500))
    e <- log(out$b$last$plasma_K_mmol/K_target); if (abs(e) < 0.001) break
    uk <- uk*exp(4.5*e)
  }
  out
}

# The four drug-free gates, evaluated on a built patient. Bands are fixed here, before any run.
V42_BANDS <- list(G1 = c(4.0, 5.2), SALT_dS = c(20.1, 22.7), SALT_dD = c(9.1, 9.8),
                  G2_dSBP = c(-24, -17), G2_dK = c(0.33, 0.63), G8 = -25)
v42_gates <- function(H, A, B, verbose = TRUE) {
  N  <- v42_healthy(H, A, c(Na_intake_rate = 138.1/1440, Kin = 70.8/1440), extra = c(m_K_ALDO = 0))
  k1 <- v42_step(H, N, c(Kin = 30/1440)); k2 <- v42_step(H, N, c(Kin = 100/1440))
  g1 <- log(100/30)/log(k2$plasma_K_mmol/k1$plasma_K_mmol)
  lo <- v42_step(H, B, c(Na_intake_rate = 50/1440)); hi <- v42_step(H, B, c(Na_intake_rate = 250/1440))
  dS <- hi$SBP - lo$SBP; dD <- hi$DBP - lo$DBP
  g <- do.call(rbind, lapply(c(0.80, 0.70, 0.65, 0.60, 0.55, 0.50), function(am) {
    r <- v42_arm(H, B, 'amil', am, 120); c(block = am, dSBP = r$SBP[['mean24']], dK = r$K[['mean24']]) }))
  g <- as.data.frame(g)
  g$ok <- g$dSBP >= V42_BANDS$G2_dSBP[1] & g$dSBP <= V42_BANDS$G2_dSBP[2] &
          g$dK >= V42_BANDS$G2_dK[1] & g$dK <= V42_BANDS$G2_dK[2]
  bp48 <- approx(g$dK, g$dSBP, xout = 0.48)$y
  e <- v42_step(H, B, c(aldo_autonomy = 0), days = 200); L <- B$b$last
  g8 <- (e$SBP - L$SBP)/(e$plasma_K_mmol - L$plasma_K_mmol)
  res <- list(
    G1 = list(value = g1, pass = g1 >= V42_BANDS$G1[1] && g1 <= V42_BANDS$G1[2]),
    SALT = list(dS = dS, dD = dD, pass = abs(dS - mean(V42_BANDS$SALT_dS)) <= 2.5 &&
                                         abs(dD - mean(V42_BANDS$SALT_dD)) <= 1.5),
    G2 = list(table = g, pass = any(g$ok), monotone = all(diff(g$dSBP) < 0) && all(diff(g$dK) > 0),
              dSBP_at_obs_dK = bp48),
    G8 = list(value = g8, pass = g8 <= V42_BANDS$G8))
  if (verbose) {
    cat(sprintf('  G1    K-load response at fixed aldosterone %.2f, band [4.0, 5.2]                         %s\n',
                g1, if (res$G1$pass) 'PASS' else 'FAIL'))
    cat(sprintf('  SALT  50 -> 250 mmol/day %+.1f/%+.1f; Pimenta office +22.7/+9.1, ambulatory +20.1/+9.8     %s\n',
                dS, dD, if (res$SALT$pass) 'PASS' else 'FAIL'))
    cat(sprintf('  G2    amiloride: pressure %+.1f at dK +0.48 (observed -20.4); smooth and monotone: %s        %s\n',
                bp48, if (res$G2$monotone) 'yes' else 'NO', if (res$G2$pass) 'PASS' else 'FAIL'))
    cat(sprintf('  G8    aldosterone excess removed: %.1f mmHg per mmol/L, required <= -25                  %s\n',
                g8, if (res$G8$pass) 'PASS' else 'FAIL'))
  }
  res
}
cat('config_v42 loaded:', V42_VERSION, '\n')
