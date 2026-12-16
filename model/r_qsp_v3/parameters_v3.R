# r_qsp_v3 parameters. Published values are read from the source parameter files, not
# retyped. v3 additions are listed in v3_new_theta() with provisional values; their
# provenance classes are recorded in parameters/r_qsp_v3/parameter_register_v3.csv.
V3_HALLOW_SRC <- 'sources/brick_h1/author_text_snapshot/calcNomParams_human.R'
V3_MADDAH_SRC <- 'sources/maddah2022/original/calcNomParams.R'
V3_PK_FIT <- 'runs/r_qsp_v1/20261023T173957_pk_refine/PK_parameters.json'
V3_ANCHOR <- 'parameters/r_qsp_v3/anchor_v3.json'

v3_hallow_theta <- function() {
  # The source function uses five unit constants before its own definitions; the same
  # values are supplied in the enclosing environment and checked against the source.
  pre <- c(L_m3 = 0.001, viscosity_length_constant = 1.5e-09, nL_mL = 1e+06, dl_ml = 0.01, L_mL = 1000)
  env <- new.env(parent = baseenv())
  for (n in names(pre)) assign(n, pre[[n]], envir = env)
  sys.source(V3_HALLOW_SRC, envir = env)
  th <- unlist(env$calcNomParams())
  stopifnot(all(abs(th[names(pre)] - pre) < 1e-15))
  th[setdiff(names(th), c('pi', 'Pi'))]
}
v3_maddah_theta <- function() {
  env <- new.env(parent = baseenv())
  sys.source(V3_MADDAH_SRC, envir = env)
  th <- unlist(env$theta)
  rn <- c(F = 'F_const', R = 'R_const', T = 'T_const', GFR = 'GFR_src')
  names(th)[names(th) %in% names(rn)] <- rn[names(th)[names(th) %in% names(rn)]]
  c(th, pi_m = pi)
}
v3_pk_theta <- function() {
  pk <- jsonlite::fromJSON(V3_PK_FIT)
  map <- c(spiro = 'sp', canrenone = 'cn', TMS = 'tm', HTMS = 'ht', bax = 'bx')
  out <- c()
  for (n in names(map)) {
    q <- pk[[n]]; s <- map[[n]]
    out[paste0(c('ka_', 'alpha_', 'beta_', 'f_', 'gain_'), s)] <- c(q$ka, q$alpha, q$beta, q$f, q$gain)
    if (!is.null(q$lag)) out[[paste0('lag_', s)]] <- q$lag
  }
  out
}
# v3 additions. Patient and phenotype values are reference (healthy) defaults.
v3_new_theta <- function() c(
  Kd_aldo_MR_nM = 1.3, aldo_free_fraction = 0.4, KI_MR = 70,
  w_sp = 1, w_cn = 1, w_tm = 1, w_ht = 1, Imax_bax = 1, IC50_bax = 6.36,
  aldo_autonomy = 0, nephron_fraction = 1, svr_multiplier = 1, Kf_multiplier = 1, pn_slope_multiplier = 1,
  preaff_resistance_multiplier = 1,
  pt_reabs_multiplier = 1, renin_drive = 1, creatinine_generation_multiplier = 1,
  k_adapt_exponent = 0, osmo_integral = 0, Na_error_bias = 0, k_na_coupling = 1, aldo_coupling = 1, k_clamp = 0,
  heart_rate = 70, duty_cycle = 0.35, pi_h = 3.14, arterial_compliance = NA,
  # [V3-11] distal K excretion law (P3-09 option B). eK_direct and eA_MR: provisional priors from
  # Young & Paulsen 1983 (PMID 6849383; adrenalectomized dogs on fixed aldosterone infusions; group
  # means in the abstract, pooled log-log regression with a group intercept: eK 4.01, eA 0.75 per
  # log of the 12.5-fold infusion ratio); full text to be read before use as calibration priors.
  # eF_distal: provisional assumption (proportional to distal Na delivery), evidence to extract.
  kblock_form = 1, eK_direct = 4.0, eA_MR = 0.75, eF_distal = 1, A_MR_ref = NA, Na_in_CD_ref = NA)

# Background-therapy effect sizes on the Hallow inputs. PROVISIONAL (class F) until the
# Hallow 2014 drug calibrations are extracted (milestone 2).
v3_background <- function(preset = 'none') {
  none <- c(pct_target_inhibition_ACEi = 0, pct_target_inhibition_ARB = 0,
            CCB_effect_on_preafferent_resistance = 1, CCB_effect_on_afferent_resistance = 1,
            CCB_effect_on_efferent_resistance = 1, HCTZ_effect_on_DT_Na_reabs = 1,
            HCTZ_effect_on_renin_secretion = 1)
  b <- none
  if (grepl('A', preset)) b['pct_target_inhibition_ACEi'] <- 0.85
  if (grepl('B', preset)) b['pct_target_inhibition_ARB'] <- 0.75
  if (grepl('C', preset)) b[c('CCB_effect_on_preafferent_resistance', 'CCB_effect_on_afferent_resistance')] <- 0.85
  if (grepl('D', preset)) b[c('HCTZ_effect_on_DT_Na_reabs', 'HCTZ_effect_on_renin_secretion')] <- c(0.6, 1.5)
  b
}

# Reference-anchored constants (class E), written by v3_anchor() via scripts/r_qsp_v3/m1_tests.R.
V3_ANCHOR_KEYS <- c('A_MR_ref', 'Na_in_CD_ref', 'arterial_compliance', 'Na_error_bias')

# anchor: TRUE reads V3_ANCHOR if present, FALSE uses none (anchoring itself), or an anchor list.
# An anchor is valid only for the structure it was built with (anchor$structure is checked).
v3_parameters <- function(overrides = NULL, mode = 'coupled', background = 'none', anchor = TRUE) {
  p <- c(v3_hallow_theta(), v3_maddah_theta(), v3_pk_theta(), v3_new_theta())
  if (anyDuplicated(names(p))) stop('Parameter name collision: ', paste(names(p)[duplicated(names(p))], collapse = ', '))
  p[names(v3_background(background))] <- v3_background(background)
  # Derived (class E)
  p[['KA_MR']] <- p[['Kd_aldo_MR_nM']] / (p[['aldo_free_fraction']] * p[['nominal_aldosterone_concentration']] / 360.44)
  p[['k_MR']] <- p[['Koff_MRA']]
  p[['aldo_obs_pmol_L']] <- p[['nominal_aldosterone_concentration']] * 2.774
  p[['UK_ref']] <- p[['Kin']]   # reference urinary K excretion = source normal intake (scenario Kin may differ)
  # Inactive in the law form (Maddah MCD term of the frozen distal block); finite placeholder.
  p[['norm_Na_reabsorption_MCD_coupled']] <- 0
  if (mode == 'source') {
    # Source mode: Maddah mechanistic distal block; law references are inert placeholders.
    p[c('k_na_coupling', 'aldo_coupling', 'osmo_integral', 'kblock_form', 'A_MR_ref', 'Na_in_CD_ref', 'arterial_compliance')] <- c(0, 0, 1, 0, 1, 1, 0.001)
    if (!is.null(overrides)) p[names(overrides)] <- overrides
    return(p)
  }
  # [V3-9] The source labels nom_intracellular_K_conc '150 #meq/L' but uses it with volumes
  # in mL (amount 3.75e6 mEq). In model units (mEq/mL) it is 0.15. Only deviations from it
  # drive the cell flux, so dynamics are unchanged; total body K becomes physical (~3.8 mol).
  p[['nom_intracellular_K_conc']] <- p[['nom_intracellular_K_conc']] / 1000
  if (!is.null(overrides)) p[names(overrides)] <- overrides
  a <- if (is.list(anchor)) anchor else if (isTRUE(anchor) && file.exists(V3_ANCHOR)) jsonlite::fromJSON(V3_ANCHOR) else NULL
  if (!is.null(a)) {
    for (n in names(a$structure))
      if (!isTRUE(all.equal(p[[n]], a$structure[[n]]))) stop('Anchor was built with ', n, ' = ', a$structure[[n]], ' but ', n, ' = ', p[[n]])
    p[V3_ANCHOR_KEYS] <- unlist(a[V3_ANCHOR_KEYS])
    keep <- intersect(names(overrides), V3_ANCHOR_KEYS)
    p[keep] <- overrides[keep]
  }
  p
}

v3_inits <- function(p) {
  s <- setNames(rep(0, length(v3_states())), v3_states())
  s[c('AngI', 'AngII', 'AT1_bound_AngII', 'AT2_bound_AngII', 'plasma_renin_concentration')] <- c(8.164, 5.17, 16.6, 5.5, 17.845)
  s[['blood_volume_L']] <- p[['blood_volume_nom']]; s[['extracellular_fluid_volume']] <- p[['ECF_nom']]
  s[['sodium_amount']] <- p[['blood_volume_nom']] * p[['ref_Na_concentration']]
  s[['ECF_sodium_amount']] <- p[['ECF_nom']] * p[['ref_Na_concentration']]
  s[c('tubulo_glomerular_feedback_effect', 'normalized_aldosterone_level_delayed', 'preafferent_pressure_autoreg_signal',
      'glomerular_pressure_autoreg_signal', 'normalized_vasopressin_concentration_delayed', 'MR_unblocked')] <- 1
  s[['cardiac_output_delayed']] <- p[['CO_nom']]; s[['F0_TGF']] <- p[['nom_LoH_Na_outflow']]
  s[['P_bowmans']] <- p[['Pc_pt_mmHg']]; s[['oncotic_pressure_difference']] <- p[['nom_oncotic_pressure_difference']]
  s[['SN_macula_densa_Na_flow_delayed']] <- p[['nom_LoH_Na_outflow']] / p[['baseline_nephrons']]
  s[['serum_creatinine']] <- p[['equilibrium_serum_creatinine']] * p[['blood_volume_nom']]
  s[['K']] <- p[['norm_plasma_K']] * p[['V_ecf']]
  s[['intracellular_K']] <- p[['nom_intracellular_K_conc']] * p[['V_ic']]
  s[['DCT_luminal_K_amount']] <- p[['DCT_luminal_K_conc0']] * p[['DCT_volume']]
  s[['CNT_luminal_K_amount']] <- p[['CNT_luminal_K_conc0']] * p[['CNT_volume']]
  s[['CCD_luminal_K_amount']] <- p[['CCD_luminal_K_conc0']] * p[['CCD_volume']]
  s[c('DCT_cell_K_conc', 'CNT_cell_K_conc', 'CCD_cell_K_conc')] <- 0.15
  s
}

# Windkessel compliance giving a target pulse pressure at a given MAP and CO.
v3_compliance <- function(MAP, CO, HR, duty, pv, PP) {
  f <- function(C) {
    R <- (MAP - pv) / CO; T <- 1 / HR; Ts <- duty * T; RC <- R * C
    s <- pv + R * CO / duty * (1 - exp(-Ts / RC)) / (1 - exp(-T / RC))
    (s - (pv + (s - pv) * exp(-(T - Ts) / RC))) - PP
  }
  uniroot(f, c(1e-5, 1), tol = 1e-12)$root
}
