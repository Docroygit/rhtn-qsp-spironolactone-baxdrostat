# ==================================================================================================
# PROTOTYPE of the 4.2 corrections. Sourced AFTER harness_v4.R. NOT canonical.
#
# The canonical 4.1.0 pipeline is left untouched so that every result recorded under it stays
# reproducible (AC27). Each addition here is OFF by default and reproduces 4.1.0 exactly when off.
#
# [V4-19] PRINCIPAL-CELL SODIUM FOLLOWS ENaC ENTRY.
#   The source potassium model (Maddah & Hallow 2022) drives basolateral K uptake with
#       (2/3) * J_Na_active_max * (Na_cell/(Na_cell + K_Na))^3 * (K_p/(K_p + K_K))^2
#   The (2/3) is the pump's 3Na:2K stoichiometry, so this term IS the pump's sodium flux times 2/3 -
#   but Na_cell is a CONSTANT (8 mmol/L), because that model had no sodium transport to draw on.
#   Coupled to Hallow's nephron, the sodium the pump extrudes is the sodium that entered through
#   ENaC, which the model computes. Holding Na_cell fixed therefore severs potassium secretion from
#   the very sodium flux that carries the pressure effect, leaving them linked only by the shared
#   receptor signal. Measured consequence on 4.1.0 (v41_gate_g2_rerun.R): blocking ENaC directly
#   lowers pressure but moves potassium one quarter as much as observed, until a threshold term
#   inherited from the source model (below) switches on abruptly.
#   CORRECTION: Na_cell = Na_cell_ref * (J_ENaC/J_ENaC_ref)^eNaCell, eNaCell = 1.
#   NOT A FITTED EXPONENT. At the source model's own nominal values (Na_cell 8, K_Na 3.8 mmol/L) the
#   pump term has elasticity 3*K_Na/(Na_cell + K_Na) = 0.97 to Na_cell, so letting cell sodium
#   follow sodium entry reproduces the pump stoichiometry to within 3%. eNaCell = 0 restores 4.1.0.
#
# COMPANION SETTINGS (parameters that already exist; no new structure):
#   m_Na_MCD = 0   The source model's surrogate for the same coupling,
#                      K_secretion_MCD = max(0, (norm - Na_reabsorption_MCD) * m_Na_MCD),
#                  is a THRESHOLD: zero at the patient's baseline and then linear. With [V4-19] on it
#                  double-counts, and on 4.1.0 it drives urinary K excretion to exactly zero for
#                  about 7 h of every dosing interval on spironolactone 25 mg (v41_within_day.R).
#   eNaDelP  = 0   [V4-10] put the sodium-delivery dependence on apical PERMEABILITY, which is
#                  nearly inert because secretion is pump-limited (kperm_mult x1.42 moves baseline
#                  potassium 0.8%). [V4-19] puts it on the rate-limiting step instead.
#
# TIME-ALIGNED READOUTS. v42_arm() resolves the final dosing interval and returns the trough, the
# 24-hour mean, and the morning/evening mean, so that each trial is scored on what it measured.
# ==================================================================================================

.v4h_ode_text_41 <- v4h_ode_text
v4h_ode_text <- function() {
  ode <- .v4h_ode_text_41()
  ode <- v4_sub1(ode, 'recruit = max(1e-6, J_ENaC/J_ENaC_ref)^eNaDelP;',
    paste('recruit = max(1e-6, J_ENaC/J_ENaC_ref)^eNaDelP;',
          'Na_cell = principal_cell_intracellular_Na*(max(1e-6, J_ENaC/J_ENaC_ref)^eNaCell);',
          sep = '\n'))
  # [V4-18b] precursor accumulation scales with the blocked synthesis flux when doc_flux = 1.
  # normalized aldosterone / (1 - bax_inh) is the uninhibited production. doc_flux = 0 restores [V4-18].
  ode <- v4_sub1(ode,
    'DOC_mult = 1 + (DOC_rise - 1)*min(1, bax_inh/max(1e-9, Imax_bax));',
    'DOC_mult = 1 + (DOC_rise - 1)*min(1, bax_inh/max(1e-9, Imax_bax))*(max(1e-6, normalized_aldosterone_level_delayed/max(1e-3, 1 - bax_inh))^doc_flux);')
  for (seg in c('DCT', 'CNT', 'CCD'))
    ode <- v4_sub1(ode,
      sprintf('((principal_cell_intracellular_Na/(principal_cell_intracellular_Na + K_Na_%s))^3)', seg),
      sprintf('((Na_cell/(Na_cell + K_Na_%s))^3)', seg))
  ode
}
.v4h_theta_base_41 <- v4h_theta_base
PROTO_BASE <- NULL   # optional named overrides applied to the anchor-stage theta as well
v4h_theta_base <- function(extra = NULL) {
  x <- .v4h_theta_base_41(extra)
  if (!('eNaCell' %in% names(x))) x <- c(x, eNaCell = 0)
  if (!('doc_flux' %in% names(x))) x <- c(x, doc_flux = 0)
  if (!is.null(PROTO_BASE)) x <- .v4h_merge(x, PROTO_BASE)
  x
}

# One treatment arm, read the way trials read it.
#   agent  'spiro' | 'bax' (dosed)  or 'amil' (a constant ENaC block, dose = AMIL_cd)
#   sched  data.frame(day, dose) for dosed agents
v42_arm <- function(H, B, agent, sched, days, extra = NULL) {
  p <- B$p
  if (!is.null(extra)) p[names(extra)] <- extra
  grid <- c(seq(0, (days - 1)*1440, by = 1440), seq((days - 1)*1440 + 30, days*1440, by = 30))
  if (agent == 'amil') { p[['AMIL_cd']] <- sched; ev <- et(time = grid) }
  else ev <- v3_regimen(agent, sched, days) |> et(time = grid)
  y <- B$b$state; y[grep('^cum_', names(y))] <- 0
  o <- tryCatch(v3_solve(v4h_model(), p, y, ev, rtol = V4H_RTOL_WORK, method = V4H_METHOD),
                error = function(e) NULL)
  if (is.null(o) || !is.finite(o[nrow(o), ]$SBP)) return(NULL)
  L <- B$b$last; d <- o[o$time > (days - 1)*1440, ]; e <- o[nrow(o), ]
  h <- (d$time - (days - 1)*1440)/60
  at <- function(col, hh) d[[col]][which.min(abs(h - hh))]
  f <- function(col) c(trough = e[[col]] - L[[col]], mean24 = mean(d[[col]]) - L[[col]],
                       home = (e[[col]] + at(col, 12))/2 - L[[col]],
                       lo = min(d[[col]]) - L[[col]], hi = max(d[[col]]) - L[[col]])
  list(SBP = f('SBP'), DBP = f('DBP'), MAP = f('mean_arterial_pressure_MAP'), K = f('plasma_K_mmol'),
       aldo_pct = 100*(c(trough = e$aldosterone_pmol_L, mean24 = mean(d$aldosterone_pmol_L))/
                       L$aldosterone_pmol_L - 1),
       sig = c(trough = e$Aldo_MR_normalised_effect, mean24 = mean(d$Aldo_MR_normalised_effect))/
             L$Aldo_MR_normalised_effect,
       MRu = c(trough = e$MR_unblocked, mean24 = mean(d$MR_unblocked), min = min(d$MR_unblocked)),
       J = mean(d$Na_in_CD - d$Na_out_CD)/(L$Na_in_CD - L$Na_out_CD),
       UK_min = min(d$urinary_K_excretion)/B$p[['Kin']],
       dBV = 1000*(mean(d$blood_volume_L) - L$blood_volume_L),
       dSVR_pct = 100*(mean(d$systemic_arterial_resistance)/L$systemic_arterial_resistance - 1),
       dCO_pct = 100*(mean(d$cardiac_output)/L$cardiac_output - 1),
       renin_x = mean(d$plasma_renin_concentration)/L$plasma_renin_concentration, out = d)
}
cat('proto_v42 loaded (NOT canonical): [V4-19] eNaCell available, time-aligned readouts\n')
