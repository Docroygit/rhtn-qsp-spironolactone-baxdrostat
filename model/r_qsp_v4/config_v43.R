# ==================================================================================================
# CONFIGURATION 4.3 (candidate). Sourced INSTEAD of config_v42.R (it sources that file first).
#
# One change of substance from 4.2: the potassium law counts aldosterone ONCE.
#   4.2 gave a total aldosterone exponent of 1.82 at matched potassium; Young & Paulsen measured 0.76
#   (runs/r_qsp_v4/20261111T101335_v42_young_gate). eA_MR is therefore 0 and eF_distal carries the
#   whole measured effect. The lever, salt slope and Kp_CO are re-solved to match.
# Identification run: runs/r_qsp_v4/20261111T101518_v43_identify.
# ==================================================================================================

source('model/r_qsp_v4/config_v42.R')
V42_VERSION <- '4.3.0-candidate'
V42_CFG[c('eA_MR', 'eF_distal', 'aldo_CD_scale', 'pn_slope_multiplier', 'Kp_CO')] <- c(0, 1.261, 0.483, 4.620, 0.397)

# Trial targets, each aligned to what the trial measured and when (all placebo-corrected).
V43_OBS <- list(
  spiro_K_wk12   = 0.40,    # PATHWAY-2 Table S9: +0.43 on spironolactone, +0.03 on placebo, end of cycle (50 mg)
  bax2_K_wk12    = 0.425,   # BaxHTN Figure S7: +0.455 on 2 mg, +0.03 on placebo, pre-dose
  spiro50_home   = c(-10.2, -11.7, -8.74),   # PATHWAY-2 Table 3, week 12, 50 mg
  spiro50_clinic = -10.9,   # PATHWAY-2 Table S5: -9.92 averaged over both visits, dose step -3.01 vs -0.97 on placebo
  spiro25_home   = -7.0,    # PATHWAY-2 Tables 3-4: -10.2 less the dose step (-3.86 vs -0.68 on placebo), week 6
  spiro25_clinic = -8.9,    # PATHWAY-2 Table S5, same construction
  spiro25_abpm   = c(-6.6, -11.2, -2.0), spiro25_office = -6.5, spiro25_K = 0.30,     # ASPIRANT, 8 weeks
  bax2_office    = c(-9.8, -10.3, -11.0),    # BaxHTN, Bax24, BrigHTN
  bax2_abpm      = list(Bax24 = c(-14.0, -17.2, -10.8), BaxHTN = c(-16.9, -25.6, -8.3)),
  bax1_office    = c(-8.7, -8.1), bax1_abpm = c(-14.6, -23.0, -6.3), bax1_K = 0.30,
  bax05_office   = -2.7,
  bax_aldo       = list(`0.5` = -32, `1` = -56, `2` = c(-52, -59, -76)))
cat('config_v43 loaded:', V42_VERSION, '\n')
