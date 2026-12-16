# ==================================================================================================
# PROTOTYPE for the disease-model rebuild (workflow step 5, option B: aldosterone is PREDICTED).
# Sourced AFTER proto_v42.R and proto_v45.R. NOT canonical. Both additions are OFF by default and the
# model then reproduces configuration 4.5 exactly.
#
# [V5-1] RENIN-INDEPENDENT, POTASSIUM-SENSITIVE ALDOSTERONE SECRETION (the disease mechanism).
#   Evidence, no study drug involved:
#     Gaddam 2008 (PMID 18541823; 279 rHTN against 53 controls): aldosterone and the aldosterone-renin
#       ratio higher, renin and potassium lower, BNP and ANP higher; aldosterone tracks cortisol
#       excretion, "a common stimulus, such as corticotropin, may underlie the aldosterone excess".
#     Pimenta 2009 (PMID 19620517), all patients on an ACE inhibitor or ARB: on 252 mmol/day sodium,
#       with renin activity down to 0.6, aldosterone stays at 10.8 ng/dL and urinary aldosterone at
#       11.7 ug/day; on 46 mmol/day renin rises 4.5 times but aldosterone only 1.33 times, which is the
#       size of the potassium effect alone (potassium +0.3; exp(0.951*0.3) = 1.33).
#   So most aldosterone in these patients does not follow renin, but it still follows potassium.
#   FORM (aldo_ri_form = 1):  aldosterone = K_effect * (AngII_effect + aldo_autonomy) * (1 - bax_inh)
#   The old form (aldo_ri_form = 0) added a constant that followed neither renin nor potassium.
#   ONE assumed parameter: aldo_autonomy, the renin-independent secretion as a multiple of normal.
#
# [V5-2] FLUID EXCHANGE BETWEEN BLOOD AND TISSUE SPACE (Starling).
#   The source model moves water between the two spaces only on a sodium-concentration difference, so
#   an isotonic loss from the blood draws nothing from the tissue space; on low salt its tissue space
#   GROWS (v45_salt_markers). Added: an isotonic flow that keeps the tissue space in proportion,
#       tissue/tissue_normal - 1 = lam_isf * (blood/blood_normal - 1)   at steady state,
#   carrying sodium at the plasma concentration, so nothing is created or lost.
#   lam_isf = 1 (ASSUMED: isotonic fluid distributes in proportion to the two spaces).
#   k_starling sets only how fast the two spaces equilibrate (ASSUMED 0.003/min, half-time about 4 h).
#   k_starling = 0 switches the term off.
#
# [V5-3] VOLUME DRIVE TO VASOPRESSIN (non-osmotic release).
#   In the source model vasopressin follows the sodium concentration only, so a natriuretic that
#   contracts blood volume leaves serum sodium almost unchanged (-0.2 against -1.7 on amiloride,
#   -1.8 on spironolactone 25 mg; Williams 2018 Appendix Table 3). Added:
#       vasopressin = 1 + osmotic term + k_vp_vol * (BV_vp_ref - blood volume)/BV_vp_ref
#   BV_vp_ref is each person's own baseline blood volume (set after the build), so the term is zero at
#   baseline. ONE parameter, k_vp_vol, identified from the amiloride sodium change (not a study drug).
#   k_vp_vol = 0 switches the term off.
# ==================================================================================================

.v4h_ode_text_45 <- v4h_ode_text
v4h_ode_text <- function() {
  ode <- .v4h_ode_text_45()
  ode <- v4_sub1(ode, 'normalized_aldosterone_level = (AngII_effect_on_aldo*K_effect_on_aldo + aldo_autonomy)*(1 - bax_inh);',
    'normalized_aldosterone_level = ((1 - aldo_ri_form)*(AngII_effect_on_aldo*K_effect_on_aldo + aldo_autonomy) + aldo_ri_form*K_effect_on_aldo*(AngII_effect_on_aldo + aldo_autonomy))*(1 - bax_inh);')
  ode <- v4_sub1(ode,
    'd/dt(blood_volume_L) = C_water_intake_ecf_volume * (water_intake) + C_urine_flow_ecf_volume * (urine_flow_rate) + Q_water*(Na_concentration - ECF_Na_concentration);',
    paste('J_starling = k_starling*ECF_nom*(lam_isf*(blood_volume_L/BV_scale_species/blood_volume_nom - 1) - (extracellular_fluid_volume/ECF_nom - 1));',
          'd/dt(blood_volume_L) = C_water_intake_ecf_volume * (water_intake) + C_urine_flow_ecf_volume * (urine_flow_rate) + Q_water*(Na_concentration - ECF_Na_concentration) - J_starling;',
          sep = '\n'))
  ode <- v4_sub1(ode, 'd/dt(extracellular_fluid_volume) = Q_water*(ECF_Na_concentration - Na_concentration);',
    'd/dt(extracellular_fluid_volume) = Q_water*(ECF_Na_concentration - Na_concentration) + J_starling;')
  ode <- v4_sub1(ode,
    'd/dt(sodium_amount) = C_na_excretion_na_amount * (Na_excretion_via_urine) + C_na_intake_na_amount * (Na_intake_rate) + Q_Na*(ECF_Na_concentration - Na_concentration);',
    'd/dt(sodium_amount) = C_na_excretion_na_amount * (Na_excretion_via_urine) + C_na_intake_na_amount * (Na_intake_rate) + Q_Na*(ECF_Na_concentration - Na_concentration) - J_starling*Na_concentration;')
  ode <- v4_sub1(ode, 'd/dt(ECF_sodium_amount) = Q_Na*(Na_concentration - ECF_Na_concentration);',
    'd/dt(ECF_sodium_amount) = Q_Na*(Na_concentration - ECF_Na_concentration) + J_starling*Na_concentration;')
  # [V5-4] shape of the receptor signal's action on collecting-duct sodium reabsorption. lever_form 0: the source model's S-shaped
  # curve (scale and slope). lever_form 1: log-dose (power-law) form, effect = signal^aldo_CD_scale, the same form as the potassium law.
  ode <- v4_sub1(ode, 'aldo_effect_on_CD= aldo_CD_int + aldo_CD_scale/(1+exp((1 - Aldo_MR_normalised_effect)/aldo_CD_slope));',
    'aldo_effect_on_CD = (1 - lever_form)*(aldo_CD_int + aldo_CD_scale/(1+exp((1 - Aldo_MR_normalised_effect)/aldo_CD_slope))) + lever_form*(max(1e-6, Aldo_MR_normalised_effect)^aldo_CD_scale);')
  ode <- v4_sub1(ode, 'normalized_vasopressin_concentration = 1 + Na_water_controller;',
    'normalized_vasopressin_concentration = max(0.05, 1 + Na_water_controller + k_vp_vol*(BV_vp_ref - blood_volume_L)/BV_vp_ref);')
  ode
}
.v50_add <- function(x) { for (n in names(V50_DEFAULTS)) if (!(n %in% names(x))) x <- c(x, V50_DEFAULTS[n]); x }
V50_DEFAULTS <- c(aldo_ri_form = 0, k_starling = 0, lam_isf = 1, k_vp_vol = 0, BV_vp_ref = 5, lever_form = 0)
.v4h_theta_base_45 <- v4h_theta_base
v4h_theta_base <- function(extra = NULL) .v50_add(.v4h_theta_base_45(extra))
.v4_new_theta_45 <- v4_new_theta
v4_new_theta <- function() .v50_add(.v4_new_theta_45())
cat('proto_v50 loaded (NOT canonical): [V5-1] renin-independent aldosterone form, [V5-2] blood-tissue fluid exchange\n')
