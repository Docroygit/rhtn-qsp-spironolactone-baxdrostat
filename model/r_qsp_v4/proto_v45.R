# ==================================================================================================
# PROTOTYPE [V4-20] PRESSURE-DEPENDENT ARTERIAL COMPLIANCE. Sourced AFTER proto_v42.R. NOT canonical.
# Off by default: eP_cmp = 0 reproduces configuration 4.3 exactly.
#
# WHY. With compliance fixed, the systolic:diastolic ratio of any pressure response is pinned near
# 1.3 to 1.8 ([V4-15] identity). Observed ratios are 2.1 to 2.8 for FOUR different interventions:
#     salt restriction        20.1/9.8  (24 h), 22.7/9.1 (office)      Pimenta 2009
#     amiloride 10 mg         10.3/3.9  against placebo                Williams 2018, Appendix Table 3
#     spironolactone 25 mg     8.3/3.0  against placebo                same table
#     baxdrostat 2 mg          9.8/3.9  office; 14.0/6.8 24 h          BaxHTN; Bax24
# Amiloride RAISES aldosterone and none of the three drugs changes sodium INTAKE, so the narrowing of
# pulse pressure follows neither MR occupancy nor sodium intake. What the four share is a fall in
# distending pressure. A stiff artery is more compliant at lower pressure; that is a passive wall
# property and applies to every intervention.
#
# FORM.  arterial_compliance_eff = arterial_compliance / (MR_stiff * Na_stiff * (MAP/P_cmp_ref)^eP_cmp)
# The baseline anchor absorbs the factor (v4_stiff_base), so every patient keeps the anchored pulse
# pressure at baseline and the term acts only on CHANGES in mean pressure. P_cmp_ref is a
# normalisation and cancels.
#
# OBSERVATION LAYER ONLY. Systolic and diastolic pressure are outputs; mean pressure, flows, volumes
# and the kidney are untouched. eP_cmp is identified from the salt experiment (v45_identify.R).
# The sodium-intake stiffness arm (eNaCmp) is set to 0 with it: both carry the same pulse-pressure
# change in the salt experiment and keeping both would count it twice.
# ==================================================================================================

.v4h_ode_text_42 <- v4h_ode_text
v4h_ode_text <- function() {
  ode <- .v4h_ode_text_42()
  v4_sub1(ode, 'arterial_compliance_eff = arterial_compliance/(MR_stiff_effect*Na_stiff_effect);',
    paste('P_stiff_effect = (max(20, mean_arterial_pressure_MAP)/P_cmp_ref)^eP_cmp;',
          'arterial_compliance_eff = arterial_compliance/(MR_stiff_effect*Na_stiff_effect*P_stiff_effect);', sep = '\n'))
}
.v45_add <- function(x) { if (!('eP_cmp' %in% names(x))) x <- c(x, eP_cmp = 0); if (!('P_cmp_ref' %in% names(x))) x <- c(x, P_cmp_ref = 100); x }
.v4h_theta_base_42 <- v4h_theta_base
v4h_theta_base <- function(extra = NULL) .v45_add(.v4h_theta_base_42(extra))
.v4_new_theta_42 <- v4_new_theta
v4_new_theta <- function() .v45_add(.v4_new_theta_42())
.v4_stiff_base_42 <- v4_stiff_base
v4_stiff_base <- function(last, p)
  .v4_stiff_base_42(last, p)*(max(20, last$mean_arterial_pressure_MAP)/p[['P_cmp_ref']])^p[['eP_cmp']]
cat('proto_v45 loaded (NOT canonical): [V4-20] pressure-dependent arterial compliance available\n')
