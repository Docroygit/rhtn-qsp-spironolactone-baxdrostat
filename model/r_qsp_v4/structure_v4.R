# r_qsp_v4 structural corrections to the coupled model, applied as explicit text edits to
# v3_ode so that provenance stays readable and model_v3.R is not modified.
#
# Usage:
#   source('model/r_qsp_v3/model_v3.R'); source('model/r_qsp_v3/parameters_v3.R')
#   source('model/r_qsp_v4/structure_v4.R')
#   mod <- v4_compile()            # v4_ode / v4_states() alongside the v3 originals
#
# Each edit names the observation it makes reachable (the F2 test in the qsp-failure-modes skill:
# never add or remove a mechanism without naming the datum it governs).
#
# VERIFIED 10 Nov 2026: v4_off() reproduces v3 to 0.000e+00 over 289 shared outputs (gate V1).
#
# ---------------------------------------------------------------------------------------------
#   [V4-1] Power-law transduction of the activated-MR signal onto the basolateral Na/K-ATPase,
#          replacing Maddah's linear slope Aldo_KSec_scale = 103.5 L/nmol.
#          Why: the linear slope was fitted over a narrow aldosterone range; with norm_Aldo about
#          0.5 nmol/L a doubling of aldosterone multiplies K secretion ~52x, and both study drugs
#          move aldosterone 2-5x. Measured consequence of the linear form: spironolactone
#          dK +0.10, baxdrostat dK +2.01 against +0.40 and +0.37 observed.
#          eA_MR = 0.76 from Young & Paulsen 1983 (PMID 6849383) groups I (20 ug/d) vs II
#          (250 ug/d) at MATCHED plasma K 4.35: 21 vs ~143 mEq/day, ln(6.8)/ln(12.5) = 0.76.
#          FIXED from evidence, not estimated. Reaches: aldosterone dose-response of K excretion.
#
#   [V4-2] Direct plasma-K regulation of apical K permeability (ROMK/BK K-load regulation), plus
#          a reference-anchored multiplier kperm_mult so the population-normal patient sits at
#          plasma K 4.2 with the mechanistic distal block driven by Hallow's tubular flows.
#          Why: coupled, the model has almost no aldosterone-independent kaliuresis. Without it
#          the K rise under MR blockade raises aldosterone enough to COMPETITIVELY DISPLACE
#          spironolactone (MR_unblocked returns to 1.000) and the predicted BP effect reverses
#          sign (+6.99 mmHg measured).
#
#   [V4-3] Plasma-K inhibition of NCC (Kir4.1/Kir5.1 basolateral K sensing -> WNK4-SPAK -> NCC)
#          at the DCT, i.e. the thiazide's own site. Senses K from the states because plasma_K is
#          defined downstream of the tubular block.
#          STATUS: eNCC_K defaults to 0. Measured inert for K-load elasticity (0 -> 9 moved it
#          only 0.96 -> 1.11) and destabilising at high plasma K, where (norm_K/K)^2 nearly
#          abolishes DCT Na reabsorption. The mechanism is real; the exponent is not supported.
#
#   [V4-4] ENaC-driven luminal potential difference.
#          Both parents omit this link for good reasons - Hallow 2017 has no potassium, and
#          Maddah 2022 has no sodium model to couple to, so its luminal_potential_difference is a
#          fixed -18.4 mV parameter. Coupled, that fixed PD breaks the principal-cell mechanism:
#          ENaC Na entry generates the lumen-negative transepithelial PD that drives K efflux
#          through ROMK/BK. With PD fixed, MR blockade cannot reduce the K driving force and a
#          thiazide cannot raise it by delivering more Na distally.
#          PD = luminal_potential_difference * (J_ENaC/J_ENaC_ref)^ePD,
#          J_ENaC = per-nephron collecting-duct Na reabsorption = Na_in_CD - Na_out_CD.
#          STATUS: the mechanism is required; ePD is INERT (0.15 to 1.00 moved nothing; see
#          failure mode F13). Keep the link, hold ePD at a stated value, do not estimate it, and
#          do not claim the amiloride gate identifies it.
#
#   [V4-5] Amiloride as a first-class comparator agent (AMIL_cd on CD Na reabsorption). It blocks
#          ENaC directly with MR untouched, and Williams 2018 (PMID 29655877) reports it as
#          effective as spironolactone (-20.4 vs -18.3 mmHg) with plasma K 4.02 -> 4.50 - which is
#          itself evidence that the MRA's antihypertensive effect is essentially all distal ENaC.
#
#   [V4-6] Restore Maddah's medullary collecting-duct arm in coupled mode.
#          parameters_v3.R:85 sets norm_Na_reabsorption_MCD_coupled = 0 - a placeholder written
#          for the frozen-distal-block law form (kblock_form = 1). With the mechanistic block on
#          it stays zero, so K_secretion_MCD is identically zero and Maddah's entire MCD
#          regulation is inert. The term is active at the reference and switches off under load,
#          which is itself elasticity: restoring it raised the fixed-aldosterone K-load
#          elasticity from 1.00 to 2.01. Anchored (class E).
#
#   [V4-7] Couple the K block's CCD water flow to Hallow's actual per-nephron CD water outflow.
#          Maddah uses CCD_water_out = DCT_water_in*(1 - CCD_water_reabs_fraction) with a FIXED
#          fraction; [V3-5] coupled DCT_water_in but left that fraction, so
#          CCD_K_out = CCD_luminal_K_conc * CCD_water_out could not respond to any drug effect on
#          collecting-duct water handling. Anchored (ccd_flow_mult) to reproduce Maddah's
#          fraction at the reference. Correctness, not a fix: it did not change the elasticity
#          (2.02 -> 2.05). It matters for agents that change urine flow.
#
#   [V4-9] Chronic potassium-dependent upregulation of the basolateral Na-K-ATPase.
#          J_Na_active_max_eff gains a factor (plasma_K/norm_plasma_K)^ePump.
#          Why: the diagnostic that located it was DCT_cell_K_conc FALLING as plasma K rose
#          (0.155 -> 0.132), so luminal K rose LESS than plasma K and secretion could not keep up.
#          The pump's only plasma-K dependence is the instantaneous Michaelis term
#          (plasma_K/(plasma_K + K_K))^2 with K_K = 0.86 mmol/L, near-saturated at 4 mmol/L and
#          worth only ~13% over the relevant range.
#          Evidence: Fujii, Mujais & Katz 1989 (PMID 2537024), rat cortical collecting tubule -
#          Na-K-ATPase activity and ouabain binding rise to THREEFOLD baseline after 7 days of
#          dietary K loading, and the adaptive response is explicitly "independent of hormonal
#          influences", i.e. aldosterone-independent, which is the arm the fixed-aldosterone
#          elasticity measures. Scaling 3x against Young & Paulsen's x1.352 plasma K over the same
#          7-10 day window gives ePump = ln(3)/ln(1.352) = 3.6.
#          RESULT: ePump = 3.6 yields elasticity 4.02, inside gate G1's band [4.0, 5.2] set from
#          the independent dog data. Cross-species, cross-experiment, not fitted to either.
#
# ---------------------------------------------------------------------------------------------
# REJECTED candidates, recorded so they are not retried:
#
#   Saturable (Michaelis-Menten) ENaC-mediated CD Na reabsorption in place of Hallow's fractional
#   law, anchored to reproduce the fractional flux at the reference. Hypothesis: a finite
#   transport maximum supplies diuretic escape. Measured: elasticity FELL from 2.01 to 1.30
#   (Km = 1x reference) and 1.20 (Km = 0.3x). Refuted.
#
#   Flow-activated maxi-K (BK) secretion in parallel with ROMK, bracket
#   f_ROMK + (1-f_ROMK)*(flow/flow_ref)^eBK. Measured: elasticity FELL monotonically
#   (2.05 -> 1.83 -> 1.76 -> 1.70). REASON, which is structural and worth keeping: at steady state
#   with fixed Na and water intake, urine flow equals water intake minus insensible loss and Na
#   excretion equals Na intake, so distal flow is PINNED - water_out_CD, urine_flow_rate and
#   Na_out_CD were constant to 6 significant figures across a 3.3x K load. No flow-gated
#   mechanism can contribute to steady-state K-load elasticity in a closed-loop model with fixed
#   Na and water intake, and Young & Paulsen's dogs were also at steady state on fixed sodium, so
#   their elasticity was achieved without a flow increase either. BK is real physiology
#   (Woda 2003, PMID 12824078: iberiotoxin blocks flow-stimulated K secretion in adult CCD, with
#   apical alpha-subunit labelling on INTERCALATED cells) and is expected to matter for
#   TRANSIENTS and for diuretic effects - but it is not the elasticity mechanism. Not implemented.
#
#   m_Na_MCD rescaling for the coupled-mode Na_reabsorption_MCD redefinition. The mismatch is
#   real (ratio 1.461) and the reconciliation is correct bookkeeping, but it moves potassium the
#   WRONG way (amiloride dK +1.29 -> +2.00). Not the quantitative fix.
#
# Default switches reproduce v3 exactly via v4_off().

stopifnot(exists('v3_ode'))

v4_sub1 <- function(txt, old, new) {
  if (!grepl(old, txt, fixed = TRUE)) stop('v4 anchor text not found: ', substr(old, 1, 60))
  sub(old, new, txt, fixed = TRUE)
}
v4_subn <- function(txt, old, new, n) {
  k <- length(gregexpr(old, txt, fixed = TRUE)[[1]])
  if (k != n) stop('v4 expected ', n, ' occurrences, found ', k, ': ', substr(old, 1, 60))
  gsub(old, new, txt, fixed = TRUE)
}

v4_build <- function(ode = v3_ode) {
  # [V4-2] apical permeability: balance multiplier + direct ROMK/BK regulation
  ode <- v4_subn(ode,
    'baseline_K_luminal_permeability*normalized_luminal_potential_difference',
    'baseline_K_luminal_permeability*kperm_mult*(max(1e-9,plasma_K/norm_plasma_K)^eP_K)*normalized_luminal_potential_difference',
    3)

  # [V4-1] power-law transduction on the activated-MR signal
  ode <- v4_sub1(ode,
    'Aldo_effect_on_K_secretion = MR_unblocked*max(0, 1 + Aldo_KSec_scale*(Aldo - norm_Aldo));',
    paste('if (ktrans_form > 0.5) {',
          '  Aldo_effect_on_K_secretion = (max(1e-9, Aldo_MR_normalised_effect)/A_MR_ref)^eA_MR;',
          '} else {',
          '  Aldo_effect_on_K_secretion = MR_unblocked*max(0, 1 + Aldo_KSec_scale*(Aldo - norm_Aldo));',
          '}', sep = '\n'))

  # [V4-9] chronic K-dependent upregulation of the basolateral Na-K-ATPase
  ode <- v4_sub1(ode,
    'J_Na_active_max_eff = J_Na_active_max*(number_of_nephrons/nephrons_K)^k_adapt_exponent*max(0,Aldo_effect_on_K_secretion);',
    'J_Na_active_max_eff = J_Na_active_max*(number_of_nephrons/nephrons_K)^k_adapt_exponent*max(0,Aldo_effect_on_K_secretion)*(max(1e-9,plasma_K/norm_plasma_K)^ePump);')

  # [V4-3] plasma-K inhibition of NCC at the DCT (thiazide's own site)
  ode <- v4_sub1(ode,
    'e_dct_sodreab = min(1,nominal_dt_na_reabsorption * aldo_effect_on_DCT*pressure_natriuresis_DCT_effect *HCTZ_effect_on_DT_Na_reabs);',
    paste('K_sense = K/(1000*extracellular_fluid_volume);',
          'e_dct_sodreab = min(1,nominal_dt_na_reabsorption * aldo_effect_on_DCT*pressure_natriuresis_DCT_effect *HCTZ_effect_on_DT_Na_reabs*((norm_plasma_K/max(1e-9,K_sense))^eNCC_K));',
          sep = '\n'))

  # [V4-5] amiloride on collecting-duct (ENaC) Na reabsorption
  ode <- v4_sub1(ode,
    'e_cd_sodreab = min(1,nominal_cd_na_reabsorption*aldo_effect_on_CD*pressure_natriuresis_CD_effect);',
    'e_cd_sodreab = min(1,nominal_cd_na_reabsorption*aldo_effect_on_CD*pressure_natriuresis_CD_effect*AMIL_cd);')

  # [V4-4] ENaC-driven luminal PD; [V4-7] CCD water flow from Hallow's CD outflow
  ode <- v4_sub1(ode,
    'normalized_luminal_potential_difference = F_const*(luminal_potential_difference)/(R_const*T_const);',
    paste('J_ENaC = max(1e-12, Na_in_CD - Na_out_CD);',
          'CCD_flow_use = ccd_flow_mult*water_out_CD*1000;',
          'PD_lum = luminal_potential_difference*(max(1e-6, J_ENaC/J_ENaC_ref)^ePD);',
          'normalized_luminal_potential_difference = F_const*(PD_lum)/(R_const*T_const);', sep = '\n'))
  # [V4-12] Vascular (extra-renal) MR effect on systemic arterial resistance.
  #   A_MR_sys uses STATES (normalized_aldosterone_level_delayed, MR_unblocked) because the
  #   systemic block precedes the MR interface section in the source ordering.
  #   Evidence: PATHWAY-2 mechanisms substudy Figure 4 - spironolactone produces the LARGEST
  #   fall in vascular resistance index of any drug in the trial (about -135 vs placebo, -5.5%),
  #   larger than doxazosin, while cardiac index barely moves. A 5.5% resistance fall at
  #   unchanged output gives about -6 mmHg MAP, essentially the whole observed -6.7.
  #   NOT a drug-specific offset: it attaches to MR OCCUPANCY, so amiloride receives none of it
  #   and baxdrostat receives it automatically, scaled by its aldosterone reduction.
  ode <- v4_sub1(ode,
    'systemic_arterial_resistance = nom_systemic_arterial_resistance*svr_multiplier*tissue_autoregulation_signal*AT1_bound_AngII_effect_on_SVR;',
    paste('A_MR_sys = normalized_aldosterone_level_delayed*MR_unblocked;',
          'MR_svr_effect = max(0.3, 1 + S_MR_SVR*(max(1e-9,A_MR_sys)/A_MR_ref - 1));',
          'systemic_arterial_resistance = nom_systemic_arterial_resistance*svr_multiplier*tissue_autoregulation_signal*AT1_bound_AngII_effect_on_SVR*MR_svr_effect;',
          sep = '
'))

  # [V4-13] Cardiac-output integral switch. A PRECONDITION for [V4-12], not a refinement.
  #   PROVEN by direct test: with the integral ON, systemic_arterial_resistance is INVARIANT to
  #   any multiplicative input - 19.3546 to six significant figures while MR_svr_effect varied
  #   1.0000 -> 1.2748. Integral action forces cardiac_output = CO_nom exactly at steady state,
  #   and cardiac output is mean_filling_pressure / resistance_to_venous_return, which is a
  #   function of systemic_arterial_resistance; so the autoregulation signal moves by precisely
  #   the reciprocal of any factor applied to it.
  #   This annihilates EVERY systemic vascular mechanism, including AT1_bound_AngII_effect_on_SVR
  #   (the background ACE inhibitor's vasodilation) and svr_multiplier as a hypertension axis.
  #   Hallow's own comment: "In order to permit a steady-state error, the integral controller can
  #   be removed. But care should be given then in choosing the proportional gain." Ki_CO = 30 vs
  #   Kp_CO = 1.5, so the integral carries 20x the authority.
  #   One-for-one copy of the [V3-4] vasopressin pattern already in this model (osmo_integral = 0,
  #   Na_error_bias as the anchored replacement). co_integral = 1 reproduces the source exactly.
  ode <- v4_sub1(ode,
    'tissue_autoregulation_signal = max(0.1,1+tissue_autoreg_scale*((Kp_CO/CO_scale_species)*(cardiac_output_delayed - CO_nom)+(Ki_CO/CO_scale_species)*CO_error));',
    'tissue_autoregulation_signal = max(0.1,1+tissue_autoreg_scale*((Kp_CO/CO_scale_species)*(cardiac_output_delayed - CO_nom)+(Ki_CO/CO_scale_species)*(co_integral*CO_error + (1-co_integral)*CO_error_bias)));')
  ode <- v4_sub1(ode, 'd/dt(CO_error) = C_co_error*(cardiac_output-CO_nom);',
    'd/dt(CO_error) = co_integral*C_co_error*(cardiac_output-CO_nom);')

  ode <- v4_sub1(ode, 'CCD_water_out = DCT_water_in*(1-CCD_water_reabs_fraction);',
    paste('if (ccd_flow_coupling > 0.5) {',
          '  CCD_water_out = CCD_flow_use;',
          '} else {',
          '  CCD_water_out = DCT_water_in*(1-CCD_water_reabs_fraction);',
          '}', sep = '\n'))

  # [V4-18] CYP11B2 PRECURSOR MINERALOCORTICOID ARM - why an ASI is weaker than its aldosterone fall.
  #
  #   THE DEFECT. With spironolactone validated (ASPIRANT -7.55 vs -6.60; PATHWAY-2 -11.86 vs
  #   -10.20) baxdrostat was over-predicted by a roughly CONSTANT, dose-independent factor
  #   (1.70x against Bax24's 24-h ABPM -14.0; 2.16x against BrigHTN office -11.0; 2.4x against
  #   BaxHTN -9.8). Its PD is exactly anchored to Freeman 2023 phase 1, so the error was NOT in
  #   aldosterone suppression. Both drugs converge on ONE node in this model,
  #   `Aldo_MR_normalised_effect = normalized_aldosterone_level_delayed * MR_unblocked`, so at equal
  #   reduction of that node the model CANNOT distinguish receptor blockade from ligand suppression.
  #   It must, because the two are not pharmacologically equivalent.
  #
  #   THE MECHANISM, and it is specific to aldosterone synthase inhibition.
  #   CYP11B2 sits at the END of the pathway (DOC -> corticosterone -> 18OH-corticosterone ->
  #   aldosterone). Inhibiting it necessarily accumulates the substrates immediately upstream, and
  #   those substrates are THEMSELVES MINERALOCORTICOID AGONISTS, so they partly substitute for the
  #   aldosterone removed. An MR ANTAGONIST is immune: it blocks the receptor, so the precursors
  #   cannot act there either. That asymmetry is the whole point, and it is encoded below by having
  #   `MR_unblocked` multiply the TOTAL mineralocorticoid drive rather than aldosterone alone.
  #
  #   EVIDENCE, three independent sources:
  #   (a) MAGNITUDE OF ACCUMULATION. Taki et al. 2026, Endocr Connect 15(7) (PMID 42307048,
  #       PMC13383238). Primary human adrenocortical cells, ACTH-stimulated, 72 h, LC-MS/MS steroid
  #       profiling: "a modest, selective rise in 11-deoxycorticosterone with baxdrostat
  #       (+3.76-fold)", against +25.4-fold for osilodrostat. DOC_rise = 3.76 is FIXED from this.
  #   (b) MR POTENCY OF THE PRECURSOR. Liu et al. 2024, J Steroid Biochem Mol Biol 243:106568
  #       (PMID 38866188, PMC13044885). Human MR reporter: "aldosterone and DOC displayed similar
  #       potency (EC50 0.45 nM and 0.30 nM)". Corticosterone (max 52-fold vs aldosterone's 31) and
  #       18OH-corticosterone (EC50 56 nM) are agonists too, so DOC is a conservative proxy for the
  #       whole accumulating pool. The same paper rules out the CORTISOL explanation I had
  #       considered: HSD11B2 raises cortisol's EC50 from 20 nM to about 2000 nM in MR-expressing
  #       tissue, a 100-fold attenuation, while aldosterone's is unchanged.
  #   (c) WHY THE EFFECTIVE SHARE IS A FRACTION, NOT EQUIMOLAR. Sharma et al. 2006, Mol Cell
  #       Endocrinol: DOC is inactivated by AKR1C3 in human mineralocorticoid target tissues. So
  #       circulating DOC, although comparable to aldosterone in concentration and equipotent at the
  #       isolated receptor, contributes only a fraction of distal MR activation. That fraction is
  #       `f_DOC` and is NOT derivable from these three papers.
  #
  #   HOW f_DOC IS SET, and how it is NOT. It is calibrated against BAXDROSTAT'S OWN POTASSIUM RISE
  #   - an independent, mechanistic, distal-nephron readout - exactly as spironolactone's KI_MR was
  #   calibrated against ITS potassium rise. A drug datum setting a drug parameter is permitted
  #   (D4-01); blood pressure then remains a PREDICTION for both drugs, which keeps the head-to-head
  #   falsifiable. It is specifically NOT back-calculated from the 1.70x BP discrepancy: that would
  #   make the comparison unfalsifiable, which is the error D4-01 exists to prevent.
  #
  #   FORM. Accumulation scales with the degree of CYP11B2 inhibition actually achieved:
  #     DOC_mult = 1 + (DOC_rise - 1)*bax_inh/Imax_bax      (1 at no drug, DOC_rise at full block)
  #     MC_drive = (1 - f_DOC)*aldosterone + f_DOC*DOC_mult
  #     Aldo_MR_normalised_effect = MC_drive * MR_unblocked
  #   Baseline invariant: with no drug, bax_inh = 0 and normalized aldosterone = 1, so
  #   MC_drive = (1 - f_DOC) + f_DOC = 1 exactly, for any f_DOC. f_DOC = 0 reproduces prior behaviour.
  ode <- v4_sub1(ode,
    'Aldo_MR_normalised_effect = normalized_aldosterone_level_delayed*MR_unblocked;',
    paste('DOC_mult = 1 + (DOC_rise - 1)*min(1, bax_inh/max(1e-9, Imax_bax));',
          'MC_drive = (1 - f_DOC)*normalized_aldosterone_level_delayed + f_DOC*DOC_mult;',
          'Aldo_MR_normalised_effect = MC_drive*MR_unblocked;', sep = '\n'))

  # [V4-17] CARDIAC FUNCTION CURVE. The heart becomes an active element instead of a conduit.
  #
  #   THE DEFECT THIS FIXES, measured over five experiments. v3 sets
  #       cardiac_output = mean_filling_pressure / resistance_to_venous_return
  #   so the heart has no properties: output is whatever the venous-return line delivers. Because
  #   resistance_to_venous_return = (8*R_venous + systemic_arterial_resistance)/31, lowering
  #   ARTERIAL resistance mechanically RAISES output. Measured in set_s_mr_svr.R: driving dSVR from
  #   -2.16% to -8.08% took dCO from -0.43% to +6.53% and left dMAP FLAT at about -3 mmHg, finally
  #   going backwards. The data requires the opposite sign on output: PATHWAY-2 Figure 4 has
  #   dSVR -5.5% WITH dCO about -2%, which together give dMAP -7.5% = about -6.7 mmHg observed.
  #   No vascular, renal or compliance gain can produce that while output is pinned to resistance.
  #
  #   WHY A CARDIAC CURVE IS THE RIGHT FIX, and why it is sufficient. A Frank-Starling curve
  #   changes BOTH sensitivities at once, in opposite and both-helpful directions:
  #       preload    -> CO   AMPLIFIED  (the curve is steep at normal filling, about 1.25
  #                                      L/min/mmHg, against dlnCO = dlnPmf for a conduit)
  #       resistance -> CO   DAMPED     (the plateau limits how far output can be dragged up)
  #   Arithmetic at the observed drug exposure, with the model's existing 17 mL volume loss and
  #   dlnSAR = -6.73%:
  #       conduit:   dCO = -1.6 (preload) + 3.6 (resistance) = +2.0%,  dMAP = -3.5%
  #       curve:     dCO = -3.3 (preload) + 1.3 (resistance) = -2.0%,  dMAP = -7.5%
  #   against observed dCO -2.0% and dMAP -6.4%. So the existing natriuresis is ALREADY sufficient;
  #   what was missing was a heart that converts preload into output. Nothing needs enlarging, and
  #   in particular the aldosterone lever does NOT (set_aldo_na_lever.R showed enlarging it 2.4-fold
  #   changes nothing and reverses sign at 3-fold).
  #
  #   STRUCTURE (Guyton's intersection, solved analytically so no inner iteration is needed).
  #     venous return   CO = (mean_filling_pressure - Pra)/(RVR*rvr_scale)
  #     cardiac curve   CO = CO_nom*cardiac_gain*Pra/(Pra + K_pra)      saturating in Pra
  #   Eliminating Pra gives a quadratic in CO,
  #     RVR'*CO^2 - CO*(Pmf + K_pra + CO_nom*cardiac_gain*RVR') + CO_nom*cardiac_gain*Pmf = 0
  #   whose SMALLER root is the physiological operating point.
  #
  #   PARAMETERS. Pra_nom = 2 mmHg (right atrial pressure at baseline) and K_pra = 2 mmHg put the
  #   baseline on the SHOULDER of the curve, where slope is about 1.25 L/min/mmHg - within the
  #   physiological 1-2 L/min/mmHg for a normal heart. Operating on the shoulder is essential: on
  #   the plateau the heart would be insensitive to preload too, and volume loss would stop working.
  #   `rvr_scale` and `cardiac_gain` are class E (anchored), solved so the baseline reproduces the
  #   reference cardiac output exactly with Pra = Pra_nom. v3 implicitly has Pra = 0, since
  #   CO = Pmf/RVR means Pmf - CO*RVR = 0, which is why the venous-return limb must be rescaled.
  #
  #   cardiac_curve = 0 reproduces v3 bit-for-bit.
  ode <- v4_sub1(ode, 'cardiac_output =  mean_filling_pressure / resistance_to_venous_return;',
    paste('CO_conduit = mean_filling_pressure / resistance_to_venous_return;',
          'RVR_eff = resistance_to_venous_return*rvr_scale;',
          'CFC_B = mean_filling_pressure + K_pra + CO_nom*cardiac_gain*RVR_eff;',
          'CFC_D = max(0, CFC_B*CFC_B - 4*RVR_eff*CO_nom*cardiac_gain*mean_filling_pressure);',
          'CO_starling = (CFC_B - sqrt(CFC_D))/(2*max(1e-9,RVR_eff));',
          'cardiac_output = cardiac_curve*CO_starling + (1-cardiac_curve)*CO_conduit;',
          'right_atrial_pressure = mean_filling_pressure - cardiac_output*RVR_eff;',
          sep = '\n'))

  # [V4-15] Arterial compliance as a function of SODIUM INTAKE and MR OCCUPANCY.
  #
  #   WHY IT IS REQUIRED, and why no other parameter can substitute. With arterial_compliance
  #   fixed, the [V3-8] observation block reduces to DBP - P_venous = k*(SBP - P_venous) with
  #   k = exp(-(pp_T - pp_Ts)/pp_RC), so the attainable dSBP:dDBP is an IDENTITY:
  #       dSBP:dDBP = 1/k = (SBP - P_venous)/(DBP - P_venous)  at baseline
  #   PATHWAY-2 147.6/84.2 with P_venous 4 gives 143.6/80.2 = 1.79; the model measures 1.76.
  #   Pimenta's baseline 145.8/83.9 gives 1.77 while Pimenta MEASURED 2.49. The joint grid
  #   confirmed this directly: at Kp_CO = 0 with dSVR exactly 0.00% the salt response is already
  #   PURE cardiac output and the ratio is still only 1.76. The gap cannot be closed by
  #   redistributing between cardiac output and resistance (DECISIONS D4-12).
  #
  #   TWO ARMS, each keyed to the exposure its own trial manipulated - they are NOT
  #   interchangeable and must not be collapsed:
  #
  #   (a) SODIUM INTAKE -> stiffness.  eNaCmp, FIXED from literature, not estimated.
  #       D'Elia 2018, J Hypertens 36:734-743 (PMID 29084085): systematic review and
  #       meta-analysis of RANDOMISED controlled trials, 11 studies, 14 cohorts, 431
  #       participants, 1-6 week interventions. Sodium reduction of 89.3 mmol/day gave a 2.84%
  #       reduction in carotid-femoral PWV (95% CI 0.51-5.08); no significant heterogeneity, no
  #       publication bias, and "at least in part independent of the changes in blood pressure".
  #         3.18% PWV per 100 mmol/day; via Bramwell-Hill (C proportional to 1/PWV^2,
  #         dlnC = -2 dlnPWV) that is dlnC/dNa = -0.0636 per 100 mmol/day, so at the reference
  #         diet 138.1 mmol/day, dlnC/dlnNa = -0.0636*1.381 = -0.0878.
  #       Implemented as a power law so it extrapolates across Pimenta's 5.5-fold intake range:
  #       over 46.1 -> 252.2 it gives compliance -13.9%, against -13.1% for the linear reading.
  #       THIS ARM IS CORRECTLY INERT FOR BOTH DRUGS - neither alters sodium INTAKE - so it
  #       cannot manufacture a drug effect. It exists to carry the salt-loading challenge.
  #
  #   (b) MR OCCUPANCY -> stiffness.  S_MR_CMP, structure in place, value PENDING (default 0).
  #       Kalizki 2017, J Clin Hypertens 19:669-676 (PMID 28211216, PMC8031041): randomised,
  #       double-blind, PLACEBO-CONTROLLED parallel-group, 51 patients with treatment-RESISTANT
  #       hypertension, eplerenone 50 mg vs placebo for 6 months, additional antihypertensives
  #       titrated to the same <140/90 target in BOTH arms.
  #         PWV eplerenone 11.3+-3.6 -> 9.8+-2.6 m/s (P<.001); placebo 10.3+-2.0 -> 10.1+-1.8
  #         (P=.60); BP falls MATCHED, -35+-20/-15+-11 vs -30+-19/-13+-7 (n.s.).
  #         Via C proportional to 1/PWV^2: eplerenone x1.330, placebo x1.040, so
  #         placebo-corrected compliance +27.9%, i.e. MR_stiff_effect = 1/1.279 = 0.782 and
  #         S_MR_CMP*(A_MR/A_MR_ref - 1) = -0.218.
  #       Corroborated by Mahmud & Feely 2005, Am J Hypertens 18:50-55 (PMID 15691617), which
  #       used a THIAZIDE active control at equal BP reduction: "both drugs significantly reduced
  #       brachial BP, but only spironolactone reduced (P<.001) pulse wave velocity and
  #       augmentation index, which remained significant when corrected for its greater reduction
  #       in mean BP." That design is what rules out pressure-dependent stiffening and places the
  #       term on MR OCCUPANCY rather than on sodium or on blood pressure.
  #       WHY S_MR_CMP IS NOT SET HERE: converting -0.218 into a gain per unit MR activation
  #       requires eplerenone 50 mg's FRACTIONAL MR blockade, which is not yet anchored. For a
  #       fractional reduction f, S_MR_CMP = 0.218/f, so f in 0.3-0.7 brackets S_MR_CMP to
  #       0.73-0.31. Left at 0 and declared PENDING rather than guessed - an F13 risk that is
  #       recorded, not hidden (DECISIONS D4-13).
  #       NOT a drug-specific offset: it attaches to MR occupancy, so baxdrostat receives it
  #       through reduced aldosterone, amiloride receives NONE of it, and the PATHWAY-2 amiloride
  #       arm is therefore an available falsification test (AGENTS.md rule 4).
  #
  #   DECLARED SIMPLIFICATION. Mahmud & Feely's aldosterone-to-renin correlations were with
  #   aortic systolic pressure, aortic pulse pressure and AUGMENTATION INDEX, and NOT with
  #   brachial BP or PWV; Kalizki likewise found AP and AP@HR75 moved while AIx did not. The real
  #   mechanism is therefore substantially WAVE REFLECTION, which this two-element Windkessel does
  #   not represent. Attaching MR occupancy to arterial_compliance reproduces the aortic
  #   pulse-pressure consequence through the only compliance-like parameter available. Stated,
  #   not hidden.
  #
  #   BASELINE INVARIANCE. At the reference diet (Na_intake_rate*1440 = Na_intake_ref) and
  #   reference MR activation (A_MR_sys = A_MR_ref) both factors are exactly 1, so
  #   arterial_compliance_eff = arterial_compliance. The existing v3_compliance() anchoring to a
  #   target pulse pressure therefore remains valid unchanged, and v4_off() reproduces v3.
  #   A_MR_sys is defined by the [V4-12] substitution, which is inserted unconditionally (it is
  #   S_MR_SVR = 0 that makes that arm inert), and the systemic block precedes [V3-8].
  ode <- v4_sub1(ode, 'pp_RC = pp_R*arterial_compliance;',
    paste('MR_stiff_effect = min(3, max(0.33, 1 + S_MR_CMP*(max(1e-9,A_MR_sys)/A_MR_ref - 1)));',
          'Na_stiff_effect = min(3, max(0.33, (max(1e-9,Na_intake_rate*1440)/Na_intake_ref)^eNaCmp));',
          'arterial_compliance_eff = arterial_compliance/(MR_stiff_effect*Na_stiff_effect);',
          'pp_RC = pp_R*arterial_compliance_eff;', sep = '\n'))

  ode
}

v4_ode <- v4_build()
v4_states <- function() sub('d/dt\\((.*)\\)', '\\1',
  regmatches(v4_ode, gregexpr('d/dt\\(([A-Za-z0-9_]+)\\)', v4_ode))[[1]])
v4_compile <- function() rxode2::rxode2(v4_ode)

# Class E (reference-anchored, not estimated): kperm_mult, J_ENaC_ref, ccd_flow_mult,
# norm_Na_reabsorption_MCD_coupled.
V4_ANCHOR_KEYS <- c('kperm_mult', 'J_ENaC_ref', 'ccd_flow_mult',
                    'norm_Na_reabsorption_MCD_coupled', 'CO_error_bias',
                    'rvr_scale', 'cardiac_gain')

# [V4-17] Anchor the cardiac function curve at a reference run. Solve rvr_scale and cardiac_gain so
# the baseline reproduces that run's cardiac output EXACTLY with right atrial pressure = Pra_nom:
#   venous return at baseline:  CO_b = (Pmf_b - Pra_nom)/(RVR_b*rvr_scale)
#   cardiac curve at baseline:  CO_b = CO_nom*cardiac_gain*Pra_nom/(Pra_nom + K_pra)
# Shared here rather than copied per script (the 0.7.7 audit: copy-paste scaffolding was the
# commonest defect class). `last` is the reference row; `p` its parameter vector.
v4_cardiac_anchor <- function(last, p) {
  Pmf <- last$mean_filling_pressure
  RVR <- last$resistance_to_venous_return
  COb <- last$cardiac_output
  pra <- p[['Pra_nom']]; kpr <- p[['K_pra']]
  if (!is.finite(Pmf) || !is.finite(RVR) || !is.finite(COb) || Pmf <= pra)
    return(c(rvr_scale = NA_real_, cardiac_gain = NA_real_))
  c(rvr_scale   = (Pmf - pra)/(COb*RVR),
    cardiac_gain = COb*(pra + kpr)/(p[['CO_nom']]*pra))
}

v4_new_theta <- function() c(
  ktrans_form = 1,       # [V4-1] 1 = power law, 0 = Maddah linear slope (verification)
  eA_MR       = 0.76,    # [V4-1] FIXED: Young & Paulsen 1983, matched plasma K 4.35
  eP_K        = 2,       # [V4-2] apical ROMK/BK exponent
  kperm_mult  = 1,       # [V4-2] class E, anchored so reference plasma K = 4.2
  eNCC_K      = 0,       # [V4-3] inert and destabilising; mechanism kept, exponent unsupported
  ePD         = 0.5,     # [V4-4] INERT (F13): mechanism required, value held, never estimated
  J_ENaC_ref  = 1,       # [V4-4] class E
  AMIL_cd     = 1,       # [V4-5] 1 = no amiloride
  norm_Na_reabsorption_MCD_coupled = NA,  # [V4-6] class E; v3 placeholder is 0 (inert)
  ccd_flow_coupling = 1, # [V4-7] 1 = CCD flow from Hallow's CD outflow
  ccd_flow_mult = 1,     # [V4-7] class E, reproduces Maddah's fraction at the reference
  S_MR_SVR    = 0,       # [V4-12] vascular MR gain on systemic resistance; 0 = off
  co_integral = 1,       # [V4-13] 1 = source PI controller; 0 = proportional only (see note)
  CO_error_bias = 0,     # [V4-13] class E, anchored at the drug-free reference
  S_MR_CMP    = 0,       # [V4-15] MR gain on arterial stiffness; PENDING, needs eplerenone
                         #   fractional MR blockade. Bracket 0.31-0.73 (Kalizki 2017). NOT a guess.
  eNaCmp      = 0.0878,  # [V4-15] FIXED: D'Elia 2018 meta-analysis, 11 RCTs; dlnC/dlnNa = -0.0878
  Na_intake_ref = 138.1, # [V4-15] reference diet mmol/day, the qualified PATHWAY-2 intake
  f_DOC       = 0,       # [V4-18] fraction of baseline distal MR drive from CYP11B2 precursors;
                         #   0 = off. Calibrated to baxdrostat's OWN K rise, never to its BP.
  DOC_rise    = 3.76,    # [V4-18] FIXED: Taki 2026, human adrenocortical cells, +3.76-fold DOC
  cardiac_curve = 0,     # [V4-17] OPT-IN: 1 = Frank-Starling heart, 0 = v3 passive conduit.
                         #   Defaults OFF because rvr_scale and cardiac_gain are class E and must
                         #   be solved by v4_cardiac_anchor() from a conduit reference run FIRST.
                         #   Switching it on with the anchors at 1 gives a nonsense baseline (NaN).
  Pra_nom     = 2,       # [V4-17] mmHg, right atrial pressure at baseline (normal 0-5)
  K_pra       = 2,       # [V4-17] mmHg, cardiac-curve half-saturation; puts baseline on the
                         #   SHOULDER (slope about 1.25 L/min/mmHg, physiological 1-2)
  rvr_scale   = 1,       # [V4-17] class E, anchored (v3 implies Pra = 0, so RVR must rescale)
  cardiac_gain = 1,      # [V4-17] class E, anchored to reproduce the reference cardiac output
  ePump       = 3.6,     # [V4-9] FIXED: Fujii 1989 3x pump / Young & Paulsen plasma K ratio
  kblock_form = 0)       # mechanistic distal block ON (v3 default 1 freezes it)

# Corrections off: reproduces v3 bit-for-bit. Verified 0.000e+00 over 289 outputs (gate V1).
v4_off <- function() c(ktrans_form = 0, eP_K = 0, eNCC_K = 0, ePD = 0, ePump = 0, AMIL_cd = 1,
                       S_MR_SVR = 0, co_integral = 1, CO_error_bias = 0,
                       S_MR_CMP = 0, eNaCmp = 0, Na_intake_ref = 138.1,
                       f_DOC = 0, DOC_rise = 3.76,
                       cardiac_curve = 0, Pra_nom = 2, K_pra = 2,
                       rvr_scale = 1, cardiac_gain = 1,
                       kperm_mult = 1, J_ENaC_ref = 1, ccd_flow_coupling = 0, ccd_flow_mult = 1,
                       norm_Na_reabsorption_MCD_coupled = 0, kblock_form = 1)

# [V4-15] BASELINE ANCHORING. Use v4_compliance() wherever v3_compliance() was used, whenever
# S_MR_CMP or eNaCmp is non-zero. SHARED here rather than copied per script: the 0.7.7 audit found
# that copy-paste scaffolding was the project's most common defect class.
#
#   WHY IT IS NEEDED. arterial_compliance is class D (anchored, solved to reproduce a reference
#   pulse pressure). [V4-15] then DIVIDES it by the stiffness factors. In the HEALTHY subject both
#   factors are exactly 1 at baseline, so nothing happens - which is why the first invariance check
#   passed. But the rHTN phenotype has baseline MR activation ABOVE the population reference
#   (A_MR_sys/A_MR_ref = 1.409 at aldo_autonomy = 0.501), so MR_stiff_effect = 1 + S_MR_CMP*0.409
#   at baseline, and the arm PERTURBS THE BASELINE it was supposed to leave alone. Observed
#   directly: baseline SBP fell 147.1 -> 129.9 once S_MR_CMP was set.
#
#   WHAT IT DOES. arterial_compliance absorbs the baseline stiffness factors, so
#   arterial_compliance_eff equals the anchored target at baseline for ANY phenotype, and [V4-15]
#   acts only on CHANGES from each patient's own baseline. That is also the correct reading of the
#   evidence: D'Elia, Kalizki, Mahmud & Feely and Aryal all measure WITHIN-PATIENT change, never a
#   cross-sectional level.
v4_stiff_base <- function(last, p) {
  mr <- min(3, max(0.33, 1 + p[['S_MR_CMP']]*(max(1e-9, last$A_MR_sys)/p[['A_MR_ref']] - 1)))
  na <- min(3, max(0.33, (max(1e-9, p[['Na_intake_rate']]*1440)/p[['Na_intake_ref']])^p[['eNaCmp']]))
  mr*na
}
v4_compliance <- function(last, p, PP_target) {
  v3_compliance(last$mean_arterial_pressure_MAP, last$cardiac_output, p[['heart_rate']],
                p[['duty_cycle']], p[['P_venous']], PP_target) * v4_stiff_base(last, p)
}

# [V4-15] Identification of S_MR_CMP from a within-patient compliance ratio.
#   compliance_eff(drug)/compliance_eff(base) = MR_stiff(base)/MR_stiff(drug), and
#   MR_stiff(x) = 1 + S*(r_x - 1), so for an observed ratio C:
#     S = (C - 1) / [ (r_base - 1) - C*(r_drug - 1) ]
#   r_base and r_drug are the model's OWN A_MR_sys/A_MR_ref before and on drug. Solving against
#   A_MR_ref instead of against r_base is wrong and yields a nonsensical S (observed: -99.1).
v4_solve_S_MR_CMP <- function(r_base, r_drug, C_ratio) {
  den <- (r_base - 1) - C_ratio*(r_drug - 1)
  if (!is.finite(den) || abs(den) < 1e-9) return(NA_real_)
  (C_ratio - 1)/den
}

v4_parameters <- function(overrides = NULL, mode = 'coupled', background = 'none', anchor = TRUE) {
  o <- v4_new_theta()
  if (!is.null(overrides)) o[names(overrides)] <- overrides
  o <- o[!is.na(o)]
  v3_parameters(overrides = o, mode = mode, background = background, anchor = anchor)
}
