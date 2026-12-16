# r_qsp_v3: one compiled model for spironolactone versus baxdrostat in resistant hypertension.
# Built from two published models used as released, plus explicitly tagged v3 changes:
#   [H]  Hallow & Gebremichael 2017 renal/BP/RAAS model (author repo commit 4631cef,
#        sources/brick_h1/author_text_snapshot/modelfile.R), GPLv3.
#   [M]  Maddah & Hallow 2022 potassium/aldosterone model (sources/maddah2022/original).
#   [V3-1] functional nephron number (CKD) replaces baseline_nephrons in hemodynamic and
#          macula densa terms
#   [V3-2] one aldosterone: AngII (H) x plasma K (M) + autonomous production, inhibited by bax
#   [V3-3] receptor-level MR interface: competitive block by four spironolactone moieties,
#          shared by distal Na reabsorption (H) and K secretion (M); aldosterone on the
#          population-normal scale, never normalized to the individual baseline
#   [V3-4] vasopressin integral term switchable (source comment: removable to allow
#          steady-state Na error); when off, a reference-anchored bias replaces it
#   [V3-5] K block driven by Hallow GFR, tubular Na and water flows (replaces Maddah's
#          sodium-balance placeholder); K distribution volume = Hallow ECF volume
#   [V3-6] per-nephron Na/K-ATPase adaptation exponent for nephron loss
#   [V3-7] PK: spironolactone parent + canrenone + TMS + HTMS and baxdrostat (v1 fits)
#   [V3-8] Windkessel SBP/DBP observation and cumulative balance counters
#   [V3-9] coupled mode only (parameters_v3.R): nom_intracellular_K_conc 150 meq/L converted
#          to model units, 0.15 mEq/mL; only deviations drive the flux, so dynamics unchanged
#   [V3-11] coupled mode (kblock_form = 1, decision P3-09 option B): urinary K excretion is an
#          algebraic law in plasma K, activated MR, distal Na delivery and functional nephrons;
#          the six fast Maddah distal states are frozen. kblock_form = 0 keeps the Maddah
#          mechanistic distal block (source mode, verification).
#   [V3-12] aldosterone feedback on renin through the MR-activated signal (P3-10)
#   [V3-13] salt-sensitivity phenotype: multiplier on the four pressure-natriuresis slopes (P3-12)
#   [V3-14] renal pre-afferent resistance phenotype multiplier (hypertension mechanism; P3-12)
# Source-mode switches (k_na_coupling = 0, aldo_coupling = 0, osmo_integral = 1) reduce the
# coupled blocks to the published equations for verification. Time unit: minutes.
v3_ode <- "
################################ [V3-7] Pharmacokinetics (rates per hour in parameters) ##
d/dt(sp_D1) = -ka_sp/60*sp_D1;
d/dt(sp_D2) = ka_sp/60*(sp_D1 - sp_D2);
d/dt(sp_F)  = (1-f_sp)*ka_sp/60*sp_D2 - alpha_sp/60*sp_F;
d/dt(sp_S)  = f_sp*ka_sp/60*sp_D2 - beta_sp/60*sp_S;
alag(sp_D1) = lag_sp*60;
d/dt(cn_D1) = -ka_cn/60*cn_D1;
d/dt(cn_D2) = ka_cn/60*(cn_D1 - cn_D2);
d/dt(cn_F)  = (1-f_cn)*ka_cn/60*cn_D2 - alpha_cn/60*cn_F;
d/dt(cn_S)  = f_cn*ka_cn/60*cn_D2 - beta_cn/60*cn_S;
d/dt(tm_D1) = -ka_tm/60*tm_D1;
d/dt(tm_D2) = ka_tm/60*(tm_D1 - tm_D2);
d/dt(tm_F)  = (1-f_tm)*ka_tm/60*tm_D2 - alpha_tm/60*tm_F;
d/dt(tm_S)  = f_tm*ka_tm/60*tm_D2 - beta_tm/60*tm_S;
d/dt(ht_D1) = -ka_ht/60*ht_D1;
d/dt(ht_D2) = ka_ht/60*(ht_D1 - ht_D2);
d/dt(ht_F)  = (1-f_ht)*ka_ht/60*ht_D2 - alpha_ht/60*ht_F;
d/dt(ht_S)  = f_ht*ka_ht/60*ht_D2 - beta_ht/60*ht_S;
d/dt(bx_D1) = -ka_bx/60*bx_D1;
d/dt(bx_D2) = ka_bx/60*(bx_D1 - bx_D2);
d/dt(bx_F)  = (1-f_bx)*ka_bx/60*bx_D2 - alpha_bx/60*bx_F;
d/dt(bx_S)  = f_bx*ka_bx/60*bx_D2 - beta_bx/60*bx_S;
C_sp = gain_sp*max(0, sp_F + sp_S);
C_cn = gain_cn*max(0, cn_F + cn_S);
C_tm = gain_tm*max(0, tm_F + tm_S);
C_ht = gain_ht*max(0, ht_F + ht_S);
C_bx = gain_bx*max(0, bx_F + bx_S);
I_MR = w_sp*C_sp/416.57*1000 + w_cn*C_cn/340.46*1000 + w_tm*C_tm/388.52*1000 + w_ht*C_ht/404.52*1000;
bax_inh = Imax_bax*C_bx/(IC50_bax + C_bx);

################################ [H] Systemic hemodynamics ################################
tissue_autoregulation_signal = max(0.1,1+tissue_autoreg_scale*((Kp_CO/CO_scale_species)*(cardiac_output_delayed - CO_nom)+(Ki_CO/CO_scale_species)*CO_error));
AT1_svr_int = 1 - AT1_svr_slope*nominal_equilibrium_AT1_bound_AngII;
AT1_bound_AngII_effect_on_SVR = AT1_svr_int + AT1_svr_slope * AT1_bound_AngII;
systemic_arterial_resistance = nom_systemic_arterial_resistance*svr_multiplier*tissue_autoregulation_signal*AT1_bound_AngII_effect_on_SVR;
resistance_to_venous_return = ((8 * R_venous + systemic_arterial_resistance) / 31);
mean_filling_pressure = nom_mean_filling_pressure + (blood_volume_L/BV_scale_species-blood_volume_nom)/venous_compliance;
cardiac_output =  mean_filling_pressure / resistance_to_venous_return;
total_peripheral_resistance = systemic_arterial_resistance + R_venous;
mean_arterial_pressure_MAP = cardiac_output * total_peripheral_resistance;

################################ [H] Renal vasculature; [V3-1] functional nephrons ########
number_of_functional_nephrons = baseline_nephrons*nephron_fraction;
AT1_preaff_int = 1 - AT1_preaff_scale/2;
AT1_effect_on_preaff = AT1_preaff_int + AT1_preaff_scale/(1+exp(-(AT1_bound_AngII - nominal_equilibrium_AT1_bound_AngII)/AT1_preaff_slope));
AT1_aff_int = 1 - AT1_aff_scale/2;
AT1_effect_on_aff = AT1_aff_int + AT1_aff_scale/(1+exp(-(AT1_bound_AngII - nominal_equilibrium_AT1_bound_AngII)/AT1_aff_slope));
AT1_eff_int = 1 - AT1_eff_scale/2;
AT1_effect_on_eff = AT1_eff_int + AT1_eff_scale/(1+exp(-(AT1_bound_AngII - nominal_equilibrium_AT1_bound_AngII)/AT1_eff_slope));
preaff_arteriole_signal_multiplier = AT1_effect_on_preaff*(preafferent_pressure_autoreg_signal)*CCB_effect_on_preafferent_resistance;
preaff_arteriole_adjusted_signal_multiplier = (1/(1+exp(preaff_signal_nonlin_scale*(1-preaff_arteriole_signal_multiplier)))+0.5);
# [V3-14] preaff_resistance_multiplier: renal (pre-afferent) vascular resistance phenotype; set
# points unchanged; 1 = source.
preafferent_arteriole_resistance = nom_preafferent_arteriole_resistance*preaff_resistance_multiplier*preaff_arteriole_adjusted_signal_multiplier;
nom_afferent_arteriole_resistance = L_m3*viscosity_length_constant/(nom_afferent_diameter^4);
afferent_arteriole_signal_multiplier = tubulo_glomerular_feedback_effect * AT1_effect_on_aff *glomerular_pressure_autoreg_signal*CCB_effect_on_afferent_resistance;
afferent_arteriole_adjusted_signal_multiplier = (1/(1+exp(afferent_signal_nonlin_scale*(1-afferent_arteriole_signal_multiplier)))+0.5);
afferent_arteriole_resistance = nom_afferent_arteriole_resistance*afferent_arteriole_adjusted_signal_multiplier;
nom_efferent_arteriole_resistance = L_m3*viscosity_length_constant/(nom_efferent_diameter^4);
efferent_arteriole_signal_multiplier = AT1_effect_on_eff *CCB_effect_on_efferent_resistance;
efferent_arteriole_adjusted_signal_multiplier = 1/(1+exp(efferent_signal_nonlin_scale*(1-efferent_arteriole_signal_multiplier)))+0.5;
efferent_arteriole_resistance = nom_efferent_arteriole_resistance*efferent_arteriole_adjusted_signal_multiplier;
peritubular_resistance = nom_peritubular_resistance*baseline_nephrons;
renal_vascular_resistance = preafferent_arteriole_resistance + (afferent_arteriole_resistance + efferent_arteriole_resistance + peritubular_resistance)/number_of_functional_nephrons;
renal_blood_flow_L_min = ((mean_arterial_pressure_MAP - P_venous) / renal_vascular_resistance);
preafferent_pressure = mean_arterial_pressure_MAP - renal_blood_flow_L_min*preafferent_arteriole_resistance;
glomerular_pressure = (mean_arterial_pressure_MAP  - renal_blood_flow_L_min * (preafferent_arteriole_resistance + afferent_arteriole_resistance / number_of_functional_nephrons));
postglomerular_pressure = (mean_arterial_pressure_MAP  - renal_blood_flow_L_min * (preafferent_arteriole_resistance + (afferent_arteriole_resistance+efferent_arteriole_resistance) / number_of_functional_nephrons));
preaff_autoreg_int = 1 - preaff_autoreg_scale/2;
preafferent_pressure_autoreg_function = preaff_autoreg_int+preaff_autoreg_scale/(1+exp((nom_preafferent_pressure - preafferent_pressure)/myogenic_steepness));
gp_autoreg_int = 1 - gp_autoreg_scale/2;
glomerular_pressure_autoreg_function = gp_autoreg_int+gp_autoreg_scale/(1+exp((nom_glomerular_pressure - glomerular_pressure)/myogenic_steepness));

################################ [H] Glomerular filtration ################################
glomerular_hydrostatic_conductance_Kf = nom_Kf*Kf_multiplier;
SNGFR_nL_min = glomerular_hydrostatic_conductance_Kf * (glomerular_pressure - oncotic_pressure_difference - P_bowmans);
GFR =  (SNGFR_nL_min / 1000 / 1000000 * number_of_functional_nephrons);
GFR_ml_min = GFR * 1000;
serum_creatinine_concentration = serum_creatinine/blood_volume_L;
creatinine_clearance_rate = GFR_ml_min * dl_ml * serum_creatinine_concentration;
Oncotic_pressure_in = 1.629*plasma_protein_concentration+0.2935*(plasma_protein_concentration^2);
SNRBF_nl_min = 1e6*1000*renal_blood_flow_L_min/number_of_functional_nephrons;
plasma_protein_concentration_out = SNRBF_nl_min*plasma_protein_concentration/(SNRBF_nl_min-SNGFR_nL_min);
Oncotic_pressure_out = 1.629*plasma_protein_concentration_out+0.2935*(plasma_protein_concentration_out^2);
oncotic_pressure_avg = (Oncotic_pressure_in+Oncotic_pressure_out)/2;

################################ [H] Sodium, vasopressin; [V3-4] integral switch ##########
Na_concentration = sodium_amount / blood_volume_L;
ECF_Na_concentration = ECF_sodium_amount/extracellular_fluid_volume;
# [V3-4] with the integral off, a fixed bias (anchored at the reference) replaces it, so the
# reference stays at the source set point while perturbations can shift plasma Na.
Na_water_controller = Na_controller_gain*(Kp_VP*(Na_concentration - ref_Na_concentration)+Ki_VP*(osmo_integral*Na_concentration_error + (1 - osmo_integral)*Na_error_bias));
normalized_vasopressin_concentration = 1 + Na_water_controller;
water_intake_vasopressin_int = 1-water_intake_vasopressin_scale/2;
water_intake = water_intake_species_scale*(nom_water_intake/60/24)*(water_intake_vasopressin_int + water_intake_vasopressin_scale/(1+exp((normalized_vasopressin_concentration_delayed-1)/water_intake_vasopressin_slope)));

################################ [H] Tubular reabsorption ##################################
L_pt = L_pt_s1_nom+L_pt_s2_nom + L_pt_s3_nom;
SN_filtered_Na_load = (SNGFR_nL_min / 1000 / 1000000)*Na_concentration;
filtered_Na_load = SN_filtered_Na_load*number_of_functional_nephrons;
pressure_natriuresis_PT_int = 1 - pressure_natriuresis_PT_scale/2;
# [V3-13] pn_slope_multiplier: salt-sensitivity phenotype (P3-12); > 1 flattens pressure
# natriuresis in all four segments; 1 = source.
pressure_natriuresis_PT_effect = max(0.001,pressure_natriuresis_PT_int + pressure_natriuresis_PT_scale / (1 + exp((postglomerular_pressure- RIHP0) / (pressure_natriuresis_PT_slope*pn_slope_multiplier))));
pressure_natriuresis_LoH_int = 1 - pressure_natriuresis_LoH_scale/2;
pressure_natriuresis_LoH_effect = max(0.001,pressure_natriuresis_LoH_int + pressure_natriuresis_LoH_scale / (1 + exp((postglomerular_pressure - RIHP0) / (pressure_natriuresis_LoH_slope*pn_slope_multiplier))));
pressure_natriuresis_DCT_magnitude = max(0,pressure_natriuresis_DCT_scale );
pressure_natriuresis_DCT_int = 1 - pressure_natriuresis_DCT_magnitude/2;
pressure_natriuresis_DCT_effect = max(0.001,pressure_natriuresis_DCT_int + pressure_natriuresis_DCT_magnitude/ (1 + exp((postglomerular_pressure - RIHP0) / (pressure_natriuresis_DCT_slope*pn_slope_multiplier))));
pressure_natriuresis_CD_magnitude = max(0,pressure_natriuresis_CD_scale);
pressure_natriuresis_CD_int = 1 - pressure_natriuresis_CD_magnitude/2;
pressure_natriuresis_CD_effect = max(0.001,pressure_natriuresis_CD_int + pressure_natriuresis_CD_magnitude/ (1 + exp((postglomerular_pressure - RIHP0) / (pressure_natriuresis_CD_slope*pn_slope_multiplier))));
AT1_PT_int = 1 - AT1_PT_scale/2;
AT1_effect_on_PT = AT1_PT_int + AT1_PT_scale/(1+exp(-(AT1_bound_AngII - nominal_equilibrium_AT1_bound_AngII)/AT1_PT_slope));

# [V3-3] MR interface. Hallow: Aldo_MR_normalised_effect = aldo x MR_antagonist_effect.
# MR_unblocked = competitive fraction of MR signal not blocked, delayed by MR turnover.
MR_unblocked_target = 1/(1 + (I_MR/KI_MR)/(1 + normalized_aldosterone_level_delayed/KA_MR));
aldosterone_concentration = normalized_aldosterone_level_delayed* nominal_aldosterone_concentration;
Aldo_MR_normalised_effect = normalized_aldosterone_level_delayed*MR_unblocked;
aldo_DCT_int = 1 - aldo_DCT_scale/2;
aldo_effect_on_DCT = aldo_DCT_int + aldo_DCT_scale/(1+exp((1 - Aldo_MR_normalised_effect)/aldo_DCT_slope));
aldo_CD_int = 1 - aldo_CD_scale/2;
aldo_effect_on_CD= aldo_CD_int + aldo_CD_scale/(1+exp((1 - Aldo_MR_normalised_effect)/aldo_CD_slope));
e_pt_sodreab = min(1,nominal_pt_na_reabsorption * pt_reabs_multiplier * AT1_effect_on_PT *pressure_natriuresis_PT_effect);
e_dct_sodreab = min(1,nominal_dt_na_reabsorption * aldo_effect_on_DCT*pressure_natriuresis_DCT_effect *HCTZ_effect_on_DT_Na_reabs);
e_cd_sodreab = min(1,nominal_cd_na_reabsorption*aldo_effect_on_CD*pressure_natriuresis_CD_effect);
Na_reabs_per_unit_length = -log(1-e_pt_sodreab)/(L_pt);
Na_pt_out = SN_filtered_Na_load*exp(-Na_reabs_per_unit_length*L_pt);
water_out_pt = ((SNGFR_nL_min / 1000 / 1000000)/SN_filtered_Na_load)*Na_pt_out;
Na_concentration_out_pt = Na_pt_out/water_out_pt;
water_in_DescLoH = water_out_pt;
Na_in_DescLoH = Na_pt_out;
Na_concentration_in_DescLoH = Na_concentration_out_pt;
Na_out_DescLoH = Na_in_DescLoH;
deltaLoH_NaFlow = LoH_flow_dependence*(Na_out_DescLoH-nom_Na_in_AscLoH);
AscLoH_Reab_Rate =(nominal_loh_na_reabsorption*(nom_Na_in_AscLoH+deltaLoH_NaFlow))/L_lh_des;
effective_AscLoH_Reab_Rate =AscLoH_Reab_Rate*pressure_natriuresis_LoH_effect;
Na_concentration_out_DescLoH = Na_concentration_in_DescLoH*exp(min(effective_AscLoH_Reab_Rate*L_lh_des,Na_in_DescLoH)/(water_in_DescLoH*Na_concentration_in_DescLoH));
water_out_DescLoH = water_in_DescLoH*Na_concentration_in_DescLoH/Na_concentration_out_DescLoH;
Na_in_AscLoH = Na_out_DescLoH;
Na_concentration_in_AscLoH = Na_concentration_out_DescLoH;
water_in_AscLoH = water_out_DescLoH;
Na_concentration_out_AscLoH0 = Na_concentration_in_AscLoH - min(L_lh_des*effective_AscLoH_Reab_Rate, Na_in_DescLoH)*(exp(min(L_lh_des*effective_AscLoH_Reab_Rate, Na_in_DescLoH)/(water_in_DescLoH*Na_concentration_in_DescLoH))/water_in_DescLoH);
Na_reabsorbed_AscLoH = (Na_concentration_in_AscLoH - Na_concentration_out_AscLoH0)*water_in_AscLoH;
Na_out_AscLoH = max(0,Na_in_AscLoH - Na_reabsorbed_AscLoH);
water_out_AscLoH = water_in_AscLoH;
Na_concentration_out_AscLoH = Na_out_AscLoH/water_out_AscLoH;
SN_macula_densa_Na_flow = Na_out_AscLoH;
MD_Na_concentration = Na_concentration_out_AscLoH;
TGF0_tubulo_glomerular_feedback = 1 - S_tubulo_glomerular_feedback/2;
tubulo_glomerular_feedback_signal = (TGF0_tubulo_glomerular_feedback + S_tubulo_glomerular_feedback / (1 + exp((MD_Na_concentration_setpoint - MD_Na_concentration)/ F_md_scale_tubulo_glomerular_feedback)));
water_in_DCT = water_out_AscLoH;
Na_in_DCT = Na_out_AscLoH;
water_out_DCT = water_in_DCT;
R_dct = -log(1-e_dct_sodreab)/L_dct;
Na_out_DCT = Na_in_DCT*exp(-R_dct*L_dct);
Na_concentration_out_DCT = Na_out_DCT/water_out_DCT;
water_in_CD = water_out_DCT;
Na_in_CD = Na_out_DCT;
Na_concentration_in_CD = Na_concentration_out_DCT;
R_cd = -log(1-e_cd_sodreab)/L_cd;
Na_out_CD = Na_in_CD*exp(-R_cd*L_cd);
ADH_water_permeability = min(1,max(0,nom_ADH_water_permeability*normalized_vasopressin_concentration));
max_water_reabs_CD = water_in_CD-(Na_concentration_in_CD*water_in_CD-Na_in_CD*(1-exp(-R_cd*L_cd)))/Na_concentration_in_AscLoH;
water_out_CD = max(0,water_in_CD - ADH_water_permeability*max_water_reabs_CD);
urine_flow_rate = water_out_CD*number_of_functional_nephrons;
Na_excretion_via_urine = Na_out_CD*number_of_functional_nephrons;

################################ [H] Tubular pressure #####################################
Pc_pt = Pc_pt_mmHg*mmHg_Nperm2_conv;
Pc_lh_des = Pc_lh_des_mmHg*mmHg_Nperm2_conv;
Pc_lh_asc = Pc_lh_asc_mmHg*mmHg_Nperm2_conv;
Pc_dt = Pc_dt_mmHg*mmHg_Nperm2_conv;
Pc_cd = Pc_cd_mmHg*mmHg_Nperm2_conv;
P_interstitial = P_interstitial_mmHg*mmHg_Nperm2_conv;
B1 = (4*tubular_compliance+1)*128*gamma/pi_h;
mean_cd_water_flow = (water_in_CD-water_out_CD)/2;
B2_cd = (Pc_cd^(4*tubular_compliance))/(Dc_cd^4);
P_in_cd = (0^(4*tubular_compliance+1)+B1*B2_cd*(mean_cd_water_flow/1e3)*L_cd)^(1/(4*tubular_compliance+1));
B2_dt = (Pc_dt^(4*tubular_compliance))/(Dc_dt^4);
P_in_dt = (P_in_cd^(4*tubular_compliance+1)+B1*B2_dt*(water_in_DCT/1e3)*L_dct)^(1/(4*tubular_compliance+1));
B2_lh_asc = (Pc_lh_asc^(4*tubular_compliance))/(Dc_lh^4);
P_in_lh_asc = (P_in_dt^(4*tubular_compliance+1)+B1*B2_lh_asc*(water_in_AscLoH/1e3)*L_lh_asc)^(1/(4*tubular_compliance+1));
A_lh_des = effective_AscLoH_Reab_Rate/(water_in_DescLoH*Na_concentration_in_DescLoH);
B2_lh_des = (Pc_lh_des^(4*tubular_compliance))*(water_in_DescLoH/1e3)/((Dc_lh^4)*A_lh_des);
P_in_lh_des = (P_in_lh_asc^(4*tubular_compliance+1)+B1*B2_lh_des*(1-exp(-A_lh_des*L_lh_des)))^(1/(4*tubular_compliance+1));
A_na = Na_reabs_per_unit_length;
flow_integral_pt = (SN_filtered_Na_load/A_na)*(1-exp(-A_na*L_pt));
B2_pt = (Pc_pt^(4*tubular_compliance))/(Dc_pt_nom^4);
B3_pt = (SNGFR_nL_min / 1e12)/SN_filtered_Na_load;
P_in_pt= (P_in_lh_des^(4*tubular_compliance+1)+B1*B2_pt*B3_pt*flow_integral_pt)^(1/(4*tubular_compliance+1));
P_in_pt_mmHg = (P_in_pt+P_interstitial)/mmHg_Nperm2_conv;

################################ [M] Potassium; [V3-5] coupling ###########################
if (k_na_coupling > 0.5) {
  V_K = 1000*extracellular_fluid_volume;
  nephrons_K = number_of_functional_nephrons;
  SNGFR_K = SNGFR_nL_min*1e-6;
  eta_PT_LoH = 1 - Na_out_AscLoH/SN_filtered_Na_load;
  DCT_water_in = water_in_DCT*1000;
  Na_reabsorption_MCD = max(0, Na_in_CD - Na_out_CD);
  norm_Na_reab_MCD_used = norm_Na_reabsorption_MCD_coupled;
} else {
  V_K = V_ecf;
  nephrons_K = number_of_nephrons;
  SNGFR_K = GFR_src/number_of_nephrons;
  filtered_Na_src = SNGFR_K*(norm_plasma_Na/1000);
  Na_out_LoH_src = max(Nain/(1-0.95)/number_of_nephrons, filtered_Na_src - filtered_Na_src*0.96);
  eta_PT_LoH = (filtered_Na_src - Na_out_LoH_src)/filtered_Na_src;
  DCT_water_in = SNGFR_K*(1-eta_PT_LoH);
  Na_reabsorption_MCD = max(0, (Na_out_LoH_src*0.5 - Nain/number_of_nephrons));
  norm_Na_reab_MCD_used = norm_Na_reabsorption_MCD;
}
# Reference anchoring only: k_clamp = 1 holds the concentration (not the amount) at normal.
plasma_K = (1 - k_clamp)*K/V_K + k_clamp*norm_plasma_K;
intracellular_K_conc = intracellular_K/V_ic;
intracellular_potassium_flux = Q_K_intracellular*(plasma_K - norm_plasma_K - (intracellular_K_conc - nom_intracellular_K_conc));
if (aldo_coupling > 0.5) {
  Aldo = norm_Aldo*normalized_aldosterone_level_delayed;
} else {
  Aldo = max(0, norm_Aldo*exp(m_K_ALDO*(plasma_K - norm_plasma_K)) + max(0,(exp(-m_Na_ALDO*(Nain - norm_Na_intake))-1)) + hyperaldo_effect);
}
Aldo_effect_on_K_secretion = MR_unblocked*max(0, 1 + Aldo_KSec_scale*(Aldo - norm_Aldo));
filtered_K = max(0, SNGFR_K*plasma_K);
K_reabsorption_PT_LoH = eta_PT_LoH*filtered_K;
PT_LoH_K_out = filtered_K - K_reabsorption_PT_LoH;
DCT_luminal_K_conc = max(0,DCT_luminal_K_amount)/DCT_volume;
CNT_luminal_K_conc = max(0,CNT_luminal_K_amount)/CNT_volume;
CCD_luminal_K_conc = max(0,CCD_luminal_K_amount)/CCD_volume;
normalized_luminal_potential_difference = F_const*(luminal_potential_difference)/(R_const*T_const);
normalized_basolateral_potential_difference = F_const*(basolateral_potential_difference)/(R_const*T_const);
DCT_K_in = PT_LoH_K_out;
DCT_K_passive_flux_lumenal = baseline_K_luminal_permeability*normalized_luminal_potential_difference*(-DCT_luminal_K_conc + DCT_cell_K_conc*exp(-normalized_luminal_potential_difference))/(1-exp(-normalized_luminal_potential_difference));
DCT_K_passive_flux_basolateral = -K_basolateral_permeability*normalized_basolateral_potential_difference*(-plasma_K + DCT_cell_K_conc*exp(-normalized_basolateral_potential_difference))/(1-exp(-normalized_basolateral_potential_difference));
K_K = (0.1*(1+140/18.5))/1000;
K_Na_DCT = (0.2*(1+DCT_cell_K_conc*1000/8.33))/1000;
J_Na_active_max_eff = J_Na_active_max*(number_of_nephrons/nephrons_K)^k_adapt_exponent*max(0,Aldo_effect_on_K_secretion);
DCT_K_active_flux_basolateral = (2/3)*J_Na_active_max_eff*((principal_cell_intracellular_Na/(principal_cell_intracellular_Na + K_Na_DCT))^3)*((plasma_K/(plasma_K + K_K))^2);
CNT_K_passive_flux_lumenal = baseline_K_luminal_permeability*normalized_luminal_potential_difference*(-CNT_luminal_K_conc + CNT_cell_K_conc*exp(-normalized_luminal_potential_difference))/(1-exp(-normalized_luminal_potential_difference));
CNT_K_passive_flux_basolateral = -K_basolateral_permeability*normalized_basolateral_potential_difference*(-plasma_K + CNT_cell_K_conc*exp(-normalized_basolateral_potential_difference))/(1-exp(-normalized_basolateral_potential_difference));
K_Na_CNT = (0.2*(1+CNT_cell_K_conc*1000/8.33))/1000;
CNT_K_active_flux_basolateral = (2/3)*J_Na_active_max_eff*((principal_cell_intracellular_Na/(principal_cell_intracellular_Na + K_Na_CNT))^3)*((plasma_K/(plasma_K + K_K))^2);
CCD_K_passive_flux_lumenal = baseline_K_luminal_permeability*normalized_luminal_potential_difference*(-CCD_luminal_K_conc + CCD_cell_K_conc*exp(-normalized_luminal_potential_difference))/(1-exp(-normalized_luminal_potential_difference));
CCD_K_passive_flux_basolateral = -K_basolateral_permeability*normalized_basolateral_potential_difference*(-plasma_K + CCD_cell_K_conc*exp(-normalized_basolateral_potential_difference))/(1-exp(-normalized_basolateral_potential_difference));
K_Na_CCD = (0.2*(1+CCD_cell_K_conc*1000/8.33))/1000;
CCD_K_active_flux_basolateral = (2/3)*J_Na_active_max_eff*((principal_cell_intracellular_Na/(principal_cell_intracellular_Na + K_Na_CCD))^3)*((plasma_K/(plasma_K + K_K))^2);
DCT_SA = pi_m*DCT_diameter*DCT_length;
CNT_SA = pi_m*CNT_diameter*CNT_length;
CCD_SA = pi_m*CCD_diameter*CCD_length;
DCT_K_secretion_rate = DCT_K_passive_flux_lumenal*DCT_SA;
CNT_K_secretion_rate = CNT_K_passive_flux_lumenal*CNT_SA*principal_fraction_CNT;
CCD_K_secretion_rate = CCD_K_passive_flux_lumenal*CCD_SA*principal_fraction_CCD;
CCD_water_out = DCT_water_in*(1-CCD_water_reabs_fraction);
DCT_K_out = DCT_luminal_K_conc*DCT_water_in;
CNT_K_out = CNT_luminal_K_conc*DCT_water_in;
CCD_K_out = CCD_luminal_K_conc*CCD_water_out;
K_MCD_effect = max(0, exp(m_plasmaK_MCD*((norm_plasma_K - plasma_K)/norm_plasma_K))-1);
K_secretion_MCD = max(0,(norm_Na_reab_MCD_used/nephrons_K - Na_reabsorption_MCD)*m_Na_MCD);
K_reabsorption_MCD_rate = (K_reabsorption_MCD_rate0 + K_MCD_effect + K_secretion_MCD);
K_reabsorption_CD = min(K_reabsorption_MCD_rate, CCD_K_out);
CD_K_out = nephrons_K*(CCD_K_out - K_reabsorption_CD);

################################ [V3-11] Distal K excretion law (P3-09 option B) ###########
# UK = UK_ref (N_f/N_0)^(1-a) (PK/PK0)^eK (A_MR/A_MR_ref)^eA (Na_CD_SN/Na_CD_SN_ref)^eF
# A_MR is the activated-MR signal that also drives distal Na reabsorption [V3-3]. References
# are the population-normal coupled reference (anchored, class E), not patient baselines.
K_excretion_law = UK_ref*(number_of_functional_nephrons/baseline_nephrons)^(1 - k_adapt_exponent)*(max(0, plasma_K)/norm_plasma_K)^eK_direct*(max(0, Aldo_MR_normalised_effect)/A_MR_ref)^eA_MR*(max(0, Na_in_CD)/Na_in_CD_ref)^eF_distal;
if (kblock_form > 0.5) {
  urinary_K_excretion = K_excretion_law;
} else {
  urinary_K_excretion = CD_K_out;
}

################################ [H] RAAS; [V3-2] unified aldosterone ######################
AT1_aldo_int = 1 - AT1_aldo_slope*nominal_equilibrium_AT1_bound_AngII;
AngII_effect_on_aldo = AT1_aldo_int + AT1_aldo_slope*AT1_bound_AngII;
if (aldo_coupling > 0.5) {
  K_effect_on_aldo = exp(m_K_ALDO*(plasma_K - norm_plasma_K));
  normalized_aldosterone_level = (AngII_effect_on_aldo*K_effect_on_aldo + aldo_autonomy)*(1 - bax_inh);
} else {
  normalized_aldosterone_level = 1*(K_Na_ratio_effect_on_aldo * AngII_effect_on_aldo);
}
md_effect_on_renin_secretion = md_renin_A*exp(-md_renin_tau*(SN_macula_densa_Na_flow_delayed*number_of_functional_nephrons - nom_LoH_Na_outflow));
AT1_bound_AngII_effect_on_PRA = (10 ^ (AT1_PRC_slope * log10(AT1_bound_AngII / nominal_equilibrium_AT1_bound_AngII) + AT1_PRC_yint));
aldo_renin_intercept = 1-aldo_renin_slope;
# [V3-12] aldosterone feedback on renin acts through the MR-activated signal (P3-10); without
# drug MR_unblocked = 1, so this equals the source expression.
aldo_effect_on_renin_secretion =  aldo_renin_slope * normalized_aldosterone_level * MR_unblocked + aldo_renin_intercept;
plasma_renin_activity = concentration_to_renin_activity_conversion_plasma* plasma_renin_concentration*DRI_effect_on_PRA;
renin_secretion_rate = (log(2)/renin_half_life)*nominal_equilibrium_PRC*renin_drive*AT1_bound_AngII_effect_on_PRA*md_effect_on_renin_secretion*HCTZ_effect_on_renin_secretion*aldo_effect_on_renin_secretion;
renin_degradation_rate = log(2)/renin_half_life;
AngI_degradation_rate = log(2)/AngI_half_life;
AngII_degradation_rate = log(2)/AngII_half_life;
AT1_bound_AngII_degradation_rate =  log(2)/AT1_bound_AngII_half_life;
AT2_bound_AngII_degradation_rate = log(2)/AT2_bound_AngII_half_life;
ACE_activity = nominal_ACE_activity*(1 - pct_target_inhibition_ACEi);
chymase_activity = nominal_chymase_activity;
AT1_receptor_binding_rate = nominal_AT1_receptor_binding_rate*(1 - pct_target_inhibition_ARB);
AT2_receptor_binding_rate = nominal_AT2_receptor_binding_rate;

################################ [V3-8] Observation #######################################
pp_R = (mean_arterial_pressure_MAP - P_venous)/cardiac_output;
pp_T = 1/heart_rate;
pp_Ts = duty_cycle*pp_T;
pp_RC = pp_R*arterial_compliance;
SBP = P_venous + pp_R*cardiac_output/duty_cycle*(1-exp(-pp_Ts/pp_RC))/(1-exp(-pp_T/pp_RC));
DBP = P_venous + (SBP - P_venous)*exp(-(pp_T-pp_Ts)/pp_RC);
plasma_K_mmol = plasma_K*1000;
aldosterone_pmol_L = normalized_aldosterone_level_delayed*aldo_obs_pmol_L;

################################ ODEs ######################################################
d/dt(AngI) = plasma_renin_activity - (AngI) * (chymase_activity + ACE_activity) - (AngI) * AngI_degradation_rate;
d/dt(AngII) = AngI * (chymase_activity + ACE_activity) - AngII * AngII_degradation_rate - AngII*AT1_receptor_binding_rate - AngII* (AT2_receptor_binding_rate);
d/dt(AT1_bound_AngII) = AngII * (AT1_receptor_binding_rate) - AT1_bound_AngII_degradation_rate*AT1_bound_AngII;
d/dt(AT2_bound_AngII) = AngII * (AT2_receptor_binding_rate) - AT2_bound_AngII_degradation_rate*AT2_bound_AngII;
d/dt(plasma_renin_concentration) = renin_secretion_rate - plasma_renin_concentration * renin_degradation_rate;
d/dt(blood_volume_L) = C_water_intake_ecf_volume * (water_intake) + C_urine_flow_ecf_volume * (urine_flow_rate) + Q_water*(Na_concentration - ECF_Na_concentration);
d/dt(extracellular_fluid_volume) = Q_water*(ECF_Na_concentration - Na_concentration);
d/dt(sodium_amount) = C_na_excretion_na_amount * (Na_excretion_via_urine) + C_na_intake_na_amount * (Na_intake_rate) + Q_Na*(ECF_Na_concentration - Na_concentration);
d/dt(ECF_sodium_amount) = Q_Na*(Na_concentration - ECF_Na_concentration);
d/dt(tubulo_glomerular_feedback_effect) = C_tgf * (tubulo_glomerular_feedback_signal-tubulo_glomerular_feedback_effect);
d/dt(normalized_aldosterone_level_delayed) =  C_aldo_secretion * (normalized_aldosterone_level-normalized_aldosterone_level_delayed);
d/dt(preafferent_pressure_autoreg_signal) = 500*(preafferent_pressure_autoreg_function - preafferent_pressure_autoreg_signal);
d/dt(glomerular_pressure_autoreg_signal) = 500*(glomerular_pressure_autoreg_function - glomerular_pressure_autoreg_signal);
d/dt(cardiac_output_delayed) = C_cardiac_output_delayed*(cardiac_output - cardiac_output_delayed);
d/dt(CO_error) = C_co_error*(cardiac_output-CO_nom);
d/dt(Na_concentration_error) = osmo_integral*C_Na_error*(Na_concentration - ref_Na_concentration);
d/dt(normalized_vasopressin_concentration_delayed)= C_vasopressin_delay*(normalized_vasopressin_concentration - normalized_vasopressin_concentration_delayed);
d/dt(F0_TGF) = C_tgf_reset*(SN_macula_densa_Na_flow*number_of_functional_nephrons - F0_TGF);
d/dt(P_bowmans) = C_P_bowmans*(P_in_pt_mmHg - P_bowmans);
d/dt(oncotic_pressure_difference) = C_P_oncotic*(oncotic_pressure_avg - oncotic_pressure_difference);
d/dt(SN_macula_densa_Na_flow_delayed) = C_md_flow*( SN_macula_densa_Na_flow - SN_macula_densa_Na_flow_delayed);
d/dt(serum_creatinine) = creatinine_synthesis_rate*creatinine_generation_multiplier - creatinine_clearance_rate;
d/dt(MR_unblocked) = k_MR*(MR_unblocked_target - MR_unblocked);
d/dt(K) = (Kin + Kinfusion - urinary_K_excretion - intracellular_potassium_flux)*(1 - k_clamp);
d/dt(intracellular_K) = intracellular_potassium_flux*(1 - k_clamp);
# [V3-11] Maddah distal states are frozen when the excretion law is active.
d/dt(DCT_luminal_K_amount) = (1 - kblock_form)*(DCT_K_in + DCT_K_secretion_rate - DCT_K_out);
d/dt(CNT_luminal_K_amount) = (1 - kblock_form)*(DCT_K_out + CNT_K_secretion_rate - CNT_K_out);
d/dt(CCD_luminal_K_amount) = (1 - kblock_form)*(CNT_K_out + CCD_K_secretion_rate - CCD_K_out);
d/dt(DCT_cell_K_conc) = (1 - kblock_form)*(-DCT_K_passive_flux_lumenal + DCT_K_passive_flux_basolateral + DCT_K_active_flux_basolateral)/SV_DCT;
d/dt(CNT_cell_K_conc) = (1 - kblock_form)*(-CNT_K_passive_flux_lumenal + CNT_K_passive_flux_basolateral + CNT_K_active_flux_basolateral)/SV_CNT;
d/dt(CCD_cell_K_conc) = (1 - kblock_form)*(-CCD_K_passive_flux_lumenal + CCD_K_passive_flux_basolateral + CCD_K_active_flux_basolateral)/SV_CCD;
d/dt(cum_Na_in) = Na_intake_rate;
d/dt(cum_Na_out) = Na_excretion_via_urine;
d/dt(cum_water_in) = water_intake;
d/dt(cum_urine) = urine_flow_rate;
d/dt(cum_K_in) = Kin + Kinfusion;
d/dt(cum_K_out) = urinary_K_excretion;
"
# K is clamped (k_clamp = 1) only for the reference re-anchoring of the K block.
v3_states <- function() {
  m <- regmatches(v3_ode, gregexpr('d/dt\\(([A-Za-z0-9_]+)\\)', v3_ode))[[1]]
  sub('d/dt\\((.*)\\)', '\\1', m)
}
v3_compile <- function() rxode2::rxode2(v3_ode)
