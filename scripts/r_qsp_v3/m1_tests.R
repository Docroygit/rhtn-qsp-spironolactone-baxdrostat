# r_qsp_v3 milestone 1 verification suite (docs/QSP_CTS_PLAN_v3.md sections 4 and 10).
# Usage: Rscript --vanilla scripts/r_qsp_v3/m1_tests.R
# Acceptance thresholds, fixed before the first run:
#   source reproduction  max relative difference < 1e-6 on shared outputs (100 x solver rtol 1e-8)
#   drift, convergence   < 0.01 mmHg BP, < 0.001 mmol/L K, < 0.01 mmol/L Na, < 0.01 mL/min GFR,
#                        < 1e-4 relative hormones over 12 weeks (about two orders of magnitude
#                        below clinical measurement resolution, ~1 mmHg and ~0.1 mmol/L)
#   steady state         max relative state change < 1e-6 per day (x 84 d x ~120 mmHg = 0.01 mmHg)
#   mass balance         inventory error < 1e-6 of max(pool, throughput)
#   runtime              median 84-day treatment simulation < 50 ms at the production tolerance
# Physiological probes check directions only. Nothing here is calibrated; background-therapy
# effects, potencies and phenotype multipliers are provisional.
source('scripts/r_qsp_v3/common.R')
source('model/brick_h1/source_compatibility.R')
run <- v3_new_run('m1_tests')
checks <- list()
check <- function(name, pass, value = NULL, note = NULL) {
  checks[[length(checks) + 1]] <<- list(test = name, pass = isTRUE(pass), value = as.list(value), note = note)
  cat(sprintf('%-64s %s  %s%s\n', name, if (isTRUE(pass)) 'PASS' else 'FAIL',
              if (is.null(value)) '' else paste(names(value), format(signif(unlist(value), 5)), collapse = '  '),
              if (is.null(note)) '' else paste0('  [', note, ']')))
}
rel_diff <- function(a, b) { a <- as.matrix(a); b <- as.matrix(b); max(abs(a - b) / pmax(abs(b), 1e-12)) }
src_ode <- function(file) {
  # Evaluate only the literal 'ode <- "..."' assignment; no other top-level source code runs.
  e <- new.env(parent = baseenv())
  for (ex in as.list(parse(file)))
    if (is.call(ex) && length(ex) == 3 && identical(ex[[1]], as.name('<-')) && identical(ex[[2]], as.name('ode'))) eval(ex, e)
  e$ode
}

# T1 compile and completeness -------------------------------------------------------------
t0 <- proc.time()[['elapsed']]; mod <- v3_compile(); compile_sec <- proc.time()[['elapsed']] - t0
p_src <- v3_parameters(mode = 'source'); p_src[c('norm_Na_reabsorption_MCD_coupled', 'arterial_compliance')] <- c(0, 0.001)
check('T1 compiled; every model parameter supplied', length(setdiff(mod$params, names(p_src))) == 0,
      c(states = length(rxState(mod)), params = length(mod$params), compile_sec = compile_sec))

# T2 Hallow: original author equations (H1 harness, runner initial states) vs v3 source mode
h_dir <- file.path(run, 'hallow_source_build'); dir.create(h_dir)
H <- build_source(normalizePath('sources/brick_h1/author_text_snapshot'), normalizePath(h_dir))
h_mod <- rxode2(H$ode); h_th <- H$theta; h_init <- H$initial
v_init <- v3_inits(p_src); stopifnot(all(names(h_init) %in% names(v_init))); v_init[names(h_init)] <- h_init
vars_h <- c('mean_arterial_pressure_MAP', 'GFR_ml_min', 'Na_concentration', 'normalized_aldosterone_level',
            'plasma_renin_concentration', 'blood_volume_L', 'Na_excretion_via_urine')
ev_eq <- et(c(0, 100000, 200000))
h1 <- v3_solve(h_mod, h_th, h_init, ev_eq); v1 <- v3_solve(mod, p_src, v_init, ev_eq)
d <- rel_diff(v1[, vars_h], h1[, vars_h])
check('T2a Hallow equilibration reproduced (200000 min)', d < 1e-6, c(max_rel_diff = d))
ref <- c(MAP = h1$mean_arterial_pressure_MAP[3], GFR = h1$GFR_ml_min[3])
check('T2b nominal MAP, GFR equal H1 record (93.1091, 94.3378)', all(abs(ref - c(93.1091, 94.3378)) < 1e-3), ref)
h_ss <- unlist(h1[3, names(h_init)]); v_ss <- v3_state_from(v1, 3)
step_ev <- et(seq(0, 28 * 1440, by = 60))
h2 <- v3_solve(h_mod, replace(h_th, 'Na_intake_rate', 200 / 1440), h_ss, step_ev)
v2 <- v3_solve(mod, replace(p_src, 'Na_intake_rate', 200 / 1440), v_ss, step_ev)
d <- rel_diff(v2[, vars_h], h2[, vars_h])
check('T2c Hallow Na intake step 100->200 mmol/day reproduced (28 d)', d < 1e-6, c(max_rel_diff = d))
e2 <- h2[nrow(h2), ]
check('T2d Na step: MAP rises, urinary Na returns to intake (+-1 mmol/d)',
      e2$mean_arterial_pressure_MAP > ref[['MAP']] && abs(e2$Na_excretion_via_urine * 1440 - 200) < 1,
      c(dMAP = e2$mean_arterial_pressure_MAP - ref[['MAP']], UNa_mmol_day = e2$Na_excretion_via_urine * 1440))

# T3 Maddah: original equations vs v3 K block in source mode --------------------------------
# runToEquilibrium.R (28 d from inits1), then PLOTDLULY72.R design: 3 d diet, KCl 0.62 mEq/min
# for 120 min, 180 min recovery; nominal intake here instead of the four study diets.
m_mod <- rxode2(src_ode('sources/maddah2022/original/modelfile_pktransit.R'))
menv <- new.env(parent = baseenv()); sys.source(V3_MADDAH_SRC, envir = menv); m_th <- unlist(menv$theta)
m_init <- c(spiro_depot = 0, spiro_t1 = 0, spiro_t2 = 0, K = m_th[['norm_plasma_K']] * m_th[['V_ecf']],
            intracellular_K = m_th[['nom_intracellular_K_conc']] * m_th[['V_ic']],
            DCT_luminal_K_amount = m_th[['DCT_luminal_K_conc0']] * m_th[['DCT_volume']],
            CNT_luminal_K_amount = m_th[['CNT_luminal_K_conc0']] * m_th[['CNT_volume']],
            CCD_luminal_K_amount = m_th[['CCD_luminal_K_conc0']] * m_th[['CCD_volume']],
            DCT_cell_K_conc = 0.15, CNT_cell_K_conc = 0.15, CCD_cell_K_conc = 0.15,
            potassium_excretion_rate = 0, MRA_effect = 1, spiro_C1 = 0, canrenone = 0, canrenone_C2 = 0)
k_states <- intersect(names(m_init), v3_states())
kvars <- c('plasma_K', 'Aldo', 'CD_K_out')
phase <- function(model, th, init, minutes, by, kinf) v3_solve(model, replace(th, 'Kinfusion', kinf), init, et(seq(0, minutes, by = by)))
plan <- data.frame(name = c('equilibrate', 'baseline', 'infusion', 'recovery'), minutes = c(28 * 1440, 3 * 1440, 120, 180),
                   by = c(60, 10, 1, 1), kinf = c(0, 0, 0.62, 0))
mk <- list(); vk <- list(); ym <- m_init; yv <- v_ss; yv[k_states] <- m_init[k_states]
for (i in seq_len(nrow(plan))) {
  a <- phase(m_mod, m_th, ym, plan$minutes[i], plan$by[i], plan$kinf[i])
  b <- phase(mod, p_src, yv, plan$minutes[i], plan$by[i], plan$kinf[i])
  mk[[plan$name[i]]] <- a; vk[[plan$name[i]]] <- b
  ym <- unlist(a[nrow(a), names(m_init)]); yv <- v3_state_from(b)
}
d <- max(mapply(function(a, b) rel_diff(b[, kvars], a[, kvars]), mk, vk))
check('T3a Maddah equilibration + KCl infusion reproduced', d < 1e-6, c(max_rel_diff = d))
k0 <- tail(mk$baseline$plasma_K, 1); a0 <- tail(mk$baseline$Aldo, 1)
check('T3b plasma K and aldosterone rise during KCl infusion', max(mk$infusion$plasma_K) > k0 && max(mk$infusion$Aldo) > a0,
      c(K_eq_mmol_L = 1000 * tail(mk$equilibrate$plasma_K, 1), dK_mmol_L = 1000 * (max(mk$infusion$plasma_K) - k0), dAldo_nmol_L = max(mk$infusion$Aldo) - a0))
y_src <- v3_state_from(vk$baseline); y_fix <- y_src
p_fix <- replace(p_src, 'nom_intracellular_K_conc', p_src[['nom_intracellular_K_conc']] / 1000)
y_fix[['intracellular_K']] <- y_src[['intracellular_K']] - (p_src[['nom_intracellular_K_conc']] - p_fix[['nom_intracellular_K_conc']]) * p_src[['V_ic']]
d <- rel_diff(phase(mod, p_fix, y_fix, 120, 1, 0.62)[, kvars], phase(mod, p_src, y_src, 120, 1, 0.62)[, kvars])
check('T3c [V3-9] intracellular K unit correction dynamically inert', d < 1e-6, c(max_rel_diff = d))

# T4 coupled anchoring (common.R v3_anchor; default structure) ------------------------------
anchor <- c(v3_anchor(mod), list(run = run)); R0 <- anchor$reference
ok4 <- anchor$steady$max_rel_change_per_day < 1e-6 && abs(anchor$steady$UK_rel) < 1e-9 && anchor$A_MR_ref > 0 && anchor$Na_in_CD_ref > 0
check('T4 anchoring steady; K excretion = intake at normal K', ok4,
      c(max_rel_change_per_day = anchor$steady$max_rel_change_per_day, UK_rel = anchor$steady$UK_rel,
        A_MR_ref = anchor$A_MR_ref, Na_in_CD_ref = anchor$Na_in_CD_ref, compliance = anchor$arterial_compliance,
        Na_error_bias = anchor$Na_error_bias, Na = R0$Na, aldo = R0$aldo), anchor$steady$worst)
if (!ok4) {
  v3_write_json(anchor, file.path(run, 'anchor_rejected.json')); v3_write_json(checks, file.path(run, 'checks.json'))
  v3_finish_run(run, 'm1_tests', list(stopped_at = 'T4', passed = sum(vapply(checks, function(k) k$pass, TRUE)), checks = length(checks)))
  quit(status = 1)
}
if (file.exists(V3_ANCHOR)) file.rename(V3_ANCHOR, paste0(V3_ANCHOR, '.superseded_', format(Sys.time(), tz = 'UTC', format = '%Y%m%dT%H%M%S')))
v3_write_json(anchor, V3_ANCHOR); file.copy(V3_ANCHOR, file.path(run, 'anchor_v3.json'))

# T5-T7 coupled reference (no background therapy) ------------------------------------------
p0 <- v3_parameters(mode = 'coupled')
s0 <- v3_steady(mod, p0, v3_inits(p0), days = 2000); B <- s0$last
check('T5a coupled reference steady state', s0$max_rel_change_per_day < 1e-6, c(max_rel_change_per_day = s0$max_rel_change_per_day), s0$worst)
check('T5b reference K 4.2 mmol/L, aldosterone 1, Na 140 mmol/L',
      abs(B$plasma_K_mmol - 4.2) < 0.01 && abs(B$normalized_aldosterone_level - 1) < 0.01 && abs(B$Na_concentration - 140) < 0.1,
      c(K = B$plasma_K_mmol, aldo = B$normalized_aldosterone_level, Na = B$Na_concentration, MAP = B$mean_arterial_pressure_MAP,
        SBP = B$SBP, DBP = B$DBP, GFR = B$GFR_ml_min))
y0 <- s0$state; y0[grep('^cum_', names(y0))] <- 0
z <- v3_solve(mod, p0, y0, et(seq(0, 84 * 1440, by = 1440)))
drift <- function(out, b) c(SBP_mmHg = max(abs(out$SBP - b$SBP)), MAP_mmHg = max(abs(out$mean_arterial_pressure_MAP - b$mean_arterial_pressure_MAP)),
  K_mmol = max(abs(out$plasma_K_mmol - b$plasma_K_mmol)), Na_mmol = max(abs(out$Na_concentration - b$Na_concentration)),
  GFR_ml_min = max(abs(out$GFR_ml_min - b$GFR_ml_min)), aldo_rel = max(abs(out$normalized_aldosterone_level / b$normalized_aldosterone_level - 1)),
  PRC_rel = max(abs(out$plasma_renin_concentration / b$plasma_renin_concentration - 1)))
dz <- drift(z, z[1, ])
check('T6 no-drug drift over 84 d within limits', all(dz < c(0.01, 0.01, 0.001, 0.01, 0.01, 1e-4, 1e-4)), dz)
check('T7a Na, water, K balance closes in no-drug run', max(v3_balance(z)) < 1e-6, v3_balance(z))

# T7b-T10a drug, phenotype and CKD probes on background A+C+D (common.R; provisional) ------
evs <- v3_probe_events(84)
PR <- v3_probe_all(mod, evs); res <- PR$res
v3_write_csv(res, file.path(run, 'drug_phenotype_probes.csv'))
print(res[, c('phenotype', 'regimen', 'base_SBP', 'base_K', 'base_GFR', 'base_aldo_pmol', 'dSBP', 'dK', 'dAldo_pmol', 'dPRC_rel', 'dGFR', 'dNa')], row.names = FALSE, digits = 4)
for (k in v3_direction_checks(res)) check(k[[1]], k[[2]], k[[3]])

# T11 solver tolerance convergence and runtime (reference phenotype) ---------------------
conv <- v3_convergence(mod, PR$P$reference, evs)
v3_write_csv(conv, file.path(run, 'solver_convergence.csv')); print(conv, row.names = FALSE, digits = 9)
dev <- function(rt) { a <- conv[conv$rtol == rt, ]; b <- conv[conv$rtol == 1e-10, ]
  c(SBP_mmHg = max(abs(a$SBP_wk12 - b$SBP_wk12)), K_mmol = max(abs(a$K_wk12 - b$K_wk12)), Na_mmol = max(abs(a$Na_wk12 - b$Na_wk12))) }
lim <- c(0.01, 0.001, 0.01)
ok <- vapply(c(1e-4, 1e-6, 1e-8), function(rt) all(dev(rt) < lim), TRUE)
check('T11a week-12 endpoints: rtol 1e-8 vs 1e-10 within limits', ok[3], dev(1e-8))
prod_rtol <- c(1e-4, 1e-6, 1e-8)[which(ok)[1]]
check(sprintf('T11b production tolerance: loosest rtol within limits = %g', prod_rtol), any(ok[1:2]), dev(prod_rtol),
      'candidates 1e-4, 1e-6, 1e-8 versus 1e-10')
med <- median(conv$median_sec[conv$rtol == prod_rtol])
check(sprintf('T10b median 84-day treatment run < 50 ms, one thread (rtol %g)', prod_rtol), med < 0.05,
      c(median_sec = med, baseline_steady_state_sec = median(res$steady_sec)))
# T10c (informational) throughput: 32 reference patients solved together on 16 threads.
st <- rxState(mod); yR <- PR$P$reference$y[st]; tolR <- v3_tol(yR, prod_rtol)
pdf <- as.data.frame(t(replicate(32, PR$P$reference$p)))
thr <- vapply(c('spiro_25_50', 'bax_2'), function(r) {
  t1 <- proc.time()[['elapsed']]
  o <- rxSolve(mod, params = pdf, events = evs[[r]], inits = yR, method = 'liblsoda', rtol = tolR$rtol, atol = tolR$atol,
               maxsteps = 5e6, cores = 16, returnType = 'data.frame')
  (proc.time()[['elapsed']] - t1) / 32 }, 0)
check('T10c (informational) 16-thread throughput < 50 ms per patient-regimen', max(thr) < 0.05, thr,
      'plan purpose: 1e4-patient populations and GSA routine; gate interpretation for the investigator')
# T11c (informational) ODEPACK lsoda (scalar tolerances, single thread): agreement and time.
ls <- do.call(rbind, lapply(c('spiro_25_50', 'bax_2'), function(r) {
  t1 <- proc.time()[['elapsed']]; o <- v3_solve(mod, PR$P$reference$p, PR$P$reference$y, evs[[r]], prod_rtol, method = 'lsoda')
  e <- o[nrow(o), ]; b <- conv[conv$rtol == 1e-10 & conv$regimen == r, ]
  data.frame(regimen = r, sec = proc.time()[['elapsed']] - t1, dSBP = abs(e$SBP - b$SBP_wk12), dK = abs(e$plasma_K_mmol - b$K_wk12)) }))
check('T11c (informational) ODEPACK lsoda endpoints vs liblsoda 1e-10 within limits', all(ls$dSBP < 0.01 & ls$dK < 0.001),
      c(max_dSBP = max(ls$dSBP), max_dK = max(ls$dK), median_sec = median(ls$sec)), 'scalar tolerances; not thread-safe')

# T12 PK exposure: the v3 implementation must reproduce the v1 PK fits to the extracted summary
# data (internal reproduction of fitted data, not validation). Spironolactone: label-derived
# steady state after 100 mg/day x 15 d (parameters/r_qsp_v1/spiro_PK.csv). Baxdrostat: phase 1
# MAD steady state (parameters/r_qsp_v1/bax_PK.csv), each value within its reported SD.
lab <- read.csv('parameters/r_qsp_v1/spiro_PK.csv'); bxd <- read.csv('parameters/r_qsp_v1/bax_PK.csv')
pR <- PR$P$reference$p; yR0 <- PR$P$reference$y
ms <- v3_pk_metrics(mod, pR, yR0, 'spiro', 100, 15); L <- lab[match(ms$moiety, lab$analyte), ]
v3_write_csv(cbind(ms, label_Cmax = L$Cmax, label_Tmax = L$Tmax, label_AUC = L$AUC), file.path(run, 'pk_spironolactone_100mg_ss.csv'))
check('T12a spironolactone moieties: Cmax, AUC within 2%, Tmax within 0.25 h of label (100 mg ss)',
      max(abs(ms$Cmax / L$Cmax - 1)) < 0.02 && max(abs(ms$AUC / L$AUC - 1)) < 0.02 && max(abs(ms$Tmax - L$Tmax)) <= 0.25,
      c(max_rel_Cmax = max(abs(ms$Cmax / L$Cmax - 1)), max_rel_AUC = max(abs(ms$AUC / L$AUC - 1)), max_abs_Tmax_h = max(abs(ms$Tmax - L$Tmax))))
mb <- do.call(rbind, lapply(bxd$dose, function(d) v3_pk_metrics(mod, pR, yR0, 'bax', d, 15)))
zb <- cbind(Cmax = (mb$Cmax - bxd$Cmax) / bxd$Cmax_SD, Ctrough = (mb$Ctrough - bxd$Ctrough) / bxd$Ctrough_SD,
            AUC = (mb$AUC - bxd$AUC) / bxd$AUC_SD, Tmax = (mb$Tmax - bxd$Tmax) / bxd$Tmax_SD)
v3_write_csv(cbind(mb, bxd[, -1]), file.path(run, 'pk_baxdrostat_ss.csv'))
check('T12b baxdrostat 0.5/1/2 mg: Cmax, trough, AUC, Tmax within 1 SD of phase 1 means', max(abs(zb)) <= 1,
      c(max_abs_z = max(abs(zb)), apply(abs(zb), 2, max)))
m50 <- v3_pk_metrics(mod, pR, yR0, 'spiro', 50, 15)
imr50 <- sum(m50$Ctrough * 1000 / lab$MW[match(m50$moiety, lab$analyte)])
check('T12c (informational) MR-active moiety exposure at trough, 50 mg (nM)', TRUE, c(I_MR_trough_nM = imr50),
      'data-consistent range: scripts/r_qsp_v3/pk_identifiability.R')
# T13 (informational) salt sensitivity of the hypertensive probe: MAP change for +100 mmol/day Na
ph <- v3_parameters(mode = 'coupled', background = 'ACD', overrides = V3_HTN)
sh <- v3_steady_path(mod, ph, v3_parameters(mode = 'coupled', background = 'ACD'), v3_inits(ph))
sh2 <- v3_steady(mod, replace(ph, 'Na_intake_rate', 200 / 1440), sh$state, 2000)
check('T13 (informational) htn probe salt sensitivity, mmHg MAP per +100 mmol/day', TRUE,
      c(dMAP = sh2$last$mean_arterial_pressure_MAP - sh$last$mean_arterial_pressure_MAP, base_SBP = sh$last$SBP),
      'Pimenta 2009 resistant hypertension: about 6.6')

v3_write_json(checks, file.path(run, 'checks.json'))
v3_finish_run(run, 'm1_tests', list(checks = length(checks), passed = sum(vapply(checks, function(k) k$pass, TRUE)),
  failed = vapply(Filter(function(k) !k$pass, checks), function(k) k$test, ''), production_rtol = prod_rtol,
  compile_sec = compile_sec, states = length(rxState(mod)), parameters = length(mod$params), calibrated = FALSE,
  note = 'Verification only; background effects, potencies and phenotypes are provisional'))
