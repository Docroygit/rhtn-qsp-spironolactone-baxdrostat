# r_qsp_v3 shared helpers: model loading, solving, run recording (no overwrites).
suppressPackageStartupMessages({ library(jsonlite); library(rxode2) })
source('model/r_qsp_v3/model_v3.R')
source('model/r_qsp_v3/parameters_v3.R')
V3_RUNS <- 'runs/r_qsp_v3'; V3_REPORTS <- 'reports/r_qsp_v3'

v3_write_json <- function(v, path) {
  if (file.exists(path)) stop('Refusing overwrite: ', path)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  write_json(v, path, auto_unbox = TRUE, pretty = TRUE, digits = NA, null = 'null', na = 'null')
}
v3_write_csv <- function(x, path) { if (file.exists(path)) stop('Refusing overwrite: ', path); write.csv(x, path, row.names = FALSE) }
v3_new_run <- function(stage) {
  path <- file.path(V3_RUNS, paste0(format(Sys.time(), tz = 'UTC', format = '%Y%m%dT%H%M%S'), '_', stage))
  dir.create(path, recursive = TRUE)
  files <- c(list.files('model/r_qsp_v3', full.names = TRUE), list.files('scripts/r_qsp_v3', full.names = TRUE),
             list.files('parameters/r_qsp_v3', full.names = TRUE), V3_HALLOW_SRC, V3_MADDAH_SRC, V3_PK_FIT,
             'sources/brick_h1/author_text_snapshot/modelfile.R', 'sources/brick_h1/author_text_snapshot/runModel.R',
             'sources/maddah2022/original/modelfile_pktransit.R', 'model/brick_h1/source_compatibility.R')
  files <- files[file.exists(files) & !file.info(files)$isdir]
  v3_write_json(list(stage = stage, utc = format(Sys.time(), tz = 'UTC', usetz = TRUE),
                     command = c('Rscript', '--vanilla', sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value = TRUE)), commandArgs(TRUE)),
                     R = R.version.string, rxode2 = as.character(packageVersion('rxode2')),
                     inputs = data.frame(path = files, MD5 = unname(tools::md5sum(files)))), file.path(path, 'execution.json'))
  path
}
v3_finish_run <- function(run, stage, summary) {
  v3_write_json(summary, file.path(run, 'summary.json'))
  dir.create(V3_REPORTS, recursive = TRUE, showWarnings = FALSE)
  ptr <- file.path(V3_REPORTS, paste0(stage, '_pointer.json'))
  if (file.exists(ptr)) file.rename(ptr, paste0(ptr, '.superseded_', format(Sys.time(), tz = 'UTC', format = '%Y%m%dT%H%M%S')))
  v3_write_json(list(run = run), ptr)
  cat(stage, ':', toJSON(summary, auto_unbox = TRUE, digits = 8), '\n')
}

# Per-state tolerances. Several source states are ~1e-9 (per-nephron luminal K amounts and
# macula densa flow), so a scalar atol leaves them unresolved. Each state's error test is
# relative to its magnitude in the starting state. Zero-start states get a scale: drug
# amounts (mg) and counters 1, integral errors 1e-4.
v3_tol <- function(y, rtol = 1e-8) {
  mag <- abs(y); z <- mag == 0
  mag[z] <- ifelse(grepl('^cum_|_D1$|_D2$|_F$|_S$|^spiro|^canrenone', names(y)[z]), 1, 1e-4)
  r <- setNames(rep(rtol, length(y)), names(y))
  # Source-mode intracellular K carries the 1000x unit offset corrected by [V3-9]; its
  # tolerance is set on the physical scale.
  if ('intracellular_K' %in% names(y) && y[['intracellular_K']] > 1e5) r[['intracellular_K']] <- rtol * 1e-3
  list(rtol = unname(r), atol = unname(r * mag))
}
# liblsoda honours the per-state tolerance vectors and is thread-safe. rxode2's ODEPACK
# 'lsoda' ignores tolerance vectors (identical results with scalar atol; tested 9 Nov 2026) and
# is not parallel; it is used only where its endpoint agreement has been tested.
v3_solve <- function(mod, p, inits, ev, rtol = 1e-8, method = 'liblsoda') {
  # rxode2 copies named parameters it needs; extra names are ignored. Tolerance vectors
  # follow the compiled state order.
  st <- rxode2::rxState(mod); y <- inits[st]
  if (anyNA(y)) stop('Missing initial states: ', paste(st[is.na(y)], collapse = ', '))
  tol <- v3_tol(y, rtol)
  as.data.frame(rxSolve(mod, params = p, events = ev, inits = y, method = method,
                        rtol = tol$rtol, atol = tol$atol, maxsteps = 5e6, returnType = 'data.frame'))
}
v3_state_from <- function(out, row = nrow(out)) unlist(out[row, v3_states()])
# Run drug-free to steady state; report the largest relative state change over the last day.
v3_steady <- function(mod, p, inits, days = 2000) {
  ev <- et(c(0, (days - 1) * 1440, days * 1440))
  out <- v3_solve(mod, p, inits, ev)
  a <- v3_state_from(out, nrow(out) - 1); b <- v3_state_from(out, nrow(out))
  if (length(b) != length(v3_states()) || anyNA(b)) stop('Steady-state solve failed (NaN or missing rows); use v3_steady_path for distant phenotypes')
  phys <- setdiff(v3_states(), grep('^cum_|_D1$|_D2$|_F$|_S$', v3_states(), value = TRUE))
  rel <- abs(b[phys] - a[phys]) / pmax(abs(b[phys]), 1e-12)
  list(state = b, max_rel_change_per_day = max(rel), worst = names(which.max(rel)), last = out[nrow(out), ])
}
# Continuation to a distant phenotype: parameters move linearly from p0 to p in `steps` stages,
# each settled for 300 d from the previous state, then a full steady-state solve at p. Avoids
# start-up transients that collapse filtration (e.g. a sudden 4-fold pre-afferent resistance).
v3_steady_path <- function(mod, p, p0, inits, steps = 4, days = 2000) {
  stopifnot(identical(names(p), names(p0)))
  y <- inits
  for (s in seq_len(steps - 1) / steps) y <- v3_steady(mod, p0 + s * (p - p0), y, days = 300)$state
  v3_steady(mod, p, y, days)
}
# Reference anchoring (coupled mode, drug-free); returns the anchor, writes nothing. Plasma K
# concentration is clamped at normal and the vasopressin integral is active. With the clamp,
# the Hallow block and aldosterone do not depend on K excretion, so the references of the
# excretion law [V3-11] are read at the population-normal reference: activated MR and
# per-nephron distal Na delivery. They do not depend on the law's exponents. The integral's
# steady value becomes the fixed controller bias [V3-4].
v3_anchor <- function(mod, overrides = NULL) {
  p <- v3_parameters(overrides = overrides, mode = 'coupled', anchor = FALSE)
  p[c('k_clamp', 'osmo_integral', 'arterial_compliance', 'A_MR_ref', 'Na_in_CD_ref')] <- c(1, 1, 0.001, 1, 1)
  st <- v3_steady(mod, p, v3_inits(p), days = 2000); L <- st$last
  a <- list(A_MR_ref = L$Aldo_MR_normalised_effect, Na_in_CD_ref = L$Na_in_CD,
            arterial_compliance = v3_compliance(L$mean_arterial_pressure_MAP, L$cardiac_output, p[['heart_rate']], p[['duty_cycle']], p[['P_venous']], 40),
            Na_error_bias = L$Na_concentration_error)
  p[names(a)] <- unlist(a)
  chk <- v3_solve(mod, p, st$state, et(c(0, 1440)))   # law at the clamped reference with anchors
  c(a, list(
    structure = list(kblock_form = p[['kblock_form']], k_na_coupling = p[['k_na_coupling']], aldo_coupling = p[['aldo_coupling']]),
    reference = list(MAP = L$mean_arterial_pressure_MAP, GFR_ml_min = L$GFR_ml_min, CO_L_min = L$cardiac_output,
                     Na = L$Na_concentration, plasma_K_mmol = L$plasma_K_mmol, aldo = L$normalized_aldosterone_level,
                     Na_in_CD_total_mmol_min = L$Na_in_CD * L$number_of_functional_nephrons, UK_ref = p[['UK_ref']]),
    steady = list(max_rel_change_per_day = st$max_rel_change_per_day, worst = st$worst,
                  UK_rel = chk$urinary_K_excretion[2] / p[['Kin']] - 1),
    derivation = paste('Coupled reference, plasma K concentration clamped at norm_plasma_K, vasopressin integral on, 2000 d',
                       'drug-free. A_MR_ref = activated-MR signal and Na_in_CD_ref = per-nephron distal Na delivery at this',
                       'reference, so urinary K excretion = UK_ref (source normal intake) at normal K. Na_error_bias = steady',
                       'integral value. Pulse pressure 40 mmHg at HR 70/min, duty 0.35 (assumed observation constants).')))
}

# Inventory closure: error of (pool change - (in - out)) relative to max(pool, throughput).
v3_balance <- function(out) {
  f <- out[nrow(out), ]; i <- out[1, ]
  err <- function(pf, pi0, cin, cout) abs((pf - pi0) - (cin - cout)) / max(pi0, cin + cout)
  c(Na = err(f$sodium_amount + f$ECF_sodium_amount, i$sodium_amount + i$ECF_sodium_amount, f$cum_Na_in - i$cum_Na_in, f$cum_Na_out - i$cum_Na_out),
    water = err(f$blood_volume_L + f$extracellular_fluid_volume, i$blood_volume_L + i$extracellular_fluid_volume, f$cum_water_in - i$cum_water_in, f$cum_urine - i$cum_urine),
    K = err(f$K + f$intracellular_K, i$K + i$intracellular_K, f$cum_K_in - i$cum_K_in, f$cum_K_out - i$cum_K_out))
}

# Provisional probes (directions only; background effects, potencies and phenotype
# multipliers are not calibrated). Hypertensive variants (P3-12) combine raised pre-afferent
# resistance (x4) with rHTN-level salt sensitivity (slope x5; Pimenta 2009, PMID 19620517:
# about 6.6 mmHg MAP per 100 mmol/day Na in resistant hypertension); background A+C+D.
V3_HTN <- c(preaff_resistance_multiplier = 4, pn_slope_multiplier = 5)
V3_PROBE_PHENOTYPES <- list(reference = NULL, htn = V3_HTN, htn_aldo_excess = c(V3_HTN, aldo_autonomy = 1),
                            htn_high_renin = c(V3_HTN, renin_drive = 3), htn_CKD = c(V3_HTN, nephron_fraction = 0.45))
v3_probe_events <- function(days = 84) {
  regs <- list(spiro_25_50 = list('spiro', data.frame(day = c(0, 42), dose = c(25, 50))),
               bax_1 = list('bax', data.frame(day = 0, dose = 1)), bax_2 = list('bax', data.frame(day = 0, dose = 2)))
  lapply(regs, function(r) v3_regimen(r[[1]], r[[2]], days) |> et(time = seq(0, days * 1440, by = 1440)))
}
v3_probe <- function(mod, label, over, evs, anchor = TRUE, background = 'ACD', rtol = 1e-8) {
  pp <- v3_parameters(overrides = over, mode = 'coupled', background = background, anchor = anchor)
  p0 <- v3_parameters(overrides = over[intersect(names(over), c('kblock_form'))], mode = 'coupled', background = background, anchor = anchor)
  phys <- setdiff(v3_states(), c(grep('^cum_', v3_states(), value = TRUE), 'CO_error', 'Na_concentration_error'))
  t0 <- proc.time()[['elapsed']]; ss <- v3_steady_path(mod, pp, p0, v3_inits(pp), days = 2000); ss_sec <- proc.time()[['elapsed']] - t0
  y <- ss$state; y[grep('^cum_', names(y))] <- 0; base <- ss$last
  rows <- lapply(names(evs), function(r) {
    t1 <- proc.time()[['elapsed']]; out <- v3_solve(mod, pp, y, evs[[r]], rtol); el <- proc.time()[['elapsed']] - t1
    e <- out[nrow(out), ]; b <- v3_balance(out)
    data.frame(phenotype = label, regimen = r, steady_rel = ss$max_rel_change_per_day, steady_sec = ss_sec,
      base_SBP = base$SBP, base_DBP = base$DBP, base_K = base$plasma_K_mmol, base_Na = base$Na_concentration,
      base_aldo_pmol = base$aldosterone_pmol_L, base_PRC = base$plasma_renin_concentration, base_GFR = base$GFR_ml_min,
      dSBP = e$SBP - base$SBP, dDBP = e$DBP - base$DBP, dK = e$plasma_K_mmol - base$plasma_K_mmol,
      dAldo_pmol = e$aldosterone_pmol_L - base$aldosterone_pmol_L, dPRC_rel = e$plasma_renin_concentration / base$plasma_renin_concentration - 1,
      dGFR = e$GFR_ml_min - base$GFR_ml_min, dNa = e$Na_concentration - base$Na_concentration,
      MR_unblocked = e$MR_unblocked, bax_inh = e$bax_inh, min_state = min(unlist(out[, phys])),
      bal_Na = b[['Na']], bal_water = b[['water']], bal_K = b[['K']], sim_sec = el)
  })
  list(table = do.call(rbind, rows), y = y, p = pp)
}
v3_probe_all <- function(mod, evs, extra = NULL, anchor = TRUE, rtol = 1e-8) {
  P <- Map(function(l, o) v3_probe(mod, l, c(o, extra), evs, anchor = anchor, rtol = rtol), names(V3_PROBE_PHENOTYPES), V3_PROBE_PHENOTYPES)
  res <- do.call(rbind, lapply(P, `[[`, 'table')); rownames(res) <- NULL
  list(P = P, res = res)
}
# Physiological direction checks (name, pass, value), shared by tests and comparisons.
v3_direction_checks <- function(res) {
  sp <- res[res$regimen == 'spiro_25_50', ]; bx <- res[res$regimen == 'bax_2', ]
  htn_sp <- grepl('^htn', sp$phenotype); htn_bx <- grepl('^htn', bx$phenotype)
  fall <- function(df, ph) -df$dSBP[df$phenotype == ph]; g <- function(df, ph, v) df[[v]][df$phenotype == ph]
  bal <- max(res[, c('bal_Na', 'bal_water', 'bal_K')])
  list(
    list('T7b Na, water, K balance closes in all drug runs', bal < 1e-6, c(max_rel_error = bal)),
    list('T8a physical states non-negative in all drug runs', min(res$min_state) >= -1e-12, c(min_state = min(res$min_state))),
    list('T8b1 both drugs lower SBP (hypertensive phenotypes)', all(c(sp$dSBP[htn_sp], bx$dSBP[htn_bx]) < 0),
         c(max_dSBP_spiro = max(sp$dSBP[htn_sp]), max_dSBP_bax = max(bx$dSBP[htn_bx]))),
    list('T8b2 both drugs raise K and renin (all phenotypes)', all(c(sp$dK, bx$dK) > 0) && all(c(sp$dPRC_rel, bx$dPRC_rel) > 0),
         c(min_dK = min(c(sp$dK, bx$dK)), min_dPRC_rel = min(c(sp$dPRC_rel, bx$dPRC_rel)))),
    list('T8c aldosterone rises on spironolactone, falls on baxdrostat', all(sp$dAldo_pmol > 0) && all(bx$dAldo_pmol < 0),
         c(min_dAldo_spiro = min(sp$dAldo_pmol), max_dAldo_bax = max(bx$dAldo_pmol))),
    list('T9 aldosterone excess (low renin) responds more than high renin (hypertensive)',
         fall(sp, 'htn_aldo_excess') > fall(sp, 'htn_high_renin') && fall(bx, 'htn_aldo_excess') > fall(bx, 'htn_high_renin'),
         c(spiro_aldo = fall(sp, 'htn_aldo_excess'), spiro_renin = fall(sp, 'htn_high_renin'),
           bax_aldo = fall(bx, 'htn_aldo_excess'), bax_renin = fall(bx, 'htn_high_renin'))),
    list('T10a CKD probe (no autonomy): lower GFR, larger K rise on both drugs',
         g(sp, 'htn_CKD', 'base_GFR') < g(sp, 'htn', 'base_GFR') &&
           g(sp, 'htn_CKD', 'dK') > g(sp, 'htn', 'dK') && g(bx, 'htn_CKD', 'dK') > g(bx, 'htn', 'dK'),
         c(GFR = g(sp, 'htn', 'base_GFR'), GFR_ckd = g(sp, 'htn_CKD', 'base_GFR'),
           base_K = g(sp, 'htn', 'base_K'), base_K_ckd = g(sp, 'htn_CKD', 'base_K'),
           dK_sp = g(sp, 'htn', 'dK'), dK_sp_ckd = g(sp, 'htn_CKD', 'dK'), dK_bx = g(bx, 'htn', 'dK'), dK_bx_ckd = g(bx, 'htn_CKD', 'dK'))))
}
# Steady-state exposure on the last dosing day (5-min grid): Cmax, Tmax (h after dose), AUC0-24
# (ng h/mL) and trough (24 h after the last dose) for each moiety.
v3_pk_metrics <- function(mod, p, y, drug, dose, days = 15) {
  t_last <- (days - 1) * 1440
  ev <- v3_regimen(drug, data.frame(day = 0, dose = dose), days) |> et(time = seq(t_last, days * 1440, by = 5))
  o <- v3_solve(mod, p, y, ev); o <- o[o$time >= t_last, ]
  cols <- if (drug == 'spiro') c(spiro = 'C_sp', canrenone = 'C_cn', TMS = 'C_tm', HTMS = 'C_ht') else c(bax = 'C_bx')
  do.call(rbind, lapply(names(cols), function(m) { C <- o[[cols[[m]]]]; th <- (o$time - t_last) / 60
    data.frame(moiety = m, dose = dose, Cmax = max(C), Tmax = th[which.max(C)],
               AUC = sum(diff(th) * (head(C, -1) + tail(C, -1)) / 2), Ctrough = tail(C, 1)) }))
}
# Week-12 endpoint convergence over rtol and median single-thread runtime (5 repeats).
v3_convergence <- function(mod, probe, evs, regimens = c('spiro_25_50', 'bax_2'), rtols = c(1e-4, 1e-6, 1e-8, 1e-10)) {
  do.call(rbind, lapply(rtols, function(rt) do.call(rbind, lapply(regimens, function(r) {
    secs <- numeric(5)
    for (k in 1:5) { t1 <- proc.time()[['elapsed']]; out <- v3_solve(mod, probe$p, probe$y, evs[[r]], rt); secs[k] <- proc.time()[['elapsed']] - t1 }
    e <- out[nrow(out), ]
    data.frame(rtol = rt, regimen = r, SBP_wk12 = e$SBP, K_wk12 = e$plasma_K_mmol, Na_wk12 = e$Na_concentration, median_sec = median(secs))
  }))))
}

# Oral regimen: daily doses (mg) into each moiety's depot; schedule = data.frame(day, dose).
v3_regimen <- function(drug, schedule, days) {
  ev <- et()
  cmts <- if (drug == 'spiro') c('sp_D1', 'cn_D1', 'tm_D1', 'ht_D1') else 'bx_D1'
  for (d in 0:(days - 1)) {
    dose <- schedule$dose[max(which(schedule$day <= d))]
    if (dose > 0) for (cm in cmts) ev <- ev |> et(time = d * 1440, amt = dose, cmt = cm)
  }
  ev
}
