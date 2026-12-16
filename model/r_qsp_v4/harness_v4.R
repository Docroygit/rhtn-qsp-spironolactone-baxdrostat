# ==================================================================================================
# THE SINGLE CANONICAL r_qsp_v4 PIPELINE.
#
# WHY THIS FILE EXISTS. The 11 November 2026 audit found two defects that share one root cause:
#
#   M4  Spironolactone's potency KI_MR was CALIBRATED at S_MR_CMP = 0.25
#       (calibrate_spiro_potency.R:52) and then VALIDATED and DEPLOYED at S_MR_CMP = 0.40
#       (validate_multitrial.R:62, cts_headtohead.R:61). The claim "dK +0.396 fitted against
#       +0.40" is therefore not the fit at the configuration where the validation and the
#       comparison are run. Nobody tested whether it moves.
#
#   M8  No run provenance exists for any v4 work. runs/r_qsp_v4/ did not exist. Of 43 v4 scripts
#       exactly one persisted anything to the project; the rest produced console text only. The
#       one systematic sensitivity analysis wrote its result to the ephemeral session scratchpad
#       and is unrecoverable. ACCEPTANCE_CRITERIA.csv AC27 requires runtime, code, parameters,
#       solver settings, seeds and command for every accepted run.
#
# THE ROOT CAUSE. 32 of 43 v4 scripts duplicated the ODE text patch and 16 duplicated build(),
# each carrying its own private CFG block. The project's own 0.7.7 audit had already identified
# copy-paste scaffolding as its commonest defect class; the v4 scripts reinstated it wholesale.
# Shared scaffolding is therefore not a tidiness preference here, it is the fix.
#
# WHAT THIS FILE GUARANTEES.
#   1. ONE definition of the ODE, the configuration, and the baseline builder.
#   2. The configuration is VERSIONED. Any script that deviates from it must pass the deviation
#      explicitly to v4h_build(), and the deviation is WRITTEN INTO execution.json. Drift becomes
#      visible in the provenance record instead of hidden in a script header. This is the part
#      that actually prevents M4 recurring - deduplication alone would not.
#   3. Every run writes runs/r_qsp_v4/<UTC timestamp>_<stage>/ containing execution.json (R and
#      rxode2 versions, command line, seed, MD5 of every model/script/parameter input, the
#      resolved configuration), the exact ODE text actually compiled, and summary.json.
#
# The 43 original scripts are PRESERVED unmodified (AGENTS.md: archive historical attempts, do
# not delete them). They remain the record of how the findings were reached. New canonical
# scripts source this file; the originals are superseded, not removed.
#
# Usage:
#   source('model/r_qsp_v3/model_v3.R'); source('model/r_qsp_v3/parameters_v3.R')
#   source('scripts/r_qsp_v3/common.R'); source('model/r_qsp_v4/structure_v4.R')
#   source('model/r_qsp_v4/harness_v4.R')
#   H   <- v4h_init('my_stage', seed = 20261111)
#   REF <- v4h_build(H)
#   ... work ...
#   v4h_finish(H, list(result = ...))
# ==================================================================================================

V4H_RUNS    <- 'runs/r_qsp_v4'
V4H_REPORTS <- 'reports/r_qsp_v4'

# --------------------------------------------------------------------------------------------------
# 1. THE CANONICAL CONFIGURATION, versioned.
#
# Every value here is either anchored to evidence or identified, with the decision record named.
# Changing any of them is a DECISION and requires a DECISIONS.md entry plus a version bump, because
# every reported number is conditioned on this block.
# --------------------------------------------------------------------------------------------------
V4H_CONFIG_VERSION <- '4.1.0'

v4h_cfg <- function() c(
  # --- physiological gains, Tier 1 (challenge experiments, no drugs) ---------------------------
  Kp_CO               = 0.10,   # D4-15/D4-17  re-identified jointly with pn_slope from Pimenta
  pn_slope_multiplier = 9,      # D4-15        Pimenta 2009 salt loading, BOTH slopes
  aldo_CD_scale       = 1.0,    # D4-17        Meneton 2004: 2-5% of filtered load
  aldo_DCT_scale      = 1.0,    # D4-17
  eNaDelP             = 1.3,    # distal Na delivery -> K secretion recruitment
  co_integral         = 0,      # [V4-13] proportional-only; the integral annihilates every
                                #          systemic vascular mechanism (D4-03, proved to 6 s.f.)
  # --- vascular arms --------------------------------------------------------------------------
  S_MR_SVR            = 0.18,   # CONTESTED. Fitted to PATHWAY-2 Fig 4, which D4-02 declares
                                #   DEVELOPMENT data. Choudhary 2021 (PA vs EH, n=130/group,
                                #   matched, drug-free) finds SVR NOT raised in aldosterone
                                #   excess, which argues this should be lower or zero.
                                #   Scheduled for re-identification; held at 0.18 so that the
                                #   change, when made, is a recorded decision and not a drift.
  S_MR_CMP            = 0.40,   # D4-14/D4-16  within the Aryal 2021 bracket; 1.06 is the
                                #   anchored UPPER bound, a 0.2-1.0x multiplier is carried
  eNaCmp              = 0.0878, # D4-13 FIXED  D'Elia 2018 meta-analysis, 11 RCTs
  # --- the CYP11B2 precursor arm --------------------------------------------------------------
  f_DOC               = 0.077,  # [V4-18] calibrated to BAXDROSTAT'S OWN K rise (a drug datum
                                #   setting a drug parameter, permitted by D4-01), never to its BP
  # --- the Frank-Starling heart ---------------------------------------------------------------
  cardiac_curve       = 1,      # [V4-17] ON. rvr_scale and cardiac_gain are class E and are
                                #   solved by v4_cardiac_anchor() inside v4h_build().
  Pra_nom             = 2,
  K_pra               = 2)

# Baseline identity of the qualified rHTN patient (Tier 2, cross-sectional).
# PATHWAY-2 Table 1 and the mechanisms substudy baseline table, n = 335.
v4h_pheno <- function() c(
  aldo_autonomy                  = 0.501,  # anchored to aldosterone 262 pmol/L
  HCTZ_effect_on_renin_secretion = 3.0,    # background thiazide, qualified
  kperm_mult                     = 0.6258) # class E, anchored so reference plasma K = 4.2

v4h_diet <- function() c(Na_intake_rate = 138.1/1440,  # 24-h urine Na, PATHWAY-2
                         Kin            = 70.8/1440,   # 24-h urine K
                         heart_rate     = 73.3)        # home HR

# Observation targets the baseline is anchored to.
V4H_PP_TARGET  <- 63.4    # home 147.6/84.2
V4H_SBP_TARGET <- 147.6   # home SBP
V4H_PREAFF_0   <- 2.623   # starting value for the pre-afferent solve

# Drug parameters (Tier 3, exposure-response only).
V4H_KIMULT   <- 1.453   # spironolactone MR potency, calibrated to ITS OWN K rise
V4H_IMAX_BAX <- 0.896   # Freeman 2023 phase 1 aldosterone dose-response
V4H_DOSE_EQ  <- 1.134   # IC50 in units of the 1 mg steady-state concentration

# Solver settings. AC07 requires these be fixed before a run, not chosen per script.
# The audit found rtol drifting between 1e-6 and 1e-7 across scripts with no refinement check.
V4H_RTOL_WORK <- 1e-7   # all reported runs
V4H_RTOL_TIGHT<- 1e-9   # refinement check
V4H_METHOD    <- 'liblsoda'

# --------------------------------------------------------------------------------------------------
# 2. THE CANONICAL ODE. One definition. Compiled once per session and cached.
#
# [V4-10] distal Na delivery recruits apical K permeability. Applied here rather than in
# structure_v4.R because it is the one correction that is a text patch on a patched line and
# must follow [V4-2] in order.
# --------------------------------------------------------------------------------------------------
v4h_ode_text <- function() {
  ode <- v4_sub1(v4_ode, 'J_ENaC = max(1e-12, Na_in_CD - Na_out_CD);',
    paste('J_ENaC = max(1e-12, Na_in_CD - Na_out_CD);',
          'recruit = max(1e-6, J_ENaC/J_ENaC_ref)^eNaDelP;', sep = '\n'))
  v4_subn(ode,
    'baseline_K_luminal_permeability*kperm_mult*(max(1e-9,plasma_K/norm_plasma_K)^eP_K)',
    'baseline_K_luminal_permeability*kperm_mult*recruit*(max(1e-9,plasma_K/norm_plasma_K)^eP_K)', 3)
}

.v4h_cache <- new.env(parent = emptyenv())
v4h_model <- function() {
  if (is.null(.v4h_cache$mod)) {
    txt <- v4h_ode_text()
    .v4h_cache$ode    <- txt
    .v4h_cache$mod    <- rxode2::rxode2(txt)
    .v4h_cache$states <- sub('d/dt\\((.*)\\)', '\\1',
      regmatches(txt, gregexpr('d/dt\\(([A-Za-z0-9_]+)\\)', txt))[[1]])
    # v3_probe/v3_solve call v3_states(); point it at the compiled state order.
    assign('v3_states', function() .v4h_cache$states, envir = globalenv())
  }
  .v4h_cache$mod
}
v4h_states <- function() { v4h_model(); .v4h_cache$states }

# --------------------------------------------------------------------------------------------------
# 3. RUN PROVENANCE (AC27). Mirrors v3_new_run but hashes the v4 inputs as well, and additionally
#    records the seed, the resolved configuration, and the exact ODE text that was compiled.
# --------------------------------------------------------------------------------------------------
v4h_init <- function(stage, seed = 20261111, cfg_override = NULL, note = NULL) {
  stopifnot(is.character(stage), nchar(stage) > 0)
  set.seed(seed)
  v4h_model()
  cfg <- v4h_cfg()
  if (!is.null(cfg_override)) {
    unknown <- setdiff(names(cfg_override), names(cfg))
    cfg[names(cfg_override)] <- cfg_override
    if (length(unknown))
      cfg <- c(cfg, cfg_override[unknown])   # a new knob, recorded as a deviation below
  }
  run <- file.path(V4H_RUNS, paste0(format(Sys.time(), tz = 'UTC', format = '%Y%m%dT%H%M%S'),
                                    '_', stage))
  dir.create(run, recursive = TRUE)

  # Archive the exact ODE compiled, then hash it with everything else.
  ode_path <- file.path(run, 'compiled_model.txt')
  writeLines(.v4h_cache$ode, ode_path)

  files <- c(list.files('model/r_qsp_v3', full.names = TRUE),
             list.files('model/r_qsp_v4', full.names = TRUE),
             list.files('scripts/r_qsp_v3', full.names = TRUE),
             list.files('parameters/r_qsp_v3', full.names = TRUE),
             'docs/DATA_ROLES_V4.md', 'docs/ACCEPTANCE_CRITERIA.csv', ode_path)
  files <- files[file.exists(files) & !file.info(files)$isdir]

  v3_write_json(list(
    stage = stage, utc = format(Sys.time(), tz = 'UTC', usetz = TRUE),
    config_version = V4H_CONFIG_VERSION,
    seed = seed, note = if (is.null(note)) NA else note,
    command = c('Rscript', '--vanilla',
                sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value = TRUE)),
                commandArgs(TRUE)),
    R = R.version.string, rxode2 = as.character(packageVersion('rxode2')),
    solver = list(rtol_work = V4H_RTOL_WORK, rtol_tight = V4H_RTOL_TIGHT, method = V4H_METHOD),
    n_states = length(.v4h_cache$states),
    config_resolved = as.list(cfg),
    config_deviation = if (is.null(cfg_override)) NA else as.list(cfg_override),
    phenotype = as.list(v4h_pheno()), diet = as.list(v4h_diet()),
    drug = list(KIMULT = V4H_KIMULT, IMAX_BAX = V4H_IMAX_BAX, DOSE_EQ = V4H_DOSE_EQ),
    inputs = data.frame(path = files, MD5 = unname(tools::md5sum(files)))),
    file.path(run, 'execution.json'))

  if (!is.null(cfg_override))
    cat('CONFIG DEVIATION recorded in execution.json:',
        paste(sprintf('%s=%s', names(cfg_override), signif(unlist(cfg_override), 6)),
              collapse = ' '), '\n')
  cat(sprintf('run %s | config %s | seed %d | %d states\n',
              run, V4H_CONFIG_VERSION, seed, length(.v4h_cache$states)))
  list(run = run, stage = stage, seed = seed, cfg = cfg, t0 = proc.time()[['elapsed']])
}

v4h_save <- function(H, obj, name) {
  p <- file.path(H$run, name)
  if (grepl('\\.csv$', name)) v3_write_csv(obj, p) else if (grepl('\\.rds$', name)) {
    if (file.exists(p)) stop('Refusing overwrite: ', p); saveRDS(obj, p)
  } else v3_write_json(obj, p)
  invisible(p)
}

v4h_finish <- function(H, summary) {
  summary$elapsed_sec <- round(proc.time()[['elapsed']] - H$t0, 1)
  summary$config_version <- V4H_CONFIG_VERSION
  v3_write_json(summary, file.path(H$run, 'summary.json'))
  dir.create(V4H_REPORTS, recursive = TRUE, showWarnings = FALSE)
  ptr <- file.path(V4H_REPORTS, paste0(H$stage, '_pointer.json'))
  if (file.exists(ptr))
    file.rename(ptr, paste0(ptr, '.superseded_',
                            format(Sys.time(), tz = 'UTC', format = '%Y%m%dT%H%M%S')))
  v3_write_json(list(run = H$run, config_version = V4H_CONFIG_VERSION, seed = H$seed), ptr)
  cat(sprintf('\n%s recorded -> %s  (%.1f s)\n', H$stage, H$run, summary$elapsed_sec))
  invisible(H$run)
}

# --------------------------------------------------------------------------------------------------
# 4. SOLVING AND BASELINE CONSTRUCTION. One definition, replacing 16 copies of build().
# --------------------------------------------------------------------------------------------------
# TWO theta levels, and the distinction is load-bearing.
#
#   v4h_theta_base()  v3 defaults + diet, WITHOUT the configuration. The class-E anchor run must
#                     use this. [V4-17] documents the trap: cardiac_curve = 1 with rvr_scale and
#                     cardiac_gain still at 1 gives a NaN baseline, because those two are solved
#                     FROM a conduit reference run by v4_cardiac_anchor(). Folding the config into
#                     the anchor run therefore fails before it starts. The original 43 scripts got
#                     this right by keeping CFG out of their TH() and passing it per call; that
#                     separation is preserved here explicitly instead of by convention.
#
#   v4h_theta()       base + the canonical configuration + per-call extras. Every working run.
# Merge named vectors by ASSIGNMENT, never by concatenation.
#
# WHY THIS HELPER EXISTS, and it cost a debugging cycle to find. c(a, b) on named numeric vectors
# that share names produces DUPLICATE entries rather than overriding: v4_new_theta() already
# carries cardiac_curve, co_integral, S_MR_SVR, S_MR_CMP, eNaCmp, f_DOC, Pra_nom and K_pra, all of
# which v4h_cfg() also sets. A later `x[names(extra)] <- extra` then reaches only the FIRST match
# and the stale duplicate survives, so cardiac_curve stayed at 1 during the class-E anchor stage
# and v3_inits() returned NaN for every state. The original 43 scripts avoided this because their
# TH() assigned into a single base vector; the refactor reintroduced it. Assignment semantics are
# now enforced in one place.
.v4h_merge <- function(x, y) {
  if (is.null(y) || !length(y)) return(x)
  if (anyDuplicated(names(x))) stop('duplicate parameter names in base theta: ',
                                    paste(unique(names(x)[duplicated(names(x))]), collapse = ', '))
  known <- intersect(names(y), names(x))
  if (length(known)) x[known] <- y[known]
  new <- setdiff(names(y), names(x))
  if (length(new)) x <- c(x, y[new])
  x
}

v4h_theta_base <- function(extra = NULL) {
  x <- .v4h_merge(v4_new_theta(), v4h_diet())
  x <- .v4h_merge(x, c(eNaDelP = 1.3))
  x <- .v4h_merge(x, extra)
  x[!is.na(x)]
}
v4h_theta <- function(H, extra = NULL) {
  x <- .v4h_merge(v4_new_theta(), v4h_diet())
  x <- .v4h_merge(x, H$cfg)
  x <- .v4h_merge(x, extra)
  x[!is.na(x)]
}

v4h_pars <- function(H, extra = NULL, bg = 'ACD', anchor = NULL)
  v3_parameters(overrides = v4h_theta(H, extra), mode = 'coupled', background = bg,
                anchor = if (is.null(anchor)) FALSE else anchor)

v4h_pars_base <- function(extra = NULL, bg = 'none', anchor = NULL)
  v3_parameters(overrides = v4h_theta_base(extra), mode = 'coupled', background = bg,
                anchor = if (is.null(anchor)) FALSE else anchor)

v4h_ss <- function(H, p, y, days = 450, rtol = V4H_RTOL_WORK) {
  out <- v3_solve(v4h_model(), p, y, et(c(0, (days - 1) * 1440, days * 1440)),
                  rtol = rtol, method = V4H_METHOD)
  list(state = unlist(out[nrow(out), v4h_states()]), last = out[nrow(out), ], out = out)
}

# Continuation: walk from p0 to p in steps so a stiff phenotype converges.
v4h_cont <- function(H, p, p0, y, steps = 3, settle = 250, days = 700) {
  for (s in seq_len(steps)/(steps + 1)) y <- v4h_ss(H, p0 + s*(p - p0), y, days = settle)$state
  v4h_ss(H, p, y, days = days)
}

# The class-E anchors that must be solved before the corrections can be used, computed from a
# drug-free, correction-free reference run. Replaces the SEL block copied into 32 scripts.
v4h_anchors <- function(H) {
  if (!is.null(.v4h_cache$sel)) return(.v4h_cache$sel)
  # BASE theta only - see the note on v4h_theta_base() above.
  a0 <- v3_anchor(v4h_model(),
                  overrides = v4h_theta_base(c(ePD = 0, ktrans_form = 0, ePump = 0,
                                               ccd_flow_coupling = 0)))
  p0 <- v4h_pars_base(c(ePD = 0, ePump = 0, ccd_flow_coupling = 0, eNaDelP = 0),
                      bg = 'none', anchor = a0)
  s0 <- v4h_ss(H, p0, v3_inits(p0))
  sel <- c(J_ENaC_ref = s0$last$Na_in_CD - s0$last$Na_out_CD,
           ccd_flow_mult = (s0$last$water_in_DCT*1000*(1 - p0[['CCD_water_reabs_fraction']])) /
                           (s0$last$water_out_CD*1000),
           norm_Na_reabsorption_MCD_coupled = (s0$last$Na_in_CD - s0$last$Na_out_CD) *
                           s0$last$number_of_functional_nephrons)
  .v4h_cache$sel <- list(sel = sel, a0 = a0, p0 = p0, KI_MR_src = p0[['KI_MR']])
  .v4h_cache$sel
}

# Build one patient's drug-free baseline.
#   extra     per-patient overrides (phenotype axes, exposure, drug parameters)
#   PR        starting pre-afferent resistance multiplier
#   PP_target this patient's own baseline pulse pressure (audit M5: a single scalar for every
#             patient gave the virtual population zero pulse-pressure variance, which suppressed
#             exactly the axis [V4-15] acts on). Defaults to the reference.
#   iters     pre-afferent solve iterations; >1 drives baseline SBP onto SBP_target
#   SBP_target NA leaves the patient's own baseline SBP wherever PR puts it
# BASELINE REPRODUCIBILITY. The original build() accepted any baseline within 0.8 mmHg of the
# 147.6 target, so the converged baseline - and therefore every drug effect computed from it -
# depended on the iteration path. Measured consequence: the same spironolactone comparison is
# recorded as -11.23 in final_fit.R and -11.86 in validate_multitrial.R, and the harness landed on
# -12.05 from a third path, all three legitimate under the old tolerance. tol is therefore 0.01
# mmHg here, which makes the baseline effectively unique and the reported effects reproducible.
# A secant update on log(PR) replaces the fixed 3.5% damped step so the tighter tolerance still
# converges in a handful of iterations.
v4h_build <- function(H, extra = NULL, PR = V4H_PREAFF_0, PP_target = V4H_PP_TARGET,
                      iters = 30, SBP_target = V4H_SBP_TARGET, tol = 0.01) {
  A <- v4h_anchors(H)
  base <- c(A$sel, v4h_pheno())
  cc   <- H$cfg[['cardiac_curve']]
  AN   <- NULL
  prev_lPR <- NA_real_; prev_err <- NA_real_

  for (it in seq_len(iters)) {
    # Stage 1: conduit heart, to supply the Frank-Starling anchors.
    ex0 <- .v4h_merge(.v4h_merge(base, extra),
                      c(preaff_resistance_multiplier = PR, cardiac_curve = 0))
    p0c <- v4h_pars(H, ex0, anchor = A$a0)
    # Continuation start: normal aldosterone AND normal pre-afferent resistance, matching the
    # original build(), so the walk goes from a non-hypertensive state to the rHTN phenotype.
    pz  <- v4h_pars(H, ex0[setdiff(names(ex0), c('aldo_autonomy',
                                                 'preaff_resistance_multiplier'))],
                    anchor = A$a0)
    b <- tryCatch(v4h_cont(H, p0c, pz, v3_inits(p0c)), error = function(e) NULL)
    if (is.null(b) || !is.finite(b$last$blood_volume_L)) return(NULL)

    if (cc > 0.5) {
      AN <- v4_cardiac_anchor(b$last, p0c)
      if (anyNA(AN)) return(NULL)
    }
    # Stage 2: the configuration of use, with class-E anchors solved.
    ex <- .v4h_merge(.v4h_merge(base, extra), c(preaff_resistance_multiplier = PR))
    ex <- .v4h_merge(ex, AN)
    p  <- v4h_pars(H, ex, anchor = A$a0)
    p[['CO_error_bias']]      <- b$last$CO_error
    p[['arterial_compliance']] <- v4_compliance(b$last, p, PP_target)
    b <- tryCatch(v4h_ss(H, p, b$state, days = 400), error = function(e) NULL)
    if (is.null(b) || !is.finite(b$last$SBP)) return(NULL)

    err <- SBP_target - b$last$SBP
    if (is.na(SBP_target) || abs(err) < tol) break
    lPR <- log(PR)
    if (is.finite(prev_err) && abs(err - prev_err) > 1e-12 && abs(lPR - prev_lPR) > 1e-12) {
      # secant on log(PR): lPR_new = lPR - err*(lPR - prev_lPR)/(err - prev_err)
      step <- -err * (lPR - prev_lPR) / (err - prev_err)
      step <- sign(step) * min(abs(step), 0.35)   # trust region
      new_lPR <- lPR + step
    } else {
      new_lPR <- lPR + log1p(0.035 * err)
    }
    prev_lPR <- lPR; prev_err <- err
    PR <- max(1, exp(new_lPR))
    if (it == iters) return(NULL)   # did not converge: fail loudly rather than return a near miss
  }
  list(p = p, b = b, PR = PR, AN = AN, PP_target = PP_target,
       iters_used = it, SBP_err = b$last$SBP - SBP_target)
}

# Baxdrostat IC50 expressed from the model's own 1 mg steady-state concentration, so the phase-1
# anchoring is dose-scale invariant. One definition, replacing the copy in every drug script.
v4h_bax_pd <- function(H, B) {
  ev <- v3_regimen('bax', data.frame(day = 0, dose = 1), 10) |>
        et(time = seq(0, 10*1440, by = 1440))
  y <- B$b$state; y[grep('^cum_', names(y))] <- 0
  o <- v3_solve(v4h_model(), B$p, y, ev, rtol = V4H_RTOL_WORK, method = V4H_METHOD)
  c(Imax_bax = V4H_IMAX_BAX, IC50_bax = V4H_DOSE_EQ * o[nrow(o), ]$C_bx)
}

# Run one treatment arm from a built baseline. Returns change from that patient's own baseline.
# NOTE ON THE ESTIMAND. There is no placebo arm anywhere in this project by design: the comparison
# of interest is spironolactone versus baxdrostat, which is a head-to-head contrast between two
# active arms and needs no placebo correction. Where a single arm is scored against a published
# placebo-corrected trial effect, the declared assumption is that the trial's placebo-arm drift is
# non-pharmacological; that assumption is stated, not tested, and is recorded here so it cannot be
# lost (audit M1).
v4h_arm <- function(H, B, drug, schedule, days, extra = NULL, rtol = V4H_RTOL_WORK) {
  p <- B$p
  if (!is.null(extra)) p[names(extra)] <- extra
  ev <- v3_regimen(drug, schedule, days) |> et(time = seq(0, days*1440, by = 1440))
  y <- B$b$state; y[grep('^cum_', names(y))] <- 0
  o <- tryCatch(v3_solve(v4h_model(), p, y, ev, rtol = rtol, method = V4H_METHOD),
                error = function(e) NULL)
  if (is.null(o) || !is.finite(o[nrow(o), ]$SBP)) return(NULL)
  L <- B$b$last; e <- o[nrow(o), ]
  list(dSBP = e$SBP - L$SBP, dDBP = e$DBP - L$DBP,
       dMAP = e$mean_arterial_pressure_MAP - L$mean_arterial_pressure_MAP,
       dK   = e$plasma_K_mmol - L$plasma_K_mmol,
       dAldo = e$aldosterone_pmol_L - L$aldosterone_pmol_L,
       K = e$plasma_K_mmol, SBP = e$SBP, out = o)
}

V4H_SCHED <- list(spiro_25    = list(drug = 'spiro', sched = data.frame(day = 0, dose = 25)),
                  spiro_25_50 = list(drug = 'spiro', sched = data.frame(day = c(0, 42),
                                                                        dose = c(25, 50))),
                  bax_1       = list(drug = 'bax',   sched = data.frame(day = 0, dose = 1)),
                  bax_2       = list(drug = 'bax',   sched = data.frame(day = 0, dose = 2)))

v4h_arm_named <- function(H, B, name, days, extra = NULL, rtol = V4H_RTOL_WORK) {
  s <- V4H_SCHED[[name]]
  if (is.null(s)) stop('unknown regimen: ', name)
  v4h_arm(H, B, s$drug, s$sched, days, extra = extra, rtol = rtol)
}

cat('harness_v4 loaded | config', V4H_CONFIG_VERSION, '\n')
