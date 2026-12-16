# Runs the whole pipeline in order, from the pharmacokinetic fit to the published tables and figures. Run from the repository root:
#     Rscript --vanilla run_all.R            everything (about 9 to 10 hours on 8 cores)
#     Rscript --vanilla run_all.R build      model building and calibration only (steps 1 to 4, about 15 minutes)
# A step that has already finished is skipped (a marker file is written under runs/_done), so an interrupted run can be restarted.
# Every script can also be run by hand with the command printed here; the order below is the order that matters.
args <- commandArgs(TRUE); ONLY <- if (length(args)) args[1] else "all"
RS <- file.path(R.home("bin"), "Rscript"); dir.create("runs/_done", recursive = TRUE, showWarnings = FALSE); dir.create("logs", showWarnings = FALSE)
Sys.setenv(RHTN_ROOT = normalizePath(".", winslash = "/"))
step <- function(id, script, sargs = character(), env = character()) {
  mark <- file.path("runs/_done", id); if (file.exists(mark)) { cat(sprintf("[skip] %s\n", id)); return(invisible()) }
  cat(sprintf("[%s] %s: Rscript --vanilla %s %s %s\n", format(Sys.time(), "%H:%M:%S"), id, script, paste(sargs, collapse = " "), if (length(env)) paste0("(", paste(env, collapse = " "), ")") else "")); flush.console()
  # environment variables are set in this process and inherited by the step (system2's own env argument is not portable to Windows)
  kv <- strsplit(env, "=", fixed = TRUE); for (e in kv) do.call(Sys.setenv, setNames(list(e[2]), e[1])); on.exit(for (e in kv) Sys.unsetenv(e[1]), add = TRUE)
  t0 <- Sys.time(); st <- system2(RS, c("--vanilla", script, sargs), stdout = file.path("logs", paste0(id, ".log")), stderr = file.path("logs", paste0(id, ".log")))
  if (st != 0) stop(sprintf("step %s failed (status %s); see logs/%s.log", id, st, id))
  writeLines(format(round(difftime(Sys.time(), t0, units = "secs"))), mark) }
P <- function(x) file.path("scripts/r_qsp_v4", x)
ptr <- function(tag) jsonlite::fromJSON(sprintf("reports/r_qsp_v4/%s_pointer.json", tag))$run

# ---- 1. pharmacokinetics and the reference person ---------------------------------------------------------------------
step("01_pk_fit", "scripts/r_qsp_v1/pk_fit.R")
step("02_reference_anchor", "scripts/r_qsp_v3/m1_tests.R")                 # writes parameters/r_qsp_v3/anchor_v3.json
# ---- 2. disease model (no study drug) --------------------------------------------------------------------------------
step("03_identify_disease_model", P("v50_identify.R"), c("16", "split"))
step("04_vasopressin_volume_gain", P("v50_sodium.R"))
step("05_test_baseline", P("v50_baseline_test.R")); step("06_test_amiloride", P("v50_amiloride_test.R"))
# ---- 3. drug modules ---------------------------------------------------------------------------------------------------
step("07_canrenone_refit", P("v60_pk_canrenone_refit.R"))
step("08_bax_phase1_first", P("v60_bax_phase1.R"))
step("09_exposure_check", P("v60_exposure_check.R")); step("10_direction_check_6", P("v70_direction_check.R"))
# ---- 4. calibration (potassium only), then the phase 1 re-fit at the calibrated share, then calibration at that IC50 --------
step("11_calibrate_first", P("v80_calibrate.R"))
step("12_bax_phase1_refit", P("v80_bax_phase1.R"))
IC50 <- format(jsonlite::fromJSON(file.path(ptr("v80_bax_phase1"), "bax_pd.json"))$IC50_bax, digits = 15)
step("13_calibrate_final", P("v80_calibrate.R"), IC50)
step("14_bax_phase1_confirm", P("v80_bax_phase1.R"))
step("15_drugfree_tests", P("v80_drugfree_tests.R")); step("16_direction_check_8", P("v80_direction_check.R"))
if (ONLY == "build") quit(save = "no")
# ---- 5. validation population and held-out validation ---------------------------------------------------------------------
for (k in 1:4) step(sprintf("17_validation_pool_chunk%d", k), P("v80_pool.R"), c("300", "6", paste0("chunk", k)), sprintf("V80_SEED=%d", 20261112L + 1000L*k))
step("18_validation_pool_merge", P("v80_pool_merge.R"))
step("19_validate", P("v80_validate.R"), "merged"); step("20_validate_renin", P("v80_validate.R"), c("merged", "renin")); step("21_validate_noegfr", P("v80_validate.R"), c("merged", "noegfr"))
step("22_renin_slope", P("v80_renin_slope.R"), "merged"); step("23_bax_markers", P("v80_bax_markers.R")); step("24_subgroup_checks", P("v80_subgroup_checks.R"))
step("25_potassium_error_shape", P("v80_k_error_shape_test.R"))
for (r in c("1", "1.25", "2", "3")) step(paste0("26_sens_rise_", r), P("v80_sens_rise.R"), IC50, paste0("V80_RISE=", r))
# ---- 6. trial simulation ---------------------------------------------------------------------------------------------------
for (k in 1:16) step(sprintf("27_simulation_pool_c%02d", k), P("v90_pool.R"), c("250", "8", paste0("c", k)), sprintf("V80_SEED=%d", 20270000L + 1000L*k))
step("28_analysis", P("v90_analysis.R"), "full")
step("29_correlations", P("v90_correlations.R"))
step("29b_baseline_tables", P("baseline_tables.R"))                      # Supplementary Table S10
step("29c_renin_coverage", P("renin_coverage.R"))                        # renin within the PATHWAY-2 range: Results, Supplementary Table S8.3
# ---- 7. identifiability, sensitivity, uncertainty, robustness ---------------------------------------------------------------
step("30_identifiability_local", P("v90_ident_local.R"), "8")
step("31_global_uncertainty", P("v90_global_uncert.R"), "8")
step("31b_uncertainty_trajectory", P("v90_uncert_trajectory.R"), "8")     # Figure 2: the 300 saved parameter sets at weeks 4 to 12
ROB <- list(base = character(), adx25 = "V90_ADX=-25", adx45 = "V90_ADX=-45", fbb02 = "V90_FBB=0.2", fbb06 = "V90_FBB=0.6", half6 = "V90_HALF=6", half24 = "V90_HALF=24",
            rise125 = "V90_RISE=1.25", rise2 = "V90_RISE=2", rise3 = "V90_RISE=3")
for (nm in names(ROB)) step(paste0("32_robust_", nm), P("v90_robust.R"), IC50, c(ROB[[nm]], paste0("V90_LABEL=", nm)))
# ---- 8. figures ---------------------------------------------------------------------------------------------------------------
step("34_figures_journal", P("figures_ehjcvp.R"))                       # Figures 2 to 6 as published (journal format)
cat("pipeline complete\n")
