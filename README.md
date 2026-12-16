# Spironolactone and baxdrostat in resistant hypertension: QSP model and trial simulation

Code for a quantitative systems pharmacology model of blood pressure, sodium, potassium and the renin-angiotensin-aldosterone
system in resistant hypertension, and for a simulated comparison of spironolactone with baxdrostat. The kidney and circulation
equations are those of Hallow and Gebremichael (2017); the potassium balance is that of Maddah and Hallow (2022). Model
configuration 8.0.

This repository holds code and the small input tables the code reads. It holds no results: every result is produced by running
the scripts.

## System requirements

| Item | Version used | Note |
|---|---|---|
| R | 4.6.1 (Windows 11, x64) | `Rscript` must be on the path |
| rxode2 | 5.1.6 | needs a C compiler: Rtools 4.5 or later on Windows, the usual toolchain on Linux or macOS |
| jsonlite | 2.0.0 | |
| ggplot2, patchwork | 4.0.3, 1.3.2 | figures only |
| parallel | with R | the population scripts start 6 or 8 worker processes |

Hardware: 8 physical cores and 16 GB of free memory are enough. No GPU is used. The whole pipeline takes about 9 to 10 hours
on an 8-core laptop; model building and calibration alone take about 15 minutes.

Install the packages once:

```r
install.packages(c("rxode2", "jsonlite", "ggplot2", "patchwork"))
```

## Before the first run: two files from Maddah and Hallow (2022)

The potassium part of the model is built on the published code of Maddah and Hallow (2022). That code is not redistributed in
this repository. Download it from the article:

Maddah E, Hallow KM. A quantitative systems pharmacology model of plasma potassium regulation by the kidney and aldosterone.
J Pharmacokinet Pharmacodyn 2022;49:471-486. https://doi.org/10.1007/s10928-022-09815-x

1. Open the article link and go to the section "Supplementary Information".
2. Download the electronic supplementary material (a ZIP file with the authors' R code) and extract it.
3. Copy the two files below, unchanged, into the folder `sources/maddah2022/original/` of this repository.

| File | Read by | When it is needed |
|---|---|---|
| `calcNomParams.R` | `model/r_qsp_v3/parameters_v3.R` | Every step from step 1 (`m1_tests.R`) onwards: the parameter values of the potassium model |
| `modelfile_pktransit.R` | `scripts/r_qsp_v3/m1_tests.R` | Step 1: the coupled model is checked against the authors' own model |

Add the files once, before the first command (`Rscript --vanilla run_all.R` or `Rscript --vanilla run_all.R build`). Without them
the pipeline stops at step `02_reference_anchor` (`m1_tests.R`). No other file of the supplement is needed.

To confirm that your copies are the version used for the paper, compare their SHA-256 checksums (Windows:
`certutil -hashfile calcNomParams.R SHA256`; Linux: `sha256sum`; macOS: `shasum -a 256`):

| File | SHA-256 (Unix line endings) |
|---|---|
| `calcNomParams.R` | `c93e881d505d8e1655ed13297538ca92934bfaab9eecb050d771cb37c61f67c0` |
| `modelfile_pktransit.R` | `34b95725fce3893a544f12ac0b3c0bdb464f4920763c17806308faa0c84766c3` |

A copy saved with Windows line endings gives a different checksum, although R reads both forms identically. Every run also
records the MD5 checksum of each input file in `execution.json` inside its run folder.

## How to run

From the repository root:

```
Rscript --vanilla run_all.R          # everything
Rscript --vanilla run_all.R build    # model building and calibration only (steps 1 to 4 below)
```

`run_all.R` runs every script in the order below, writes one log per step to `logs/`, and skips steps that have already finished,
so an interrupted run can be restarted with the same command. All scripts must be started from the repository root.

Outputs go to `runs/` (one folder per run, named by time and step) and `reports/r_qsp_v4/` (a small pointer file per step that
names its latest run, and the figures). Later steps find earlier results through these pointer files, so the order matters.

## Order of the scripts

| Step | Script (in `scripts/r_qsp_v4/` unless a folder is given) | Arguments | What it does |
|---|---|---|---|
| 1 | `scripts/r_qsp_v1/pk_fit.R` | | Pharmacokinetics of spironolactone, canrenone, the two thiomethyl metabolites and baxdrostat |
| 1 | `scripts/r_qsp_v3/m1_tests.R` | | Builds the coupled model, checks it against the two source models, writes the reference person |
| 2 | `v50_identify.R` | `16 split` | Disease model: eight values from eight observations without a study drug |
| 2 | `v50_sodium.R` | | Volume drive to vasopressin |
| 2 | `v50_baseline_test.R`, `v50_amiloride_test.R` | | Tests of the disease model on data not used to set it |
| 3 | `v60_pk_canrenone_refit.R` | | Canrenone kernel re-fitted to the day-1 profile |
| 3 | `v60_bax_phase1.R` | | Baxdrostat action on aldosterone synthesis, phase 1 day 1 |
| 3 | `v60_exposure_check.R`, `v70_direction_check.R` | | Exposure checks; direction of change of every marker |
| 4 | `v80_calibrate.R` | | Calibration to potassium: non-aldosterone share (baxdrostat) and spironolactone potency |
| 4 | `v80_bax_phase1.R` | | Phase 1 re-fit at the calibrated share; gives the IC50 |
| 4 | `v80_calibrate.R` | that IC50 | Final calibration; writes configuration 8.0 |
| 4 | `v80_bax_phase1.R`, `v80_drugfree_tests.R`, `v80_direction_check.R` | | Confirmation and repeat of the tests at configuration 8.0 |
| 5 | `v80_pool.R` | `300 6 chunk1` to `chunk4`, with `V80_SEED` = 20261112 + 1000 x chunk | Validation population, four chunks |
| 5 | `v80_pool_merge.R` | | Merges the four chunks |
| 5 | `v80_validate.R` | `merged`; `merged renin`; `merged noegfr` | Model against the held-out trials; two alternative matchings |
| 5 | `v80_renin_slope.R` | `merged` | Response against baseline renin, aldosterone and their ratio |
| 5 | `v80_bax_markers.R`, `v80_subgroup_checks.R`, `v80_k_error_shape_test.R` | | Marker, subgroup and potassium-reading checks |
| 5 | `v80_sens_rise.R` | the IC50, with `V80_RISE` = 1, 1.25, 2, 3 | Sensitivity of the pivotal baxdrostat assumption |
| 6 | `v90_pool.R` | `250 8 c1` to `c16`, with `V80_SEED` = 20270000 + 1000 x chunk | Trial-simulation population, sixteen chunks, six arms each |
| 6 | `v90_analysis.R` | `full` | Main analysis: three populations, dose strategies, subgroups, sample size |
| 6 | `v90_correlations.R` | | Baseline correlations and the re-weighted sensitivity analysis |
| 6 | `baseline_tables.R` | | Baseline characteristics of the three virtual populations (Supplementary Table S10) |
| 6 | `renin_coverage.R` | | Patients with renin within the range reported in PATHWAY-2 (Supplementary Table S8.3) |
| 7 | `v90_ident_local.R` | `8` | Identifiability and local sensitivity |
| 7 | `v90_global_uncert.R` | `8` | Global sensitivity and uncertainty |
| 7 | `v90_uncert_trajectory.R` | `8` | Uncertainty of the trajectory: the 300 saved parameter sets again, weeks 4 to 12 (Figure 2) |
| 7 | `v90_robust.R` | the IC50, with `V90_LABEL` and one of `V90_ADX`, `V90_FBB`, `V90_HALF`, `V90_RISE` | Ten structural alternatives, each fully re-fitted |
| 8 | `figures_ehjcvp.R` | | Figures 2 to 6 as published, in `reports/r_qsp_v4/figures_ehjcvp/` |

The exact command and environment variables of every step are in `run_all.R`.

## Where each result of the article is produced

Each step writes its tables to its own run folder under `runs/`; the pointer file `reports/r_qsp_v4/<step>_pointer.json` names
that folder. The two table scripts write to `reports/r_qsp_v4/tables/` and the figure script to `reports/r_qsp_v4/figures_ehjcvp/`.

| Result | Script (output file) |
|---|---|
| Table 1, held out validation; Supplementary Tables S4 and S6 | `v80_validate.R merged` (`summary.json`); alternative matchings `merged renin`, `merged noegfr` |
| Table 2, changes at week 12 in the combined population; Supplementary Table S9.1 | `v90_analysis.R full` (`1_transport_dose.csv`) |
| Figure 1, model diagram | drawing only, no data |
| Figure 2, trajectories with 95% uncertainty intervals | `v90_uncert_trajectory.R`, then `figures_ehjcvp.R` |
| Figures 3 to 6, dose strategies, subgroups, forest plot, trial size | `figures_ehjcvp.R`, from `v90_analysis.R full` and `v90_global_uncert.R` |
| Supplementary Table S1, parameters | `model/r_qsp_v4/config_v80.R`, with values set by `v50_identify.R`, `v80_calibrate.R` and `v80_bax_phase1.R` |
| Supplementary Table S2, equations | `model/r_qsp_v3/model_v3.R`, `model/r_qsp_v4/structure_v4.R` |
| Supplementary Table S3, assumption D4 (range 1.25 to 3.0) | `v80_sens_rise.R` |
| Supplementary Table S5.1, response against baseline renin, aldosterone and their ratio | `v80_renin_slope.R merged` |
| Supplementary Tables S5.2 and S5.4, subgroup contrasts and baxdrostat markers | `v80_subgroup_checks.R`, `v80_bax_markers.R` (printed to the log) |
| Supplementary Table S5.3, markers on spironolactone 25 mg | `v80_calibrate.R` (`summary.json`, ASPIRANT-matched patient) |
| Supplementary Table S5.5, drug free tests | `v50_baseline_test.R`, `v50_amiloride_test.R`, `v80_drugfree_tests.R` |
| Supplementary Table S5.6, pharmacokinetic checks | `pk_fit.R`, `v60_pk_canrenone_refit.R`, `v60_exposure_check.R`, `v80_bax_phase1.R` |
| Supplementary Table S5.7, direction of change of each marker | `v80_direction_check.R` |
| Supplementary Tables S7.1 and S7.2, identifiability and local sensitivity | `v90_ident_local.R` |
| Supplementary Tables S7.3 and S7.4, global sensitivity and uncertainty | `v90_global_uncert.R` |
| Supplementary Table S8.1, ten structural alternatives | `v90_robust.R` (one run per alternative) |
| Supplementary Table S8.2, re-weighted population | `v90_correlations.R` |
| Supplementary Table S8.3, renin within the PATHWAY-2 range | `renin_coverage.R` (`renin_coverage.csv`) |
| Supplementary Tables S9.2 to S9.5, dose strategies, subgroups, trial size | `v90_analysis.R full` (`4_5_titration_benefit_risk.csv`, `6_headline_contrasts.csv`, `6_subgroups.csv`, `7_sample_size.csv`) |
| Supplementary Table S10, baseline characteristics | `baseline_tables.R` (`baseline_virtual_populations.csv`) |

## Layout

| Folder | Content |
|---|---|
| `sources/` | Hallow and Gebremichael's renal model files (included, GPLv3) and the folder for the two Maddah and Hallow files (downloaded by the user, see above) |
| `model/r_qsp_v3/` | The coupled model (equations and parameters) |
| `model/r_qsp_v4/` | Structural additions, configurations 4.2 to 9.0, disease model, population layer, sensitivity code |
| `model/r_qsp_v4/obs/`, `parameters/r_qsp_v1/`, `Evidence/` | Published summary values the scripts read (no patient-level data) |
| `scripts/` | The pipeline scripts listed above |

## Reproducibility

Random seeds are fixed in the scripts and in `run_all.R`; each virtual patient has its own seed, so results do not depend on the
number of worker processes. Run folders carry the time of the run in their name, so folder names differ between runs while the
numbers do not.

This copy of the code was checked on 13 November 2026 (Windows 11, R 4.6.1, rxode2 5.1.6, 8 cores): `run_all.R` was run from
start to finish in a folder containing only the files of this repository (with the two Maddah and Hallow files in place), and every output table was compared, value by value,
with the results reported in the manuscript. All pharmacokinetic, disease-model and calibration values, both virtual populations
(every patient and every regimen), the validation, the trial simulation, the subgroup, sample-size, identifiability, sensitivity,
uncertainty and robustness tables were identical. Two diagnostic numbers that enter no result differed in the seventh significant
digit (the effective half-life in the exposure check and the final objective value of the canrenone re-fit).

On 16 December 2026 the two scripts added for the published figures (`v90_uncert_trajectory.R` and `figures_ehjcvp.R`) were
run in this copy on the results of that run: all 300 parameter sets completed, the uncertainty intervals of the trajectory were
identical to those behind the published Figure 2, and Figures 2 to 6 were identical, pixel by pixel, to the submitted figure files.
The two table scripts (`baseline_tables.R`, `renin_coverage.R`) gave files identical, byte by byte, to those behind Supplementary
Tables S10 and S8.3.

Three values in the configuration files (`model/r_qsp_v4/config_v42.R` to `config_v45.R`) were set during earlier model versions
and are kept as fixed constants here: the gain of whole-body autoregulation (0.397) and two exponents of the potassium excretion
law. The scripts of those earlier versions are not part of this repository.

## Third-party code

- `sources/brick_h1/author_text_snapshot/`: three R files of the renal model of Hallow and Gebremichael (2017;
  https://doi.org/10.1002/psp4.12178), from the authors' repository https://github.com/hallowkm/RenalModel (commit 4631cef).
  They are included unchanged under the GNU General Public License version 3, whose text is in `license.txt` in the same
  folder. Copyright remains with the authors.
- `sources/maddah2022/original/`: holds only a short note in this repository. The two files of Maddah and Hallow (2022) are
  downloaded from the article, as described under "Before the first run". Copyright remains with the authors and the publisher.

## Licence

The code of this repository is released under the GNU General Public License, version 3 (file `LICENSE`). The files of Hallow
and Gebremichael in `sources/brick_h1/` remain under their own GPLv3 licence. The software is provided without any warranty.

## Citation

If you use this code, please cite the article (details will be added on publication) and the two source models: Hallow KM,
Gebremichael Y. CPT Pharmacometrics Syst Pharmacol 2017;6:383-392; Maddah E, Hallow KM. J Pharmacokinet Pharmacodyn
2022;49:471-486.
