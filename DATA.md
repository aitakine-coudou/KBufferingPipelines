# Data held outside this repository

The analysis code, configurations, tests, figures and report documents of all
three pipelines are committed here, and so is the raw experimental data that the
modelling rests on. What remains outside is the population cohort's raw
recordings and a handful of bulk numerical dumps the pipelines regenerate. This
file catalogues each one so a package can be made whole again.

## Raw data that *is* committed

Despite the size policy below, the experimental basis of the modelling is
committed in full. It is Pipeline 1's data and lives at
`pipeline1_operator_validation/data/`; Pipeline 3 reads the same two directories
through a symlink rather than a second copy:

| Data | Files | Size | What it is |
|---|---|---|---|
| `1_Initial_xp_fit/*.db` | 18 | 611 MB | The 18 Optuna SQLite databases of simulated fits, at 50–175 nA for CONTROL, MFA and BARIUM. |
| `1_Initial_xp_fit/*_TRACES.csv` | 3 | — | Trace exports accompanying those studies. |
| `1_Initial_xp_fit/*_BEST_FIT_PARAM.csv` | 3 | — | Best-fit parameters per condition. |
| `2_K+ Pumps Data/*.atf` | 37 | 508 MB | Raw K-pump ATF electrophysiology recordings — the reviewer-facing experimental dataset. |

`INPUTS_NOT_INCLUDED.md` in that package describes these as not shipped at the
time; they are here now, and
`pipeline1_operator_validation/README.md` lists the config keys to point at them.

Five files exceed GitHub's 50 MB advisory threshold (three Optuna databases at
~75 MB, two ATF recordings at ~59 MB). None approaches the 100 MB hard limit, so
no Git LFS is needed; expect a size warning on clone or push.

## Inclusion policy

A file is kept out of git when it meets any of these rules **and** is not raw
experimental input:

| Rule | Threshold |
|---|---|
| Any single file, whatever its type | ≥ 50 MB |
| Bulk tabular or binary data — `.csv .csv.gz .npz .npy .pkl .parquet .h5 .jsonl .sqlite .db .atf .tif` | ≥ 10 MB |
| Whole trees of raw input or regenerable run output | see below |

Report PDFs are kept at any size, since they are the deliverables. Raw
experimental recordings are kept regardless of size, as above. Build caches and
editor droppings (`__pycache__`, `.venv*`, `.pytest_cache`, `tectonic-cache`,
`.DS_Store`, LaTeX `.aux/.fls/.fmt/.fdb_latexmk`) were dropped without
cataloguing, as they carry no information.

## Trees omitted wholesale

| Tree | Size | Why | How to restore |
|---|---|---|---|
| Pipeline 2 `Kabeer_data/` | 24 GB | Raw experimental source recordings for the population cohort. | `<ADD PUBLIC DRIVE LINK>` |
| Pipeline 2 `Kabeer_data_essential/` | 11 GB | Curated subset of the same raw recordings. | `<ADD PUBLIC DRIVE LINK>` |
| Pipeline 2 `analysis/runs/` | 17 GB | Per-run pipeline output. Regenerable. | `analysis/run_full_dataset.sh` |
| Pipeline 2 `context/` | 74 MB | Thesis manuscript context, not pipeline material. | Thesis sources |

The population cohort's raw recordings are the one experimental dataset still
outside the repository — at 35 GB they are too large for git on any policy.

## Files catalogued individually

26 files, 1097 MB. All are bulk numerical output or
LaTeX source bundles, not primary data. Paths are repository-relative: drop a
file back at its listed path and the surrounding package is complete. `sha256`
verifies a restored copy; `data_manifest.csv` carries the full 64-character
digests plus the rule that excluded each file.

### Pipeline 2 — population analysis

12 files, 444 MB

| Size | Path | sha256 |
|---:|---|---|
| 170.0 MB | `pipeline2_population_analysis/release_r9_numerical/reference/matched/challenge_reference_uncertainty_draws.npz` | `733f6db7210467e6…` |
| 55.0 MB | `pipeline2_population_analysis/release_r9_numerical/reference/matched/reference_uncertainty_draws.npz` | `05e9a11cc26dbcd9…` |
| 44.2 MB | `pipeline2_population_analysis/release_r9_numerical/statistics/protocol/leave_one_animal_out.csv` | `e278d8c30e051f6e…` |
| 35.3 MB | `pipeline2_population_analysis/release_r9_numerical/statistics/protocol/animal_metrics.csv` | `1bdd884592801bc8…` |
| 34.0 MB | `pipeline2_population_analysis/release_r9_numerical/data/animal_protocol_metrics.csv` | `982730da2f41514a…` |
| 28.3 MB | `pipeline2_population_analysis/release_r9_numerical/sensitivities/metric_sensitivity_comparison.csv` | `a9cbea20ee2bf6f0…` |
| 16.2 MB | `pipeline2_population_analysis/release_r9_numerical/acceptance_review/statistical_review/final_r9/ALL_SCALAR_METRIC_CONTRASTS_CLASSIFIED.csv` | `f26e4ee3d42340e1…` |
| 16.2 MB | `pipeline2_population_analysis/release_r9_numerical/results/ALL_SCALAR_METRIC_CONTRASTS_CLASSIFIED.csv` | `f26e4ee3d42340e1…` |
| 13.1 MB | `pipeline2_population_analysis/release_r9_numerical/statistics/protocol/contrasts.csv` | `7d2c9ffd41625de2…` |
| 10.5 MB | `pipeline2_population_analysis/release_r9_numerical/acceptance_review/statistical_review/final_r9/PRESPECIFIED_SENSITIVITY_EFFECT_CHANGES.csv` | `9e72f38674ef9a27…` |
| 10.5 MB | `pipeline2_population_analysis/release_r9_numerical/results/PRESPECIFIED_SENSITIVITY_EFFECT_CHANGES.csv` | `9e72f38674ef9a27…` |
| 10.2 MB | `pipeline2_population_analysis/release_r9_numerical/sensitivities/sensitivity_contrasts.csv` | `c2aa39025d042893…` |

### Pipeline 3 — degeneracy model

4 files, 67 MB

| Size | Path | sha256 |
|---:|---|---|
| 27.7 MB | `pipeline3_degeneracy_model/outputs/legacy_mechanisms/legacy_fit_mechanisms_windowed.csv` | `324093696a8c36cd…` |
| 13.7 MB | `pipeline3_degeneracy_model/outputs/mechanisms/accepted_fit_mechanisms_windowed.csv` | `3fdea43ef1fccfcb…` |
| 13.1 MB | `pipeline3_degeneracy_model/outputs/reviewer_synthesis/cell_fits_pre_random_acceptance160_20260614_164228/step04_cell_fits.sqlite` | `c976060a0f7e84ce…` |
| 12.7 MB | `pipeline3_degeneracy_model/outputs/reviewer_synthesis/cell_fits_pre_random_acceptance160_20260614_164228/candidate_sweep_metrics.csv` | `48bafef91c97d53d…` |

### Result reports

10 files, 586 MB

| Size | Path | sha256 |
|---:|---|---|
| 97.8 MB | `result_reports/article_scaffold_plos/tables/reviewer2_fixed_pipeline_outputs_02_model_threshold_fixed_tables_accepted_mechanistic_scores_with_phenotypes_FIXED.csv` | `bf69093484aa0dd0…` |
| 86.8 MB | `result_reports/pipeline1_stage33/Stage33_Results_Methods_Source.zip` | `5f2e3eb58f5013f9…` |
| 81.7 MB | `result_reports/article_scaffold_plos/tables/reviewer2_threshold_pipeline_outputs_ensemble_thresholding_tables_mechanistic_window_scores_all_screened.csv` | `be57e55301ebb766…` |
| 63.4 MB | `result_reports/pipeline1_full_through_stage3391/Full_Pipeline_Results_Methods_Through_3391_Source.zip` | `4dc7e92a5177cc0b…` |
| 61.2 MB | `result_reports/pipeline1_stage3.2_integrated/astrocyte_integrated_pipeline_report_source.zip` | `7522b595b53054b8…` |
| 58.7 MB | `result_reports/article_scaffold_plos/tables/reviewer2_fixed_pipeline_outputs_smoked_02_model_threshold_fixed_tables_accepted_mechanistic_scores_with_phenotypes_FIXED.csv` | `b920d825309965a5…` |
| 58.6 MB | `result_reports/article_scaffold_plos/tables/full_revision_pipeline_outputs_02_model_reviewer_full_tables_accepted_mechanistic_scores_with_phenotypes.csv` | `fa885eef295a201f…` |
| 37.3 MB | `result_reports/k_dynamics_protocol_comparison/previous_audit/K_Recovery_Balance_Diagnostic/outputs/diagnostic_trajectories.csv.gz` | `48630bcf5161b54c…` |
| 30.5 MB | `result_reports/article_scaffold_plos/tables/reviewer2_threshold_pipeline_outputs_ensemble_thresholding_tables_accepted_mechanistic_scores_with_phenotypes.csv` | `cdb108a7b7b0d96c…` |
| 10.4 MB | `result_reports/article_scaffold_plos/tables/reviewer2_fixed_pipeline_outputs_02_model_threshold_fixed_tables_model_features_threshold_passfail_FIXED.csv` | `c871a47750f2c751…` |

