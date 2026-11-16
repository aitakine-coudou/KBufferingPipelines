# Full Reviewer 1/2 revision analysis pipeline

This package implements the additional analyses requested in the current thread.

It does **not** run new Optuna optimization. It uses the old Optuna DB ensembles and filters/summarizes them using thresholds generated from the new K-pump ATF data.

## Important design choice

The experimental feature extraction is preserved from the uploaded `astro_atf_analysis_improved_threshold.ipynb` logic. The wrapper `scripts/run_original_atf_thresholds.py` imports the original notebook logic and only sets local paths. It does not redefine the plateau-slope/rise/decay feature extraction.

## Main scripts

- `scripts/atf_original_logic.py` — extracted original ATF notebook logic, with import-time I/O disabled.
- `scripts/model_core_original.py` — extracted original model/classifier notebook logic.
- `scripts/run_original_atf_thresholds.py` — runs the original ATF feature extraction and threshold generation.
- `scripts/reviewer1_full_model_analysis.py` — screens old DB ensembles, computes fit metrics, slope/overshoot diagnostics, mechanistic scores, Ko classes, and dynamical tables.
- `scripts/postprocess_clustering_reviewer_maps.py` — cluster postprocessing and reviewer mapping; the included run was also completed manually with the same code path because the session timeout interrupted the longer script.
- `run_all_full_revision_pipeline.sh` — a runnable recipe.

## Main outputs

Experimental outputs:

- `outputs/01_experimental_original_logic/ipatch_r_features_by_sweep_improved.csv`
- `outputs/01_experimental_original_logic/threshold_for_good_enough_fits_all_conditions.csv`
- `outputs/01_experimental_original_logic/experimental_plateau_slope_by_condition.csv`
- `outputs/01_experimental_original_logic/experimental_plateau_slope_by_region_condition_sweep.csv`
- `outputs/01_experimental_original_logic/experimental_dataset_ledger.csv`

Model outputs:

- `outputs/02_model_reviewer_full/tables/fit_performance_by_trial.csv`
- `outputs/02_model_reviewer_full/tables/model_slope_overshoot_fit_metrics.csv`
- `outputs/02_model_reviewer_full/tables/accepted_mechanistic_scores_with_phenotypes.csv`
- `outputs/02_model_reviewer_full/tables/Ko_compensation_classes_by_trial_with_clusters.csv`
- `outputs/02_model_reviewer_full/tables/cluster_validation_metrics.csv`
- `outputs/02_model_reviewer_full/tables/cluster_assignments.csv`
- `outputs/02_model_reviewer_full/tables/local_jacobian_eigenmodes.csv`
- `outputs/02_model_reviewer_full/tables/phase_equilibria_and_eigenmodes.csv`
- `outputs/02_model_reviewer_full/tables/frozen_gate_comparison_outcomes.csv`

Reviewer-facing outputs:

- `outputs/02_model_reviewer_full/remark_to_figure_table.csv`
- `outputs/02_model_reviewer_full/manuscript_rewording_blocks.md`
- `outputs/02_model_reviewer_full/figures/*.png`

## Run included in this package

- Experimental ATF feature rows: 222 from 37 ATF files.
- Old model configurations simulated: top 20 non-penalty trials per DB, 360 total attempted rows.
- Accepted by min/max threshold at 70% feature pass: 159.
- Clustering performed in original parameter space, effective parameter space, and mechanistic-score space.
- UMAP was not available in this environment, so the scripts used PCA visualization and cluster validation in the original high-dimensional spaces. The scripts support UMAP if `umap-learn` is installed.

## How to run over all old DB data

Set `TOP_N=0` to load all non-penalty trials from each DB. This can be computationally heavy.

```bash
TOP_N=0 SIM_DT_MS=100 bash run_all_full_revision_pipeline.sh \
  /path/to/old/data \
  /path/to/K+\ Pumps\ Data
```

For a runtime-bounded but larger run:

```bash
TOP_N=100 SIM_DT_MS=100 bash run_all_full_revision_pipeline.sh \
  /path/to/old/data \
  /path/to/K+\ Pumps\ Data
```
