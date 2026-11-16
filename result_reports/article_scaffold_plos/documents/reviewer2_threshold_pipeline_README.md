# Reviewer 2 threshold-based old-ensemble pipeline

This package implements the requested reviewer-response analysis without running new Optuna optimization. It reuses the old Optuna ensembles and filters them using empirical thresholds from the new K-pump ATF recordings.

## Pipeline stages

1. `01_experimental_thresholds.py` / `01_experimental_thresholds.ipynb`
   - Parses the K-pump ATF files.
   - Detects pump onset/offset from the IP current command in each sweep.
   - Extracts membrane kinetic features.
   - Writes q05–q95 and min–max threshold tables.

2. `02_ensemble_threshold_classifier.py` / `02_old_ensemble_threshold_filtering.ipynb`
   - Loads the top-N old Optuna trials per database.
   - Simulates each configuration using the old model equations.
   - Re-filters old ensembles against the new experimental thresholds.
   - Computes mechanistic/local-spatial classifier scores and phenotype tags.

3. `03_dynamical_validation_atlas.py` / `03_dynamical_atlas_and_virtual_perturbation.ipynb`
   - Runs local Jacobian/eigenmode analysis.
   - Searches phase-specific equilibria.
   - Runs frozen-gate comparisons: dynamic sigmoid, closed ionic gate, fully open gate.
   - Builds small parameter-transition maps.
   - Applies virtual MFA and MFA+Ba perturbation operators to accepted control configurations.

4. `04_reviewer_mapping_report.py` / `04_reviewer_mapping_report.ipynb`
   - Maps reviewer remarks to specific pipeline outputs and current response status.

## Run performed here

- Experimental ATF files parsed: 37
- Experimental feature rows: 220
- Old Optuna configurations screened: 180, i.e. top 10 per old DB
- q05–q95 accepted configurations: 81
- min–max accepted configurations: 86
- Accepted configs passed to dynamical atlas: 81
- Equilibrium configs attempted: 24
- Virtual perturbation rows: 168

## Important interpretation notes

- This is not a new optimization. It uses threshold filtering of already-generated old ensembles.
- The default run uses q05–q95 experimental thresholds and a 75% feature-pass rule.
- Because the old BARIUM ensemble did not pass the new q05–q95 thresholds in this top-10 run, BARIUM validation is currently stronger as a falsification point than as a positive model-class match.
- The virtual MFA+Ba operator used here is deliberately simple: pk and gs are scaled by 0.286 and gKir by 0.1. This is a first-pass pharmacological operator, not a refitted perturbation model.

## Most important reviewer-facing outputs

- `outputs/experimental_thresholds/experimental_thresholds_condition_current.csv`
- `outputs/ensemble_thresholding/tables/model_trial_features_thresholded.csv`
- `outputs/ensemble_thresholding/tables/accepted_mechanistic_scores_with_phenotypes.csv`
- `outputs/ensemble_thresholding/tables/parameter_ranges_before_after.csv`
- `outputs/dynamical_atlas/tables/local_jacobian_eigenmodes.csv`
- `outputs/dynamical_atlas/tables/phase_equilibria_eigenmodes.csv`
- `outputs/dynamical_atlas/tables/virtual_perturbation_summary.csv`
- `outputs/dynamical_atlas/tables/model_class_to_region_alignment.csv`
- `outputs/reviewer_mapping/reviewer_remark_to_pipeline_mapping.csv`
- `outputs/reviewer_mapping/reviewer_response_analysis_report.md`
