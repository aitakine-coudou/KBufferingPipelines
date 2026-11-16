# Pipeline overview

For the complete DH/VH dataset, regional covariance, 2-D/3-D perturbation operators, and stimulation-vector extension, begin with **`README_COMPLETE_DATA.md`**. The material below documents the preserved base pipeline.

# Astrocyte K-buffering degeneracy validation pipeline

This package re-audits the old Optuna databases and experimental K-pump traces using one feature implementation, cell-level CONTROL covariance, physical-domain safeguards, decoded categorical parameters, five-part structural robustness, stationarity/NESS metrics, explicit degeneracy categories, identifiability diagnostics, no-refit pharmacology, and retrospective cross-current validation.

## Inputs

- `data_dir`: folder containing the 18 SQLite databases and the three trace CSV files.
- `atf_dir`: folder containing the original CONTROL `.atf` recordings. Repeated files from one cell are aggregated before biological covariance estimation.
- `legacy_candidate_csv`: old `all_top_trial_features_and_acceptance.csv` table.

`CONTROL_TRACES_old.csv` is not used.

## Install

```bash
python -m pip install -r requirements.txt
```

## Validate the software

```bash
python -m pytest -q
python -m compileall -q astrodeg run_pipeline.py
```

## Run the completed validation profile

```bash
python run_pipeline.py \
  --config configs/demo.json \
  --source-script /path/to/astro_kpump_atf_analysis.py \
  --source-script /path/to/filtered_basline_sweep.py \
  --source-script /path/to/unified_astrocyte_k_buffering_characterization.py
```

## Larger runs

- `configs/publication_validation.json`: top 60 decoded trials per database.
- `configs/full_publication.json`: top 300 per database, 5-ms output grid, 2000 bootstrap samples, uncapped acceptance. Edit paths before running.

The full profile is computationally expensive. Run it as a batch job and preserve `resolved_config.json` and `run_summary.json`.

## Evidence tiers

- `covariance_accepted`: passes the bootstrap Mahalanobis voltage criterion and physical-safety checks.
- `legacy_provisional_top_objective_reaudit`: appeared in the old table but was originally selected by objective rank without a usable experimental threshold.

Never pool these tiers without retaining the tier label.

## Five structural tests

1. Exact equivalence of the original `G` coordinate and transformed total-gain `Y` coordinate.
2. Backward compatibility under small positive `lambda_s` during the finite pump protocol.
3. Sensitivity to perturbations along the former equilibrium-line direction `v0`.
4. Sensitivity to alternative loading closures.
5. Stability of the robust current/mechanism vector and mechanism label.

## Degeneracy categories

1. Structural state degeneracy.
2. Parameter redundancy/practical non-identifiability.
3. Voltage equivalence with divergent model-predicted `Ko`.
4. Model-internal functional-degeneracy candidate: similar voltage and model-predicted `Ko`, different robust mechanisms.
5. Different observable voltage function.

Category 4 is not cell-level biological homeostatic degeneracy because no matched cell-level experimental `Ko` equivalence target exists.

## Primary outputs

- `legacy_accepted_candidate_full_classification.csv`
- `experimental_uncertainty_registry.csv`
- `accepted_configurations.csv`
- `structural_robustness_and_NESS_classification.csv`
- `pairwise_degeneracy_classification.csv`
- `local_feature_sensitivities.csv`
- `FIM_eigenspectra.csv`
- `database_profile_likelihoods.csv`
- `prediction_profiles.csv`
- `no_refit_virtual_pharmacology.csv`
- `retrospective_cross_current_validation.csv`

The Kiani-inspired phenotype tags are qualitative population-level analogues only; the current model has no explicit Na/K-ATPase state.
