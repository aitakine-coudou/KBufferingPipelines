# Stage 3: multiscale degeneracy and generalized phenotype operators

Stage 3 is a **read-only extension** of the corrected Stage-2 cell-level validation pipeline. It never writes into `complete_data_top300_stage2`. All new tables, figures, checkpoints and logs are written under a new Stage-3 output directory.

## Scientific scope

Stage 3 adds five linked analyses:

1. observable-voltage and latent-mechanism sensitivities;
2. four FIM coordinate bases plus a latent-output Gram analysis;
3. effective-parameter distances added to the existing 577,633 corrected pairwise relationships;
4. a hierarchical 300-source CONTROL panel spanning five mechanism neighbourhoods at six currents;
5. gate-aware MFA and MFA+Ba operators, generalization tests and a Pipeline-2 handoff table.

The Stage-2 voltage covariance remains the experimental basis for observable FIMs. The latent-output sensitivity matrix is intentionally called a **mechanistic sensitivity/Gram analysis**, not an experimental FIM, because no matched cell-level covariance exists for hidden `Ko`, flux or recruitment outputs.

## Added files

```text
pipeline/
├── stage3/
│   ├── __init__.py
│   ├── config.py
│   ├── coordinates.py
│   ├── distances.py
│   ├── io.py
│   ├── operators_extended.py
│   ├── outputs.py
│   ├── pairwise.py
│   ├── phenotypes.py
│   ├── plots.py
│   ├── postprocess.py
│   ├── prepare.py
│   ├── sampling.py
│   └── sensitivity.py
├── configs/
│   ├── stage3_publication.json
│   └── stage3_quickcheck.json
├── tests/test_stage3.py
├── prepare_stage3.py
├── run_stage3_identifiability.py
├── run_stage3_pairwise.py
├── select_stage3_sources.py
├── run_stage3_operators.py
├── postprocess_stage3.py
├── validate_stage3.py
├── run_stage3.py
└── requirements_stage3.txt
```

## 1. Install and compile

From the existing `pipeline` directory:

```bash
python -m pip install -r requirements_stage3.txt
python -m compileall -q stage3 \
  prepare_stage3.py \
  run_stage3_identifiability.py \
  run_stage3_pairwise.py \
  select_stage3_sources.py \
  run_stage3_operators.py \
  postprocess_stage3.py \
  validate_stage3.py \
  run_stage3.py
```

Run the Stage-3 unit tests:

```bash
python -m pytest -q tests/test_stage3.py
```

Then run the complete pipeline test suite:

```bash
python -m pytest -q
```

## 2. Configure paths

Edit only these two fields in `configs/stage3_publication.json` if your paths differ:

```json
"stage2_results": ".../results/complete_data_top300_stage2",
"output_dir": ".../results/complete_data_top300_stage3_generalized_operator"
```

Set a shell variable:

```bash
CONFIG="configs/stage3_publication.json"
```

Restrict numerical-library threading:

```bash
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
```

## 3. Prepare and freeze the Stage-2 inputs

```bash
python -u prepare_stage3.py \
  --config "$CONFIG" \
  2>&1 | tee stage3_prepare.log
```

Validate:

```bash
python validate_stage3.py \
  --config "$CONFIG" \
  --stage prepare
```

Expected core counts:

```text
3077 robust/resolved configurations
1323 robust CONTROL configurations
4610 scope rows
```

The preparation stage writes SHA-256 hashes for all Stage-2 source files. It also creates `stage3_phenotype_direction_registry.csv`, which keeps two evidence tiers separate: the existing qualitative Kiani-inspired directions and additional model-internal recruitment hypotheses derived from current-specific robust CONTROL quantiles.

## 4. Identifiability and mechanistic sensitivity

### 4.1 Two-configuration pilot

```bash
python -u run_stage3_identifiability.py \
  --config "$CONFIG" \
  --limit 2 \
  2>&1 | tee stage3_identifiability_pilot.log
```

```bash
python validate_stage3.py \
  --config "$CONFIG" \
  --stage identifiability
```

Every row in `stage3_identifiability_status.csv` must be `success`.

### 4.2 Full run, resuming from the pilot

The publication configuration selects up to 20 mechanism/parameter/Ko-diverse robust configurations per database. With the current Stage-2 ensemble this yields 288 source configurations, because four MFA databases contain fewer than 20 robust configurations.

```bash
caffeinate -i python -u run_stage3_identifiability.py \
  --config "$CONFIG" \
  --resume \
  2>&1 | tee stage3_identifiability_full.log
```

Final validation:

```bash
python validate_stage3.py \
  --config "$CONFIG" \
  --stage identifiability \
  --require-complete
```

Principal outputs:

```text
stage3_identifiability_source_manifest.csv
observable_sensitivities_raw.csv
observable_sensitivities_effective.csv
mechanistic_sensitivities_raw.csv
mechanistic_sensitivities_effective.csv
FIM_full11_eigenspectra.csv
FIM_intrinsic_raw7_eigenspectra.csv
FIM_intrinsic_effective6_eigenspectra.csv
FIM_consensus_subset_eigenspectra.csv
FIM_parameter_subset_selection.csv
FIM_basis_comparison.csv
mechanistic_Gram_eigenspectra.csv
mechanistic_Gram_mode_loadings.csv
```

## 5. Effective-parameter pairwise augmentation

This stage reads the corrected 577,633-row pair table and adds raw/effective parameter distances without altering the existing degeneracy categories.

```bash
caffeinate -i python -u run_stage3_pairwise.py \
  --config "$CONFIG" \
  2>&1 | tee stage3_pairwise.log
```

If the augmented table was written but a later summary step was interrupted:

```bash
python -u run_stage3_pairwise.py \
  --config "$CONFIG" \
  --resume \
  2>&1 | tee stage3_pairwise_resume.log
```

Validate:

```bash
python validate_stage3.py \
  --config "$CONFIG" \
  --stage pairwise
```

The augmented CSV is large, approximately several hundred megabytes. Ensure adequate disk space.

Principal outputs:

```text
pairwise_degeneracy_augmented_stage3.csv
parameter_distance_thresholds_stage3.csv
configuration_category_membership.csv
control_configuration_category_membership.csv
prototype_counts_vs_parameter_radius.csv
category_parameter_representatives.csv
category_Ko_representatives.csv
figures/control_pairwise_stage3/
```

## 6. Select the hierarchical 300-source CONTROL panel

```bash
python -u select_stage3_sources.py \
  --config "$CONFIG" \
  2>&1 | tee stage3_source_selection.log
```

Validate:

```bash
python validate_stage3.py \
  --config "$CONFIG" \
  --stage sources
```

Expected panel:

```text
6 currents
5 mechanism neighbourhoods per current
10 unique sources per neighbourhood
300 unique CONTROL sources
```

Principal outputs:

```text
operator_source_manifest_hierarchical_300.csv
operator_source_neighbourhood_assignments.csv
operator_source_selection_summary_stage3.csv
operator_source_stable_forward_subset.csv
```

## 7. Pilot the extended operators

The pilot uses 100 nA, two sources per mechanism neighbourhood, all 12 operator families and 32 Sobol points per family plus identity/anchor points.

### 7.1 Pilot global screen

```bash
caffeinate -i python -u run_stage3_operators.py \
  --config "$CONFIG" \
  --profile pilot \
  --phase screen \
  2>&1 | tee stage3_operator_pilot_screen.log
```

Validate the raw checkpoints:

```bash
python validate_stage3.py \
  --config "$CONFIG" \
  --stage operators \
  --profile pilot \
  --phase screen
```

Postprocess the screen and create refinement seeds:

```bash
python -u postprocess_stage3.py \
  --config "$CONFIG" \
  --profile pilot \
  --phase screen \
  2>&1 | tee stage3_operator_pilot_screen_postprocess.log
```

### 7.2 Pilot refinement

```bash
caffeinate -i python -u run_stage3_operators.py \
  --config "$CONFIG" \
  --profile pilot \
  --phase refine \
  2>&1 | tee stage3_operator_pilot_refine.log
```

```bash
python validate_stage3.py \
  --config "$CONFIG" \
  --stage operators \
  --profile pilot \
  --phase refine
```

Final pilot postprocessing:

```bash
python -u postprocess_stage3.py \
  --config "$CONFIG" \
  --profile pilot \
  --phase final \
  2>&1 | tee stage3_operator_pilot_final.log
```

```bash
python validate_stage3.py \
  --config "$CONFIG" \
  --stage final \
  --profile pilot
```

Do not start the full operator run until all pilot checkpoint rows contain successful simulations or every failure has been classified and justified.

## 8. Full adaptive operator search

### 8.1 Full screen

```bash
caffeinate -i python -u run_stage3_operators.py \
  --config "$CONFIG" \
  --profile full \
  --phase screen \
  --resume \
  2>&1 | tee stage3_operator_full_screen.log
```

The full screen contains approximately:

```text
300 sources × 12 families × (256 Sobol + identity + anchor)
= 928800 simulations
```

Postprocess the full screen:

```bash
python -u postprocess_stage3.py \
  --config "$CONFIG" \
  --profile full \
  --phase screen \
  2>&1 | tee stage3_operator_full_screen_postprocess.log
```

### 8.2 Full local refinement

```bash
caffeinate -i python -u run_stage3_operators.py \
  --config "$CONFIG" \
  --profile full \
  --phase refine \
  --resume \
  2>&1 | tee stage3_operator_full_refine.log
```

This adds at most:

```text
300 × 12 × 32 = 115200 simulations
```

Final postprocessing:

```bash
python -u postprocess_stage3.py \
  --config "$CONFIG" \
  --profile full \
  --phase final \
  2>&1 | tee stage3_operator_full_final.log
```

Final validation:

```bash
python validate_stage3.py \
  --config "$CONFIG" \
  --stage final \
  --profile full
```

All operator jobs are checkpointed by source and operator family. Repeating a command with `--resume` skips completed checkpoint files.

## 9. Final operator outputs

```text
stage3_phenotype_direction_registry.csv
extended_operator_family_registry.csv
extended_operator_predictions_full_screen.csv.gz
extended_operator_predictions_full_refine.csv.gz
extended_operator_predictions_full_final.csv.gz
extended_operator_shared_scores_full_final.csv
extended_operator_global_shared_best_full_final.csv
extended_operator_biological_anchors_full_final.csv
extended_operator_Pareto_front_full_final.csv
extended_operator_leave_one_configuration_out.csv
extended_operator_leave_one_neighbourhood_out.csv
extended_operator_leave_one_current_out.csv
extended_operator_leave_one_gate_family_out.csv
generalized_operator_predictions.csv
generalized_operator_coefficients.csv
generalized_operator_cross_validation.csv
generalized_operator_model_comparison.csv
generalized_operator_preferred_families.csv
pipeline2_forward_model_manifest.csv
```

`pipeline2_forward_model_manifest.csv` is the Stage-3 forward-model handoff. Pipeline 2 must add the neuronal flux `J_N(t)` and validate population-level `Ko(t)` out of sample.

## 10. Optional orchestrator

The explicit commands above are safer during development. Once every stage has passed independently, `run_stage3.py` can run selected stages in sequence. Example:

```bash
python -u run_stage3.py \
  --config "$CONFIG" \
  --stage prepare \
  --stage sources
```

Do not use the orchestrator for the first full million-simulation operator run; retain the explicit screen/postprocess/refine commands and their separate logs.

## 11. Freeze the completed Stage-3 output

```bash
STAGE3="/Users/tng/Documents/GPT_iNTRO_REVISIONS/1st_article_review/Results_figures/final_pipeline/test_pipline/results/complete_data_top300_stage3_generalized_operator"

cd "$STAGE3"
find . -type f -print0 \
  | sort -z \
  | xargs -0 shasum -a 256 \
  > STAGE3_FILE_SHA256.txt
```

Archive from the parent directory:

```bash
cd "$(dirname "$STAGE3")"
tar -czf complete_data_top300_stage3_generalized_operator.tar.gz \
  complete_data_top300_stage3_generalized_operator
```

## Interpretation boundary

- Stage-2 voltage covariance supplies the cell-level experimental constraint.
- Hidden `Ko`, recruitment and flux outputs remain model-internal until Pipeline 2.
- Kiani-inspired DH/VH phenotype checks are directional mechanistic constraints, not matched cell-level `Ko` observations.
- The extended MFA/MFA+Ba operators are reduced-model hypotheses; gate-coordinate changes must not be described as direct molecular binding effects of MFA.
