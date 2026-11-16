# Stage 3.1 and Stage 3.2: source-phenotype completion and shared regional perturbation operators

## Purpose

This package is a **read-only extension** of the completed Stage-1, Stage-2, and Stage-3 pipeline. It does not modify any validated upstream table. It adds two linked layers:

1. **Stage 3.1 — source-phenotype completion**
   - re-audits all robust CONTROL configurations using baseline, pre-perturbation regional/mechanistic scores;
   - re-simulates configurations from the current MFA databases under the CONTROL protocol and tests them against the pooled CONTROL covariance;
   - creates additional CONTROL-valid, spatially recruited candidate configurations by perturbing independent effective coordinates;
   - includes exploratory Kir-rectification variants while keeping nominal `gki` unchanged;
   - retains a separate `gki`-reduction sensitivity branch, clearly labelled exploratory;
   - subjects every newly recovered or synthesized candidate to the five-part structural-robustness and sustained-equilibrium/NESS analysis;
   - constructs parameter-diverse DH-like and VH-like CONTROL source libraries.

2. **Stage 3.2 — shared regional operator prediction**
   - defines the source phenotype **before** perturbation;
   - applies the same operator point to DH-like and VH-like source configurations;
   - asks whether DH-like sources enter the DH covariance envelope and VH-like sources enter the VH envelope;
   - retains joint DH/VH acceptance rather than treating it as failure;
   - reports whether a joint response is closer to its expected region;
   - scores post-operator mechanistic changes separately from baseline regional identity;
   - compares three BARIUM hypothesis classes:
     - spatial-only null controls with Kir unchanged;
     - explicit `gki`-reduction tests;
     - exploratory Kir-rectification tests with `gki` fixed.

The causal logic is:

```text
CONTROL-valid source phenotype, defined before perturbation
        ↓
one shared MFA or MFA+Ba operator
        ↓
regional kinetic response under DH or VH covariance
        ↓
post-operator mechanistic-direction audit
        ↓
Pipeline-2 handoff for population-level Ko validation with JN(t)
```

The package does **not** use an older external database cohort because that cohort was unavailable. It uses only:

- the current robust CONTROL ensemble;
- current MFA databases resimulated under the CONTROL protocol;
- mechanism-directed synthesis from CONTROL-valid parent configurations.

---

## Scientific separation enforced by the code

### Baseline regional identity

The original unperturbed CONTROL configuration receives:

```text
baseline_source_phenotype
baseline_expected_region
baseline_DH_directional_fraction
baseline_VH_directional_fraction
baseline_spatial_readiness_score
baseline_mechanistic_mode
```

These fields are calculated before any operator is applied.

The source classes are:

```text
DH_LIKE
VH_LIKE_STRICT_SPATIAL
VH_LIKE_RECRUITED
VH_PROXIMAL
AMBIGUOUS
```

The continuous mechanism axes remain primary:

```text
stim_log10_local_uptake_over_spatial_export
stim_current_log10_kir_over_gap
```

### Regional kinetic response after perturbation

Each transformed source is scored against both regional covariance envelopes:

```text
DH_normalized_distance
VH_normalized_distance
DH_accepted
VH_accepted
joint_accepted
```

The regional-specificity classes are:

```text
expected_region_specific
joint_accepted_expected_region_closer
joint_accepted_overlap
wrong_region_only
neither
```

Joint acceptance is therefore preserved. It means the transformed voltage-feature vector lies in the overlap of the DH and VH experimental covariance envelopes.

### Post-operator mechanistic direction

The transformed configuration receives a separate causal audit:

```text
post_operator_direction_fraction
post_operator_n_direction_checks
delta__...
```

This score asks whether the intervention reduced gap/spatial recruitment and, for the BARIUM target, whether Kir-related outputs moved in the intended direction. It does not redefine the original source phenotype.

---

## Model extension for exploratory Kir rectification

The default core Kir current is recovered exactly when:

```text
kir_rectification_slope_mV = 19.2
kir_rectification_shift_mV = 0.0
```

The Stage-3.1/3.2 variant evaluates:

```text
IKir = gki * sqrt(Ko) * (Va - EK)
       / (1 + exp(((Va - EK) - rectification_shift) / rectification_slope))
```

The exploratory rectification branches change the slope and/or shift while keeping nominal `gki` fixed.

The package also retains a separate explicit `gki`-reduction branch. It is marked as a sensitivity test and is not silently conflated with the rectification hypothesis.

---

# Files added to the pipeline

```text
pipeline/
├── stage31/
│   ├── __init__.py
│   ├── config.py
│   ├── crossfit.py
│   ├── enrich.py
│   ├── io.py
│   ├── model_variant.py
│   ├── phenotype.py
│   ├── plots.py
│   ├── prepare.py
│   ├── selection.py
│   └── structural.py
├── stage32/
│   ├── __init__.py
│   ├── operators.py
│   ├── plots.py
│   └── postprocess.py
├── configs/
│   ├── stage31_32_publication.json
│   └── stage31_32_quickcheck.json
├── tests/test_stage31_32.py
├── prepare_stage31.py
├── run_stage31_crossfit.py
├── run_stage31_enrichment.py
├── run_stage31_structural.py
├── select_stage31_sources.py
├── plot_stage31.py
├── run_stage32_operators.py
├── postprocess_stage32.py
├── plot_stage32.py
├── validate_stage31_32.py
├── run_stage31_32.py
└── requirements_stage31_32.txt
```

The package imports the existing `astrodeg` and `stage3` modules. The completed Stage-3 extension must remain installed in the same pipeline directory.

---

# 1. Install the extension safely

Run these commands from the parent directory that contains your current `pipeline` folder:

```bash
cd "/Users/tng/Documents/GPT_iNTRO_REVISIONS/1st_article_review/Results_figures/final_pipeline/test_pipline/astrocyte_complete_data_operator_validation"
```

Back up the pipeline:

```bash
STAMP="$(date +%Y%m%d_%H%M%S)"

cp -R \
  pipeline \
  "pipeline_before_stage31_32_${STAMP}"
```

Extract the overlay:

```bash
unzip -q \
  ~/Downloads/astrocyte_stage31_32_extension.zip \
  -d .
```

Enter the pipeline:

```bash
cd pipeline
```

Verify the scripts:

```bash
ls -lh \
  prepare_stage31.py \
  run_stage31_crossfit.py \
  run_stage31_enrichment.py \
  run_stage31_structural.py \
  select_stage31_sources.py \
  run_stage32_operators.py \
  postprocess_stage32.py \
  validate_stage31_32.py
```

---

# 2. Install dependencies, compile, and run tests

Install or verify dependencies:

```bash
python -m pip install -r requirements_stage31_32.txt
```

Compile every added file:

```bash
python -m compileall -q \
  stage31 \
  stage32 \
  prepare_stage31.py \
  run_stage31_crossfit.py \
  run_stage31_enrichment.py \
  run_stage31_structural.py \
  select_stage31_sources.py \
  plot_stage31.py \
  run_stage32_operators.py \
  postprocess_stage32.py \
  plot_stage32.py \
  validate_stage31_32.py \
  run_stage31_32.py
```

No output means compilation succeeded.

Run the new unit tests:

```bash
python -m pytest -q tests/test_stage31_32.py
```

Expected:

```text
...........                                                      [100%]
```

Run the Stage-3 and Stage-3.1/3.2 tests together:

```bash
python -m pytest -q \
  tests/test_stage3.py \
  tests/test_stage31_32.py
```

Expected:

```text
....................                                             [100%]
```

Then run the complete local suite:

```bash
python -m pytest -q
```

The complete suite requires the local Optuna database paths referenced by the older core tests to exist.

---

# 3. Verify configuration paths

Publication configuration:

```bash
CONFIG="configs/stage31_32_publication.json"
```

Quick-check configuration:

```bash
QCONFIG="configs/stage31_32_quickcheck.json"
```

Inspect the publication config:

```bash
cat "$CONFIG"
```

The four paths should point to:

```json
{
  "stage1_results": ".../base_results_top300_stage1_raw",
  "stage2_results": ".../complete_data_top300_stage2",
  "stage3_results": ".../complete_data_top300_stage3_generalized_operator",
  "output_dir": ".../complete_data_top300_stage31_32_source_completion"
}
```

Set the output path:

```bash
STAGE31_32="/Users/tng/Documents/GPT_iNTRO_REVISIONS/1st_article_review/Results_figures/final_pipeline/test_pipline/results/complete_data_top300_stage31_32_source_completion"
```

Limit low-level numerical threading:

```bash
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
```

All outputs are written beneath `$STAGE31_32`. The upstream Stage-1, Stage-2, and Stage-3 directories are read-only inputs.

---

# 4. Run the isolated quick check first

The quick-check configuration writes to a separate directory and uses reduced simulation counts.

## 4.1 Prepare and audit the full robust CONTROL ensemble

```bash
python -u prepare_stage31.py \
  --config "$QCONFIG" \
  2>&1 | tee stage31_quick_prepare.log
```

Validate:

```bash
python validate_stage31_32.py \
  --config "$QCONFIG" \
  --stage prepare
```

The current validated Stage-3 ensemble should produce approximately:

```text
1323 robust CONTROL configurations
```

## 4.2 Cross-fit current MFA-database configurations under CONTROL

```bash
python -u run_stage31_crossfit.py \
  --config "$QCONFIG" \
  2>&1 | tee stage31_quick_crossfit.log
```

Validate:

```bash
python validate_stage31_32.py \
  --config "$QCONFIG" \
  --stage crossfit
```

This step resimulates the selected MFA-origin parameter configurations with:

```text
experiment = CONTROL
current = original current
acceptance = pooled CONTROL covariance
```

It does not retain their old MFA acceptance labels.

## 4.3 Run the source-enrichment pilot

```bash
python -u run_stage31_enrichment.py \
  --config "$QCONFIG" \
  --profile pilot \
  2>&1 | tee stage31_quick_enrichment.log
```

Validate:

```bash
python validate_stage31_32.py \
  --config "$QCONFIG" \
  --stage enrichment \
  --profile pilot
```

The enrichment families are recorded in:

```text
stage31/tables/stage31_synthesis_family_registry.csv
```

They include:

```text
primary spatial/gate enrichment, gki fixed
exploratory rectification enrichment, gki fixed
exploratory gki-reduction sensitivity branch
```

## 4.4 Structurally validate the pilot candidates

```bash
python -u run_stage31_structural.py \
  --config "$QCONFIG" \
  --profile pilot \
  2>&1 | tee stage31_quick_structural.log
```

Validate:

```bash
python validate_stage31_32.py \
  --config "$QCONFIG" \
  --stage structural \
  --profile pilot \
  --require-zero-structural-errors
```

Every retained new candidate is checked for:

```text
G↔Y coordinate equivalence
lambda_s voltage-feature stability
v0 output stability
alternative-recruitment stability
mechanism stability
sustained equilibrium/NESS status
```

## 4.5 Build the quick DH/VH source library

```bash
python -u select_stage31_sources.py \
  --config "$QCONFIG" \
  --profile pilot \
  2>&1 | tee stage31_quick_sources.log
```

Validate:

```bash
python validate_stage31_32.py \
  --config "$QCONFIG" \
  --stage sources
```

Plot Stage 3.1 diagnostics:

```bash
python -u plot_stage31.py \
  --config "$QCONFIG" \
  --profile pilot
```

## 4.6 Run the shared-operator quick screen

```bash
python -u run_stage32_operators.py \
  --config "$QCONFIG" \
  --profile pilot \
  --phase screen \
  2>&1 | tee stage32_quick_screen.log
```

Validate:

```bash
python validate_stage31_32.py \
  --config "$QCONFIG" \
  --stage operators \
  --profile pilot \
  --phase screen
```

Postprocess the screen and create refinement seeds:

```bash
python -u postprocess_stage32.py \
  --config "$QCONFIG" \
  --profile pilot \
  --phase screen \
  2>&1 | tee stage32_quick_screen_postprocess.log
```

## 4.7 Run the quick refinement

```bash
python -u run_stage32_operators.py \
  --config "$QCONFIG" \
  --profile pilot \
  --phase refine \
  2>&1 | tee stage32_quick_refine.log
```

Validate:

```bash
python validate_stage31_32.py \
  --config "$QCONFIG" \
  --stage operators \
  --profile pilot \
  --phase refine
```

Final quick postprocessing:

```bash
python -u postprocess_stage32.py \
  --config "$QCONFIG" \
  --profile pilot \
  --phase final \
  2>&1 | tee stage32_quick_final.log
```

Final validation:

```bash
python validate_stage31_32.py \
  --config "$QCONFIG" \
  --stage final \
  --profile pilot
```

Plot Stage 3.2 diagnostics:

```bash
python -u plot_stage32.py \
  --config "$QCONFIG" \
  --profile pilot \
  --phase final
```

Do not start the publication-scale run unless all quick checks print `PASS`.

---

# 5. Publication Stage 3.1 — baseline source-phenotype audit

Run:

```bash
python -u prepare_stage31.py \
  --config "$CONFIG" \
  2>&1 | tee stage31_prepare.log
```

Validate:

```bash
python validate_stage31_32.py \
  --config "$CONFIG" \
  --stage prepare
```

Principal outputs:

```text
stage31/tables/stage31_source_hashes.csv
stage31/tables/stage31_baseline_CONTROL_source_audit.csv
stage31/tables/stage31_baseline_source_audit_summary.csv
stage31/stage31_prepare_summary.json
```

The audit is calculated on the complete robust CONTROL ensemble, not only the previous 300-source operator panel.

---

# 6. Publication Stage 3.1 — MFA-database to CONTROL cross-fit

Run all available top-300 configurations in the six current MFA databases under the CONTROL protocol:

```bash
caffeinate -i python -u run_stage31_crossfit.py \
  --config "$CONFIG" \
  --resume \
  2>&1 | tee stage31_crossfit_full.log
```

The maximum expected simulations are:

```text
6 MFA databases × 300 configurations = 1800
```

Validate:

```bash
python validate_stage31_32.py \
  --config "$CONFIG" \
  --stage crossfit
```

Principal outputs:

```text
stage31/tables/stage31_crossfit_predictions.csv.gz
stage31/tables/stage31_crossfit_CONTROL_accepted.csv
stage31/tables/stage31_crossfit_checkpoint_manifest.csv
stage31/stage31_crossfit_summary.json
```

The accepted table contains only MFA-origin parameters that were newly accepted by the pooled CONTROL covariance and passed physical sanity.

---

# 7. Publication Stage 3.1 — enrichment pilot

Before the complete enrichment run, use the publication configuration in pilot mode:

```bash
python -u run_stage31_enrichment.py \
  --config "$CONFIG" \
  --profile pilot \
  2>&1 | tee stage31_enrichment_pilot.log
```

Validate:

```bash
python validate_stage31_32.py \
  --config "$CONFIG" \
  --stage enrichment \
  --profile pilot
```

Structurally validate the pilot shortlist:

```bash
python -u run_stage31_structural.py \
  --config "$CONFIG" \
  --profile pilot \
  2>&1 | tee stage31_structural_pilot.log
```

```bash
python validate_stage31_32.py \
  --config "$CONFIG" \
  --stage structural \
  --profile pilot \
  --require-zero-structural-errors
```

Inspect the pilot families explicitly:

```bash
column -s, -t \
  "$STAGE31_32/stage31/tables/stage31_synthesis_family_registry.csv"
```

---

# 8. Publication Stage 3.1 — full source completion

Run the complete enrichment search:

```bash
caffeinate -i python -u run_stage31_enrichment.py \
  --config "$CONFIG" \
  --profile full \
  --resume \
  2>&1 | tee stage31_enrichment_full.log
```

With the publication settings, the approximate maximum is:

```text
6 currents
× 12 parent sources per current
× 5 synthesis families
× (96 Sobol points + identity)
= 34920 simulations
```

Validate:

```bash
python validate_stage31_32.py \
  --config "$CONFIG" \
  --stage enrichment \
  --profile full
```

Principal outputs:

```text
stage31/tables/stage31_enrichment_parents_full.csv
stage31/tables/stage31_synthesis_points_full.csv
stage31/tables/stage31_enrichment_predictions_full.csv.gz
stage31/tables/stage31_enrichment_structural_shortlist_full.csv
stage31/tables/stage31_enrichment_checkpoint_manifest_full.csv
stage31/stage31_enrichment_full_summary.json
```

The structural shortlist prioritizes:

```text
strict-spatial status
VH directional fraction
spatial-readiness score
CONTROL normalized distance
maximin effective-parameter diversity
```

---

# 9. Publication Stage 3.1 — full structural/NESS validation

Run:

```bash
caffeinate -i python -u run_stage31_structural.py \
  --config "$CONFIG" \
  --profile full \
  --resume \
  2>&1 | tee stage31_structural_full.log
```

The candidate pool contains:

```text
all current MFA→CONTROL cross-fit acceptances
+
up to 80 synthesized shortlist candidates per current
```

Validate:

```bash
python validate_stage31_32.py \
  --config "$CONFIG" \
  --stage structural \
  --profile full \
  --require-zero-structural-errors
```

If one row fails repeatedly for a deterministic reason, preserve it as structurally unresolved and exclude it from the source library. Do not silently convert it to non-robust.

Principal outputs:

```text
stage31/tables/stage31_structural_validation_full.csv
stage31/tables/stage31_structurally_robust_new_candidates_full.csv
stage31/stage31_structural_full_summary.json
```

---

# 10. Build the publication DH-like/VH-like source libraries

Run:

```bash
python -u select_stage31_sources.py \
  --config "$CONFIG" \
  --profile full \
  2>&1 | tee stage31_source_selection.log
```

Validate:

```bash
python validate_stage31_32.py \
  --config "$CONFIG" \
  --stage sources
```

The publication target is:

```text
30 DH-like sources/current
30 VH-like sources/current
6 currents
maximum total = 360
```

A shortage is not hidden. It is reported in:

```text
stage31/tables/stage31_source_library_coverage.csv
```

Principal source tables:

```text
stage31/tables/stage31_source_library.csv
stage31/tables/stage31_DH_source_library.csv
stage31/tables/stage31_VH_source_library.csv
stage31/tables/stage31_source_library_coverage.csv
stage31/stage31_source_selection_summary.json
```

The selector uses maximin diversity in independent effective-parameter space, including Kir-rectification coordinates where present.

Plot Stage 3.1:

```bash
python -u plot_stage31.py \
  --config "$CONFIG" \
  --profile full
```

Expected Stage-3.1 figure families include:

```text
baseline phenotype planes
baseline phenotype counts
MFA→CONTROL cross-fit acceptance
enrichment fit versus spatial readiness
enrichment phenotype by synthesis family
rectification synthesis versus spatial readiness
source-library coverage
```

---

# 11. Stage 3.2 operator-hypothesis registry

Before the pilot, inspect:

```bash
python - <<'PY'
from stage31.config import Stage31Config
from stage32.operators import family_registry

cfg = Stage31Config.load("configs/stage31_32_publication.json")
registry = family_registry(cfg)
print(registry[
    [
        "operator_family",
        "target_condition",
        "operator_hypothesis_class",
        "active_coordinates",
        "gki_is_changed",
        "kir_rectification_is_changed",
        "exploratory",
    ]
].to_string(index=False))
PY
```

There are 20 families in four hypothesis classes:

```text
6 MFA shared spatial/gate primary families
6 BARIUM spatial-only null-control families, gki unchanged
6 BARIUM gki-reduction sensitivity-test families
2 BARIUM rectification exploratory families, gki unchanged
```

The null-control and rectification branches ensure that BARIUM is not interpreted only through direct reduction of `gki`.

---

# 12. Publication Stage 3.2 pilot screen

The pilot uses:

```text
100 nA
up to 5 DH-like sources
up to 5 VH-like sources
20 operator families
16 Sobol points + identity + anchor
```

Approximate maximum:

```text
10 × 20 × 18 = 3600 simulations
```

Run:

```bash
caffeinate -i python -u run_stage32_operators.py \
  --config "$CONFIG" \
  --profile pilot \
  --phase screen \
  2>&1 | tee stage32_operator_pilot_screen.log
```

Validate:

```bash
python validate_stage31_32.py \
  --config "$CONFIG" \
  --stage operators \
  --profile pilot \
  --phase screen
```

Postprocess and create refinement seeds:

```bash
python -u postprocess_stage32.py \
  --config "$CONFIG" \
  --profile pilot \
  --phase screen \
  2>&1 | tee stage32_operator_pilot_screen_postprocess.log
```

Inspect hypothesis-level best points:

```bash
column -s, -t \
  "$STAGE31_32/stage32/tables/stage32_preferred_shared_operator_by_hypothesis_pilot_screen.csv"
```

---

# 13. Publication Stage 3.2 pilot refinement

Run:

```bash
caffeinate -i python -u run_stage32_operators.py \
  --config "$CONFIG" \
  --profile pilot \
  --phase refine \
  2>&1 | tee stage32_operator_pilot_refine.log
```

Validate:

```bash
python validate_stage31_32.py \
  --config "$CONFIG" \
  --stage operators \
  --profile pilot \
  --phase refine
```

Final pilot postprocessing:

```bash
python -u postprocess_stage32.py \
  --config "$CONFIG" \
  --profile pilot \
  --phase final \
  2>&1 | tee stage32_operator_pilot_final.log
```

Final pilot validation:

```bash
python validate_stage31_32.py \
  --config "$CONFIG" \
  --stage final \
  --profile pilot
```

Plot:

```bash
python -u plot_stage32.py \
  --config "$CONFIG" \
  --profile pilot \
  --phase final
```

Do not run the full operator search until the pilot has:

```text
both DH-like and VH-like source groups
zero malformed checkpoint tables
zero silent simulation failures
correct joint/regional-specificity fields
all four operator hypothesis classes in the hypothesis summary
```

---

# 14. Full Stage 3.2 shared-operator screen

Let:

```text
N = number of rows in stage31_source_library.csv
```

The full screen evaluates approximately:

```text
N × 20 families × (192 Sobol + identity + anchor)
= N × 3880 simulations
```

At the maximum `N = 360`:

```text
1,396,800 screen simulations
```

Run or resume:

```bash
caffeinate -i python -u run_stage32_operators.py \
  --config "$CONFIG" \
  --profile full \
  --phase screen \
  --resume \
  2>&1 | tee stage32_operator_full_screen.log
```

Validate:

```bash
python validate_stage31_32.py \
  --config "$CONFIG" \
  --stage operators \
  --profile full \
  --phase screen
```

Postprocess:

```bash
python -u postprocess_stage32.py \
  --config "$CONFIG" \
  --profile full \
  --phase screen \
  2>&1 | tee stage32_operator_full_screen_postprocess.log
```

Principal screen outputs:

```text
stage32/tables/stage32_shared_operator_predictions_full_screen.csv.gz
stage32/tables/stage32_shared_operator_scores_full_screen.csv
stage32/tables/stage32_best_shared_point_per_family_full_screen.csv
stage32/tables/stage32_preferred_shared_operator_full_screen.csv
stage32/tables/stage32_preferred_shared_operator_by_hypothesis_full_screen.csv
stage32/tables/stage32_biological_anchor_summary_full_screen.csv
stage32/tables/stage32_operator_refinement_seeds_full.csv
```

---

# 15. Full Stage 3.2 local refinement

The full refinement evaluates at most:

```text
N × 20 families × 32 local points
```

At `N = 360`:

```text
230,400 refinement simulations
```

Run or resume:

```bash
caffeinate -i python -u run_stage32_operators.py \
  --config "$CONFIG" \
  --profile full \
  --phase refine \
  --resume \
  2>&1 | tee stage32_operator_full_refine.log
```

Validate:

```bash
python validate_stage31_32.py \
  --config "$CONFIG" \
  --stage operators \
  --profile full \
  --phase refine
```

Final postprocessing:

```bash
python -u postprocess_stage32.py \
  --config "$CONFIG" \
  --profile full \
  --phase final \
  2>&1 | tee stage32_operator_full_final.log
```

Final validation:

```bash
python validate_stage31_32.py \
  --config "$CONFIG" \
  --stage final \
  --profile full
```

Plot:

```bash
python -u plot_stage32.py \
  --config "$CONFIG" \
  --profile full \
  --phase final
```

---

# 16. Interpretation of shared-operator metrics

For every operator point, the code reports:

```text
DH_expected_pass_fraction
VH_expected_pass_fraction
overall_expected_pass_fraction
balanced_expected_pass_fraction
harmonic_expected_pass_fraction
expected_region_specific_fraction
joint_expected_region_closer_fraction
joint_overlap_fraction
wrong_region_only_fraction
median_expected_region_normalized_distance
median_other_region_normalized_distance
median_post_operator_direction_fraction
```

The primary shared score is:

```text
balanced_expected_pass_fraction
```

which is:

```text
min(DH expected pass fraction, VH expected pass fraction)
```

This prevents an operator that works only for DH-like sources from appearing successful merely because the panel contains many DH-like configurations.

Joint acceptance is retained:

```text
DH accepted AND VH accepted
```

Joint responses are then divided into:

```text
joint_accepted_expected_region_closer
joint_accepted_overlap
```

using:

```text
other_region_distance - expected_region_distance >= regional_closeness_margin
```

The default margin is `0.05` normalized-distance units.

---

# 17. Final Stage-3.2 output tables

```text
stage32/tables/stage32_shared_operator_family_registry.csv
stage32/tables/stage32_operator_points_full_screen.csv
stage32/tables/stage32_operator_points_full_refine.csv
stage32/tables/stage32_shared_operator_predictions_full_screen.csv.gz
stage32/tables/stage32_shared_operator_predictions_full_refine.csv.gz
stage32/tables/stage32_shared_operator_scores_full_final.csv
stage32/tables/stage32_best_shared_point_per_family_full_final.csv
stage32/tables/stage32_preferred_shared_operator_full_final.csv
stage32/tables/stage32_preferred_shared_operator_by_hypothesis_full_final.csv
stage32/tables/stage32_biological_anchor_summary_full_final.csv
stage32/tables/stage32_leave_one_current_out.csv
stage32/tables/stage32_leave_one_current_out_summary.csv
stage32/tables/stage32_leave_one_source_origin_out.csv
stage32/tables/stage32_leave_one_source_origin_out_summary.csv
stage32/tables/stage32_best_shared_operator_source_results.csv
stage32/tables/stage32_expected_region_accepted_source_transform_pairs.csv
stage32/tables/pipeline2_forward_model_manifest_stage32.csv
```

The hypothesis-level table is essential for separating:

```text
BARIUM spatial-only null
BARIUM gki-reduction test
BARIUM rectification test
```

The overall preferred BARIUM result is only the best among tested hypotheses. Its hypothesis class and exploratory status must always be reported.

---

# 18. Final validation sequence

Run all Stage-3.1 checks:

```bash
python validate_stage31_32.py \
  --config "$CONFIG" \
  --stage all \
  --profile full \
  --require-zero-structural-errors
```

Then validate the two full operator phases:

```bash
python validate_stage31_32.py \
  --config "$CONFIG" \
  --stage operators \
  --profile full \
  --phase screen
```

```bash
python validate_stage31_32.py \
  --config "$CONFIG" \
  --stage operators \
  --profile full \
  --phase refine
```

Final postprocessed products:

```bash
python validate_stage31_32.py \
  --config "$CONFIG" \
  --stage final \
  --profile full
```

Every command must print `PASS`.

---

# 19. Checkpoint and interruption behavior

The following stages are checkpointed:

```text
crossfit: one checkpoint per source database
enrichment: one checkpoint per parent × synthesis family
structural: one checkpoint per candidate configuration
operators: one checkpoint per source × operator family × profile × phase
```

Use `--resume` after interruption.

The operator combiner explicitly normalizes heterogeneous family-specific audit columns to a union schema before writing the combined compressed CSV. This prevents malformed rows when BARIUM, rectification, and null-control families emit different delta columns.

Do not delete completed checkpoint directories after an interrupted run.

---

# 20. Failure handling

## One transient simulation failure

Document the row, remove only its checkpoint, and rerun with `--resume`.

## Repeated deterministic failure

Classify it explicitly as unresolved. Do not silently count it as non-robust or successful.

## Source-library shortage

Keep the actual number available. Do not borrow ambiguous sources merely to force equal sample size. The shortage table is part of the scientific result.

## No VH-like sources for a current

Do not run a balanced Stage-3.2 claim for that current. The absence of a VH-like source population is evidence that source completion has not yet succeeded at that current.

---

# 21. Pipeline-2 handoff

The final handoff table is:

```text
stage32/tables/pipeline2_forward_model_manifest_stage32.csv
```

It contains only source/operator pairs accepted by the source’s expected regional covariance.

Important fields include:

```text
configuration_id
source_current_na
baseline_expected_region
baseline_source_phenotype
source_origin
source_parent_configuration_id
target_condition
operator_family
operator_hypothesis_class
operator_exploratory
regional_specificity_class
expected_region_normalized_distance
other_region_normalized_distance
regional_closeness_margin
post_operator_direction_fraction
operator coordinates
predicted voltage features
predicted latent Ko features
transformed model parameters
JN_placeholder
```

Pipeline 2 must add `JN(t)` and validate population-level `Ko(t)` out of sample.

---

# 22. Freeze the completed extension output

After every validation passes:

```bash
cd "$STAGE31_32"
```

Create checksums:

```bash
find . \
  -type f \
  -print0 \
  | sort -z \
  | xargs -0 shasum -a 256 \
  > STAGE31_32_FILE_SHA256.txt
```

Archive from the parent directory:

```bash
cd "$(dirname "$STAGE31_32")"
```

```bash
tar -czf \
  complete_data_top300_stage31_32_source_completion.tar.gz \
  complete_data_top300_stage31_32_source_completion
```

Verify:

```bash
tar -tzf \
  complete_data_top300_stage31_32_source_completion.tar.gz \
  | head
```

---

# 23. Interpretation boundary

Stage 3.1 can demonstrate that the current model supports parameter-diverse, CONTROL-valid DH-like and VH-like source mechanisms.

Stage 3.2 can demonstrate that one shared reduced-model perturbation produces the expected regional cell-level kinetic responses from those different baseline source phenotypes.

Neither stage alone proves population-level extracellular-potassium behavior. Hidden `Ko`, recruitment, and flux variables remain model-internal until Pipeline 2 incorporates the neuronal source `JN(t)` and tests population-level `Ko(t)` data.

Changes in gate midpoint, gate steepness, `gki`, or Kir rectification are reduced-model hypotheses. They must not be described as direct molecular binding mechanisms of MFA or barium without independent evidence.
