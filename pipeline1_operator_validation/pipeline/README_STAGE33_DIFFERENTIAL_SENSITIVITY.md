# Stage 3.3.6 execution guide

## 1. Purpose and stopping rule

This overlay answers three questions before the final heavy operator search is frozen:

1. Do saved Sobol predictions contain phenotype-compatible operators that the old same-point/same-current balanced score obscured?
2. Does one common MFA family and direction work with different phenotype-level magnitudes?
3. Does effective barium behavior saturate near \(g_{Kir}=0\)?

The overlay first reuses existing prediction files without ODE calls, then performs two small, explicitly approved simulation audits. It does **not** launch the final heavy search.

## 2. Set the current configuration

From the installed `pipeline/` directory:

```bash
RCONFIG="configs/stage33_local_realized_core.json"
```

Limit numerical-library threading:

```bash
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
```

## 3. Refresh provenance after installation

The overlay changes Stage-3.3 code, so refresh the implementation signature. This does not rerun source generation, the atlas, the classifier, the manifold, or Sobol convergence.

```bash
python -u prepare_stage33.py \
  --config "$RCONFIG" \
  2>&1 | tee stage33_v336_prepare_refresh.log
```

```bash
python validate_stage33.py \
  --config "$RCONFIG" \
  --stage prepare
```

The reported pipeline version should be:

```text
3.3.6-differential-sensitivity-profile-audit
```

## 4. Static and data preflight

```bash
python -u run_stage33_differential_sensitivity.py \
  --config "$RCONFIG" \
  --start-at preflight \
  --through preflight \
  2>&1 | tee stage33_v336_preflight.log
```

```bash
python validate_stage33_differential_sensitivity.py \
  --config "$RCONFIG" \
  --stage preflight
```

For the user's current run, the expected inventory is:

- 20 strict Core sources: 12 DH and 8 VH;
- six frozen currents per source;
- 48 convergence checkpoint files;
- 12 families;
- four Sobol scrambles;
- complete MFA/BARIUM DH/VH empirical LOO-CV radii.

Stop if any checkpoint, source-current profile, or predictive radius is missing.

## 5. No-new-ODE rescore of the completed convergence experiment

```bash
caffeinate -i python -u run_stage33_differential_sensitivity.py \
  --config "$RCONFIG" \
  --start-at rescore \
  --through rescore \
  --ray-candidate-pool 128 \
  --ray-cosine-threshold 0.98 \
  2>&1 | tee stage33_v336_rescore.log
```

This reads the 48 completed convergence checkpoint files and computes:

- strict fixed-radius acceptance;
- empirical LOO-CV predictive compatibility;
- regional Gaussian log-likelihood margins;
- equal-current whole-profile scores;
- CV-radius reliability-weighted sensitivity scores;
- H0, H1, ordered H1, H2, and H3 tables;
- current-window tables for selected candidates.

It performs zero new ODE simulations. It may still take substantial time because it reads and aggregates approximately 2.36 million saved prediction rows.

Validate:

```bash
python validate_stage33_differential_sensitivity.py \
  --config "$RCONFIG" \
  --stage rescore
```

## 6. Synchronized whole-cell bootstrap

Build a 1,000-replicate bootstrap in which the same resampled cell identities are used across all six currents:

```bash
caffeinate -i python -u run_stage33_differential_sensitivity.py \
  --config "$RCONFIG" \
  --start-at profile-bootstrap \
  --through bootstrap-candidates \
  --profile-bootstrap-reps 1000 \
  2>&1 | tee stage33_v336_profile_bootstrap.log
```

Validate both phases:

```bash
python validate_stage33_differential_sensitivity.py \
  --config "$RCONFIG" \
  --stage profile-bootstrap
```

```bash
python validate_stage33_differential_sensitivity.py \
  --config "$RCONFIG" \
  --stage bootstrap-candidates
```

This stage runs no ODE simulations.

## 7. First review packet and figures

```bash
python -u run_stage33_differential_sensitivity.py \
  --config "$RCONFIG" \
  --start-at review \
  --through figures \
  2>&1 | tee stage33_v336_first_review.log
```

Validate:

```bash
python validate_stage33_differential_sensitivity.py \
  --config "$RCONFIG" \
  --stage review
```

```bash
python validate_stage33_differential_sensitivity.py \
  --config "$RCONFIG" \
  --stage figures
```

Primary review files:

```text
stage33_ds_hypothesis_comparison.csv
stage33_ds_H0_preferred_shared_point.csv
stage33_ds_H1_preferred_sampled_direction.csv
stage33_ds_H1_ordered_preferred_sampled_direction.csv
stage33_ds_H2_preferred_same_family.csv
stage33_ds_H3_phenotype_specific_best.csv
stage33_ds_candidate_current_windows.csv
stage33_ds_bootstrap_candidate_bootstrap_phenotype_scores.csv
stage33_ds_review_summary.md
```

The sampled H1 analysis is exploratory because it compares approximately collinear points that happened to be present in the global Sobol designs.

## 8. Exact old-MFA point and phenotype-sensitivity ray

This is the first new ODE phase. It is deliberately approval-gated.

```bash
caffeinate -i python -u run_stage33_differential_sensitivity.py \
  --config "$RCONFIG" \
  --start-at old-mfa \
  --through mfa-ray \
  --resume \
  --approve-targeted-mfa-simulations \
  2>&1 | tee stage33_v336_exact_MFA_and_ray.log
```

The command first requires the exact saved Stage-3.2 preferred MFA point. Do not add `--allow-documented-old-mfa-fallback` unless the exact resolver stops and the saved Stage-3.2 table has been manually inspected.

Expected workloads for 20 sources:

- exact old MFA point: 120 perturbation simulations;
- 21-point MFA ray: 2,520 perturbation simulations.

Validate:

```bash
python validate_stage33_differential_sensitivity.py \
  --config "$RCONFIG" \
  --stage old-mfa
```

```bash
python validate_stage33_differential_sensitivity.py \
  --config "$RCONFIG" \
  --stage mfa-ray
```

The ray permits only phenotype-level magnitudes. It never selects a separate value by source or current.

## 9. Bootstrap the targeted MFA results and rebuild review products

```bash
caffeinate -i python -u run_stage33_differential_sensitivity.py \
  --config "$RCONFIG" \
  --start-at bootstrap-targeted \
  --through figures \
  2>&1 | tee stage33_v336_MFA_targeted_review.log
```

```bash
python validate_stage33_differential_sensitivity.py \
  --config "$RCONFIG" \
  --stage bootstrap-targeted
```

```bash
python validate_stage33_differential_sensitivity.py \
  --config "$RCONFIG" \
  --stage review
```

```bash
python validate_stage33_differential_sensitivity.py \
  --config "$RCONFIG" \
  --stage figures
```

Key MFA files:

```text
stage33_ds_exact_old_MFA_point.json
stage33_ds_exact_old_MFA_current_phenotype.csv
stage33_ds_exact_old_MFA_phenotype_scores.csv
stage33_ds_exact_old_MFA_shared_profile_score.csv
stage33_ds_MFA_sensitivity_ray_points.csv
stage33_ds_MFA_sensitivity_ray_phenotype_scores.csv
stage33_ds_MFA_sensitivity_ray_H0_H1_summary.csv
stage33_ds_MFA_sensitivity_ray_LOSO_summary.csv
stage33_ds_MFA_sensitivity_ray_LOCO_summary.csv
stage33_ds_MFA_sensitivity_ray_bootstrap_phenotype_scores.csv
```

Stop and review these before any final heavy search architecture is selected.

## 10. Optional exact-zero/near-zero barium audit

The barium diagnostic is separate and approval-gated:

```bash
caffeinate -i python -u run_stage33_differential_sensitivity.py \
  --config "$RCONFIG" \
  --start-at barium-zero \
  --through barium-zero \
  --resume \
  --approve-barium-zero-sweep \
  2>&1 | tee stage33_v336_barium_zero.log
```

Default effective Kir factors:

```text
0, 1e-6, 1e-5, 1e-4, 1e-3, 0.003162277660168379, 0.01
```

With two leading families, the maximum workload is approximately 5,040 source-current simulations; deduplication may reduce it.

Validate:

```bash
python validate_stage33_differential_sensitivity.py \
  --config "$RCONFIG" \
  --stage barium-zero
```

Bootstrap and finalize the review products:

```bash
python -u run_stage33_differential_sensitivity.py \
  --config "$RCONFIG" \
  --start-at bootstrap-barium \
  --through final-figures \
  2>&1 | tee stage33_v336_barium_final_review.log
```

Then validate `bootstrap-targeted`, `review`, and `figures` again.

## 11. Decision boundary before the final heavy search

Use all of the following together:

- strict chi-square acceptance;
- empirical predictive compatibility;
- expected-versus-other whole-profile margin;
- whole-cell bootstrap probabilities;
- leave-one-source-out results;
- leave-one-current-out results;
- phenotype-specific current windows;
- operator-family/direction agreement;
- barium zero-saturation behavior.

Do not select H0/H1/H2/H3 after seeing a final heavy-search result. Freeze the architecture first.

## 12. Archive the diagnostic output

```bash
STAGE33="$(python - <<'PY'
import json
print(json.load(open('configs/stage33_local_realized_core.json'))['output_dir'])
PY
)"

cd "$STAGE33"
find . -type f -print0 | sort -z | xargs -0 shasum -a 256 \
  > STAGE33_V336_DIAGNOSTIC_FILE_SHA256.txt
```

The Stage 2–3.2 trees remain read-only and should be archived independently.
