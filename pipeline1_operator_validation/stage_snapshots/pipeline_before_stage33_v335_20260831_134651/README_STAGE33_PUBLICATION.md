# Stage 3.3.3 publication orchestration — execution guide

This release supersedes all earlier Stage-3.3 overlays. Stage 2, Stage 3,
Stage 3.1, and Stage 3.2 are read-only inputs.

## 1. Install transactionally

Unpack the release bundle outside the project, dry-run the installer, then
apply it. The installer backs up and removes all old Stage-3.3 paths before
copying the new payload and verifies that upstream Stage 2–3.2 code hashes are
unchanged.

## 2. Static preflight

From the installed pipeline directory:

```bash
python -m pip install -r requirements_stage33.txt
python run_stage33_final_preflight.py --pipeline-root .
```

Do not continue unless it prints `STAGE 3.3 FINAL PREFLIGHT: PASS`.

## 3. Generate separate local configurations

```bash
RESULTS_PARENT="/ABSOLUTE/PATH/TO/results"

python configure_stage33_final.py \
  --pipeline-root . \
  --stage2-results "$RESULTS_PARENT/complete_data_top300_stage2" \
  --stage3-results "$RESULTS_PARENT/complete_data_top300_stage3_generalized_operator" \
  --stage31-32-results "$RESULTS_PARENT/complete_data_top300_stage31_32_source_completion" \
  --output-parent "$RESULTS_PARENT"
```

This creates distinct:

```text
configs/stage33_local_quickcheck.json
configs/stage33_local_publication.json
```

## 4. Rerun the complete diagnostic quickcheck after installation

Because v3.3.3 changes the cross-current challenge forcing and publication
safeguards, do not reuse the previous Stage-3.3 diagnostic output as a code
validation result.

```bash
python run_stage33_final_quickcheck.py \
  --pipeline-root . \
  --config configs/stage33_local_quickcheck.json \
  --archive-existing-output
```

The quickcheck is intentionally limited to preparation, enrichment/audit,
structural validation, shortage-allowed seed selection, one-source six-current
stimulation, one-source profile structural validation, and classifier
calibration. It does not expose operator discovery or confirmation.

## 5. Verify the publication contract

```bash
python verify_stage33_corrections.py
python verify_stage33_design.py \
  --config configs/stage33_local_publication.json
```

Expected key design quantities:

```text
60 final sources
40 discovery sources
20 confirmation sources
360 frozen source-current profiles
12 operator families
558720 full discovery-screen predictions
92160 full discovery-refinement predictions
```

## 6. Publication Phase A — build and freeze the source panel

```bash
CONFIG="configs/stage33_local_publication.json"

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1

caffeinate -i python -u run_stage33_publication.py \
  --pipeline-root . \
  --config "$CONFIG" \
  --through freeze-sources \
  --archive-existing-output \
  --resume \
  2>&1 | tee stage33_publication_phase_A.log
```

The runner validates every material boundary. It stops on a real shortage; it
does not duplicate sources, borrow across current, promote Broad sources to
Core, or weaken structural/gate rules.

Do not continue unless the source validator confirms exactly 30 DH Core and 30
VH Core unique sources, 360 profiles, 40 discovery sources, 20 confirmation
sources, and zero parent-lineage overlap.

## 7. Publication Phase B — calibration, manifold, convergence, operator pilot

Run without approval of the expensive screen:

```bash
caffeinate -i python -u run_stage33_publication.py \
  --pipeline-root . \
  --config "$CONFIG" \
  --start-at classifier \
  --through operator-full-screen \
  --resume \
  2>&1 | tee stage33_publication_phase_B.log
```

The runner intentionally stops before `operator-full-screen` with
`STOP_REVIEW_REQUIRED`.

Review at minimum:

```text
stage33_sobol_convergence_review.csv
stage33_sobol_convergence_summary.csv
stage33_sobol_convergence_winners.csv
stage33_operator_scores_pilot_discovery_final.csv
stage33_preferred_operator_pilot_discovery_final.csv
stage33_operator_refinement_seeds_pilot_discovery.csv
```

Do not approve the full screen solely because one pilot score is high. Check
budget gain, scramble dispersion, current coverage, boundary proximity,
regional specificity, wrong-region-only behavior, and seed-diversity flags.

## 8. Publication Phase C — full discovery, refinement, and basin gate

After accepting the convergence/pilot review:

```bash
caffeinate -i python -u run_stage33_publication.py \
  --pipeline-root . \
  --config "$CONFIG" \
  --start-at operator-full-screen \
  --through basins \
  --resume \
  --approve-expensive-search \
  2>&1 | tee stage33_publication_phase_C.log
```

Review:

```text
stage33_preferred_operator_full_discovery_final.csv
stage33_operator_basin_summary.csv
stage33_confirmatory_operator_registry.csv
stage33_basin_review.json
```

A target without a basin-supported operator remains a negative result. Do not
manually substitute an isolated point.

## 9. Publication Phase D — expose held-out confirmation only after basin review

After accepting the basin registry:

```bash
caffeinate -i python -u run_stage33_publication.py \
  --pipeline-root . \
  --config "$CONFIG" \
  --start-at confirmation-locked \
  --through figures \
  --approve-confirmation \
  2>&1 | tee stage33_publication_phase_D.log
```

This runs locked confirmation, FIM-null pilot/full robustness, sequential
MFA→Barium, and final figures. The source/stimulation profile is never retuned.

## 10. Final validation

```bash
python validate_stage33.py --config "$CONFIG" --stage sources
python validate_stage33.py --config "$CONFIG" --stage classifier
python validate_stage33.py --config "$CONFIG" --stage manifold
python validate_stage33.py --config "$CONFIG" --stage convergence
python validate_stage33.py --config "$CONFIG" --stage operators-final --profile full
python validate_stage33.py --config "$CONFIG" --stage basins
python validate_stage33.py --config "$CONFIG" --stage confirmation
python validate_stage33.py --config "$CONFIG" --stage fim-null
python validate_stage33.py --config "$CONFIG" --stage sequential
python validate_stage33.py --config "$CONFIG" --stage figures
```

## 11. Archive

After all requested publication stages are complete, hash and archive only the
Stage-3.3 result root. Preserve Stage 2–3.2 separately and unchanged.
