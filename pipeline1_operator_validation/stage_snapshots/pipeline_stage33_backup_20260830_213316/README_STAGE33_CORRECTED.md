# Stage 3.3 corrected gate-aware confirmatory extension

**Version:** `3.3.2-empty-safe`

This package supersedes every earlier Stage-3.3 bundle. Do **not** reuse Stage-3.3 checkpoints generated with an earlier package. Completed Stage 1, Stage 2, Stage 3, Stage 3.1 and Stage 3.2 results remain read-only inputs and are not modified.

## Scientific architecture

Stage 3.3 is the final confirmatory source/operator layer:

1. CONTROL-only current-stratified DH source enrichment with explicit 150/175-nA gate-retention challenges.
2. VH 50/75-nA low-current recruitment audit and optional CONTROL-only VH completion.
3. Structural/NESS auditing of newly synthesized candidates.
4. Up to 30 independent DH seed candidates per origin current.
5. One fixed intrinsic source tested over all six CONTROL currents using the two-dimensional stimulation vector `(Kbath_middle, epsilon_effective)`.
6. Regularized near-nominal six-current stimulation paths and Core/Broad/Intermediate/Local coverage tiers.
7. Six-current structural validation and freezing of 30 DH Core + 30 VH Core intrinsic sources if available.
8. Parent-lineage-separated discovery and confirmation panels.
9. Experimental DH/VH/abstain classifier calibration.
10. Source-manifold audit in six declared effective coordinates only.
11. Replicated Sobol convergence, 6 MFA families and 6 nested MFA × gKir families, operator-basin analysis.
12. Locked confirmation, negative controls, effective-FIM weak/null-subspace robustness, and sequential CONTROL→MFA→MFA+Ba.

## Important corrections relative to the defective bundle

The corrected package fixes:

- the `current_mechanism` import failure;
- stimulation `Kbath_middle` and `epsilon_effective` propagation to the ODE;
- correct effective-coordinate back-transformations for `alpha_s` and `rho_alpha`;
- Stage-3.1 final source-table phenotype schema handling;
- intrinsic-source hashing, including baseline `eps` and gate-family identity while excluding stimulation coordinates;
- target-current propagation into structural analysis;
- preservation of Stage-3.3 synthesized configuration IDs;
- seven-feature structural covariance alignment;
- structural defaults aligned with the validated Stage-2 pipeline;
- enforcement of the DH high-current gate challenge in the structural shortlist;
- maximin source selection when optional path-cost fields are absent;
- source-manifold interpolation restricted to the six declared intrinsic effective coordinates;
- design-signature checkpoint namespaces;
- actual effective-FIM weak/null-subspace perturbations in the FIM-null confirmation audit.

See `STAGE33_CORRECTION_AUDIT.md` for details.

## Safe installation

From the directory containing the existing `pipeline/` folder:

```bash
cd "/Users/tng/Documents/GPT_iNTRO_REVISIONS/1st_article_review/Results_figures/final_pipeline/test_pipline/astrocyte_complete_data_operator_validation"
STAMP="$(date +%Y%m%d_%H%M%S)"
cp -R pipeline "pipeline_before_stage33_corrected_${STAMP}"
```

Archive any old Stage-3.3 output directory. Do **not** delete or move Stage 1–3.2 outputs.

```bash
STAGE33="/Users/tng/Documents/GPT_iNTRO_REVISIONS/1st_article_review/Results_figures/final_pipeline/test_pipline/results/complete_data_top300_stage33_final_gate_aware_confirmation"
if [ -d "$STAGE33" ]; then
    mv "$STAGE33" "${STAGE33}_from_older_stage33_${STAMP}"
fi
```

Install the corrected overlay:

```bash
unzip -oq ~/Downloads/astrocyte_stage33_corrected_extension.zip -d .
cd pipeline
```

Confirm the version:

```bash
cat STAGE33_CORRECTED_VERSION.txt
```

## Mandatory pre-run validation

```bash
python -m pip install -r requirements_stage33.txt
python -m compileall -q stage33 \
  prepare_stage33.py run_stage33_dh_enrichment.py \
  run_stage33_vh_low_current_audit.py run_stage33_vh_enrichment.py \
  run_stage33_structural.py select_stage33_origin_seeds.py \
  run_stage33_stimulation_profiles.py run_stage33_profile_structural.py \
  freeze_stage33_sources.py calibrate_stage33_classifier.py \
  build_stage33_source_manifold.py build_stage33_prior.py \
  run_stage33_sobol_convergence.py run_stage33_operators.py \
  run_stage33_operator_basins.py run_stage33_confirmation.py \
  run_stage33_sequential_barium.py plot_stage33.py validate_stage33.py \
  verify_stage33_design.py verify_stage33_corrections.py

python verify_stage33_corrections.py
python -m pytest -q tests/test_stage33.py
python -m pytest -q tests/test_stage3.py tests/test_stage31_32.py tests/test_stage33.py
```

Expected for this package:

```text
20 passed          # Stage 3.3 tests
40 passed          # Stage 3 + Stage 3.1/3.2 + Stage 3.3 extension tests
```

Run the full repository suite locally as an additional check:

```bash
python -m pytest -q
```

Legacy tests containing absolute local database paths can only run where those databases exist.

## Configuration

```bash
CONFIG="configs/stage33_publication.json"
QCONFIG="configs/stage33_quickcheck.json"
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
```

Inspect both JSON files and confirm the three read-only input roots and the new Stage-3.3 output root.

```bash
python verify_stage33_design.py --config "$CONFIG"
```

## Mandatory isolated quick check

Run the following before publication-scale computation:

```bash
python -u prepare_stage33.py --config "$QCONFIG"
python validate_stage33.py --config "$QCONFIG" --stage prepare

python -u run_stage33_dh_enrichment.py --config "$QCONFIG" --profile pilot --limit-parents 1
python validate_stage33.py --config "$QCONFIG" --stage enrichment --profile pilot

python -u run_stage33_vh_low_current_audit.py --config "$QCONFIG"
python validate_stage33.py --config "$QCONFIG" --stage vh-audit

python -u run_stage33_structural.py --config "$QCONFIG" --profile pilot --phenotype both --limit 2
python validate_stage33.py --config "$QCONFIG" --stage structural --profile pilot

python -u select_stage33_origin_seeds.py --config "$QCONFIG" --profile pilot --allow-shortage

python -u run_stage33_stimulation_profiles.py --config "$QCONFIG" --profile pilot --phase all --limit-sources 1
python validate_stage33.py --config "$QCONFIG" --stage stimulation --profile pilot
python validate_stage33.py --config "$QCONFIG" --stage profiles --profile pilot

python -u calibrate_stage33_classifier.py --config "$QCONFIG"
python validate_stage33.py --config "$QCONFIG" --stage classifier
```

The one-source stimulation scan must contain exactly `6 × 5 × 5 = 150` rows under the default grid and must show output changes when either `Kbath_middle_mM` or `epsilon_effective_stim` changes.

## Publication Stage 3.3A — gate-aware source completion

```bash
python -u prepare_stage33.py --config "$CONFIG"
python validate_stage33.py --config "$CONFIG" --stage prepare

python -u run_stage33_dh_enrichment.py --config "$CONFIG" --profile pilot --limit-parents 2
caffeinate -i python -u run_stage33_dh_enrichment.py --config "$CONFIG" --profile full --resume
python validate_stage33.py --config "$CONFIG" --stage enrichment --profile full

python -u run_stage33_vh_low_current_audit.py --config "$CONFIG"
python validate_stage33.py --config "$CONFIG" --stage vh-audit
```

If the VH audit recommends completion:

```bash
caffeinate -i python -u run_stage33_vh_enrichment.py --config "$CONFIG" --profile full --resume
```

Structural validation:

```bash
caffeinate -i python -u run_stage33_structural.py --config "$CONFIG" --profile full --phenotype both --resume
python validate_stage33.py --config "$CONFIG" --stage structural --profile full
```

Origin-current DH seed selection:

```bash
python -u select_stage33_origin_seeds.py --config "$CONFIG" --profile full
```

Do not use `--allow-shortage` in the primary publication run.

## Publication Stage 3.3B — full six-current cell construction

```bash
caffeinate -i python -u run_stage33_stimulation_profiles.py --config "$CONFIG" --profile full --phase scan --resume
python validate_stage33.py --config "$CONFIG" --stage stimulation --profile full

python -u run_stage33_stimulation_profiles.py --config "$CONFIG" --profile full --phase postprocess
python validate_stage33.py --config "$CONFIG" --stage profiles --profile full

caffeinate -i python -u run_stage33_profile_structural.py --config "$CONFIG" --profile full --resume
python validate_stage33.py --config "$CONFIG" --stage profile-structural --profile full

python -u freeze_stage33_sources.py --config "$CONFIG" --profile full
python validate_stage33.py --config "$CONFIG" --stage sources
```

The primary design requires 30 unique DH Core and 30 unique VH Core intrinsic sources, each with a frozen six-current stimulation path and no parent-lineage overlap between discovery and confirmation. If that target is not reached, report the shortage rather than duplicating sources or weakening the Core definition.

## Publication Stage 3.3C — classifier and source-manifold audit

```bash
python -u calibrate_stage33_classifier.py --config "$CONFIG"
python validate_stage33.py --config "$CONFIG" --stage classifier

caffeinate -i python -u build_stage33_source_manifold.py --config "$CONFIG"
python validate_stage33.py --config "$CONFIG" --stage manifold
```

## Publication Stage 3.3D — operator discovery

```bash
python -u build_stage33_prior.py --config "$CONFIG"

caffeinate -i python -u run_stage33_sobol_convergence.py --config "$CONFIG" --max-budget 64
python validate_stage33.py --config "$CONFIG" --stage convergence

caffeinate -i python -u run_stage33_sobol_convergence.py --config "$CONFIG" --max-budget 512 --resume
```

Pilot operator sequence:

```bash
python -u run_stage33_operators.py --config "$CONFIG" --profile pilot --phase screen
python -u run_stage33_operators.py --config "$CONFIG" --profile pilot --phase screen-postprocess
python -u run_stage33_operators.py --config "$CONFIG" --profile pilot --phase refine
python -u run_stage33_operators.py --config "$CONFIG" --profile pilot --phase final
```

Then the full discovery sequence:

```bash
caffeinate -i python -u run_stage33_operators.py --config "$CONFIG" --profile full --phase screen --resume
python validate_stage33.py --config "$CONFIG" --stage operators-screen --profile full

python -u run_stage33_operators.py --config "$CONFIG" --profile full --phase screen-postprocess
caffeinate -i python -u run_stage33_operators.py --config "$CONFIG" --profile full --phase refine --resume
python -u run_stage33_operators.py --config "$CONFIG" --profile full --phase final
python validate_stage33.py --config "$CONFIG" --stage operators-final --profile full

caffeinate -i python -u run_stage33_operator_basins.py --config "$CONFIG" --profile full
python validate_stage33.py --config "$CONFIG" --stage basins
```

## Publication Stage 3.3E — locked confirmation

```bash
caffeinate -i python -u run_stage33_confirmation.py --config "$CONFIG" --phase locked
python validate_stage33.py --config "$CONFIG" --stage confirmation

caffeinate -i python -u run_stage33_confirmation.py --config "$CONFIG" --phase fim-null --limit-sources 2
caffeinate -i python -u run_stage33_confirmation.py --config "$CONFIG" --phase fim-null

caffeinate -i python -u run_stage33_sequential_barium.py --config "$CONFIG" --panel confirmation
python validate_stage33.py --config "$CONFIG" --stage sequential
```

The FIM-null phase now uses the Stage-3 effective-6 FIM eigenspaces, requires six-current CONTROL equivalence and structural robustness, and only then tests the frozen pharmacological operator.

## Figures and archive

```bash
python -u plot_stage33.py --config "$CONFIG"
python validate_stage33.py --config "$CONFIG" --stage figures
```

After all validation succeeds:

```bash
cd "$STAGE33"
find . -type f -print0 | sort -z | xargs -0 shasum -a 256 > STAGE33_FILE_SHA256.txt
cd "$(dirname "$STAGE33")"
tar -czf complete_data_top300_stage33_corrected_confirmation.tar.gz \
  complete_data_top300_stage33_final_gate_aware_confirmation
```

## Interpretation boundary

Stage 3.3 may support *DH-like* and *VH-like forward-predictive model sources*. It does not convert Kiani-inspired design features or latent model-predicted `Ko` into independent cell-level measurements. Population-level biological designation remains reserved for the downstream external-validation pipeline.
