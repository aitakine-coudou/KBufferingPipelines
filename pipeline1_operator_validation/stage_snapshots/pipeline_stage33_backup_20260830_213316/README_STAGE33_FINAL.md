# Stage 3.3 final: gate-aware multi-current source completion and locked confirmation

Stage 3.3 is the final read-only extension of the completed Stage-2, Stage-3, and Stage-3.1/3.2 analyses. It does not overwrite any upstream table. It addresses the last inferential gap: a source discovered at one current must become one fixed intrinsic astrocyte configuration that remains CONTROL-compatible over all six currents under a frozen, physically calibrated stimulation profile. Pharmacological operators are then discovered on parent-lineage-separated sources and tested without stimulation retuning.

## Scientific architecture

```text
Stage 3.3A  CONTROL-only, current-stratified DH enrichment
            + explicit DH gate-suppression challenge at 150/175 nA
            + VH low-current gate-recruitment audit at 50/75 nA
            + optional CONTROL-only VH completion if needed

Stage 3.3B  same intrinsic source × six current-specific stimulation vectors
            independent-best upper bound
            regularized, near-nominal, smooth six-current stimulation path
            Core/Broad/Intermediate/Local source tiers
            six-current physical and structural validation

Stage 3.3C  freeze 30 unique DH Core + 30 unique VH Core sources
            freeze one six-current stimulation profile per source
            parent-lineage-separated discovery/confirmation split

Stage 3.3D  experimental DH/VH/abstain classifier calibration
            constrained source-manifold audit
            replicated Sobol convergence
            12 nested shared operator families
            local operator-basin analysis

Stage 3.3E  locked confirmation, negative controls, FIM-null robustness
            sequential CONTROL → MFA → MFA+Ba on the same source
```

## Gate-aware source policy

The pipeline does not demand the same absolute gate state at every load. It tests the biologically difficult current ranges explicitly:

- **DH retention challenge:** a DH source must remain locally dominated and weakly recruited at 150 and 175 nA. The DH synthesis search can shift the gate midpoint by as much as +120 mM and reduce gate slope, even when the parent was discovered at 50 nA.
- **VH low-current challenge:** a VH source must show substantial gate opening and spatial recruitment at 50 and 75 nA. The existing VH library is audited first. If fewer than 30 sources meet the low-current requirement, an optional CONTROL-only VH enrichment branch lowers the midpoint, increases spatial capacity and recruitment, and reduces Kir contribution.

Default primary thresholds are declared in the JSON configuration:

```text
DH at 150/175 nA:
  gate_end <= 0.25
  dKs activation <= 0.25
  local/proximal D_F and D_I

VH at 50/75 nA:
  gate_end >= 0.75
  dKs activation >= 0.50
  spatial/proximal D_F and D_I
```

These are model-internal source-design constraints, not experimental observables. All accepted sources must independently pass pooled CONTROL voltage covariance, physical sanity, and structural robustness.

## Source identity and stimulation identity

One final source is:

```text
one fixed intrinsic parameter vector theta_s
+
one frozen six-current stimulation profile U_s
```

The intrinsic hash excludes:

```text
current_na
K_bath_value_middle
epsilon_effective_stim
eps_middle
```

The stimulation path may differ across sources and currents, but it is selected only inside the previously calibrated Kbath/epsilon window and is frozen before pharmacological discovery.

## Multi-current stimulation evidence levels

For every source and current, the pipeline reports:

1. **Independent current-specific best:** optimistic upper bound.
2. **Regularized source-specific path:** primary source-construction rule; maximizes accepted currents, remains near calibration, and changes smoothly over current.
3. **Shared current calibration:** secondary population-level calibration test.

Source tiers are assigned from the regularized path:

```text
Core         6/6 currents accepted
Broad        5/6
Intermediate 3–4/6
Local        1–2/6
Rejected     0/6
```

A Core source must additionally pass the phenotype-specific gate policy, physical sanity, and all six structural analyses.

## Final source split

The primary target is:

```text
30 unique DH Core sources
30 unique VH Core sources
60 intrinsic sources total
360 frozen source-current rows
```

The final split is by parent lineage:

```text
Discovery:    20 DH + 20 VH
Confirmation: 10 DH + 10 VH
```

No parent lineage may occur in both panels.

## Final operator catalogue

The confirmatory catalogue contains 12 families and no Kir-rectification coordinate.

```text
6 MFA spatial/gate families
6 corresponding MFA×gKir BARIUM families
```

Every BARIUM family is the corresponding MFA family with one additional logarithmically sampled gKir factor. Identity and biological-anchor points are explicit.

## Experimental classifier

Regional inference is calibrated from the independent experimental cells, not from model sources. The package computes:

- leave-one-cell-out shrinkage LDA (primary);
- leave-one-cell-out shrinkage QDA-like sensitivity analysis;
- cell-level bootstrap classifier draws;
- current-specific abstention margins.

Joint covariance acceptance is retained. Region-specific classification can be DH, VH, overlap/abstain, or outside both.

## Operator discovery and confirmation

Discovery uses only the 40 discovery sources. Confirmation sources remain untouched until family, point/basin, classifier and success criteria are frozen.

The primary shared score is parent-lineage weighted and current balanced. The ranking favors:

1. number of currents with nonzero DH and VH success;
2. lower quartile of the six current-specific balanced pass fractions;
3. mean current-balanced pass;
4. continuous expected-region margin;
5. regional specificity and low wrong-region behavior;
6. correct mechanistic direction;
7. lower experimental distance and lower complexity.

The final layer also performs:

- independently scrambled nested Sobol convergence;
- local operator-basin jitter;
- identity, label-permutation and operator-reversal controls;
- FIM-null source perturbations retained only if CONTROL-equivalent;
- sequential CONTROL→MFA→MFA+Ba on the same source.

---

# Installation

## 1. Back up the current pipeline

```bash
cd "/Users/tng/Documents/GPT_iNTRO_REVISIONS/1st_article_review/Results_figures/final_pipeline/test_pipline/astrocyte_complete_data_operator_validation"

STAMP="$(date +%Y%m%d_%H%M%S)"
cp -R pipeline "pipeline_before_stage33_final_${STAMP}"
```

## 2. Install the overlay

```bash
unzip -oq ~/Downloads/astrocyte_stage33_final_gate_aware_extension.zip -d .
cd pipeline
```

This overlay adds `stage33/`, new entry-point scripts, configurations and tests. It does not replace `astrodeg/`, `stage3/`, `stage31/` or `stage32/`.

## 3. Install dependencies

```bash
python -m pip install -r requirements_stage33.txt
```

## 4. Compile

```bash
python -m compileall -q \
  stage33 \
  prepare_stage33.py \
  run_stage33_dh_enrichment.py \
  run_stage33_vh_low_current_audit.py \
  run_stage33_vh_enrichment.py \
  run_stage33_structural.py \
  select_stage33_origin_seeds.py \
  run_stage33_stimulation_profiles.py \
  run_stage33_profile_structural.py \
  freeze_stage33_sources.py \
  calibrate_stage33_classifier.py \
  build_stage33_source_manifold.py \
  build_stage33_prior.py \
  run_stage33_sobol_convergence.py \
  run_stage33_operators.py \
  run_stage33_operator_basins.py \
  run_stage33_confirmation.py \
  run_stage33_sequential_barium.py \
  plot_stage33.py \
  validate_stage33.py \
  verify_stage33_design.py
```

No output means compilation passed.

## 5. Run tests

```bash
python -m pytest -q tests/test_stage33.py
```

Expected:

```text
............                                                     [100%]
```

Run all extension tests:

```bash
python -m pytest -q \
  tests/test_stage3.py \
  tests/test_stage31_32.py \
  tests/test_stage33.py
```

Expected total in the supplied code base: 35 passing tests.

---

# Configuration

```bash
CONFIG="configs/stage33_publication.json"
QCONFIG="configs/stage33_quickcheck.json"

STAGE33="/Users/tng/Documents/GPT_iNTRO_REVISIONS/1st_article_review/Results_figures/final_pipeline/test_pipline/results/complete_data_top300_stage33_final_gate_aware_confirmation"

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
```

Inspect:

```bash
cat "$CONFIG"
python verify_stage33_design.py --config "$CONFIG"
```

The verifier must report 12 operator families, DH high-current challenges `[150,175]`, VH low-current challenges `[50,75]`, 60 final intrinsic sources, and 360 frozen source-current profiles.

---

# Isolated quick check

The quick configuration writes to a separate output directory.

## Q1. Prepare and hash upstream inputs

```bash
python -u prepare_stage33.py --config "$QCONFIG" 2>&1 | tee stage33_quick_prepare.log
python validate_stage33.py --config "$QCONFIG" --stage prepare
```

## Q2. DH gate-aware enrichment pilot

```bash
python -u run_stage33_dh_enrichment.py \
  --config "$QCONFIG" --profile pilot --limit-parents 1 \
  2>&1 | tee stage33_quick_DH_enrichment.log

python validate_stage33.py \
  --config "$QCONFIG" --stage enrichment --profile pilot
```

Inspect the `c150__*` and `c175__*` columns in the prediction table. The source is not shortlisted solely because it fits its origin current.

## Q3. VH low-current audit

```bash
python -u run_stage33_vh_low_current_audit.py \
  --config "$QCONFIG" 2>&1 | tee stage33_quick_VH_audit.log

python validate_stage33.py --config "$QCONFIG" --stage vh-audit
```

If the audit reports a shortage, run the optional pilot:

```bash
python -u run_stage33_vh_enrichment.py \
  --config "$QCONFIG" --profile pilot \
  2>&1 | tee stage33_quick_VH_enrichment.log
```

## Q4. Structural pilot

```bash
python -u run_stage33_structural.py \
  --config "$QCONFIG" --profile pilot --phenotype both --limit 2 \
  2>&1 | tee stage33_quick_structural.log

python validate_stage33.py \
  --config "$QCONFIG" --stage structural --profile pilot
```

## Q5. Select diagnostic origin-current DH seeds

```bash
python -u select_stage33_origin_seeds.py \
  --config "$QCONFIG" --profile pilot --allow-shortage \
  2>&1 | tee stage33_quick_origin_seeds.log
```

## Q6. One-source multi-current stimulation check

```bash
python -u run_stage33_stimulation_profiles.py \
  --config "$QCONFIG" --profile pilot --phase all --limit-sources 1 \
  2>&1 | tee stage33_quick_stimulation.log

python validate_stage33.py --config "$QCONFIG" --stage stimulation --profile pilot
python validate_stage33.py --config "$QCONFIG" --stage profiles --profile pilot
```

This executes 6 currents × 25 stimulation points for one fixed intrinsic source.

## Q7. Classifier quick check

```bash
python -u calibrate_stage33_classifier.py \
  --config "$QCONFIG" 2>&1 | tee stage33_quick_classifier.log

python validate_stage33.py --config "$QCONFIG" --stage classifier
```

A small quick run is not intended to create the final 60-source library. Stop and inspect all logs before publication-scale work.

---

# Publication Stage 3.3A — gate-aware source completion

## A1. Start a clean output root

```bash
if [ -d "$STAGE33" ]; then
  mv "$STAGE33" "${STAGE33}_before_restart_${STAMP}"
fi

python -u prepare_stage33.py --config "$CONFIG" 2>&1 | tee stage33_prepare.log
python validate_stage33.py --config "$CONFIG" --stage prepare
```

## A2. DH enrichment pilot

```bash
python -u run_stage33_dh_enrichment.py \
  --config "$CONFIG" --profile pilot --limit-parents 2 \
  2>&1 | tee stage33_DH_enrichment_pilot.log

python validate_stage33.py \
  --config "$CONFIG" --stage enrichment --profile pilot
```

Inspect:

```text
stage33_DH_enrichment_predictions_pilot.csv.gz
stage33_DH_structural_shortlist_pilot.csv
```

The pilot should contain explicit 150/175-nA gate challenge metrics.

## A3. Full DH enrichment

The publication search uses up to 12 parents/current, six families and 96 Sobol points/family. Each candidate is evaluated at its origin current and the declared high-current challenge currents.

```bash
caffeinate -i python -u run_stage33_dh_enrichment.py \
  --config "$CONFIG" --profile full \
  2>&1 | tee stage33_DH_enrichment_full.log

python validate_stage33.py \
  --config "$CONFIG" --stage enrichment --profile full
```

## A4. VH low-current audit and conditional completion

```bash
python -u run_stage33_vh_low_current_audit.py \
  --config "$CONFIG" 2>&1 | tee stage33_VH_low_current_audit.log

python validate_stage33.py --config "$CONFIG" --stage vh-audit
```

Read `stage33_VH_low_current_gate_audit_summary.json`. If `enrichment_recommended` is true:

```bash
caffeinate -i python -u run_stage33_vh_enrichment.py \
  --config "$CONFIG" --profile full \
  2>&1 | tee stage33_VH_enrichment_full.log
```

## A5. Structural and NESS validation

```bash
caffeinate -i python -u run_stage33_structural.py \
  --config "$CONFIG" --profile full --phenotype both \
  2>&1 | tee stage33_enrichment_structural_full.log

python validate_stage33.py \
  --config "$CONFIG" --stage structural --profile full
```

## A6. Select up to 30 independent DH seeds per origin current

```bash
python -u select_stage33_origin_seeds.py \
  --config "$CONFIG" --profile full \
  2>&1 | tee stage33_origin_seed_selection.log
```

Do not use `--allow-shortage` for the primary publication analysis. If a current has a shortage, inspect the coverage table before changing bounds.

---

# Publication Stage 3.3B — construct complete six-current cell profiles

## B1. Run the full stimulation scan

For every unique candidate source:

```text
6 currents × 5 Kbath values × 5 effective-epsilon values = 150 simulations/source
```

```bash
caffeinate -i python -u run_stage33_stimulation_profiles.py \
  --config "$CONFIG" --profile full --phase scan --resume \
  2>&1 | tee stage33_stimulation_scan_full.log

python validate_stage33.py \
  --config "$CONFIG" --stage stimulation --profile full
```

## B2. Construct regularized stimulation profiles

```bash
python -u run_stage33_stimulation_profiles.py \
  --config "$CONFIG" --profile full --phase postprocess \
  2>&1 | tee stage33_stimulation_postprocess_full.log

python validate_stage33.py \
  --config "$CONFIG" --stage profiles --profile full
```

Inspect:

```text
stage33_stimulation_best_per_source_current_full.csv
stage33_stimulation_regularized_path_full.csv
stage33_source_multicurrent_qualification_full.csv
```

The primary tier comes from the regularized path, not the independent-best upper bound.

## B3. Six-current structural validation

```bash
caffeinate -i python -u run_stage33_profile_structural.py \
  --config "$CONFIG" --profile full \
  2>&1 | tee stage33_profile_structural_full.log

python validate_stage33.py \
  --config "$CONFIG" --stage profile-structural --profile full
```

## B4. Freeze 60 unique Core sources

```bash
python -u freeze_stage33_sources.py \
  --config "$CONFIG" --profile full \
  2>&1 | tee stage33_freeze_sources.log

python validate_stage33.py --config "$CONFIG" --stage sources
```

Required:

```text
30 unique DH Core
30 unique VH Core
60 sources
360 source-current profiles
40 discovery / 20 confirmation
zero parent-lineage overlap
```

The frozen stimulation profile is not changed during later pharmacology.

---

# Publication Stage 3.3C — calibration and source-manifold audit

## C1. Experimental regional classifier

```bash
python -u calibrate_stage33_classifier.py \
  --config "$CONFIG" 2>&1 | tee stage33_classifier.log

python validate_stage33.py --config "$CONFIG" --stage classifier
```

## C2. Source-manifold audit

```bash
caffeinate -i python -u build_stage33_source_manifold.py \
  --config "$CONFIG" \
  2>&1 | tee stage33_source_manifold.log

python validate_stage33.py --config "$CONFIG" --stage manifold
```

This is a constrained source-space connectivity audit, not an equilibrium bifurcation continuation.

---

# Publication Stage 3.3D — operator discovery

## D1. Build the previous-screen proposal prior

```bash
python -u build_stage33_prior.py \
  --config "$CONFIG" 2>&1 | tee stage33_prior.log
```

The old million-point screen is used only to focus 128 of the 194 points/family. Sixty-four points/family always cover the full range.

## D2. Replicated Sobol convergence pilot

```bash
caffeinate -i python -u run_stage33_sobol_convergence.py \
  --config "$CONFIG" --max-budget 64 \
  2>&1 | tee stage33_sobol_convergence_64.log

python validate_stage33.py --config "$CONFIG" --stage convergence
```

If clean, run the full declared convergence experiment:

```bash
caffeinate -i python -u run_stage33_sobol_convergence.py \
  --config "$CONFIG" --max-budget 512 --resume \
  2>&1 | tee stage33_sobol_convergence_512.log
```

This is a separate computational experiment. Inspect convergence curves before accepting the final search budget.

## D3. Verify design

```bash
python verify_stage33_design.py --config "$CONFIG"
python validate_stage33.py --config "$CONFIG" --stage design
```

## D4. Operator discovery pilot

```bash
caffeinate -i python -u run_stage33_operators.py \
  --config "$CONFIG" --profile pilot --phase screen \
  2>&1 | tee stage33_operator_pilot_screen.log

python validate_stage33.py \
  --config "$CONFIG" --stage operators-screen --profile pilot \
  --require-zero-simulation-failures

python -u run_stage33_operators.py \
  --config "$CONFIG" --profile pilot --phase screen-postprocess \
  2>&1 | tee stage33_operator_pilot_screen_postprocess.log

caffeinate -i python -u run_stage33_operators.py \
  --config "$CONFIG" --profile pilot --phase refine \
  2>&1 | tee stage33_operator_pilot_refine.log

python -u run_stage33_operators.py \
  --config "$CONFIG" --profile pilot --phase final \
  2>&1 | tee stage33_operator_pilot_final.log

python validate_stage33.py \
  --config "$CONFIG" --stage operators-final --profile pilot
```

## D5. Full discovery screen

The primary design uses 40 discovery sources × six currents, 12 families and 194 points/family:

```text
558,720 source-current predictions
```

```bash
caffeinate -i python -u run_stage33_operators.py \
  --config "$CONFIG" --profile full --phase screen --resume \
  2>&1 | tee stage33_operator_full_screen.log

python validate_stage33.py \
  --config "$CONFIG" --stage operators-screen --profile full
```

## D6. Score and create four distinct seeds/family

```bash
python -u run_stage33_operators.py \
  --config "$CONFIG" --profile full --phase screen-postprocess \
  2>&1 | tee stage33_operator_full_screen_postprocess.log
```

## D7. Full refinement

```bash
caffeinate -i python -u run_stage33_operators.py \
  --config "$CONFIG" --profile full --phase refine --resume \
  2>&1 | tee stage33_operator_full_refine.log

python -u run_stage33_operators.py \
  --config "$CONFIG" --profile full --phase final \
  2>&1 | tee stage33_operator_full_final.log

python validate_stage33.py \
  --config "$CONFIG" --stage operators-final --profile full
```

## D8. Operator-basin analysis

```bash
caffeinate -i python -u run_stage33_operator_basins.py \
  --config "$CONFIG" --profile full \
  2>&1 | tee stage33_operator_basins.log

python validate_stage33.py --config "$CONFIG" --stage basins
```

---

# Publication Stage 3.3E — locked confirmation

## E1. Locked confirmation and controls

```bash
caffeinate -i python -u run_stage33_confirmation.py \
  --config "$CONFIG" --phase locked \
  2>&1 | tee stage33_locked_confirmation.log

python validate_stage33.py --config "$CONFIG" --stage confirmation
```

Controls include identity, phenotype-label permutation and operator reversal.

## E2. FIM-null robustness

Pilot:

```bash
caffeinate -i python -u run_stage33_confirmation.py \
  --config "$CONFIG" --phase fim-null --limit-sources 2 \
  2>&1 | tee stage33_FIM_null_pilot.log
```

Full:

```bash
caffeinate -i python -u run_stage33_confirmation.py \
  --config "$CONFIG" --phase fim-null \
  2>&1 | tee stage33_FIM_null_full.log
```

Only CONTROL-equivalent perturbations are used to judge operator stability.

## E3. Sequential CONTROL→MFA→MFA+Ba

```bash
caffeinate -i python -u run_stage33_sequential_barium.py \
  --config "$CONFIG" --panel confirmation \
  2>&1 | tee stage33_sequential_barium.log

python validate_stage33.py --config "$CONFIG" --stage sequential
```

The confirmed MFA operator is frozen first. Only incremental `gki_factor` is varied in the second step.

---

# Figures, validation and archive

## Generate figures

```bash
python -u plot_stage33.py \
  --config "$CONFIG" 2>&1 | tee stage33_plotting.log

python validate_stage33.py --config "$CONFIG" --stage figures
```

## Re-run final validators

```bash
python validate_stage33.py --config "$CONFIG" --stage prepare
python validate_stage33.py --config "$CONFIG" --stage enrichment --profile full
python validate_stage33.py --config "$CONFIG" --stage vh-audit
python validate_stage33.py --config "$CONFIG" --stage structural --profile full
python validate_stage33.py --config "$CONFIG" --stage stimulation --profile full
python validate_stage33.py --config "$CONFIG" --stage profiles --profile full
python validate_stage33.py --config "$CONFIG" --stage profile-structural --profile full
python validate_stage33.py --config "$CONFIG" --stage sources
python validate_stage33.py --config "$CONFIG" --stage classifier
python validate_stage33.py --config "$CONFIG" --stage manifold
python validate_stage33.py --config "$CONFIG" --stage design
python validate_stage33.py --config "$CONFIG" --stage convergence
python validate_stage33.py --config "$CONFIG" --stage operators-final --profile full
python validate_stage33.py --config "$CONFIG" --stage basins
python validate_stage33.py --config "$CONFIG" --stage confirmation
python validate_stage33.py --config "$CONFIG" --stage sequential
python validate_stage33.py --config "$CONFIG" --stage figures
```

## Freeze

```bash
cd "$STAGE33"
find . -type f -print0 | sort -z | xargs -0 shasum -a 256 > STAGE33_FINAL_FILE_SHA256.txt

cd "$(dirname "$STAGE33")"
tar -czf complete_data_top300_stage33_final_gate_aware_confirmation.tar.gz \
  complete_data_top300_stage33_final_gate_aware_confirmation
```

## Interpretation boundary

- Voltage covariance and the regional classifier are experimental cell-level constraints.
- Gate state, spatial flux, hidden `Ko`, mechanism labels and source-manifold structure are model-internal until independently validated.
- Kiani-inspired directions are design priors, not independent validation if they were used in source construction.
- A successful final claim requires a frozen operator basin to outperform negative controls on untouched parent lineages without stimulation retuning.
- Population-level `Ko(t)` validation remains the task of Pipeline 2 after adding neuronal flux `J_N(t)`.
