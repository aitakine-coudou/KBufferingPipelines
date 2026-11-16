# Stage 3.3.7 — acceptance-first regional profile signatures

Version: `3.3.7-acceptance-profile-signature`

This is an **additive analysis layer** for the installed Stage 3.3.6 workflow. It reads the completed experimental/model tables, keeps the old covariance metrics and source criteria, and writes a new child result directory. It does not install another replacement `stage33` package.

The intended scientific priority is:

1. Expected-region kinetic acceptance; DH/VH overlap is acceptable.
2. Six-current coverage of each fixed intrinsic source, with strict and predictive lanes kept separate.
3. Agreement with the experimental change in the six-current **peak-depolarization** profile: DH change, VH change and DH-minus-VH change.
4. Plateau level, stimulation-end depolarization and correlated three-feature signature as sensitivities; incremental barium rise-time change is secondary.
5. Existing LDA/QDA evidence as an extra classifier-supported match, never a primary rejection or ranking criterion.

The new signature analysis is a declared retrospective extension using the same experimental data. It is not new independent biological validation. A software PASS is not a positive biological result.

## Before starting

Continue in the `astro33` environment that passed your prior tests. Keep the `/Users/tng` compatibility symlink if that is how the old configs locate the new Mac's files. Do not rename your account or rewrite old results.

```bash
PROJECT="/Users/tng/Documents/GPT_iNTRO_REVISIONS/1st_article_review/Results_figures/final_pipeline/test_pipline/astrocyte_complete_data_operator_validation"
RELEASE="$HOME/Downloads/stage33_profile_signature_v337"

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
set -o pipefail
```

`pipefail` makes a failed Python command remain a failure when its output is piped into `tee`.

## 0. Verify and extract the release

Download `stage33_profile_signature_v337.zip` and its checksum file to Downloads.

```bash
cd "$HOME/Downloads"
shasum -a 256 -c stage33_profile_signature_v337_SHA256.txt
unzip -t stage33_profile_signature_v337.zip
unzip -q stage33_profile_signature_v337.zip
```

Extract into a fresh directory. Do not use `unzip -o` to overwrite a different previously extracted release. A successful checksum line ends in `OK`.

## 1. Add the new analysis without replacing existing files

Dry-run:

```bash
python "$RELEASE/install_stage33_profile_signature.py" \
  --project-root "$PROJECT"
```

Apply after checking the printed directory:

```bash
python "$RELEASE/install_stage33_profile_signature.py" \
  --project-root "$PROJECT" \
  --apply
```

Expected ending:

```text
INSTALL: PASS
Existing files unchanged: PASS
```

The installer verifies the payload hash manifest, snapshots the existing pipeline, and adds only absent or byte-identical new files. A different existing destination is refused, not overwritten. Copy failure removes files added in that invocation. Old `stage33/`, configs, simulation outputs and provenance receipts are not edited. An identical reinstall is safe.

```bash
cd "$PROJECT/pipeline"
cat STAGE33_PROFILE_SIGNATURE_VERSION.txt
```

Do **not** rerun `prepare_stage33.py` for this release. Stage 3.3.7 has its own frozen input/code contract. Rewriting an old implementation manifest would obscure which implementation produced earlier outputs.

## 2. Check the environment and run tests

Record, rather than upgrade, the current environment:

```bash
python -V
python -m pip freeze > stage337_environment_before.txt
python -m pip check
```

The new dependency list is `requirements_stage337.txt`. It uses packages already needed by the original analysis, including `statsmodels`. Only if an import is missing, install the missing requirements without a blanket upgrade:

```bash
python -m pip install -r requirements_stage337.txt
```

Compile:

```bash
python -m compileall -q \
  stage337 \
  configure_stage33_profile_signature.py \
  run_stage33_profile_signature.py \
  validate_stage33_profile_signature.py
```

New regression suite:

```bash
python -m pytest -q tests/test_stage337_profile_signature.py
```

This release has **35 new tests**. All 35 passed in the build environment. Dependency warnings are distinct from failed tests.

Also run your existing test files on the workstation; those files are not changed by this installer:

```bash
python -m pytest -q \
  tests/test_stage3.py \
  tests/test_stage31_32.py \
  tests/test_stage33.py \
  tests/test_stage33_final_contract.py \
  tests/test_stage33_publication.py \
  tests/test_stage33_realized_core.py \
  tests/test_stage33_differential_sensitivity.py \
  tests/test_stage337_profile_signature.py
```

The old suite's count depends on the actual installed snapshot. The build report does not claim that the unavailable full Stage-3.3.6 installation was retested here.

## 3. Generate a NEW sidecar config

```bash
RCONFIG="configs/stage33_local_realized_core.json"
PCONFIG="configs/stage33_profile_signature.json"

python configure_stage33_profile_signature.py \
  --base-config "$RCONFIG" \
  --output-config "$PCONFIG" \
  --run-name stage337_acceptance_signature \
  --bootstrap-reps 2000
```

The old config is unchanged. The new output is:

```text
<existing Stage-3.3 output>/stage337_acceptance_signature/
```

The generator deliberately refuses to overwrite an existing sidecar. For a changed design, choose a different config filename AND run name before starting, not an overwrite of a completed contract.

Inspect the sidecar:

```bash
cat "$PCONFIG"
```

Expected datasets, if present on your workstation:

- `convergence`: the exact saved checkpoint namespace, not a mixture of old runs;
- `mfa_ray`: the Stage-3.3.6 exact sensitivity-ray predictions;
- `old_mfa`: the exact historical MFA point evaluated on the full primary panel;
- `pilot`: the completed full-panel pilot/refinement predictions.

They remain separate because the convergence panel has 4 DH + 4 VH while the full primary panel has 12 DH + 8 VH. No result silently pools the two source sets.

Resolve the new output directory:

```bash
OUT="$(python -c 'import json,sys; print(json.load(open(sys.argv[1]))["output_dir"])' "$PCONFIG")"
echo "$OUT"
```

## 4. Freeze and validate the input contract

```bash
python -u run_stage33_profile_signature.py \
  --config "$PCONFIG" --stage preflight \
  2>&1 | tee stage337_preflight.log
```

The preflight verifies:

- all primary sources still satisfy the existing strict six-current CONTROL/physical/gate/mechanism/structural flags;
- every source has exactly six frozen baseline rows;
- experimental conditions remain independent, six currents remain within-cell repeated observations;
- covariance feature order, condition aliases and both saved radii;
- saved prediction schemas and physical/simulation flags;
- source/condition/current correspondence;
- available plateau and stimulation-end fields;
- optional source-script and classifier data availability;
- input/code SHA-256 hashes.

Inspect:

```text
input_schema_inventory.csv
experimental_group_counts.csv
experimental_missingness.csv
acceptance_radii.csv
contract.json
```

A source or operator schema inconsistency stops the analysis with a receipt. Do not edit upstream tables to make a check pass. Explicit alternative file paths can be set in the NEW sidecar before a new preflight; ambiguous input locations are never guessed.

## 5. Reconstruct the experimental profile targets

```bash
caffeinate -i python -u run_stage33_profile_signature.py \
  --config "$PCONFIG" --stage experiment \
  2>&1 | tee stage337_experiment.log
```

This uses the original source-script Gaussian GEE structure:

```text
feature ~ region × condition × centered numeric sweep index
```

It retains Exchangeable working correlation with the original Independence fallback. Sweeps are encoded 1–6, not 50–175; amplitudes therefore have slope units **mV/sweep**. Divide by 25 for mV/nA.

For every contrast and feature, it produces:

```text
delta_DH
delta_VH
delta_DH_minus_VH
```

Contrasts:

```text
CONTROL_to_MFA
CONTROL_to_BARIUM
MFA_to_BARIUM
```

Two thousand independent cell-cluster bootstrap draws resample cells separately in all six condition×region groups, preserving each selected cell's six sweeps. Exactly the same resampling schedule is used across signature features to estimate their joint uncertainty.

Complete balanced features use a verified exact GEE/mean-cell-slope shortcut. Missing plateau values are not imputed: the original GEE is refit on every bootstrap draw retaining its feature-wise missing-row pattern. Bootstrap failures or insufficient data mark a sensitivity as unavailable; they do not silently remove the primary peak signature.

Inspect:

```text
experimental_slopes.csv
experimental_GEE_contrasts.csv
experimental_signature_targets.csv
experimental_fit_audit.json
experimental_multivariate_sensitivity.json
```

Important interpretation:

- Do not expect exact equality to numbers rounded in a slide made from an older data snapshot.
- Confidence intervals describe **population mean condition contrasts**, not intervals for individual biological or model cells.
- A component with a bootstrap interval crossing zero has uncertain direction; no forced sign or equivalence-to-zero claim is added.
- The original whole-feature-family BH correction is not recomputed on this selected feature subset.
- For this data-informed extension, use “primary selected signature” rather than claim a wholly untouched confirmatory experiment.

## 6. Re-score completed simulations — no new ODE calls

```bash
caffeinate -i python -u run_stage33_profile_signature.py \
  --config "$PCONFIG" --stage rescore --resume \
  2>&1 | tee stage337_rescore.log
```

One saved checkpoint is processed at a time. Resume reuses a cached result only when the input and result hashes agree. Existing convergence/ray outputs are not regenerated.

Expected-region acceptance is computed twice using the unchanged registry:

```text
strict_expected = physical AND d_expected <= primary_radius
predictive_expected = physical AND d_expected <= saved_LOO_CV_radius
```

Acceptance by the other region cannot reduce this score. Missing kinetic features follow the verified upstream finite-subspace Mahalanobis rule and are explicitly counted; the layer neither adds imputation nor pretends that a six-feature comparison is seven-feature evidence. Such cases require visual review.

For every source/operator mapping:

- strict and predictive accepted-current counts, from 0 to 6;
- separate 6/6, ≥5/6 and ≥4/6 indicators;
- within-source CONTROL→perturbed sweep-slope changes;
- explicit failure/missingness records.

Six-of-six is a full accepted profile. Four-of-six and five-of-six remain partial profiles. A high cohort average is not labeled a complete model cell.

Main outputs:

```text
<dataset>_point_regions.csv.gz
scan_audit.json
cache/<dataset>/*_profiles.csv.gz
cache/<dataset>/*_points.csv.gz
```

Only newly derived outputs are written. A missing source/current row is an incomplete simulation object, not an opportunity to stitch another source into the profile.

## 7. Compare H0/H1/H2/H3 using acceptance, then peak signatures

```bash
caffeinate -i python -u run_stage33_profile_signature.py \
  --config "$PCONFIG" --stage hypotheses \
  2>&1 | tee stage337_hypotheses.log
```

Each threshold lane is analyzed separately. Ranking first considers balanced full-profile coverage, ≥5/6, ≥4/6 and accepted-current counts; then the primary peak signature. Regional fractions are balanced after calculating each source's whole-profile coverage, not by requiring DH and VH success at the same isolated current.

The peak signature compares the **cohort mean** DH change, VH change and their difference to the experimental bootstrap intervals. All three are required for peak compatibility. An individual model source is never tested against a population-mean confidence interval as if it were a cell-level prediction interval.

H0: identical sampled point for both phenotypes.

H1: same-family approximately collinear sampled points, with the declared cosine cutoff. On the exact MFA ray, the map is an exact common direction. General cloud-based H1 remains approximate.

Ordered H1: MFA only, with VH magnitude no larger than DH magnitude.

H2: same family, different DH/VH points.

H3: potentially different family and point.

H2/H3/H1 pair searches use declared acceptance-only candidate pools (default 128 per region). The complete point tables remain archived. Results disclose truncated pools; they are not claims of global optimum or impossibility outside the tested pool.

Review:

```text
hypothesis_summary.csv
signature_compatible_alternatives.csv
candidate_registry.csv.gz
search_pool_audit.csv
review_summary.csv
```

The summary records the strongest acceptance-first mapping. The alternatives table separately records the strongest peak-compatible mapping found for the same dataset/condition/lane/hypothesis, so a higher-coverage but signature-incompatible point cannot hide a useful lower-coverage match.

A candidate's peak result is cohort-level. Classifier scores and parent lineage are not used in the ranking.

## 8. Generate all finalist feature plots and the secondary classifier layer

```bash
caffeinate -i python -u run_stage33_profile_signature.py \
  --config "$PCONFIG" --stage review \
  2>&1 | tee stage337_review.log
```

This creates figures for **every source and all six currents** of shortlisted mappings, including failures. Identical source/point plots are reused rather than generated repeatedly under several hypothesis names.

Figure panels include the seven covariance features, expected-region experimental cell profiles, experimental centers, projected strict/predictive bands and the peak change relative to CONTROL. Shaded bands are coordinate projections of seven-dimensional ellipsoids, **not** independent or simultaneous seven-dimensional acceptance rules.

Inspect:

```text
figures/source_qc/
figures/signature_*.png
finalist_current_rows.csv.gz
finalist_source_evidence.csv
visual_review_decisions.csv
classifier_adapter_audit.json
```

Classifier joins use exact source/point/condition identifiers from existing Stage 3.3.6 synchronized bootstrap files. If a newly selected point was not previously bootstrapped, it is `NOT_AVAILABLE`, not falsely reported as classifier failure or success. Ambiguous duplicates remain unavailable pending audit. No classifier output is erased.

A `regional_super_match` requires full source coverage in that lane, a compatible cohort peak signature and strong non-abstaining LDA bootstrap evidence. QDA agreement is recorded as an additional sensitivity. Visual approval is a further requirement where QC is mandatory. This extra label does not govern primary acceptance.

## 9. Run the prespecified secondary feature/signature comparisons

```bash
python -u run_stage33_profile_signature.py \
  --config "$PCONFIG" --stage sensitivity \
  2>&1 | tee stage337_sensitivity.log
```

Finalist model GEE fits use the original feature-wise missing-row treatment when appropriate. Missing plateau values are not replaced by peak or end-of-stimulation values. No model-source p-value is used as biological evidence.

Outputs:

```text
finalists_secondary_original_form_GEE.csv
finalists_multivariate_signature_sensitivity.csv
```

The multivariate sensitivity uses the three correlated amplitude DD features and an experimental bootstrap shrinkage covariance. It is compared with—not substituted for—the conservative peak-only result. `rise_tau_s` is retained for the barium-specific secondary comparisons.

## 10. Fixed-MFA-ray source robustness, without new ODE simulations

If `mfa_ray` was discovered in the sidecar:

```bash
caffeinate -i python -u run_stage33_profile_signature.py \
  --config "$PCONFIG" --stage ray-loso --dataset mfa_ray \
  2>&1 | tee stage337_ray_loso.log
```

The point(s) are selected inside each model-source training fold using acceptance and the training-cohort signature. The held source is assessed by endpoint coverage, not by testing its individual shift against a population-mean interval. This is robustness across model sources, not independent biological validation.

General globally refined candidates are not misleadingly labeled nested cross-validation: this command is restricted to the fixed ray. Parent-lineage exclusions are not introduced.

## 11. First decision report — STOP HERE before heavy search

```bash
python -u run_stage33_profile_signature.py \
  --config "$PCONFIG" --stage report \
  2>&1 | tee stage337_report.log
```

Review:

```text
REVIEW_REPORT.md
review_gate.json
review_summary.csv
signature_compatible_alternatives.csv
experimental_signature_targets.csv
```

Expected gate:

```text
REVIEW_REQUIRED
```

This is not a crash. The new layer does not automatically launch the old million-prediction screen.

At this boundary compare: acceptance/coverage, peak compatibility, how DH/VH changes combine, strict-versus-predictive differences, secondary disagreements, and fixed-ray robustness. A failure to find compatible signatures under the tested mappings remains a recorded result; do not widen the target interval or remove sources retrospectively.

## 12. Visual review and optional full voltage-trace audit

For every `qc_required=True` row, inspect its figure. In a COPY of `visual_review_decisions.csv`, retain every row and identifier; fill:

```text
visual_decision: PASS or REJECT
reviewer: your name/initials
reason: explicit assessment
```

Leave not-yet-reviewed rows `PENDING`. Do not invent PASS values with a shell one-liner. Check sign/amplitude, rise/decay shape, plateau/end behavior, missing features, outliers and dependence on the broad envelope. Do not reject merely for expected-and-other regional overlap.

For final predictive-only candidates, obtain full trace overlays using their exact new `candidate_id`:

```bash
CANDIDATE="PASTE_THE_SELECTED_MFA_CANDIDATE_ID_HERE"

caffeinate -i python -u run_stage33_profile_signature.py \
  --config "$PCONFIG" --stage trace-audit \
  --candidate "$CANDIDATE" --approve-ode --resume \
  2>&1 | tee stage337_trace_audit.log
```

This is the first optional new simulation stage. A 20-source candidate needs at most 20×6×2 = 240 CONTROL/target replay calls. The eight-source convergence subset needs at most 96. It does not replay all search points.

The installed `stage33.runtime` is used, retaining your current ODE implementation. Replay peak values are checked against the saved predictions. A numerical mismatch is flagged, never silently substituted into the old result. Model and experimental traces are aligned by their recorded stimulus onset and baseline. Raw experimental downsampled traces are used when present; model-only plots are explicitly labeled when they are unavailable.

Outputs are under:

```text
trace_audit/<candidate_id>/
```

After recording the review decisions, submit them:

```bash
python run_stage33_profile_signature.py \
  --config "$PCONFIG" --stage finalize-review \
  --decisions "$OUT/visual_review_decisions_completed.csv"
```

The completed file must contain the original columns/figure hashes plus your decisions. Rejected sources remain in the denominator. No source is silently dropped and no operator is reoptimized during visual review.

The result is written separately to `finalist_source_evidence_reviewed.csv`.

## 13. Lock the MFA mapping before the sequential barium audit

Only after reviewing acceptance, the peak signature, sensitivity and QC:

```bash
python run_stage33_profile_signature.py \
  --config "$PCONFIG" --stage lock-mfa \
  --candidate "$CANDIDATE"
```

`locked_MFA.json` records the exact DH/VH operator maps, candidate ID, source and stimulation hashes. A different second lock is refused. This is explicitly a diagnostic lock: locking does not itself assert that a candidate passed every biological criterion.

A shared H0 map and distinct H1/H2/H3 regional maps are handled without source-specific or current-specific tuning. The MFA map is required to leave gKir unchanged.

## 14. Sequential MFA→MFA+Ba, with CONTROL-referenced final signatures

```bash
caffeinate -i python -u run_stage33_profile_signature.py \
  --config "$PCONFIG" --stage sequential \
  --approve-ode --resume \
  2>&1 | tee stage337_sequential.log
```

The default incremental gKir factors are:

```text
0, 1e-6, 1e-5, 1e-4, 0.001, 0.01, 0.1, 1
```

On 20 sources, the maximum new call count is 120 MFA + 960 combined-condition simulations = **1,080**. Individual completed calls are resumable.

The sequence is **parameter composition**: apply the frozen MFA operator, then vary only incremental gKir, retaining the same CONTROL-derived stimulation profile. It is not a longitudinal simulated drug-delivery experiment.

Output distinctions:

```text
sequential_TOTAL_CONTROL_to_BARIUM.csv
sequential_INCREMENTAL_MFA_to_BARIUM.csv
sequential_joint_acceptance.csv
sequential_contrast_identity_audit.csv
```

Primary final-state evidence:

- expected regional MFA+Ba kinetic acceptance;
- whole-source current coverage;
- CONTROL→MFA+Ba peak-slope change in DH, VH and DD.

Secondary incremental evidence:

- MFA→MFA+Ba amplitude/plateau change within the experimentally estimated interval;
- incremental regional rise-time signature;
- joint acceptance of the intermediate MFA and final Barium states.

The algebraic identity `(B-C) = (M-C) + (B-M)` is tested numerically. A small/nonsignificant incremental amplitude contrast is not treated as proof of zero; it is compared with its observed uncertainty interval. gKir=0 is a legitimate evaluated boundary.

Generate the same predictive-only QC package for the leading sequential Barium endpoints, without additional simulations:

```bash
python run_stage33_profile_signature.py \
  --config "$PCONFIG" --stage sequential-review
```

It retains the leading coverage point and the strongest peak-compatible alternative in each threshold lane, when available. Every source/current of those endpoints is shown, including failures. Files are written under `sequential_qc/`, with a separate manual `visual_review_decisions.csv` template. The MFA map is not reoptimized.

After reviewing those plots, submit a completed COPY of the sequential review template:

```bash
python run_stage33_profile_signature.py \
  --config "$PCONFIG" --stage finalize-review \
  --review-scope sequential \
  --decisions "$OUT/sequential_qc/visual_review_decisions_completed.csv"
```

Regenerate the report:

```bash
python run_stage33_profile_signature.py --config "$PCONFIG" --stage report
```

## 15. Validation and reproducible archiving

Every material command already runs its stage validator. Independent validation is available:

```bash
python validate_stage33_profile_signature.py --config "$PCONFIG" --stage preflight
python validate_stage33_profile_signature.py --config "$PCONFIG" --stage experiment
python validate_stage33_profile_signature.py --config "$PCONFIG" --stage rescore
python validate_stage33_profile_signature.py --config "$PCONFIG" --stage hypotheses
python validate_stage33_profile_signature.py --config "$PCONFIG" --stage review
python validate_stage33_profile_signature.py --config "$PCONFIG" --stage sensitivity
python validate_stage33_profile_signature.py --config "$PCONFIG" --stage report
```

Run `ray-loso`, `sequential` and `sequential-review` validation only after those stages exist. Do not run the legacy `--stage sources` validator that expects the old 60-source split.

For an archive, hash ONLY the new result directory; exclude the checksum file itself:

```bash
python - "$OUT" <<'PY'
from pathlib import Path
import hashlib, sys
root = Path(sys.argv[1]).resolve()
dest = root / 'STAGE337_RESULT_SHA256.txt'
entries = []
for p in sorted(root.rglob('*')):
    if not p.is_file() or p == dest:
        continue
    h = hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda: f.read(1024 * 1024), b''):
            h.update(b)
    entries.append(f'{h.hexdigest()}  {p.relative_to(root).as_posix()}')
dest.write_text('\n'.join(entries) + '\n')
print(dest)
PY

tar -czf "$HOME/Downloads/stage337_acceptance_signature_results.tar.gz" \
  -C "$(dirname "$OUT")" "$(basename "$OUT")"
```

Old Stage 2–3.3.6 tables and the strict Pipeline-2 baseline-source registry remain unchanged. The new result provides evidence labels and a reviewed perturbation mapping, not a relabeling of the original 20 source identities.

## Failure recovery

Each command writes a JSON receipt. On failure:

```text
<OUT>/receipts/<stage>_ERROR.json
```

contains the traceback and elapsed time. Read it rather than assuming a missing downstream file is a second scientific failure.

Resume only the failed stage, with `--resume` for rescoring/ODE replay. Do not reinstall, refresh the old provenance, or rerun expensive upstream simulations merely because a new adapter or schema contract stopped.

If inputs, config or implementation change after preflight, create a separately named run. Old run contracts are not overwritten to make resume succeed.
