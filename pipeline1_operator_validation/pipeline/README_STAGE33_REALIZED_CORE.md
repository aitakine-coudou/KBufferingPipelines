# Stage 3.3.5 realized-Core continuation — execution guide

This guide starts from the current workstation state in which Stage 3.3A/B Phase A already completed through multi-current structural qualification, but the legacy 30/30 freeze failed. The observed strict source funnel is expected to yield **12 DH + 8 VH strict Core** sources. Stage 3.3.5 adopts those sources rather than weakening the source criteria or imposing parent-lineage/distance exclusions that are not biological identities.

The base Stage 3.3.4 result directory is reused. Do not rerun the expensive DH/VH enrichment unless a new independent source-generation experiment is deliberately started.

---

## 0. Environment

```bash
PROJECT="/Users/tng/Documents/GPT_iNTRO_REVISIONS/1st_article_review/Results_figures/final_pipeline/test_pipline/astrocyte_complete_data_operator_validation"
cd "$PROJECT/pipeline"

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
```

The installed release should report:

```bash
cat STAGE33_REALIZED_CORE_VERSION.txt
```

```text
Version: 3.3.5-realized-core-crossvalidated
```

---

# Phase 1 — Create the realized-Core continuation config

Create a new config **from** the already working publication config. The output directory deliberately remains the same Phase-A result directory so the completed source-generation tables are reused.

```bash
python configure_stage33_realized_core.py \
  --base-config configs/stage33_local_publication.json \
  --output-config configs/stage33_local_realized_core.json
```

Set:

```bash
RCONFIG="configs/stage33_local_realized_core.json"
```

Inspect it:

```bash
cat "$RCONFIG"
```

Important resolved policies must include:

```text
realized_core_mode = true
realized_core_primary_panel = primary
realized_core_lineage_hard_gate = false
realized_core_distance_hard_gate = false
operator_primary_weighting = source_equal
manifold_source_panel = primary
operator_sobol_scrambles = 4
operator_sobol_max_power = 10
realized_core_operator_total_points_by_dimension = {2:256,3:512,4:1024}
operator_refinement_points = 64
operator_basin_jitter_points = 128
```

Refresh Stage-3.3 implementation/config provenance without rerunning Phase A:

```bash
python -u prepare_stage33.py \
  --config "$RCONFIG" \
  2>&1 | tee stage33_v335_prepare_refresh.log
```

Validate:

```bash
python validate_stage33.py \
  --config "$RCONFIG" \
  --stage prepare
```

---

# Phase 2 — Adopt the realized strict Core panel and build direct source evidence

Run:

```bash
python -u adopt_stage33_realized_core.py \
  --config "$RCONFIG" \
  --profile full \
  --build-atlas-data \
  2>&1 | tee stage33_v335_adopt_realized_core.log
```

For the current Phase-A result tables, the expected primary counts are:

```text
n_primary_sources = 20
n_DH_primary = 12
n_VH_primary = 8
```

and the expected Coverage-Core backup inventory is:

```text
n_backup_sources = 35
n_DH_backup = 5
n_VH_backup = 30
```

Stop if the strict primary count differs unexpectedly; do not manually edit the manifest.

Validate:

```bash
python validate_stage33_realized_core.py \
  --config "$RCONFIG" \
  --stage adopt
```

```bash
python validate_stage33_realized_core.py \
  --config "$RCONFIG" \
  --stage atlas
```

Principal source files:

```text
stage33_realized_core_source_manifest.csv
stage33_realized_core_backup_manifest.csv
stage33_realized_core_coverage.csv
stage33_realized_core_lineage_registry.csv
stage33_realized_core_effective_coordinates.csv
stage33_realized_core_multicurrent_mechanism_summary.csv
stage33_realized_core_within_phenotype_pairwise_diversity.csv
stage33_realized_core_CONTROL_trajectories.csv.gz
stage33_realized_core_CONTROL_metrics.csv
stage33_realized_core_CONTROL_feature_residuals.csv
pipeline2_realized_core_source_manifest.csv
```

Generate the source figures immediately:

```bash
python plot_stage33_realized_core.py \
  --config "$RCONFIG"
```

The `source_trajectories/` directory contains one six-current CONTROL voltage figure for every strict Core source. The acceptance-distance heatmap and feature-residual tables provide the quantitative cell-level acceptance evidence; the smooth full traces are visual audits rather than a replacement for the seven-feature covariance gate.

**Recommended review boundary:** inspect these source plots/tables before operator discovery. This is the cleanest point to document that Pipeline 1 has produced 20 complete multi-current strict Core model sources.

---

# Phase 3 — Classifier, source-manifold and old-screen proposal prior

Run:

```bash
python -u run_stage33_realized_core.py \
  --config "$RCONFIG" \
  --start-at classifier \
  --through prior \
  --resume \
  2>&1 | tee stage33_v335_phase_classifier_manifold_prior.log
```

This performs:

```text
experimental classifier calibration (1000 cell-level bootstraps)
↓
source-manifold interpolation/structural audit
↓
Stage-3.2 heavy-screen proposal prior
```

Validate the classifier with the existing validator:

```bash
python validate_stage33.py \
  --config "$RCONFIG" \
  --stage classifier
```

Validate the manifold:

```bash
python validate_stage33.py \
  --config "$RCONFIG" \
  --stage manifold
```

Important: the manifold contains the strict primary endpoints plus ambiguous CONTROL bridge nodes. Within-phenotype mechanism distance is descriptive; no minimum distance is imposed on the primary source manifest.

---

# Phase 4 — Replicated Sobol convergence and operator pilot

For the publication analysis, the complete convergence experiment is:

```bash
caffeinate -i python -u run_stage33_realized_core.py \
  --config "$RCONFIG" \
  --start-at convergence \
  --through pilot-final \
  --max-convergence-budget 1024 \
  --resume \
  2>&1 | tee stage33_v335_convergence_and_pilot.log
```

The convergence subset contains a **soft-maximin representative** 4 DH + 4 VH sources. This only improves diagnostic coverage; it does not exclude any source from the real operator screen.

Convergence uses four independently scrambled Sobol sequences and nested budgets:

```text
64 → 128 → 256 → 512 → 1024
```

The convergence calculation is intentionally substantial. It estimates search-design stability rather than simply finding one large-budget winner.

Validate:

```bash
python validate_stage33_realized_core.py \
  --config "$RCONFIG" \
  --stage convergence
```

```bash
python validate_stage33_realized_core.py \
  --config "$RCONFIG" \
  --stage pilot
```

## Review before the full search

Inspect:

```text
stage33_sobol_convergence_summary.csv
stage33_sobol_convergence_winners.csv
stage33_operator_scores_pilot_primary_final.csv
stage33_preferred_operator_pilot_primary_final.csv
stage33_operator_refinement_seeds_pilot_primary.csv
```

Review:

1. convergence of current-balanced mean and lower quartile across budgets;
2. agreement/disagreement among Sobol scrambles;
3. whether winners remain on global parameter bounds;
4. current coverage;
5. wrong-region-only behavior;
6. whether source-equal and lineage-weighted sensitivity scores tell the same qualitative story;
7. seed-diversity shortfalls.

Lineage-weighted results are sensitivity evidence. A difference does not automatically invalidate legitimate strict sources; it must be reported as provenance sensitivity.

---

# Phase 5 — Full dimension-dependent operator search, refinement, cross-validation and basins

The realized-Core search uses all **20 strict sources** at all six frozen currents.

Sobol density by active family dimension:

```text
2D: 256 Sobol + identity + anchor
3D: 512 Sobol + identity + anchor
4D: 1024 Sobol + identity + anchor
```

Half of each Sobol budget is full-range and half is old-screen-prior-focused.

For the current 20-source panel, the screen is approximately:

```text
924,480 source-current predictions
```

and 64-point/family refinement adds:

```text
92,160 predictions
```

Run:

```bash
caffeinate -i python -u run_stage33_realized_core.py \
  --config "$RCONFIG" \
  --start-at full-screen \
  --through basins \
  --resume \
  --approve-expensive-search \
  2>&1 | tee stage33_v335_full_operator_crossvalidation_basins.log
```

This executes:

```text
full screen
↓
source-equal screen scoring
↓
diversity-aware local refinement
↓
final all-point scoring
↓
nested leave-one-source-out cross-validation
↓
leave-one-current-out cross-validation
↓
leave-one-parent-lineage-out sensitivity analysis
↓
local operator-basin audit
```

Validate:

```bash
python validate_stage33_realized_core.py --config "$RCONFIG" --stage full-final
python validate_stage33_realized_core.py --config "$RCONFIG" --stage crossvalidation
python validate_stage33_realized_core.py --config "$RCONFIG" --stage basins
```

Principal operator products:

```text
stage33_operator_predictions_full_primary.csv.gz
stage33_operator_scores_full_primary.csv
stage33_operator_refinement_seeds_full_primary.csv
stage33_operator_predictions_full_primary_refine.csv.gz
stage33_operator_predictions_full_primary_final.csv.gz
stage33_operator_scores_full_primary_final.csv
stage33_preferred_operator_full_primary_final.csv
stage33_crossvalidated_operator_selections.csv
stage33_crossvalidated_operator_heldout_predictions.csv.gz
stage33_crossvalidated_operator_summary.csv
stage33_crossvalidated_operator_stability.csv
stage33_operator_basin_summary.csv
stage33_confirmatory_operator_registry.csv
```

## How to interpret the generalization outputs

### Primary

- `leave_one_source_out`: one intrinsic source is held out, and **family + point selection occurs inside the training fold**;
- `leave_one_current_out`: family + point are selected on five currents and evaluated on the sixth.

### Secondary sensitivity

- `leave_one_parent_lineage_out_sensitivity`.

Do not replace the primary source-equal result with the lineage-weighted result. Report both if they diverge.

The operator-basin registry is still a hard downstream safeguard: a favorable isolated numerical point is not enough.

---

# Phase 6 — Frozen-operator controls, FIM weak/null robustness and sequential Barium

Run:

```bash
caffeinate -i python -u run_stage33_realized_core.py \
  --config "$RCONFIG" \
  --start-at controls \
  --through sequential \
  --resume \
  2>&1 | tee stage33_v335_controls_fim_sequential.log
```

This evaluates:

```text
basin-supported frozen operator
identity
operator reversal
source-level phenotype-label permutation
FIM weak/null source perturbations
sequential CONTROL → MFA → incremental gKir → MFA+Ba
```

Validate:

```bash
python validate_stage33_realized_core.py --config "$RCONFIG" --stage controls
python validate_stage33_realized_core.py --config "$RCONFIG" --stage fim-null
python validate_stage33_realized_core.py --config "$RCONFIG" --stage sequential
```

The source-level permutation is the primary label null. Parent-lineage effects are already reported separately as sensitivity rather than being treated as the biological sampling unit.

---

# Phase 7 — Optional backup audit and post-freeze challenge

The current run is expected to retain **5 DH + 30 VH** Coverage-Core backups. These sources failed one or more strict phenotype-policy/mechanism/structural eligibility requirements, so they are not automatically Pipeline-2 DH/VH-like sources.

First audit them structurally without changing the operator:

```bash
caffeinate -i python -u run_stage33_realized_core.py \
  --config "$RCONFIG" \
  --start-at backup-audit \
  --through backup-audit \
  2>&1 | tee stage33_v335_backup_structural_audit.log
```

Validate:

```bash
python validate_stage33_realized_core.py \
  --config "$RCONFIG" \
  --stage backup
```

After reviewing the audit, the already frozen operator can be challenged on the structurally credible backups:

```bash
caffeinate -i python -u run_stage33_realized_core.py \
  --config "$RCONFIG" \
  --start-at backup-challenge \
  --through backup-challenge \
  --approve-backup-challenge \
  2>&1 | tee stage33_v335_backup_operator_challenge.log
```

This stage **cannot retune the operator**. It asks whether the primary operator extends to less phenotype-pure Coverage-Core sources.

If a future analysis uses these backups to re-optimize the operator after seeing primary results, call that an explicitly exploratory operator-expansion analysis rather than the primary Stage-3.3.5 result.

---

# Phase 8 — Pipeline-2 handoff and final figures

Create the final strict-source handoff and all figures:

```bash
python -u run_stage33_realized_core.py \
  --config "$RCONFIG" \
  --start-at handoff \
  --through figures \
  2>&1 | tee stage33_v335_handoff_figures.log
```

Validate:

```bash
python validate_stage33_realized_core.py --config "$RCONFIG" --stage handoff
python validate_stage33_realized_core.py --config "$RCONFIG" --stage figures
```

Principal Pipeline-2 files:

```text
pipeline2_stage33_realized_core_source_manifest_final.csv
pipeline2_stage33_realized_core_source_current_manifest_final.csv
```

Only strict realized-Core sources are included. Backup sources remain separate.

The figure suite includes source-level CONTROL trajectories, CONTROL-distance heatmaps, within-phenotype diversity, recruitment profiles, Sobol convergence, source-equal versus lineage-weighted sensitivity, cross-validation, operator basins and sequential Barium.

---

# Phase 9 — Freeze the result tree

Resolve the result directory:

```bash
STAGE33="$(python - <<'PY'
import json
print(json.load(open('configs/stage33_local_realized_core.json'))['output_dir'])
PY
)"

echo "$STAGE33"
```

Hash the final tree:

```bash
cd "$STAGE33"
find . -type f -print0 | sort -z | xargs -0 shasum -a 256 > STAGE33_V335_FILE_SHA256.txt
```

Archive:

```bash
cd "$(dirname "$STAGE33")"
tar -czf "$(basename "$STAGE33")_v335_realized_core.tar.gz" "$(basename "$STAGE33")"
```

---

# Publication wording boundary

The strict panel can be described as:

> multi-current, pooled-CONTROL-compatible, physically valid, phenotype-consistent and structurally robust DH-like/VH-like forward-predictive model sources.

Do not convert synthetic parent lineage into a biological cell lineage. Do not claim the backup pool has the same phenotype evidence as the strict primary panel. Do not claim real DH/VH molecular identity until the downstream independent Pipeline-2 population-level K+ validation is performed.
