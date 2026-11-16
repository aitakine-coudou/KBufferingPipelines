# Stage 3.3.5 design specification
## Realized-Core, cross-validated shared-operator continuation

### Scientific purpose

Stage 3.3.5 begins **after** the multi-current source funnel has already shown that the original 30-DH/30-VH target is not the realized strict-Core population. It does not weaken the biological/model source criteria to manufacture a target count. Instead it freezes every source that genuinely passes the strict multi-current phenotype definition and redesigns operator inference around that realized ensemble.

For the current run the expected strict panel is:

- 12 DH strict Core sources;
- 8 VH strict Core sources;
- 20 total intrinsic sources;
- 120 frozen CONTROL source-current profiles.

The observed Coverage-Core but non-primary backup pool is expected to contain:

- 5 DH;
- 30 VH.

Those backup sources are **not equivalent** to the strict primary sources. They passed six-current CONTROL coverage but failed one or more phenotype-policy/mechanism/structural eligibility requirements. They are reserved for post-freeze sensitivity/challenge analysis only.

## 1. Hard source gates versus descriptive diversity

A source enters the primary panel only if it satisfies all of:

1. one fixed intrinsic parameter vector across currents;
2. regularized `CORE_6_OF_6` pooled-CONTROL acceptance;
3. physical sanity at all six currents;
4. the phenotype-specific current-end gate policy;
5. mechanistic phenotype consistency;
6. six-current structural robustness.

These remain hard gates.

The following are **not** hard biological exclusion rules in v3.3.5:

- parent-configuration lineage count;
- number of descendants per synthetic parent;
- minimum within-phenotype effective-parameter distance;
- minimum within-phenotype mechanism distance.

Rationale: DH-like sources are expected to resemble one another mechanistically, as are VH-like sources. Within-phenotype variation is informative biological/model heterogeneity, but it need not be as large as the distances that separated the original broad mechanistic classes or the opposite ends of the DH↔VH spectrum.

Parameter and multi-current mechanism distances are therefore saved and plotted descriptively. Parent lineage remains provenance and a sensitivity/generalization variable, not a definition of biological identity.

## 2. Primary and backup registries

`adopt_stage33_realized_core.py` creates:

- `stage33_realized_core_source_manifest.csv` — all strict Core sources;
- `stage33_frozen_source_manifest.csv` — compatibility alias used by the simulation engine, with `analysis_panel=primary`;
- `stage33_frozen_source_current_profiles.csv` — the six frozen stimulation settings per strict source;
- `stage33_realized_core_backup_manifest.csv` — Coverage-Core sources excluded from the strict panel, with explicit exclusion reasons;
- `stage33_realized_core_lineage_registry.csv` — lineage metadata only;
- `stage33_realized_core_within_phenotype_pairwise_diversity.csv` — descriptive effective/mechanism distances;
- `pipeline2_realized_core_source_manifest.csv` — strict source handoff skeleton.

No source is removed from the strict primary panel merely because several strict sources share a parent.

## 3. Direct source evidence

The source-atlas stage resimulates every strict source under its six frozen CONTROL stimulation settings and saves:

- full membrane-voltage trajectories;
- latent `Ko`, Kir, gap-current and gate trajectories for audit;
- seven kinetic features;
- pooled-CONTROL normalized distance;
- experimental-center standardized feature residuals.

This permits direct visual and numerical demonstration that the source panel consists of complete multi-current CONTROL-compatible model cells before pharmacology.

## 4. Operator primary weighting

Every strict source has equal primary weight.

For phenotype `r` and current `c`, the primary pass fraction is the mean across unique intrinsic sources in that phenotype/current stratum. The current-balanced quantity remains

`min(p_DH,c, p_VH,c)`.

Parent-lineage-weighted pass fractions are calculated in parallel but are sensitivity diagnostics. They are not used to delete sources or define the primary ranking.

If the source-equal and lineage-weighted conclusions differ materially, the result is reported as lineage-sensitive rather than silently reweighted.

## 5. Fine but efficient Sobol design

The final 12 operator families are unchanged: six MFA and six nested MFA×gKir families, with no rectification coordinates.

Because the primary source panel is small, Stage 3.3.5 increases operator-space resolution using dimension-dependent budgets. The total Sobol budget per family, excluding identity and biological anchor, is:

| Active dimensions | Total Sobol points | Global | prior-focused |
|---:|---:|---:|---:|
| 2 | 256 | 128 | 128 |
| 3 | 512 | 256 | 256 |
| 4 | 1024 | 512 | 512 |

Identity and biological anchor are added to every family.

With the realized 12-DH/8-VH panel (20 sources × 6 currents), the full screen is approximately **924,480 source-current predictions**, followed by **92,160** 64-point/family refinement predictions.

The separate Sobol convergence experiment uses four independent scrambled sequences and nested budgets 64, 128, 256, 512 and optionally 1024 on a soft-maximin subset of four DH and four VH strict sources. Soft maximin is only a representative sampling strategy for this diagnostic; it is not a source-eligibility filter.

## 6. Cross-validated generalization replaces the unattainable fixed 40/20 split

There is no artificial discovery/confirmation source split in v3.3.5. Generalization is estimated from the full prediction table without additional ODE simulation by nested selection inside each fold:

### Primary: leave-one-source-out

For each intrinsic source:

1. remove the source;
2. score **all families and all operator points** on the remaining sources;
3. select the best family+point independently for MFA and BARIUM;
4. evaluate that frozen choice on the held-out source.

Family choice is therefore inside the fold rather than selected once globally.

### Primary complementary test: leave-one-current-out

For each current, select family+point using the other five currents and evaluate the held-out current.

### Secondary sensitivity: leave-one-parent-lineage-out

This is retained only to reveal whether performance depends heavily on one synthetic parent. It is not a hard source criterion and is explicitly labeled `sensitivity` in the output.

## 7. Operator basins

The final all-source operator point is not sufficient by itself. Leading points undergo local Sobol jitter. A basin-supported operator must retain current coverage and a declared fraction of the center's performance across nearby points.

Only basin-supported points enter the final operator registry used by FIM-null, sequential Barium and Pipeline-2 handoff.

## 8. Negative controls

The strict primary panel is tested with:

- identity operator;
- operator reversal;
- source-level phenotype-label permutation.

Parent-lineage permutation is no longer a primary control in this continuation; lineage effects are already reported separately as sensitivity analyses.

## 9. FIM weak/null robustness

The effective-six FIM weak/null analysis is applied to the strict primary sources. Perturbed alternatives must remain six-current CONTROL-compatible and structurally robust before the frozen basin-supported operator is evaluated.

## 10. Sequential Barium

The primary combined-perturbation test remains:

`CONTROL → frozen MFA operator → incremental gKir reduction → MFA+Ba`.

The six-current stimulation profile is never retuned after pharmacology begins.

## 11. Backup policy

Coverage-Core backups are retained because they may be biologically/model informative. However they are not allowed to rescue the primary operator post hoc.

The optional backup workflow is:

1. six-current structural audit of the backup pool;
2. freeze the already selected basin-supported primary operator;
3. apply that operator to structurally credible backups without retuning;
4. report extension/failure by backup exclusion reason.

If a future analysis deliberately uses backups to **re-optimize** the operator, that is a new exploratory analysis and cannot be presented as the same cross-validated primary result.

## 12. Pipeline-2 handoff

All strict realized-Core sources can be handed to Pipeline 2 regardless of whether they were siblings in the synthetic provenance tree. The final handoff records source identity, parent provenance, frozen six-current stimulation profile, operator response, cross-validation metadata, basin status and later latent potassium/neuronal-flux fields.

Backup sources are kept in a separate registry and are never silently promoted to strict DH/VH-like Pipeline-2 sources.
