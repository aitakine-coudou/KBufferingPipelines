# Pipeline 2 — Control 231003 K1 calibration-chain decision

Date: 2026-10-15. Sensor: **K1 made 2023-10-02**. Candidate: `23o03000.abf`. Run: `pipeline2_231003_calibration_r5_20261015T155936Z`. Decision: **UNRESOLVED_PHYSICAL_CHAIN; acquisition clarification required**.

The recorded sensor identity and historical processing are supported. The physical solution-to-voltage and voltage-to-experimental-coordinate links are not yet demonstrated. **No concentration trials were admitted**, and no absolute resting K concentration was established. The remaining ZT3 extension is conditional on completing this chain and has therefore not started. R4 voltage statistics and the deferred manifold were not rerun.

## Requested deliverables

| Deliverable | File | State |
| --- | --- | --- |
| Compact plateau table | [compact_plateau_table.csv](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_231003_calibration_r5_20261015T155936Z/02_chain/compact_plateau_table.csv) | Eight recorded RLT calibration points, selected windows, means/SD, equation predictions and residuals. Physical standard assignments pending. |
| Calibration validation | [calibration_validation.csv](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_231003_calibration_r5_20261015T155936Z/02_chain/calibration_validation.csv) | Nine evidence checks with explicit supported/reconstructed/unresolved states. |
| Matched waveform validation | [matched_waveform_validation.csv](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_231003_calibration_r5_20261015T155936Z/02_chain/matched_waveform_validation.csv) | All 16 primary PXP voltage/stored-K pairs reproduced. |
| Calibrated trial-feature table | [calibrated_trial_features.csv](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_231003_calibration_r5_20261015T155936Z/02_chain/calibrated_trial_features.csv) | Header-only, zero admitted rows. No unsupported numerical feature values fabricated. |
| Trial admission audit | [trial_admission_decisions.csv](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_231003_calibration_r5_20261015T155936Z/02_chain/trial_admission_decisions.csv) | All 16 primary trials retained with the same unresolved physical-chain reasons. |
| One-chain decision | This report and [DECISION.json](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_231003_calibration_r5_20261015T155936Z/02_chain/DECISION.json) | Clarification required; no automatic validation. |

## Evidence recovered

The notebook says K1 made 02/10/23 and identifies slice1 VH and slice2 DH. The calibration ABF tag says K1 made Oct 2. The RLT contains K1 23/10/02 and references `23o03000_reduced_1.abf`. The historical PXP uses the specified polynomial for every primary stored K trace. The expected Control 231003 cohort/region identity was retained.

The original calibration is 433.12 s, 200 samples/s per channel, with Kext/ADC1, K_raw/ADC5 and K_ref/ADC6, all declared mV. Digital scaling, declared instrument/signal gain and offsets were recovered. The reduced ABF and backup are both ABF2, sampled at 2 Hz; their K_raw arrays differ, while their Kext/reference values at the sampled windows agree. No file version was substituted as an accepted calibration source.

The matching RLT has been **partially decoded numerically for this specific content hash**, without making a universal decoder a prerequisite. The typed numerical cells in its Statistics sheet and eight-point XY vector were recovered. String/pointer cells are rejected by the reader. Exact byte offsets, file hash and label checks are retained in the source and the recovery tables. The XY voltage vector is exactly the Statistics `Mean 1..2` vector divided by 1000, proving the recorded mV-to-V step for those fit inputs. The recovered concentration labels show an operational 3.5-plus-increment scale; they do not independently resolve the solution recipe or tag-to-window chronology.

A reconstructed quadratic fit, using the first recorded voltage as the reference, gives:

```
Reference voltage = 0.004642740726470947 V
K_recorded = 3.567696846 + 4.031195870 * (V - V_reference)
                           + 85.062154978 * (V - V_reference)^2
```

The linear and quadratic coefficients agree with the historical polynomial after its reported rounding. The historical constant 3.56 differs from the reconstructed 3.5677; this constant offset cancels when calculating an excursion by subtracting the same function's baseline. No coefficients were changed in production. A separate RLT fit-vector direction contains voltage as a function of concentration; it was not mistaken for the inverse K-versus-voltage calibration. The RLT also contains K2/231010 references and fit results, so its active/final fit sheet cannot simply be assumed to be the K1 inverse calibration.

The historical polynomial evaluated on the recovered reference-subtracted K1 inputs has RMSE **0.25926 in the recorded mM-labelled scale**, maximum absolute residual **0.52144**, and the reconstructed unrounded fit has R² **0.993626**. These are descriptions of the recovered eight calibration points, not independent validation or a newly relaxed acceptance threshold. Within-window SD is recorded; the sampled points are not independent biological replication. The ninth Statistics row overlaps the second calibration window and was not promoted to an independent held-out standard.

| RLTRow | WindowStart_s | WindowEnd_s | RecordedFitConcentration | RLTMean_mV | RLTSD_mV | ReferenceSubtractedInput_V | HistoricalEquationPrediction | HistoricalResidual |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | 300.5 | 307.5 | 3.5 | 4.642741 | 5.836145 | 0 | 3.56 | 0.06 |
| 2 | 359 | 366 | 3.65 | 7.361484 | 6.329909 | 0.002718743 | 3.571589 | -0.07841148 |
| 3 | 265.5 | 272 | 3.8 | 21.75249 | 2.377811 | 0.01710975 | 3.653874 | -0.1461264 |
| 4 | 214 | 221 | 4.1 | 61.38306 | 2.487109 | 0.05674032 | 4.062579 | -0.0374209 |
| 5 | 174.5 | 181.5 | 4.75 | 122.2534 | 1.251968 | 0.1176107 | 5.210685 | 0.4606852 |
| 6 | 155 | 161.5 | 6 | 154.6496 | 21.90598 | 0.1500068 | 6.078732 | 0.0787317 |
| 7 | 130 | 137 | 8.5 | 210.0926 | 1.117801 | 0.2054498 | 7.978561 | -0.5214391 |
| 8 | 91.5 | 98 | 13.5 | 325.6995 | 1.032051 | 0.3210568 | 13.62201 | 0.1220109 |


`RecordedFitConcentration` is the historical RLT label. `HistoricalResidual` is equation prediction minus that label. The table does not assert chemically verified total K. Tag times and labels are preserved separately in [recorded_solution_tags.csv](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_231003_calibration_r5_20261015T155936Z/02_chain/recorded_solution_tags.csv).

## Concrete conflicts that prevent physical admission

The RLT's concentration assignments and the ABF's tag chronology do not provide an unambiguous solution mapping. For example, the RLT uses 300.5–307.5 s for 3.5 and 359–366 s for 3.65; the original file tags 0.3 mM at 314.4 s and regular aCSF at 360 s. Tags may have been entered after sampling the preceding solution; that convention must not be guessed. The recovered numeric scale suggests additions to 3.5 mM, but the actual standard recipe and mapping still need confirmation.

The exact same selected windows produce different K_raw means across versions:

| RLTRow | WindowStart_s | WindowEnd_s | RLTMean_mV | OriginalKrawMean_mV | ReducedKrawMean_mV | BackupKrawMean_mV |
| --- | --- | --- | --- | --- | --- | --- |
| 1 | 300.5 | 307.5 | 4.642741 | 5.220445 | 24.91671 | 25.8076 |
| 2 | 359 | 366 | 7.361484 | -16.52872 | -0.05434059 | 7.361483 |
| 3 | 265.5 | 272 | 21.75249 | 22.22341 | 44.0525 | 41.0117 |
| 4 | 214 | 221 | 61.38306 | 61.32835 | 86.62874 | 77.87166 |
| 5 | 174.5 | 181.5 | 122.2534 | 122.4805 | 149.7694 | 136.6066 |
| 6 | 155 | 161.5 | 154.6496 | 156.2139 | 183.3007 | 167.9351 |
| 7 | 130 | 137 | 210.0926 | 210.1402 | 240.1663 | 222.04 |
| 8 | 91.5 | 98 | 325.6995 | 325.7091 | 358.0005 | 335.5521 |


The original and reduced file means cannot be interchanged, and the backup matches the 359–366 s RLT value while differing in other windows. A diagnostic fixed 2-Hz decimation of the original does not reproduce all RLT means; no downsampling phase, gain or drift correction was tuned to force agreement. The needed missing link is the actual preprocessing/version and reference used for the stored K_raw means. This is more specific than an inability to read the RLT.

## Experimental waveform and electrical correspondence

The exact polynomial applied to the **saved, historically processed PXP voltage waves** reproduces all 16 primary stored K waveforms. The largest absolute discrepancy is **2.3841e-07**, and maximum waveform RMSE **9.4434e-08**, in the historical equation's output units. These are computation-fidelity checks.

The PXP history records trial-specific background subtraction before the polynomial. All those operations and their sums were recovered in [experimental_zeroing_operations.csv](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_231003_calibration_r5_20261015T155936Z/02_chain/experimental_zeroing_operations.csv). The matched DAT candidate is Adc-3, V, 100 Hz, with the recorded scaler and no extra gain adjustment. A fixed unit gain and only the history-recorded background offsets were used for the DAT/PXP comparison. The existing binomial-100 sensitivity was inspected without searching filters or gains; residual differences remain and are exported rather than being called an exact reconstruction. DAT and PXP results were not silently replaced.

The experimental ABF headers name Kext, mV, ADC1. Only the first primary 10Hz30 event window from each region was read for an additional fixed-gain comparison, anchored to its recorded event tag. The ABF and PXP excursions are approximately 0.174 versus 0.179 V (VH), and 0.104 versus 0.100 V (DH). This supports the recorded voltage scale. The fixed-tag pointwise coordinate RMSE remains about 0.031–0.034 V, so neither precise temporal identity nor a complete processing reconstruction is certified by these comparisons. See [fixed_gain_ABF_PXP_comparison.csv](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_231003_calibration_r5_20261015T155936Z/03_electrical/fixed_gain_ABF_PXP_comparison.csv) and the neighboring header record. No per-trial gain, timing optimization or tissue-amplitude target was used.

A remaining physical distinction matters: the calibration result references K_raw, while physiology is labelled Kext, and each PXP experimental baseline was independently subtracted. For a nonlinear polynomial, the excursion is

```
DeltaK = f(V_baseline + DeltaV) - f(V_baseline)
       = (4.0312 + 2*85.06*V_baseline)*DeltaV + 85.06*DeltaV^2
```

in the calibration's input coordinate. Setting V_baseline=0 by display/background normalization requires a supported relationship to that coordinate. The polynomial intercept or a saved baseline near 3.56 cannot establish actual tissue resting K. Until the coordinate link is confirmed, neither physical DeltaK nor absolute resting K is certified. No amplitude was compared with Excel to choose a gain, reference or calibration.

[Inspected evidence figure](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_231003_calibration_r5_20261015T155936Z/02_chain/one_chain_evidence.png) shows the original calibration traces, recovered calibration points and two representative waveform reproductions. Its calibration view clips switching artifacts visually; it does not remove samples from the numerical tables.

## Specific questions for Kabeer

1. For `K1 231002.rlt`, please confirm the actual solution concentrations and their plateau assignments. The recovered fit labels are 3.5, 3.65, 3.8, 4.1, 4.75, 6, 8.5 and 13.5. Were the ABF labels 10/2.5/1.25/0.6/0.3 mM additions to 3.5 mM aCSF, and were tags entered after sampling the preceding solution? In particular, the RLT assigns 300.5–307.5 s to 3.5 and 359–366 s to 3.65, while “reg aCSF” is tagged at 360 s. Please confirm or correct those two assignments and identify the missing 5 and 0.15 mM additions, if applicable.

2. Which `K_raw` processing/version produced the K1 RLT calibration points? At 359–366 s, the RLT mean is +7.36148 mV, the original `23o03000.abf` mean is −16.52872 mV, the reduced ABF mean is −0.05434 mV, and the `.bak` mean is +7.36148 mV. Other windows also differ across versions. Please specify the drift/offset/reference corrections and the reference underlying the RLT value 4.64274 mV. If those operations are not recorded elsewhere, the needed export is just the K1 calibration XY table plus its window/mean/SD table and preprocessing settings, identifying the final K1 second-order fit—not the unrelated K2 fit references also present in this RLT.

3. What fixed electrical and zero-reference mapping connects calibration `K_raw` (ABF ADC5, mV) to experimental `Kext` (ABF ADC1, mV; corresponding DAT candidate Adc-3, V)? The PXP subtracts different background voltages from each trial before applying `3.56 + 4.0312 V + 85.06 V²`. Was that zero tied to a measured calibration reference, or was each tissue baseline assigned approximately 3.5 mM by convention? Please give the common gain/reference rule or acquisition setting; no per-trial gain adjustment is needed. This determines whether the output supports physical ΔK or only a response conditional on an imposed baseline.

No universal RLT decoder is required to resolve these questions. If answers plus the existing recovered data establish the chain, that evidence can be used directly. If an export is needed, it is the **final K1 eight-row calibration XY table**, its associated Statistics window/mean/SD rows, the actual reference and preprocessing settings, and any recorded coefficient uncertainty/fit residuals. Identify its X and Y units and the inverse K-versus-voltage fit; a complete database export or the K2 fit is unnecessary.

## Reproducibility and preservation

New source: [audit_231003_calibration_chain.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/audit_231003_calibration_chain.py). New test: [test_231003_calibration_chain.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_231003_calibration_chain.py). Four deterministic synthetic tests failed while the helper was absent and all four pass afterward: typed-cell rejection, explicit voltage/window semantics, reference-preserving inverse reconstruction, and rejection of incomplete physical evidence despite a perfect historical match. Actual-file recovery also checks the pinned RLT hash, required sheet labels, and redundant equality of recovered voltage/Statistics vectors. No existing source file was edited in this task.

All 291 R4 delivery-manifest entries were rechecked unchanged, including the R4 source snapshot and report. Ten unique raw inputs in the final audit were rehashed unchanged. Three essential-data copies have the same calibration/RLT/backup hashes as the primary folder, so they do not resolve the conflicting processing versions. Pre-existing tracked Git diffs are byte-identical to R5 start. Branch remains `codex/pipeline2-finalization-r2`, HEAD `f6cb982c1e89e240dbfece595fd2b0e745a4eb2c`; no branch or commit was created. The index is empty and `git diff --check` passes.

Evidence: [preservation_final.json](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_231003_calibration_r5_20261015T155936Z/provenance/preservation_final.json), [Git status](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_231003_calibration_r5_20261015T155936Z/provenance/git_status_current.txt), [Git diff stat](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_231003_calibration_r5_20261015T155936Z/provenance/git_diff_current.stat), [Git whitespace check](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_231003_calibration_r5_20261015T155936Z/provenance/git_diff_check.txt), [New source/test textual diff](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_231003_calibration_r5_20261015T155936Z/provenance/new_source_test_diff.patch). Tracked stat includes the earlier R2/R4 work and omits the two new untracked files. Commands, red/green logs, input/source hashes and dependency source copies are retained in provenance. Exploratory layout probes are marked as superseded; only typed numeric recovery in 02_chain is used in this decision.

The stopping condition is the author's requested acquisition-information boundary: resolve the questions above before admitting measurements or extending the procedure to other ZT3 sensors. All outputs and modifications remain unstaged and uncommitted.
