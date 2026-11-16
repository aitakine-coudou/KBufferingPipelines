# Pipeline 2 — applied historical calibration reconstruction

Date: 2026-10-15. Run: `pipeline2_applied_calibration_r6_20261015T191034Z`. Scope: the 13 included ZT3 animals only. Decision: **APPLIED TRANSFORMATIONS RECONSTRUCTED; TWO PRIMARY SOURCE-IDENTITY DEFECTS; PHYSICAL SENSOR TRANSFER REMAINS UNRESOLVED**.

The specified 231003 polynomial was recovered from the original PXP history, and **all 24 stored K waveforms were reproduced exactly at their saved float32 precision** using the appropriate saved voltage states. A separate acquisition-derived reconstruction reproduces all 24 K outputs and their 24 voltage inputs within the existing comparison tolerance. Extending the history replay to the other included ZT3 files reproduces **282/282 stored K outputs**, including 200 named primary protocol outputs. These are waveform counts, not animal n or an assertion that 200 independent, scientifically admissible trials exist.

Two of those 200 named primary outputs in 230925 have wrong trial identities. Their numerical reproduction exposes the errors; it does not repair or validate them. No current primary measurement, physical mM value, resting concentration, population statistic or GO decision is admitted by this audit. Existing R4 voltage outputs, R5 evidence, cohort decisions and raw files are preserved.

## Main deliverables

- [Compact per-wave applied-calibration table](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_applied_calibration_r6_20261015T191034Z/14_delivery/per_wave_applied_calibration.csv): one row per stored output, with source PXP/hash/wave, matched acquisition channel, history event, coordinate operations, complete expression, postoperations, numerical error, source-identity flags and remaining uncertainty.
- [Detailed versioned lineage](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_applied_calibration_r6_20261015T191034Z/14_delivery/per_wave_detailed_lineage.json), [all 290 sensor-assignment events](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_applied_calibration_r6_20261015T191034Z/13_final_identity_checked_journal/all_sensor_calibration_assignments.csv) and each animal's history/events: preserve superseded assignments as well as the final ancestry. Twenty-eight assignments do not contribute to the final stored outputs. No earlier direct output snapshot is claimed where none was explicitly compared.
- [231003 independent acquisition-to-PXP-to-K checks](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_applied_calibration_r6_20261015T191034Z/09_231003_acquisition_chain_precision/acquisition_to_PXP_to_K_validation.csv) and [matched DAT source coordinates](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_applied_calibration_r6_20261015T191034Z/09_231003_acquisition_chain_precision/matched_DAT_sources.csv).
- [Earlier 231003 cache/source comparison](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_applied_calibration_r6_20261015T191034Z/14_delivery/earlier_231003_cache_source_comparison.csv), [processing-candidate error comparison](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_applied_calibration_r6_20261015T191034Z/14_delivery/processing_candidate_comparison.csv) and [historical scientific alerts](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_applied_calibration_r6_20261015T191034Z/16_constraints_and_figure/historical_scientific_alerts.csv).
- [Independent numerical verification](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_applied_calibration_r6_20261015T191034Z/15_independent_checks/VERIFICATION.json) and [evidence figure](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_applied_calibration_r6_20261015T191034Z/16_constraints_and_figure/231003_reconstruction_evidence.png).

## The 231003 chain

The history assigns `K = 3.56 + 4.0312*V + 85.06*V^2` to the historically background-subtracted voltage waves. For example, `K_DH_10Hz30_1` is assigned at history line 1286 after subtracting the sample value at point 2866 (28.66 s). The imports identify the DAT export tuple: DH10Hz30 repeat1 is group 1, series count 8, sweep 1, exported trace 2 from `slice2_DHC.dat`. Its actual DAT header is **ADC3 / Adc-3, V, 100 Hz**. VH uses `slice1_VHC.dat` with its own recorded tuple. Neither the calibration appendix nor tissue peak amplitudes supplied this mapping.

An initial 101-tap, unity-DC linear-filter identification used **only DH10Hz30 repeat1 voltage** and the already printed background offset. Its nonzero support identified a fixed nine-point Gaussian kernel. The fixed analytic kernel uses lags -4 through +4, sigma **1.3250518176 samples**, normalized weights, unity gain and repeated endpoints. This is compatible with a 10-Hz Gaussian export at 100-Hz sampling. Its effective numerical mapping is inferred; an acquisition-program setting naming that filter has not been recovered. The other 15 primary protocol/repeat/region pairs were held out of identification. Four 100-Hz and four intensity outputs were then checked with the same kernel, without fitting gains, offsets, polynomial coefficients or K targets.

The resulting sequence is:

```
matched DAT ADC3 voltage in V
  -> fixed nine-tap Gaussian export filter, repeated endpoints, unity gain
  -> historical PXP import / renames
  -> every recorded background subtraction, in order
  -> the polynomial recovered from that PXP history
  -> stored K output
```

Using the literal printed history offsets, all 24 voltage waves reproduce with maximum error **5.0664e-7 V**, and all 24 stored K waves reproduce with maximum error **1.7643e-5 historical output units**. These results use the unchanged comparison rule `abs(error) <= 3e-6 + 3e-6*abs(stored)`. Starting with the observed PXP voltage rather than acquisition, all 24 saved K outputs are bit-identical after the recorded float32 output cast. There is no extra post-calibration smoothing in the final 231003 K-wave ancestry.

A stricter supplementary attempt recovered each unrounded background offset from its recorded sample index, independently of K. It reproduces 22/24 chains, with maximum voltage error **8.9407e-8 V** and K error **3.3379e-6** among reconstructed chains. Two checks remain unresolved: DH10Hz30 repeat2 at history line 292 predicts 0.000271651893854 V versus the printed 0.000271654 V, and the DH320A chain at line 248 predicts 0.000819703564048 V versus 0.000819705 V. Each exceeds the printed rounding half-width of 5e-10 V by a few nanovolts. They indicate unresolved export/intermediate precision, not an unknown macroscopic gain. The precision assertions were retained as failures; they were not relaxed. The independently observed PXP input states still reproduce both final K outputs exactly, and the literal-history acquisition reconstruction passes both complete-wave comparisons. Four extra noncalibrated voltage nodes without a required stored-K path are explicitly marked outside this 24-chain denominator.

## Extension to the other ZT3 files

The replay represents imports, renames, preserved copies, repeated arithmetic, sensor expressions and smoothing as distinct time-ordered versions. It can recover an earlier voltage state by inverting a recorded later affine edit. It never inverts stored K to manufacture a voltage input, never inverts smoothing, and never selects the equation that happens to match best. Unsupported edits remain barriers. Where the final PXP moved a uniquely named voltage wave to `OLD WAVES` without a recorded move, leaf identity is an explicitly **inferred relocation**, not an invented recorded event; ambiguous leaves are rejected.

The first replay with original-binomial smoothing reproduced 230/282 outputs. The remaining 52 were localized to recorded default `Smooth 100` operations: 2 in Control231002, 20 in Control240430, 20 in Control240502, 8 in Epileptic240319 and 2 in Epileptic240321. The default smoothing and `/B` smoothing are different operations. Igor documents that its default binomial implementation can switch to a multipass box approximation for num >=50; `/EVEN/B 100` is a 100-point boxcar, with one extra earlier point. See [WaveMetrics Smooth documentation](https://docs.wavemetrics.com/igorpro/commands/smooth).

One symmetric, unit-DC kernel identified on **Control240502 DH10Hz30 repeat1**, after its recorded calibration, corresponds to a seven-point boxcar applied ten times. That single fixed effective kernel was checked on the other 19 outputs in the same file and all other affected files, including sequences with preceding boxcar smoothing and repeated later `Smooth 100`. It resolves all 52 comparisons under the same tolerance. This is an inferred effective implementation for these recorded `Smooth 100` events, not a replacement production smoother or a claim to have recovered Igor's internal version/settings. No chemical coefficient or per-trace gain was optimized. The explicit audit option leaves the original-binomial candidate as the default when omitted.

| Animal | Stored outputs reproduced | Named primary waves | Maximum full-wave error |
| --- | ---: | ---: | ---: |
| Control_ZT3_230925 | 20/20 | 16 | 3.43323e-05 |
| Control_ZT3_230926 | 20/20 | 16 | 0 |
| Control_ZT3_231002 | 24/24 | 16 | 2.38419e-06 |
| Control_ZT3_231003 | 24/24 | 16 | 0 |
| Control_ZT3_231010 | 24/24 | 16 | 0 |
| Control_ZT3_240430 | 20/20 | 16 | 1.14441e-05 |
| Control_ZT3_240502 | 20/20 | 16 | 7.62939e-06 |
| Epileptic_ZT3_240319 | 40/40 | 16 | 4.29153e-06 |
| Epileptic_ZT3_240321 | 20/20 | 16 | 3.33786e-06 |
| Epileptic_ZT3_240403 | 20/20 | 16 | 3.8147e-06 |
| Epileptic_ZT3_240418 | 20/20 | 16 | 2.86102e-06 |
| Epileptic_ZT3_240516 | 10/10 | 8 | 3.8147e-06 |
| Epileptic_ZT3_250127 | 20/20 | 16 | 0 |

The 282 outputs include nonprimary 100-Hz/intensity waves and 20 preserved smoothed copies in 240319. Those copies are not additional trials or animals. Their maximum error, **3.4332e-5**, occurs in a large historical output and satisfies the unchanged combined absolute/relative tolerance. There are **no unexplained full-wave numerical mismatches within that tolerance** after the recorded state/order and fixed effective smoother are accounted for. Full errors and the failed original-binomial candidates remain exported.

All 230 unique final-lineage import identities were matched independently to DAT headers: exported trace 2 is ADC3/Adc-3, V, 100 Hz in these files. This identifies the acquisition channel associated with the import; it does not claim that fresh DAT filtering was numerically validated for every other animal. The full acquisition-to-PXP mapping was established numerically for 231003. Other reconstructions use their actual saved/preserved PXP voltage state, without assuming that every date used the same export filter.

## Historical defects that remain despite waveform agreement

| Output/state | Executed evidence | Scientific implication |
| --- | --- | --- |
| 230925 `K_DH_10Hz10_2` | Line 916 uses `DH_10Hz10_1_K` in both terms. Its final stored array equals repeat1 at every sample. | A duplicated first trial, not a recovered second independent trial. The missing second raw voltage is not supplied by this K wave. |
| 230925 `K_DH_2_5Hz40_2` | Line 876 uses repeat2 in the linear term and repeat1 in the quadratic term. | A mixed-source historical expression. It must not be used as a correctly calibrated repeat2 measurement. |
| 250127 `K_DH_10Hz10s_2` | Recorded prefactor edits 3.5 -> 3.88 -> 3.5 -> 3.3; the final stored wave uses 3.3, while the other primary waves use 3.5. | Computationally identifiable, but the sensor/physical justification for this trial-specific coefficient remains unestablished. It was preserved, not normalized to match the other traces. |
| 250127 `VH_10Hz10s_2_K` | Both lines 145 and 153 divide the same input by 10. | Both operations are replayed. An earlier export state cannot be inferred from a single assumed division; the historical intent of the repeated scaling remains uncertain. |
| All stored K outputs | Native PXP wave-unit metadata remains `V`, inherited through the waveform operations. | Neither the native unit label nor a concentration-looking baseline establishes physical mM. The explicit historical domain and units qualification must accompany export. |

Of the 200 named primary outputs, **198 have matching named input identities; 2 fail that check**. The 198 are not an admitted-trial count: physical calibration and existing metric/QC eligibility remain separate gates. The versioned replay also distinguishes **457 exponential decay-fit assignment lines** from **290 sensor-calibration assignment events**; a fitted decay tau was never substituted for a sensor calibration parameter. All 28 superseded sensor assignments are retained, including historical corrections. The source records, including mistakes, were not altered.

## Comparison with earlier 231003 validation

The earlier saved run `full_dataset_clarified_v2_fixed_20260903_114642` contains 16 successful DAT calibration rows for 231003. All 16 corresponding saved raw arrays are pointwise identical to the current history-matched DAT source arrays (**maximum difference zero**). Thus a different raw recording version is not needed to explain this disagreement.

The baseline implementation at `00e47d1` loads the zeroing CSV but applies the equation to `raw_arrays["raw_baseline_corrected"]` from a fresh robust DAT baseline/detrending pass. That is a different coordinate/processing sequence from the historically filtered import followed by the recorded point background subtractions. An `EXACT_WAVE_EQUATION` label established coefficient selection, not equality of input versions. That old run also reports the polynomial intercept as `BaselineTotalK_mM`; it is a function value at an imposed zero, not an independent measurement of resting tissue K.

R5 already reproduced all 16 primary PXP K waves, with unrounded calculation discrepancies <=2.3841e-7. R6 agrees and extends the same-history check to all 24 outputs; the zero discrepancy now reflects explicit saved float32 precision. R5's unmatched DAT comparison used a binomial100 sensitivity rather than the recovered export filter. R6 resolves that particular acquisition-to-PXP processing gap. It does not invalidate R5's independent observations of differing original/reduced/backup calibration versions or establish chemical standards by inference.

The current production expression parser and calibration gates were not replaced. The new audit evaluator preserves full expressions, wave identities and chronological state, including mixed-source mistakes, inner arithmetic and repeated scaling. Successful replay is not an instruction to relax the production parser's ambiguity rejection. No Excel amplitudes were read or used in reconstruction.

## Matching RLT/ABF constraints and the remaining physical questions

R5's bounded numerical RLT recovery was reused after rechecking the matching RLT and three calibration ABF/backup content hashes. The eight recovered labels and voltage coordinates, with reference **0.00464274072647 V**, refit to coefficients **3.567696846, 4.031195870, 85.062154978**. This independently supports the recorded polynomial's linear/quadratic coefficients after rounding; the RLT was a constraint/check, not the assumed source of PXP processing. The recorded rounded polynomial has RMSE **0.2592577** against the eight historical concentration labels. That residual was reported without inventing a new acceptance threshold. See [RLT constraint check](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_applied_calibration_r6_20261015T191034Z/16_constraints_and_figure/RLT_polynomial_constraint_check.csv).

The physical gaps are now specific: the true solution/tag-to-plateau assignments; the processing/version that produced the RLT K_raw means; and the fixed electrical/reference relationship between calibration K_raw and experimental Kext with per-trial PXP zeroing. The original/reduced/backup calibration means differ in the same windows (for example, the RLT 359–366-s mean is +7.36148 mV, original -16.52872, reduced -0.05434, backup +7.36148). Those are distinct versions, not interchangeable references. Original calibration headers identify K_raw ADC5, K_ref ADC6 and Kext ADC1 in mV; experimental DAT ADC3 in V is established, but that alone does not establish the cross-channel sensor reference.

For the nonlinear polynomial, `f(Vbaseline + dV) - f(Vbaseline)` depends on the calibration-coordinate baseline. Replaying historical per-trial zeroing therefore establishes the operational historical result but does not independently establish physical delta-K or absolute resting K. An independently supported delta-K calibration would still not, by itself, measure resting K. Missing a direct parameter file or a universal RLT decoder is **not** the remaining blocker: the applied transformation is already recovered. The specific physical evidence above remains unresolved. No concentration statistics were recomputed on an unsupported unit scale.

## Evidence states

| State | Evidence |
| --- | --- |
| READ / EXECUTED | Authoritative PXP history and arrays for all 13 ZT3 animals; recorded import/copy/zero/scale/calibration/smoothing commands; 231003 DAT numeric arrays; matching DAT headers for 230 import identities; old 231003 cache arrays; reused hash-checked RLT/ABF evidence. |
| INFERRED / NUMERICALLY CROSS-CHECKED | The 231003 fixed Gaussian export mapping; the effective seven-point/ten-pass Smooth100 mapping; unique preserved-folder relocation; earlier states recovered by inverting explicitly recorded affine edits. |
| AUTHOR-CONFIRMED POLICY/IDENTITY | The 45-animal inclusion policy, excluded 250401/240515, authorized ZT3 scope, Control231003/K1 made October2 starting chain and approved sensor/source decisions. These are not physical calibration certificates. |
| STILL UNCERTAIN | Physical solution definitions/reference transfer; two nanovolt-level background precision reconstructions; unrecorded folder-move timing; internal filter/runtime settings; historical intent of 250127 trial-specific edits. Two 230925 identity errors are observed defects, not merely uncertain coefficients. |

## Tests, preservation and review

Eighteen new deterministic history-replay contracts pass. The initial 12 failed while the helper was absent; added preserved-state/self-scaling fixtures exposed two failures, then passed after correction; the explicit Smooth100 candidate fixture failed before implementation and passes afterward. A first preserved-state implementation still failed two assertions and was corrected; those red logs are retained. The two additional background-point precision guards pass synthetic fixtures, while the actual-file precision conflicts described above remain unresolved without weakening their assertions.

The final focused suite reports **38 tests passed plus 36 subtests passed**, including existing physical-admission tests. Independent saved-array verification checks all 282 complete output arrays, unchanged tolerance, exact 45-animal policy, the 13-animal ZT3 subset, both wrong-source flags, and that no measurement was silently admitted. The acquisition-chain literal checks pass 48/48 (24 voltage +24 K); stricter point-precision checks pass 44/48 and retain four unresolved rows representing two chains. These unresolved supplementary precision checks are not hidden by the successful literal-history comparisons.

Only four new source/test files were added in this task: `extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/applied_calibration.py`, `pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/reconstruct_applied_calibration.py`, `pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/verify_231003_acquisition_mapping.py`, and `pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_applied_calibration_reconstruction.py`. This report and the versioned R6 run are also new. The production runner, estimators, calibration equations, QC rules and existing tracked edits were not modified in this task.

Branch remains `codex/pipeline2-finalization-r2`, HEAD `f6cb982c1e89e240dbfece595fd2b0e745a4eb2c`. The existing tracked diff is unchanged from R6 start; its 17-file stat reflects earlier work. No staging/commit/merge/push occurred. Final raw-input and R4/R5 preservation checks, source snapshots, command logs, environment, focused textual diff, Git status/stat and whitespace checks are stored under `provenance/`. R4's 291 and R5's 79 delivery-manifest entries are preserved. Exploratory candidate stages remain in the run; **13_final_identity_checked_journal**, **14_delivery**, **09_231003_acquisition_chain_precision**, **15_independent_checks** and **16_constraints_and_figure** define this delivery.

Review the per-wave source identities and the limited physical questions before authorizing a concentration-domain analysis. The next analysis must use actual eligible per-metric animal counts and retain the existing animal hierarchy; numerical reproduction alone cannot supply missing trials or independent animals. No ZT8/ZT15, deferred manifold, calibration repair or unchanged voltage-statistics task was started.
