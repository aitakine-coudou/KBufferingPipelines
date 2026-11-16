# Pipeline 2 — independent ZT3 Excel-versus-PXP historical calibration audit, R8

Date: **2026-10-17, Europe/Paris**. Run: `pipeline2_zt3_excel_comparison_r8_20261017T002806Z`.

**The established session equations reproduce much of Kabeer’s original Excel analysis, but no single saved processing state reproduces every workbook value.** Differences include original source mistakes, actual historical smoothing, inconsistent time origins and copied/transcribed Excel values. There is no evidence here that a new global gain or a fitted per-trial calibration is needed. R6 reconstruction was reused, not restarted. R7 waveforms, source decisions, eligibility and statistics are unchanged. This audit does **not** certify physical mM, physical ΔK or resting K.

## Scope and deliverables

The included scope is exactly **13 ZT3 animals, 25 animal-regions and 200 primary technical trial identities**. Control: 230925, 230926, 231002, 231003, 231010, sham240430 and sham240502. Epileptic: 240319, 240321, 240403, 240418, VH-only240516 and250127. Both shams remain Control and use the already verified pre-barium R7 sources. The four non-100-Hz protocols and the one-valid-trial rule are unchanged. Animal is the biological unit. These 200 audit targets are not 200 independent animals or 200 QC-admitted measurements.

| Deliverable | File |
| --- | --- |
| Complete comparison, source/version, workbook cells, discrepancy, provenance and physical flags | [CALIBRATION_COMPARISON.csv](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_zt3_excel_comparison_r8_20261017T002806Z/10_final_delivery/CALIBRATION_COMPARISON.csv) |
| Evidence-first candidate ranking, with numerical order only within each metric/tier | [RANKED_CANDIDATES.csv](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_zt3_excel_comparison_r8_20261017T002806Z/10_final_delivery/RANKED_CANDIDATES.csv) |
| Historically applied sensor/session expressions and designation basis | [HISTORICAL_SESSION_DESIGNATIONS.csv](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_zt3_excel_comparison_r8_20261017T002806Z/10_final_delivery/HISTORICAL_SESSION_DESIGNATIONS.csv) |
| All original values, formulas, cached values, units and missingness | [structured Excel measurements](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_zt3_excel_comparison_r8_20261017T002806Z/02_structured_excel/trial_measurement_representations.csv) |
| Explicit date/repeat crosswalk | [trial identities](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_zt3_excel_comparison_r8_20261017T002806Z/02_structured_excel/trial_identifiers.csv) |
| All recorded WaveStats/CurveFit events and fit windows | [measurement events](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_zt3_excel_comparison_r8_20261017T002806Z/06_final_comparison/historical_measurement_events.csv); [decay-window diagnostics](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_zt3_excel_comparison_r8_20261017T002806Z/06_final_comparison/all_recorded_decay_windows.csv) |
| Excel protocol-versus-summary contradictions | [WORKBOOK_INTERNAL_CONFLICTS.csv](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_zt3_excel_comparison_r8_20261017T002806Z/10_final_delivery/WORKBOOK_INTERNAL_CONFLICTS.csv) |
| R7 feature filter/baseline versus historical feature definitions | [R7_FEATURE_DEFINITION_COMPARISON.csv](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_zt3_excel_comparison_r8_20261017T002806Z/10_final_delivery/R7_FEATURE_DEFINITION_COMPARISON.csv) |
| Explained and unresolved discrepancies | [ISSUE_ADJUDICATION.csv](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_zt3_excel_comparison_r8_20261017T002806Z/12_review/ISSUE_ADJUDICATION.csv); [GENUINELY_UNRESOLVED_CASES.csv](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_zt3_excel_comparison_r8_20261017T002806Z/12_review/GENUINELY_UNRESOLVED_CASES.csv) |
| Unmatched undershoot source values | [UNDERSHOOT_UNMATCHED_REFERENCES.csv](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_zt3_excel_comparison_r8_20261017T002806Z/10_final_delivery/UNDERSHOOT_UNMATCHED_REFERENCES.csv) |
| Candidate waveform arrays, including rejected audit controls | [candidate_waveforms.npz](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_zt3_excel_comparison_r8_20261017T002806Z/06_final_comparison/candidate_waveforms.npz) |

The comparison has **451 waveform states and 3,157 reference/candidate rows**, including repeated representations of the same measurement. These counts are not biological n. The original workbooks were read with formulas and cached values separately and were never saved or recalculated. The main Control workbook’s two essential copies are byte-identical, so they are not independent confirmations. All nonempty cells were retained for provenance; source workbook statistics were not rerun or adopted as new inference. Fifty ancillary100-Hz identities are extracted separately and do not enter the primary comparison.

## What the Excel measurements actually mean

**Peak:** protocol H/J cells are total numerical historical K-wave maxima from selected Igor WaveStats cursor intervals. I/K formulas explicitly calculate `H/J - 3.5` for all13 animals. Thus Excel’s nominal “K+ (mM)” increment uses a **fixed3.5 reference**, not a measured pre-stimulus baseline. For example, Control231003 `10Hz10s!H10=4.82041`, `I10=H10-3.5=1.32041`. Its historical polynomial intercept is3.56. Neither the3.5 subtraction nor the3.56 intercept establishes actual resting K.

R7 `PeakAmplitude_hKU` instead uses its operational baseline, drift handling, filter and response window. This audit separately computes historical as-saved total peak, peak−3.5 and peak−measured-baseline diagnostics. The definition table decomposes the fixed-reference difference from the remaining R7 filter/window/drift effect. An extra smoothing operation is never applied to an already stored K waveform. Recorded pre/post-smoothing candidates are distinct chronological states of the same trial, never extra repeats.

**Time to peak:** the historical quantity is `V_maxloc - stimulus onset` when the source record establishes that convention. Onset is10s for230925 and30s for the other included sessions. The protocol and summary sheets are not fully consistent: 38 primary Control timing cells disagree between those representations, often by10 or20s. For231003 DH2.5Hz40 repeat1, the recorded peak location45.65s gives15.65s after onset; the summary has15.65 while the protocol has5.65. These differences do not identify a different voltage gain.

**Decay tau:** Excel contains manually entered historical `exp_XOffset` fit parameters from `y0 + A*exp(-(x-X0)/tau)`, with per-trial cursor windows and sometimes several successive fits. It is not t1/e or a fixed-window R7 tau. All recorded windows and parameters remain available. Independent positive-decay feature diagnostics use those exact inclusive sample windows, a fitted offset/amplitude and a one-dimensional positive-tau optimization. This is **not an exact replay of unrestricted Igor optimizer behavior**. Negative/enormous historical failed fits remain explicitly labelled; a positive diagnostic is not substituted for them. Excel matches some recorded fit parameters even where a fresh fit of the final saved waveform differs.

**Undershoot:** the sheets label signed `DX (mM)`, `X (s)` and `Ab Time=X-60`. This differs from R7’s positive detected magnitude and QC. Control M1–M8 and Epileptic M1–M6 have no date/protocol/source-wave crosswalk. The Epileptic M5 VH-only pattern is consistent with240516 but does not prove the other mappings. Independent timing/source checks did not establish a unique assignment. All32 Control and22 Epileptic populated signed values, their time coordinates and formulas are preserved; the six absent DH fields for Epileptic M5 remain missing. They are **not silently assigned by ordinal position** or counted as verified comparisons.

## Agreement with the R7-selected waveforms

For numerical review only, the descriptive bands below are0.0001 historical units for peaks,0.011s for time to peak and0.01s for the positive-tau diagnostic. These are **not new QC thresholds, calibration-validation criteria or modified precision assertions**. All exact discrepancies are exported, including values outside these bands. Total peak and peak−3.5 are algebraically linked and are not independent validation endpoints.

| Protocol-sheet quantity | References | Within descriptive band | Median absolute discrepancy |
| --- | ---: | ---: | ---: |
| Total historical peak | 200 | 171 | 0.00000324 historical units |
| Peak minus fixed3.5 | 200 | 171 | 0.00000324 historical units |
| Time to peak | 200 | 136 | approximately0s |
| Positive-decay diagnostic on recorded historical window | 200 | 149 | 0.001479s |

Separately, reading the existing PXP log finds an exact printed same-name history value for **178/200 total peaks and193/200 Excel taus**. This proves correspondence to recorded analysis parameters, not independent waveform or physical validation. In particular,193 printed tau matches must not be called193 successfully refitted or QC-admitted trials.

| Animal | Total-peak references | R7-selected within0.0001 | Maximum absolute discrepancy, hKU numerical comparison |
| --- | ---: | ---: | ---: |
| Control_ZT3_230925 | 16 | 13 | 1.68432 |
| Control_ZT3_230926 | 16 | 16 | 4.69032e-06 |
| Control_ZT3_231002 | 16 | 11 | 2.24876 |
| Control_ZT3_231003 | 16 | 16 | 4.97452e-06 |
| Control_ZT3_231010 | 16 | 14 | 0.141106 |
| Control_ZT3_240430 | 16 | 16 | 4.67316e-05 |
| Control_ZT3_240502 | 16 | 16 | 4.9498e-05 |
| Epileptic_ZT3_240319 | 16 | 9 | 1.951 |
| Epileptic_ZT3_240321 | 16 | 16 | 4.91348e-05 |
| Epileptic_ZT3_240403 | 16 | 13 | 1.62156 |
| Epileptic_ZT3_240418 | 16 | 10 | 1.68237 |
| Epileptic_ZT3_240516 | 8 | 8 | 4.09027e-06 |
| Epileptic_ZT3_250127 | 16 | 13 | 2 |

Among the29 total-peak discrepancies, nine are consistent with actual earlier processing states, four have wrong-wave reference evidence, two support cross-region copying, two involve preserved R7 source repairs, one is an internal workbook conflict and eleven remain unresolved at the exported-value level. Including actual recorded alternative states gives numerical peak agreement for180/200 identities; this is **not** selection of one calibration/processing path that jointly reproduces all Excel endpoints.

## Candidate decisions and important disagreements

**231003:** retain `3.56 + 4.0312*V + 85.06*V²` as the **historically applied analysis calibration for that session’s K1 chain**, on its documented PXP voltage coordinate. Independent evaluation on the original PXP voltage reproduces all16 saved K arrays exactly after the documented float32 storage. All16 protocol-sheet Excel peaks agree within **4.97452e-6hKU**. The positive-tau diagnostic’s maximum Excel discrepancy is0.004247s. This is strong historical reproducibility evidence. The original/reduced/backup calibration K_raw states still lack the physical transfer to independently zeroed experimental Kext. Their RLT differences cannot legitimately be added to tissue voltage as new candidate calibrations. No arbitrary reference shift, coefficient fit or tissue-peak target was introduced.

**230925:** retain both R7 source repairs and their genuine source identities. The original duplicate DH10Hz10 repeat2 cannot become independent evidence merely because an Excel value is closer. Recovered repeat2 total peak is4.276868 versus Excel4.20660; the old exact exported state remains unidentified. Corrected DH2.5Hz40 repeat2 is3.692458 versus Excel3.70029, which matches the original mixed-input output. That agreement documents the historical mistake and does not authorize restoring it. The DH10Hz30 repeat2 protocol peak5.93182 comes from a VH WaveStats call made after appending the DH wave; summary delta0.72 is another inconsistent copy. R7’s correct DH waveform remains4.247502 total. Existing metric-specific QC and repeat1-only sensitivities remain unchanged.

**231002:** DH2.5Hz40 repeat1/2 Excel peaks4.01628/4.00569 match the recorded pre-smoothing assignments4.01628256/4.00568581. Later smoothing produces approximately3.996058/3.994492. This is a processing-state distinction with the same equation. DH10Hz10 repeat2 Excel6.843 equals a VH WaveStats value, while its DH waveform is4.594237. VH2.5Hz40 repeat1 Excel5.96895 matches VH5Hz20; the history itself requests that different protocol. DH10Hz30 repeat1 Excel tau3.076 differs from printed13.076 and diagnostic13.076327, supporting a dropped leading digit.

**240418:** actual recorded100-point boxcar-smoothed states explain five prominent peak differences: DH10Hz10 repeat2 and both repeats/regions of10Hz30. Final R7 peaks exceed the corresponding Excel values by0.859765–1.682369hKU, approximately14.48–24.87%. Replaying the recorded smoothing gives discrepancies0.72–5.22e-6hKU. Independent boxcar calculations agree with these candidates within2.38e-7hKU. One value is slightly beyond a strict five-decimal half-rounding interval, so this is not claimed as bit-exact Excel equality. Later zeroing/deletion/reassignment remains in the chronological audit; no earlier state is promoted into R7 by minimizing Excel error. DH2.5Hz40 repeat1 remains separate and unexplained: Excel4.53200 versus saved4.62280.

**240319:** VH10Hz30 Excel peaks match pre-postoperation assignment states, not final saved waves. The VH2.5Hz40 repeat1/2 Excel peaks3.93263/4.65308 match DH saved peaks within3.6e-6, supporting cross-region copying. First-repeat DH/VH Excel taus3.4978/3.3505 reverse the named PXP fit parameters3.3505/3.4978. Other2.5Hz40 fits include negative or very large failed taus; they remain visible rather than being turned into successful physical measurements. Preserved `_smth` copies are comparison states of the same trials.

**250127:** the recorded3.3 DH prefactor,3.5/3.88 superseded assignments and the VH single-division counterfactual are all compared without tuning. The final3.3 remains historically selected, with R7’s affected peak eligibility false. The double-divided VH10Hz10 repeat2 remains excluded from historical primary endpoints. Its protocol-sheet total3.55187 agrees with the saved state, but summary delta2.63187 disagrees with protocol delta0.05187. Repeat1 summary delta2.85781 also disagrees with protocol0.85781. Agreement with either copy does not establish the scientific intent of these edits. DH5Hz20 repeat1 protocol4.01611 conflicts with PXP4.09611 and summary delta0.59611. VH5Hz20 repeat2 Excel5.80548 differs from PXP3.80548 by2.0; no supported gain or normalization is inferred.

**Shams:** the verified pre-barium protocol-sheet totals match all16 measurements per animal within0.0001hKU. For240502 DH10Hz30, the separate peak-summary increments are exactly3.0 lower than the protocol-sheet formula values. The recorded pre-stimulus baselines are around3.15–3.24, not6.5; the summary discrepancy is not adopted as an alternative resting concentration.

Overall, the historical **sensor/session equations remain designated from their actual history and reproduced lineage**. Excel is an independent consistency check. There is no universal replacement calibration, no per-trial gain fit and no new primary candidate selection. Rankings first enforce identity/provenance, then distinguish recorded states, superseded states, counterfactuals and rejected controls. Numerical order is metric-specific and does not override those tiers.

## Genuinely unresolved evidence

The eleven remaining total-peak values without a supported numerical/source explanation are:

| Animal | Region | Protocol | Repeat | Excel total, nominal mM | R7 historical total, hKU |
| --- | --- | --- | ---: | ---: | ---: |
| Control_ZT3_231002 | VH | 10Hz_10s | 2 | 7.2143 | 6.843 |
| Control_ZT3_231010 | VH | 10Hz_30s | 1 | 7.3321 | 7.47321 |
| Control_ZT3_231010 | VH | 10Hz_30s | 2 | 7.1238 | 7.1918 |
| Epileptic_ZT3_240319 | DH | 10Hz_30s | 1 | 6.4786 | 7.23098 |
| Epileptic_ZT3_240403 | VH | 10Hz_30s | 1 | 6.7378 | 5.46152 |
| Epileptic_ZT3_240403 | VH | 10Hz_30s | 2 | 7.04174 | 5.42018 |
| Epileptic_ZT3_250127 | VH | 5Hz_20s | 1 | 5.09611 | 4.12384 |
| Epileptic_ZT3_250127 | VH | 5Hz_20s | 2 | 5.80548 | 3.80548 |
| Epileptic_ZT3_240319 | DH | 2.5Hz_40s | 1 | 4.206 | 3.93263 |
| Epileptic_ZT3_240319 | DH | 2.5Hz_40s | 2 | 4.2003 | 4.65308 |
| Epileptic_ZT3_240418 | DH | 2.5Hz_40s | 1 | 4.532 | 4.6228 |

The detailed unresolved table additionally retains old-export uncertainty for the two authorized230925 repairs, unresolved time-origin cases and35 cases where Excel matches a printed historical tau but the independent fit on final saved arrays differs beyond0.01s. These are feature/source-version questions, not evidence of a renewed global gain problem. No failed stricter R6 precision assertion was weakened or reclassified by this audit.

Only the following records would close the remaining historical gaps: (1) date/protocol/source-wave and baseline/nadir-window crosswalks for the opaque undershoot labels; (2) the original exported PXP/measurement snapshot or cell-edit provenance for the listed peak disagreements and old230925 repeat2 values; (3) historical fit masks/optimizer or exact pre-fit wave versions where the printed tau matches Excel but the final-wave diagnostic differs. Existing250127 edit-intent questions remain unchanged. The two231003 chemical/reference questions in the preserved R7 physical report also remain; Excel agreement cannot answer them.

Three identical external `AITAKIN10Hz10secZT3` workbooks contain numeric-only ten-column signal exports without a dated column manifest. A bounded check made2,470 fixed-time-zero/fixed-unit-factor prefix comparisons against saved ZT3 10Hz10 K/voltage candidates, including231003. None matched exactly or within1e-6; export lengths42,501 also differ from the saved primary K waves. No fitted gains, offsets, free clock shifts or resampling were introduced. These remain ancillary unmatched evidence, requiring a date/column/time-processing manifest rather than an assumed five-animals-by-two-repeats assignment. The complete evidence is retained with the independent reviews.

## Verification, preservation and review state

**48 tests plus29 subtests pass**, including the seven new deterministic definition tests and the existing R6/R7 reconstruction, source-admission and calibration-chain tests. Independent NumPy checks recompute all451 candidate peaks with maximum discrepancy1.78e-15 and verify3,155 finite comparison discrepancies arithmetically. All200 R7-selected arrays remain bitwise identical to the frozen R7 delivery. Additional independently checked smoothing and231003 polynomial evidence is under `11_independent_review_final/` and the final provenance package.

Only three new source/test files were created: `scripts/extract_original_zt3_excel_r8.py`, `scripts/audit_zt3_excel_comparison_r8.py` and `tests/test_zt3_excel_comparison_r8.py` under the clarified package. Existing scientific source, equations, QC thresholds, statistical methods and cohort/configuration files were not edited. New audit outputs are confined to this versioned run and this report. Original workbooks/recordings and R4–R7 deliverables are preserved. No full runner, unchanged population statistics, calibration refit, staging, commit, merge or push was performed. Git status/stat, focused new-file diff, source/input hashes and final delivery checksums are in `provenance/`.

The work stops with this audit for author review. Historical reproducibility and independent physical calibration certification remain separate.
