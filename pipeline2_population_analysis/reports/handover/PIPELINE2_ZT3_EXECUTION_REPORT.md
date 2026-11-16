# Pipeline 2 — scoped ZT3 execution report

Date: 2026-10-15. Author review pending. Run: `pipeline2_zt3_r4_20261015T081047Z`.

## Delivery status

| Component | State | Meaning |
| --- | --- | --- |
| ZT3 voltage core | EXECUTED; source/coverage, metric-QC and numerical checks passed within the recorded PXP voltage scope | 13 animals, 25 primary animal-region observations, 98 protocol estimates. Not physiological mM validation. |
| Robustness and dedicated clearance scaling | IMPLEMENTED, EXECUTED, TESTED | 25 within-animal models of each type, 75 fits total; sparse protocol fits remain descriptive. |
| Per-recording calibration admission | IMPLEMENTED, SYNTHETIC CONTRACT TESTS PASSED | A supported recording can pass independently while another remains unresolved. |
| Real ZT3 concentration measurements | UNRESOLVED; no physically validated chain yet | 25 animal-region chains individually reviewed, 199 recording decisions. No mM measurements admitted. This is missing validation evidence, not a finding that all calibrations are wrong. |
| Historical processing comparison | EXECUTED | Complete expressions directly reproduce 124/199 stored primary K traces; historical reproduction does not validate the sensor calibration. |
| Reference-dependent resilience/vulnerability | DEFERRED | Total uncertainty needs complete reference refitting within animal-level resampling. |
| Optional manifold | DEFERRED; known regression remains FAILED | No distances computed; no relaxation of the leakage assertion. |
| Full 45-animal final GO | NOT CLAIMED | This delivery is selected ZT3 only. |

The adopted evaluation is the authorization for this scope. October 13 cohort decisions remain unchanged. The earlier partial `pipeline2_zt3_r3_20261014T224252Z` preparation was interrupted; this report concerns a new execution directory and completes that partial implementation. Earlier R2/R3 files remain intact. No ZT8/ZT15 observations enter extraction, preflight or inference. The user/acquirer confirmation of animal/date independence is recorded; no new identity ledger was demanded.

## Cohort, source and hierarchy

Control dates: 230925, 230926, 231002, 231003, 231010, 240430, 240502. Epileptic dates: 240319, 240321, 240403, 240418, 240516, 250127. Control 250401 and Epileptic 240515 remain excluded globally. 240516 contributes VH only. Technical trials are never counted as independent animals.

| Cohort | Animals | DH primary | VH primary | DH–VH pairs |
| --- | --- | --- | --- | --- |
| Control, including sham | 7 | 7 | 7 | 7 |
| Epileptic | 6 | 5 | 6 | 5 |

All 199 selected PXP voltage candidates have native voltage units V and time-axis units s, a historical Rename mapping to the selected K wave and notebook sensor evidence. Source admission is explicitly limited to the recorded PXP coordinate; acquisition-to-PXP gain is not independently physically certified. The two sham controls retain `Sham` and `PreBariumVerified` metadata: primary imported series 6/8/12/14/16/18/20/22 precede notebook barium addition after series 23. Post-barium series are rejected by a synthetic regression test. No new DAT channel was chosen.

There are no repeated raw-wave hashes among the 199 candidates. All 26 PXP/notebook input hashes remained unchanged. The 30 parser warnings were examined at the record-header level: 28 zero-point PS1 start/end waves, one zero-point W_WaveAverage and one zero-point wave1; none is a selected primary wave. The reader itself was not changed. Detailed source evidence: [source_admission.csv](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_zt3_r4_20261015T081047Z/01_extraction/source_admission.csv); [short_PXP_records.csv](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_zt3_r4_20261015T081047Z/04_verification/short_PXP_records.csv).

188 traces pass joint core EF admission. They yield 98/100 possible protocol estimates: Control 230925 DH and 231010 DH lack 10Hz10. All other primary protocols remain available; all 25 regions have at least three. Eight protocol estimates use one trial and 90 use two, preserving one-trial admissibility. 230925 VH 10Hz30 remains recovered via its valid second repeat. The missing physical DH trial in 230925 is not fabricated.

## Metric-specific admission and values

Existing numerical calculations and thresholds are retained. New producer metadata records actual optimizer convergence, fit sample count, trace bounds and whether the direct decay crossing was observed. Source failure, extraction failure, manual EXCLUDE/EXCLUDE_TRIAL and low/unknown SNR block affected measurements. Spontaneous-event, smoothing and poor-tau warnings do not automatically erase valid EF.

Core metrics require their own peak/crossing landmarks; EF must satisfy both rate and timing identities. Direct t1/e requires an observed crossing. Tau requires optimizer convergence, at least eight fit samples, valid fit bounds and existing R² ≥ 0.8. Exposure requires the complete stimulus-onset to offset+120s window and documented baseline/drift/end behavior. Undershoot detection requires adequate observation and return-to-baseline evidence. A valid non-detection is retained as a binary presence observation; its magnitude is NA, never a fabricated measured zero.

| Metric | Eligible traces |
| --- | --- |
| AccumulationRate_25_75 | 199 |
| ClearanceRate_75_25 | 188 |
| DecayTime_75_25_s | 188 |
| EF_AccumulationOverClearance | 188 |
| LogEF_AccumulationOverClearance | 188 |
| PeakAmplitude | 199 |
| PositiveExposure | 164 |
| PositiveExposurePerPeak_s | 164 |
| RiseTime_25_75_s | 199 |
| T1e_Direct_s | 190 |
| TauDecay_s | 151 |
| UndershootMagnitude | 145 |
| UndershootPerPeak | 145 |
| UndershootPresence | 153 |

Primary 10Hz30 animal denominators:

| Metric | Control DH | Control VH | Epileptic DH | Epileptic VH |
| --- | --- | --- | --- | --- |
| AccumulationRate_25_75 | 7 | 7 | 5 | 6 |
| ClearanceRate_75_25 | 7 | 7 | 5 | 6 |
| DecayTime_75_25_s | 7 | 7 | 5 | 6 |
| EF_AccumulationOverClearance | 7 | 7 | 5 | 6 |
| LogEF_AccumulationOverClearance | 7 | 7 | 5 | 6 |
| PeakAmplitude | 7 | 7 | 5 | 6 |
| PositiveExposure | 7 | 6 | 5 | 5 |
| PositiveExposurePerPeak_s | 7 | 6 | 5 | 5 |
| RiseTime_25_75_s | 7 | 7 | 5 | 6 |
| T1e_Direct_s | 7 | 7 | 5 | 6 |
| TauDecay_s | 6 | 3 | 5 | 6 |
| UndershootMagnitude | 6 | 6 | 5 | 5 |
| UndershootPerPeak | 6 | 6 | 5 | 5 |
| UndershootPresence | 7 | 6 | 5 | 5 |

All measured values, eligibility reasons, units and missingness survive in [metric_eligibility.csv](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_zt3_r4_20261015T081047Z/02_analysis/metric_eligibility.csv). The available-case protocol interface is [metric_protocol_values.csv](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_zt3_r4_20261015T081047Z/02_analysis/metric_protocol_values.csv), with eligible/available trial counts and exact repeat IDs. EF aggregates geometrically; other scalar endpoints aggregate arithmetically. Group means of undershoot presence summarize observed trial-detection fractions, not exact zero magnitudes or a new biological prevalence estimator.

The joint slope models use the same core-eligible technical trials for amplitude, rise, clearance and EF, avoiding mismatched denominators between model variables. Peak/rise observations from EF-ineligible traces remain available in the separate metric table. Optional metrics are omitted from the core wide table to avoid leaking legacy unqualified averages into consumers.

## Primary EF results and inference

EF is rise-to-clearance balance measured in the voltage domain. Higher/lower EF is not an automatic ranking of homeostatic quality. Nonlinear K calibration can alter these quantities; this report does not claim equivalence to a concentration-domain phenotype.

| Condition | Region | N | GeometricMean | GeometricMeanCI_Low | GeometricMeanCI_High |
| --- | --- | --- | --- | --- | --- |
| Control | DH | 7 | 4.137 | 3.042 | 5.617 |
| Control | VH | 7 | 8.759 | 5.467 | 14.8 |
| Epileptic | DH | 5 | 3.555 | 2.672 | 5.572 |
| Epileptic | VH | 6 | 3.704 | 2.624 | 5.536 |

| Contrast | EF_Ratio | CI95_Low_Ratio | CI95_High_Ratio | ExactP | HolmP |
| --- | --- | --- | --- | --- | --- |
| Epileptic-Control within DH | 0.8594 | 0.5477 | 1.455 | 0.5896 | 1 |
| Epileptic-Control within VH | 0.4229 | 0.225 | 0.7813 | 0.03671 | 0.1836 |
| VH-DH within Control | 2.117 | 1.281 | 3.963 | 0.04688 | 0.1875 |
| VH-DH within Epileptic | 1.077 | 0.5966 | 2.156 | 0.8125 | 1 |
| Condition x Region difference-in-differences | 0.5088 | 0.2144 | 1.187 | 0.2033 | 0.6098 |

Independent disease contrasts compare animals within region. Regional contrasts pair DH/VH within the same animal. The interaction compares those paired contrasts between independent cohorts. Existing exact label permutations/sign flips and 20,000 animal-level bootstrap replicates were used, seed 20261015 plus the existing deterministic stratum offsets. Trials are aggregated before biological inference. The family is explicitly the five ZT3 EF contrasts; Holm p-values therefore differ from the earlier 15-contrast all-ZT family. These scoped results must not be pooled later as though multiplicity across all ZTs had already been controlled.

No primary contrast has Holm p < 0.05. Pointwise bootstrap CIs are not multiplicity-adjusted and need not agree with adjusted significance decisions. Small-n uncertainty remains substantial. Mean CIs and log-normal/model-based biological prediction intervals have separate columns. EF variability, technical repeatability and leave-one-animal-out interaction tables are exported; no multi-ZT model or pooled healthy-reference fit was run.

## Robustness and clearance scaling

Within each animal-region, fit OLS with an intercept against centered log amplitude. A missing 2.5Hz denominator does not prevent fitting. Positive finite values, three distinct primary protocols, estimable predictor range and consistent recorded source scale remain required. Two protocol gaps leave two three-point regions; the others have four points.

Executed models:

- Robustness: log(EF) versus centered log(A / 1 V), exported signed slope and absolute slope.
- Clearance–amplitude: log(C / 1 V/s) = intercept + beta_A log(A / 1 V).
- Clearance–rise: log(C / 1 V/s) = log(kappa_at_reference) + beta_R log(R / 1 V/s).

C is the existing 75–25% clearance rate and R the existing 25–75% accumulation rate. These are voltage-based scaling fits, not mM/s laws. Reference units and coefficients are explicit; kappa_at_reference is the fitted response ratio at R = 1 V/s and is unit-dependent. The implementation does not silently substitute the separate 90–10% rate definition.

[challenge_scaling_models.csv](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_zt3_r4_20261015T081047Z/02_analysis/challenge_scaling_models.csv) contains all 75 fits, observed protocol values, range, coefficients, slope/coefficient 95% CIs, R² and leave-one-protocol-out sensitivity. Uncertainty for each fit is OLS model-based conditional on 3–4 protocol points, not biological replication or total calibration/measurement uncertainty. Some fits have low R² and large uncertainty: median R² is 0.480 for robustness, 0.752 for clearance–amplitude and 0.660 for clearance–rise. Among the 23 four-protocol regions, omitted-protocol slope signs are unstable in 6 robustness, 6 clearance–amplitude and 7 clearance–rise fits. The two three-point fits cannot support a three-point fit after omission; no estimate is imputed.

All 25 old-normalized versus centered-log robustness comparisons agree in slope, fitted values and R² to numerical tolerance on the same observations. An independent NumPy least-squares calculation reproduces all 75 exported slopes. Cross-animal slope summaries and condition tests are exploratory; their existing BH adjustment covers the two regions within each model/metric, not a global family of every exploratory endpoint. They do not establish causal astrocyte mechanisms or shared physiological amplitude scales across animals.

## Calibration evidence and unresolved physical requirements

The global concentration-output stub has been replaced by exact-recording contracts: sensor/session, complete expression, explicit raw/input units, channel, gain, offset, standard definition, calibration/validation source hashes, cache hash and uncertainty evidence. Missing or false evidence cannot become affirmative. `ProtocolID` is required for nonempty segment tables. Ambiguous historical equations cannot win by row order. The full-expression evaluator retains inner multipliers and offsets; the regression explicitly checks exp(1000*V/142). The physical transformation uses f(g*V+o), with excursion f(g*V+o)−f(g*V_baseline+o), not an independently zeroed voltage substitute. A contract verifies supplied evidence completeness/content identity; it is not a substitute for laboratory validation.

A synthetic production-path test exports one individually supported recording, leaves another unresolved, and passes the admitted result through the real reconciliation selector into ExactHistoricalK. Actual ZT3 contracts were not manufactured to make this test apply to real recordings.

211 historical expression candidates were compared to stored K waveforms; 124 match, 79 do not, and 8 cannot be evaluated in the final saved-wave coordinate. At trace level, 124/199 have a direct reproduced history candidate. Those values are not relabelled as physically validated mM. Subsequent zeroing/smoothing or earlier coordinate states may explain mismatches, but that explanation has not been certified. Zeroing operations and their history line numbers were recovered. RLT signature/text fragments were recovered with byte offsets from six included-cohort RLT files; their numerical parameter tables remain undecoded and no fit coefficients were guessed from binary bytes.

[reviewed_sensor_candidate_links.csv](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_zt3_r4_20261015T081047Z/03_calibration/reviewed_sensor_candidate_links.csv) records 25 region-specific evidence reviews. Examples of concrete progress and limits:

| Dates | Matching evidence or remaining conflict |
| --- | --- |
| 230925/230926 | Notebook K2 made 19/09 matches 23926000.abf; shared calibration is author-confirmed. Other same-folder files name K1/K3. |
| 231002 | Two K3 calibration sessions exist; exact segment unresolved. Cropped exports retain tags outside their shortened duration. |
| 231003 | K1 made Oct 2 matches 23o03000.abf. |
| 231010 | K2 matches 23o10001.abf; 000 is K1 and 002 is K3. K2 RLT is stored in the 231003 folder. |
| 240430 | Notebook K2 matches 24430001.abf; 000 identifies K4. |
| 240502 | K3 matches 24502002 and 003; latter is a second calibration, so exact fit/session remains unresolved. |
| 240319 | Notebook K2+ versus K2 old label in 24319001; that file has no concentration tags. Standard interval and identity equivalence need evidence. |
| 240321 | Notebook K2+, but local tagged standards identify K1/K3; shared historical equation is insufficient to resolve the source. |
| 240403/240418/240516 | Matching K1/K4/K1 tagged candidates exist. Direct historical reproduction remains incomplete or absent. |
| 250127 | K3 January 10 matches 25127001; 002 identifies January 20. Corrected/out-of-order standard tags require interval resolution. |

Across these chains, the available labels do not yet establish total versus added K, the acquisition-to-PXP/equation gain and zero coordinate, or independently checked fit uncertainty. A 0 mM label alongside regular aCSF is particularly insufficient to assume a total-K standard definition. Matching tag candidates are explicitly not newly accepted calibration choices. Accordingly, none of the 25 chains is certified here; none is discarded from voltage analysis. This is a specific unfinished physical validation, not a dataset-wide block or a conclusion that the sensors were defective.

250424 is outside this run. Its separate file/segment clarification remains for later full-dataset work. Neither 002 nor 003 was substituted or reanalyzed here.

## Regression and independent verification evidence

Final isolated-process tally: **150 tests, 149 passed, 1 known deferred manifold failure**. [FINAL_TEST_SUMMARY.json](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_zt3_r4_20261015T081047Z/provenance/FINAL_TEST_SUMMARY.json) lists every test file and the newest applicable log. All 30 existing R1 cohort/Boolean/cache/schema tests pass. R2 interfaces, channel admission, calibration gating, QC, statistics, ABF metadata, PXP selection and provisional-analysis tests pass.

Red/green evidence is retained, without weakening assertions:

- Earlier interrupted R3 slope suite: 14 failures/errors before the centered-slope implementation; current 14 pass, including missing reference, invariance, source mixing, no variation, protocol count and unit/eligibility contracts.
- Earlier scope fixture: 4 failures before the module existed; current 4 pass. The earlier metric red log is an import failure, not a claim of 14 numerical failures; current 14 metric-contract tests pass.
- This execution: 3 producer-evidence failures before convergence/crossing metadata was added; all 3 pass afterward.
- Per-recording application/schema: 3 new failures before the helper/schema correction; current 4 tests pass including mixed supported/unsupported production reconciliation. The initial log also discovered imported fixture tests redundantly; those are not counted as extra new cases.
- Scoped preflight: 3 failures before the new scoped entry point; all 3 pass. Optional calibration/tau missingness cannot block the core, but missing source/pre-barium evidence and incomplete primary coverage reject certification.
- Manual EXCLUDE_TRIAL alias: 1 failure before honoring that exclusion in every metric; current metric suite passes. Re-evaluation of all 2,786 actual eligibility records is identical, so this safety correction changes no current ZT3 result.
- The old three-protocol smoke fixture lacked required animal/source identity and absolute amplitude. It was completed with synthetic identity/source metadata and strengthened to assert the analytical slope 0.5; no production admission rule was relaxed.
- An initial mixed calibration-consumer test mistakenly expected normalize() to rename domains. It was corrected to exercise the actual choose_candidates() consumer; it now verifies the intended ExactHistoricalK result and eligibility.
- The optional manifold held-out perturbation still changes reference-derived distances; its test remains a real failure and no manifold analysis was executed on ZT3 data.

An attempted all-in-one discovery produced 16 failures and 34 errors because the R1 metadata suite deliberately installs forbidden numerical-operation stubs into process-global modules. Its documented protocol is a separate process. Those logs are retained; final counts use fresh processes for each file rather than disabling those safety guards or numerical assertions.

Independent output checks: 199 fresh traces × 10 numerical metrics equal the prior R2 PXP extraction to 1e-12 tolerance; 98 EF aggregates independently reproduced; 75 slopes independently reproduced; 25 normalization-invariance checks; zero duplicate source-wave hashes; all 26 PXP/notebook hashes unchanged. See [STATUS.json](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_zt3_r4_20261015T081047Z/04_verification/STATUS.json) and neighboring detailed comparisons. Source evidence and the statistical scope were selected before inference. No old analysis cache was reused; broader CACHE-01 remains unrepaired.

## Files, reproducibility and Git review

Current branch `codex/pipeline2-finalization-r2`, HEAD `f6cb982c1e89e240dbfece595fd2b0e745a4eb2c`. Protected baseline 00e47d1 retained. No staging, commits, merges, pushes, new branch, raw edits, cohort edits or historical-result overwrites.

New/changed source and tests since this resumed R4 execution started:

| Status | File |
| --- | --- |
| MODIFIED_SINCE_R4_START | [extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/local_trace.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/local_trace.py) |
| MODIFIED_SINCE_R4_START | [extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/metric_eligibility.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/metric_eligibility.py) |
| MODIFIED_SINCE_R4_START | [extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/pipeline.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/pipeline.py) |
| NEW_SINCE_R4_START | [pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/audit_zt3_calibration.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/audit_zt3_calibration.py) |
| NEW_SINCE_R4_START | [pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/analyze_zt3_scoped.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/analyze_zt3_scoped.py) |
| NEW_SINCE_R4_START | [pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/extract_zt3_scoped.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/extract_zt3_scoped.py) |
| MODIFIED_SINCE_R4_START | [pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/calibrate_dat_from_history.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/calibrate_dat_from_history.py) |
| MODIFIED_SINCE_R4_START | [pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_zt3_metric_eligibility.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_zt3_metric_eligibility.py) |
| MODIFIED_SINCE_R4_START | [pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_clarified_v2.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_clarified_v2.py) |
| NEW_SINCE_R4_START | [pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_zt3_producer_evidence.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_zt3_producer_evidence.py) |
| NEW_SINCE_R4_START | [pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_zt3_analysis.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_zt3_analysis.py) |
| NEW_SINCE_R4_START | [pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_zt3_calibration_application.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_zt3_calibration_application.py) |
| NEW_SINCE_R4_START | [pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_zt3_source_evidence.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_zt3_source_evidence.py) |

Partial ZT3 implementation already present at R4 start, tested and used here:

- [extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/challenge_slopes.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/challenge_slopes.py)
- [extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/calibration_contract.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/calibration_contract.py)
- [extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/scoped_zt3.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/scoped_zt3.py)
- [extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/statistics.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/statistics.py)
- [pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/analyze_robustness_non100hz.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/analyze_robustness_non100hz.py)
- [pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_zt3_challenge_slopes.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_zt3_challenge_slopes.py)
- [pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_zt3_calibration_contract.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_zt3_calibration_contract.py)
- [pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_zt3_scope.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_zt3_scope.py)

The working tree also contains earlier R2 modifications. They were retained; the full Git diff must not be interpreted as all newly created by this execution. Full review artifacts: [git status --short](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_zt3_r4_20261015T081047Z/provenance/git_status_final.txt), [git diff --stat](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_zt3_r4_20261015T081047Z/provenance/git_diff_final.stat), [tracked textual diff](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_zt3_r4_20261015T081047Z/provenance/git_diff_final.patch), [git diff --check (empty; exit 0)](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_zt3_r4_20261015T081047Z/provenance/git_diff_check.txt). The staged path list is empty. Git stat omits untracked modules: their exact contents and every source/config/test/authority file used are preserved in [source hash manifest](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_zt3_r4_20261015T081047Z/provenance/source_final_sha256.json) and the adjacent `source_snapshot` tree.

The run includes exact stage commands, UTC execution times/exit codes, stage-specific source hashes, input hashes, output hashes, Python/package versions and recoverable helper scripts. Source helper commands originally used /tmp; their final copies are saved in provenance and must be used from that saved location for reproduction. The first figure draft is retained separately; use [reviewed summary figure](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_zt3_r4_20261015T081047Z/05_figures_v2/zt3_voltage_core.png) or [PDF](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_zt3_r4_20261015T081047Z/05_figures_v2/zt3_voltage_core.pdf). It is generated exclusively from the scoped primary/model CSVs; the visual was inspected after correcting caption spacing. No prior scientific figure was overwritten.

Analysis table entry points: [primary_10Hz30.csv](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_zt3_r4_20261015T081047Z/02_analysis/primary_10Hz30.csv), [primary_EF_contrasts.csv](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_zt3_r4_20261015T081047Z/02_analysis/primary_EF_contrasts.csv), [metric_protocol_values.csv](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_zt3_r4_20261015T081047Z/02_analysis/metric_protocol_values.csv), [metric_sample_sizes.csv](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_zt3_r4_20261015T081047Z/02_analysis/metric_sample_sizes.csv), [challenge_scaling_models.csv](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_zt3_r4_20261015T081047Z/02_analysis/challenge_scaling_models.csv). Their meanings, scope and limitations above are part of the output contract. They are not an unrestricted downstream physiological phenotype handoff.

## Remaining work and stopping point

The scoped voltage core is delivered for author review. The smallest next concentration step is to settle the standards definition and demonstrate one complete ZT3 sensor/session chain, including its raw channel/gain/zero coordinate and numerical fit evidence; then admit only supported recordings and report their actual n. Recover/validate RLT numerical tables where they are needed, instead of treating text recovery as a decoder. Resolve specific multiple-session and K2+ source conflicts individually. No choice was forced here.

Reference-dependent resilience/vulnerability require an animal-resampled reference-refit implementation and sensitivity checks before total uncertainty is claimed. The optional manifold remains deferred. Sparse three/four-protocol scaling estimates, uncertain physical gain across animals, model-based intervals and observational confounding remain scientific limitations. ZT8/ZT15 and 250424 belong to later work. No full-dataset GO is issued.

Stop for author review with all modifications unstaged and uncommitted.
