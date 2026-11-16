# Pipeline 2 analysis status — takeover audit

Audit date: 2026-10-09. Scope: population/tissue extracellular potassium analysis only. This is a documentation and scientific-provenance audit, not a new analysis run or approval of existing scientific results. The historical handoff's final paragraph reverses the pipeline numbers; throughout this document, Pipeline 2 means the population pipeline.

All reported animal counts from existing software are counts of date-based `AnimalID` proxies unless explicitly stated otherwise. Independent biological identity, region pairing and repeated-ZT status remain to be verified; see the scientific audit.

## Overall status

**Pipeline 2 is not finalized.** The August PXP-based analysis has an executed statistical output set with matching run summaries. The September clarified source-reconciliation work has substantial executed extraction and calibration outputs, but its latest saved preflight is **NO_GO: 11/18 checks passed, 7 failed**. Its statistical and enhanced-robustness directories contain no completed output set. Current code/configuration differs from the September run's frozen policy. No author-nominated, scientifically accepted final run is established by the inspected files.

The audit did not rerun tests, stochastic fits, calibrations, PXP/DAT conversions, or bulk pipeline stages. Read-only source/table inspections and limited arithmetic checks are distinguished below from prior execution. A separate takeover syntax inspection parsed 22 Python files successfully; syntax success is not a test-suite result or scientific validation.

### Meaning of states

| State | Evidence required or limit |
|---|---|
| `DESCRIBED` | Stated in the handoff or other documentation; not proof of implementation. |
| `IMPLEMENTED` | Relevant code/configuration exists and was inspected. |
| `EXECUTED` | Existing output is accompanied by a matching run record or stage summary. This does not certify scientific validity or the current checkout. |
| `VALIDATED` | Scoped tests and independent/sanity evidence passed for the specified object. No blanket `VALIDATED` designation is assigned to the final scientific pipeline. |
| `PENDING` | Required implementation, execution, review, or validation is unfinished. |
| `FAILED` | A recorded stage/gate failed; the reason and run are specified. |
| `[TO VERIFY]` | Evidence is incomplete or authority/mapping remains ambiguous. |

An old run can be `EXECUTED` while its replacement remains `PENDING`. A successful extraction can coexist with failed scientific eligibility. Files called `SUCCESS.txt` and existing plots establish neither scientific approval nor numerical validity.

## Evidence locations

Every alias below resolves beneath the absolute workspace root `/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace`. A suffix such as `S:228–278` identifies inspected one-based source lines, not a separate file.

| Alias | Absolute path |
|---|---|
| `V2` | `/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2` |
| `BASE` | `/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE` |
| `E` | `/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/engine/k_buffering_local_pipeline.py` |
| `D` | `/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/extract_dat_primary_protocols.py` |
| `R` | `/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/reconcile_sources.py` |
| `B` | `/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/analyze_robustness_non100hz.py` |
| `P` | `/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/pipeline.py` |
| `S` | `/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/statistics.py` |
| `G` | `/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/plotting.py` |
| `OLD` | `/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/full_dataset_20260822_172504` |
| `SEP2` | `/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/full_dataset_clarified_v2_20260902_221905` |
| `FIXED` | `/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/full_dataset_clarified_v2_fixed_20260903_114642` |

For old statistical outputs, `OLD/02_analysis/{Domain}/tables/` means two distinct paths, with `{Domain}` equal to `VoltagePXP` or `ExactHistoricalK`. Branches must not be combined as interchangeable observations.

## Run and policy reconciliation

| Candidate | What is evidenced | What is not established |
|---|---|---|
| Base package `2026.08.21`; statistical module version `2026-08-21-full-dataset-smallN-inference-v2` (`S:35`) | `OLD/02_analysis/ANALYSIS_SUMMARY.json` records both domains, 20,000 bootstrap iterations, seed 20260821, plots and cross-domain matching. Domain `RUN_SUMMARY.json` and `SUCCESS.txt` accompany the named tables. Voltage primary: 45 animal IDs/86 rows; historical K primary: 44 IDs/85 rows. | Acceptance under the later clarified source/cohort/QC policy; completeness of the required phenotype contract; validation of every scientific output. Old inclusion of 100 Hz in reserve analyses must not be silently carried forward. |
| Clarified V2 `2026-09-02-source-reconciled-v2` (`V2/VERSION.json`) | `FIXED/01_extracted_clarified/EXTRACTION_SUMMARY.json`: 46 included animals, 1,431 selected trace-domain rows, 709 protocol-domain rows, four non-100-Hz protocols. `FIXED/01_dat_calibrated/CALIBRATION_APPLICATION_SUMMARY.json`: 582 usable DAT inputs, 522 calibrated feature rows, 60 missing-calibration rows. | Final statistical execution or acceptance. These counts belong to the September snapshot, not today's 45-animal ledger. Calibration feature generation is not proof that every equation/channel/zeroing association is scientifically valid. |
| Saved clarified preflight | `FIXED/01_final_preflight/FINAL_PREFLIGHT_STATUS.json` and `FINAL_PREFLIGHT_CHECKS.csv` record NO_GO, 18 checks, 11 passes, 7 failures. | A current-code preflight result. The current source has changed, so the saved gate result cannot certify current behavior. |
| Current checkout/configuration | `V2/config/Cohort_Final.csv`, `V2/tests/test_clarified_v2.py:38–41` and `V2/scripts/final_preflight.py:8` specify Control ZT3/8/15 = 7/8/6 and Epileptic ZT3/8/15 = 6/8/10, totaling 45. | A new matching extraction/statistical run; author acceptance of the exact final version. |

The saved September cohort check expected 9 Epileptic ZT8 animals, totaling 46. Current preflight expects 8, no longer contains the saved 240515-specific fallback/interrupted-trial checks, and unconditionally passes smoothing as a `NON_BLOCKING_WARNING` (`V2/scripts/final_preflight.py:33–48`). The earlier saved preflight failed smoothing. These policy differences require explicit version reconciliation; a newer source timestamp is not scientific authority.

### Recorded September preflight failures

| Recorded failed check | Saved evidence |
|---|---|
| `PRIMARY_10HZ30_COVERAGE` | Two expected animal-region-domain coverage cells missing. |
| `ROBUSTNESS_MIN_3_PROTOCOLS` | Three expected animal-region-domain coverage cells ineligible. |
| `240515_K1_5Hz_20s` | Zero qualifying rows in the saved check. |
| `240515_K1_2.5Hz_40s` | Zero qualifying rows in the saved check. |
| `250424_CALIBRATED_5Hz_20s` | Zero calibrated rows. |
| `250424_CALIBRATED_2.5Hz_40s` | Zero calibrated rows. |
| `SMOOTHING_STABILITY` | Five usable noisy DAT rows failed or lacked the required stability result. |

Source: `FIXED/01_final_preflight/FINAL_PREFLIGHT_CHECKS.csv`. These are historical failure facts, not a prescription to reinstate or remove any exclusion. `HumanClarificationsRemaining: 0` in that JSON does not mean scientific review is complete. The current gate policy needs separate author review.

The runner places final statistics after preflight (`V2/run_clarified_full_dataset.sh:94–108`). The inspected clarified `02_analysis_smoke`, `02_analysis`, and `03_robustness_clarified` directories have no completed statistical/robustness artifacts. Do not assign final clarified execution from directory presence.

## Status of the 15 requested analysis families

| # | Analysis | Implementation and exact source evidence | Existing execution evidence | Validation limits and remaining status |
|---:|---|---|---|---|
| 1 | Raw PXP inventory/import, trial QC and waveform extraction | **IMPLEMENTED.** PXP selection/import/extraction in `P:246–270,334–416`; trial-level QC/metadata in `P:372–395`; DAT extraction in `D`; source selection in `R:44–69,140–199`. | **EXECUTED, existing stages.** `OLD/01_extracted/EXTRACTION_SUMMARY.json`, extracted features/cache audits; `FIXED/01_pxp_extracted/EXTRACTION_SUMMARY.json`, `01_dat_raw/DAT_EXTRACTION_SUMMARY.json`, and reconciled stage summary/features. | **PENDING scientific validation/current-policy execution.** Historical parser/discovery and representative regression tests are narrow. Every current trial's identity, chosen source, duplicate/parse audit and QC acceptance are not established merely by extraction success. |
| 2 | Historical K calibration and the two domains | **IMPLEMENTED, partial reconstruction.** `V2/scripts/extract_calibration_provenance.py`, `calibrate_dat_from_history.py`, `audit_abf_sources.py`; distinct branch/source choices in `R:164–189`; stored-PXP units/provenance in `P:364–396`. | **EXECUTED, partial.** `FIXED/01_calibration_provenance/CALIBRATION_PROVENANCE_SUMMARY.json`; 522 calibrated DAT rows/60 missing rows in calibration application summary; existing historical PXP branch. ABF summary reports 209 files inventoried, including 103 calibration and 77 continuous-experiment ABFs. | **FAILED/PENDING/[TO VERIFY].** Required calibrated fallback rows failed saved preflight. ABF/RLT presence and ABF inventory are not full calibrated waveform reconstruction; ABF continuous event alignment remains unimplemented in the automatic primary route. Equation/zeroing/sensor mapping and expression support need scientific verification. Do not substitute an approximate calibration. |
| 3 | Peak, rise/decay, rates, direct t1/e, fitted tau, exposure and undershoot | **IMPLEMENTED.** `E:120–148,1211–1221,1277–1319,1331–1487`; wrapper aliases/direct crossings `P:273–323`, `D:190–235`. | **EXECUTED as feature extraction** in old and clarified trial/protocol CSVs. `R:72–115` supplies clarified technical aggregation. | **PENDING metric-level validation.** Direct t1/e and fitted tau are distinct. Concentration peak is a baseline-subtracted excursion. Tau/AUC review flags remain among generically usable traces; absent significant undershoot is missing magnitude, not zero. Historical single-animal regression is not all-data validation. |
| 4 | EF definition, sign and log(EF) | **IMPLEMENTED, dual convention.** Legacy `E:331–336,1400–1424` gives rise-duration/decay-duration; canonical aliases `P:297–323`, `D:211–235` give accumulation-rate/clearance-rate = decay-duration/rise-duration. Statistics uses canonical positive EF via `S:47–48,167–168`. | **EXECUTED** feature and old statistical columns. Read-only current audit found the canonical trial identity consistent in finite positive usable FIXED rows; see scoped check below. | **PENDING convention/schema certification.** Inverse legacy columns coexist. EF uses geometric trial means while durations/rates use arithmetic means (`R:98–105`), so the identity need not hold between aggregated columns. Nonpositive/missing values must remain explicit. EF is balance, not a universal quality score. |
| 5 | Amplitude-conditioned recovery / Wallraff type | **IMPLEMENTED, narrower than full claim.** `S:228–278` fits healthy log direct-t1/e versus log relative peak plus Region, with ProtocolID in the all-protocol reference, separately by ZT. | **EXECUTED in old run.** `OLD/02_analysis/{Domain}/tables/07_protocol_resilience_residuals.csv` and `07b_healthy_reference_models.csv`, with matching domain summaries. | **PENDING clarified execution/validation.** Covariate is peak normalized to each animal-region's 2.5-Hz peak, not absolute mM burden. No standalone animal-level Wallraff slope export found. Check rank, animal counts, overlap/extrapolation and whether this matches the desired scientific estimand. |
| 6 | Absolute clearance / Buskila amplitude scaling | **IMPLEMENTED feature layer only.** 25–75 and 90–10 absolute rates, plus peak/tau, in `P:299–317`, `D:211–230`. | **EXECUTED rate features** in existing extractions. `G:76–90` makes an EF-versus-relative-load scatter, not an absolute-clearance scaling fit. | **PENDING scaling implementation/execution/validation.** No fitted absolute-clearance-versus-amplitude coefficient/test/export found in inspected unpacked code. Physiological mM/s interpretation requires a verified historical-K input. |
| 7 | Accumulation–clearance power law, `Clearance = kappa * RiseRate**beta` | **DESCRIBED** in handoff. No kappa/beta fit/export found in inspected unpacked Python. | **No matching executed fit/output identified.** EF ratios and EF-load plots do not establish this analysis. | **PENDING.** Define animal-level repeated-protocol estimator, calibration branch, load range and uncertainty before implementing. Archive presence alone is not implementation/execution evidence. |
| 8 | Robustness versus load | **IMPLEMENTED.** Old OLS logEF versus log relative peak, ≥3 rows/≥2 distinct loads (`S:214–226`). Enhanced non-100-Hz script requires ≥3 distinct protocols and exports fit diagnostics/protocol-LOO for four points (`B:14–58`). | **EXECUTED old version:** table 06, V88/K86 rows; most have five load points (V78/K79), including the now-excluded fifth/100-Hz protocol. No completed enhanced `ROBUSTNESS_SUMMARY.json` found in clarified runs. | **PENDING clarified execution/validation.** Load is observed relative amplitude, not protocol drive. New slope routine does not explicitly guard identical x-values (`B:25–32`). Sparse protocols and missing normalizer must be reported. New interaction p-values are not multiplicity-adjusted. |
| 9 | Healthy-reference resilience | **IMPLEMENTED.** Healthy reference excludes the target control animal; disease rows receive mean predictions across healthy LOO fits. Residual = predicted log t1/e − observed log t1/e (`S:228–278`), positive means faster recovery. | **EXECUTED old version:** table 07/07b and primary residuals in table 10. | **PENDING clarified execution/validation.** Reference matches ZT and models Region/protocol, but uses relative peak. Minimum row counts do not assure enough independent animals/full rank. Downstream resampling treats generated residuals as fixed and does not propagate reference-fit uncertainty. |
| 10 | Vulnerability | **IMPLEMENTED.** Within animal-region OLS resilience versus log relative peak, ≥3 rows/≥2 distinct loads; vulnerability = negative slope (`S:280–287`). | **EXECUTED old version:** table 08, V88/K86 rows; most have five resilience points and inherit legacy protocol scope. | **PENDING clarified execution/validation.** Inherits load/reference limitations and reference uncertainty. No new non-100-Hz final vulnerability output or dedicated stability validation established. |
| 11 | Technical/biological variation, ICC, repeatability | **IMPLEMENTED.** First two clean primary trials; within-unit logEF SD = SD(trial difference)/sqrt(2), approximate one-way ICC and limits of agreement (`S:144–165`). Descriptive variance subtraction (`S:373–399`); biological variability comparison (`S:198–212`). | **EXECUTED old version:** tables 01 technical pairs/summary, 05 variability, and 12c variance decomposition. | **PENDING clarified execution/validation.** ICC pools ZTs/regions within condition; heterogeneity can inflate between-unit variance. Method-of-moments subtraction truncates at zero and is not a fitted variance-component model. Variability-test p-values lack multiplicity adjustment. |
| 12 | Animal CI, prediction intervals, LOO sensitivity | **IMPLEMENTED for EF and selected scalar components.** Animal-value bootstrap (`S:58–67`); EF reference/PI (`S:111–142`); component CI (`S:325–331`); EF-interaction animal LOO (`S:401–416`). | **EXECUTED old version:** tables 03, 03b, 11 and 13. Matching old summary records 20,000 bootstrap draws and seed 20260821. Bayesian reference uses 50,000 posterior draws in code (`S:505`). | **PENDING full phenotype coverage/current execution.** EF PI is a parametric new-animal interval under normality of logEF; mean bootstrap CI is different. No nested technical-trial bootstrap. LOO covers EF interaction, not every required phenotype. No reference-table IQR export found. |
| 13 | Paired DH/VH; independent cohorts; Condition × Region × ZT | **IMPLEMENTED.** Paired AnimalID contrasts, independent cohort comparison (`S:167–196,348–370`). Cross-ZT paired-contrast HC3 OLS plus clustered row-level sensitivity (`S:418–458`). | **EXECUTED old version:** tables 04, 12b and 14; table 14 has six paired-contrast terms plus twelve marginal sensitivity terms in each domain. | **PENDING current execution/design certification.** Confirm AnimalID and ZT structure, missingness and full rank. Cross-ZT inference is asymptotic OLS covariance, not small-N permutation/bootstrap. Selected tables have Holm/BH adjustments; not every p-value is adjusted. |
| 14 | Calibration-branch agreement/sensitivity | **IMPLEMENTED, limited scope.** Match animal-region-protocols, compute EF K/V and percent change, robustness differences, identity plot (`G:102–128`). | **EXECUTED old version:** `OLD/02_analysis/cross_domain/tables/`; analysis summary records 417 matched protocols, 84 primary pairs and 86 robustness rows. | **PENDING clarified execution/full validation.** Matching group keys does not guarantee identical technical repeats or raw-source composition. No full-vector agreement intervals/calibration uncertainty or equivalence test. Clarified filename interface defect prevents the existing consumer from locating renamed inputs. |
| 15 | Downstream phenotype vector and schema validation | **IMPLEMENTED partial export.** `S:513–515,529–538` writes table 10 and related references. | **EXECUTED old export:** table 10 has V86/K85 rows, supported by old run summaries. All ten handoff-named tables exist in old analysis branches; consult output registry for exact schemas. | **PENDING complete contract and validation.** Table 10 omits absolute peak/rates, fitted tau, absolute exposure/undershoot and explicit Domain/Units; it uses relative proxies. No schema-validator tests located. Existing branch directory and filename do not replace per-output provenance or a versioned contract. |

## Blocking interface and scientific review gaps

### Clarified producer/consumer filenames do not match

`R:184–189` writes `RawVoltage_Reconciled_trace_features.csv`, `RawVoltage_Reconciled_protocol_features.csv`, and equivalent `HistoricalCalibratedK_Reconciled_*` files. `BASE/src/kbuffer_full/cli.py:66–74` looks for `VoltagePXP_*` and `ExactHistoricalK_*` pairs and returns exit code 2 when no domain is found. `G:104–105` uses the same legacy filenames. The clarified runner calls that consumer directly (`V2/run_clarified_full_dataset.sh:102–103`). This is a source-confirmed **IMPLEMENTED interface defect**; the saved run stopped earlier at preflight, so it is not reported as an observed statistical-stage failure.

### Calibration/source and QC must be settled before statistics

The declared ABF/RLT fallback policy in `V2/VERSION.json` exceeds the implemented automatic reconstruction route. `FIXED/01_abf_audit/ABF_AUDIT_SUMMARY.json` explicitly says DAT remains automatic primary because continuous ABF alignment requires tags/LFP validation. Historical-expression parsing, equation selection and zeroing require verification against exact source records; populated calibrated rows alone do not certify this. The detailed calibration defects and evidence are recorded in the companion scientific audit.

The current generic usability flag is insufficient for all exported metrics. `E:1540–1568` treats low SNR and primary threshold failure as severe; poor tau and unresolved negative AUC end are review flags. `R:72–106` aggregates generically usable traces without metric-specific tau/AUC exclusion. Missing significant undershoot is not a measured zero.

### Resampling and reference interpretation need accurate labels

The implementation bootstraps aggregated animals or paired animal differences, not technical trials as independent n. This respects the primary replicate in those contrasts, but it is not a full nested hierarchical bootstrap and does not refit healthy-reference models within residual/slope resamples. `S:69–103` switches exact randomization to 100,000 Monte Carlo draws above the enumeration limits, with hard-coded seed 20260817; an `ExactP` column can therefore contain an approximation. The code uses Holm for primary contrasts, BH for specified component families, and unadjusted p-values elsewhere.

First-stage resilience excludes the target control animal (`S:228–278`). The optional healthy-manifold calculation (`S:289–322`) excludes its target row at the second stage but uses other controls' already-computed residuals, whose reference fits can include the target. Potential indirect leakage remains **[TO VERIFY]**; the manifold is exploratory and cannot substitute for the requested phenotype contract.

## Validation evidence and its limits

| Evidence | What it supports | What it does not support |
|---|---|---|
| `BASE/tests/test_protocols.py`, `BASE/tests/test_scan.py` | Five implemented tests of wave naming, exclusion of fit/average names, folder discovery/notebook flags and ambiguity detection. | Kinetic estimators, calibration correctness, reference leakage, bootstrap validity, or final export schemas. |
| `BASE/VALIDATION_SUMMARY.json`; `BASE/docs/PIPELINE_VALIDATION.md` | Historical 2026-08-21 report of static checks, five unit tests, representative two-domain smoke and missing-region smoke. | A fresh pass in this environment or validation of current clarified code/data. |
| `BASE/docs/REGRESSION_VALIDATION_240319.csv` | Historical narrow regression: 20 matched historical-K traces of animal 240319; zero recorded differences in peak, rise, decay, canonical EF, direct t1/e and fitted tau. | Independent physiological truth, all animals, clarified DAT-first transformations, AUC/undershoot or statistical outputs. |
| `V2/tests/test_clarified_v2.py:18–41` | Six implemented tests: polynomial/exponential parsing, one-trial aggregation, three-protocol robustness, 100-Hz exclusion, current 45-animal ledger counts. | Full expression syntax, sensor mapping, metric windows/identities, reference uncertainty, sparse-load failure cases or output schemas. |
| `V2/docs/PIPELINE_VALIDATION.md` | Describes prior six-test and representative DAT/calibration/reconciliation smoke checks. | Current exact-source validation. It still says 46 included animals while the current test/config says 45; this is stale documentation. |
| Takeover read-only AST inspection | Twenty-two Python files parsed successfully. | Unit/integration test execution, imports/dependency availability, run success or scientific validation. |
| Takeover existing-CSV identity/QC check below | Limited consistency and counts of the specific saved FIXED trial table. | Waveform recomputation, statistical refit, calibration correctness or final approval. |

### Scoped existing-CSV check performed during this audit

The audit read `FIXED/01_extracted_clarified/all_trace_features.csv` using Python standard-library CSV/arithmetic only. It selected rows whose `StrictEvokedSelected` and `ExtensionUsable` flags were both true. No scientific code was imported, no metrics were re-extracted, and no table was rewritten.

| Check on existing rows | VoltagePXP | ExactHistoricalK |
|---|---:|---:|
| Usable trial-domain rows | 686 | 684 |
| Invalid/nonpositive canonical EF among these rows | 0 | 0 |
| EF inconsistent with both rate ratio and decay/rise duration ratio, relative tolerance 1e−10, among finite positive values | 0 | 0 |
| Usable rows still flagged `TAU_POOR_FIT` | 146 | 126 |
| Usable rows still flagged `AUC_UNRESOLVED_NEGATIVE_END` | 136 | 131 |
| Usable rows flagged `NO_SIGNIFICANT_UNDERSHOOT` | 44 | 67 |

The identity check is a narrowly passed sanity check of saved columns, not a `VALIDATED` designation for the whole metric family. QC counts demonstrate why automatic usability and presence of final-looking values are insufficient for scientific certification.

## Completion boundary

Current authority/cohort/QC reconciliation, calibrated source mapping, the producer/consumer interface, missing scaling implementations, per-metric QC, current-run statistical execution, and the complete versioned downstream contract remain unfinished. The existing data and code support substantial bounded follow-up work, but no further execution is authorized by this audit. The smallest ordered tasks are specified in `PIPELINE2_COMPLETION_PLAN.md`; author review is required before implementation or generation of candidate results.
