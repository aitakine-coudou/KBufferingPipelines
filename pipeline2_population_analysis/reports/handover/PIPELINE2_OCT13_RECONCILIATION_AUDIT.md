# Pipeline 2 — October 13 policy reconciliation

Audit date: 2026-10-14. Scope: source, provenance and saved-output reconciliation only. **No current 45-animal GO is established.** The October 13 cohort decision is settled; measurement validity and reproducible execution remain unresolved.

Only the five requested reconciliation documents were created. Scientific code, configuration, tests, raw recordings, calibrations, prior tables/plots and previous audits were preserved. No scientific runner, extraction, fitting, bootstrap, recalibration, figure generation, package installation or Git mutation was performed. File comparisons, CSV row/header/count inspection and selective notebook XML reading are audit operations, not new scientific results. Existing tests were inspected, not rerun.

## 1. Authority, paths and evidence states

The current authority is [PIPELINE2_AUTHORITY_2026-10-13.md](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/updated_handover/PIPELINE2_AUTHORITY_2026-10-13.md), read together with the [resolved CSV ledger](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/updated_handover/KABEER_RESOLVED_DATA_LEDGER_2026-10-13.csv), [ledger interpretation](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/updated_handover/KABEER_RESOLVED_DATA_LEDGER_2026-10-13.md), and [historical calibration anchors](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/updated_handover/KABEER_HISTORICAL_CALIBRATION_REFERENCES_2026-10-13.csv). The anchors are comparison references, not certified converted measurements.

The task pointer in AGENTS names `prompts/03_CODEX_OCT13_READONLY_RECONCILIATION.md`, which is absent. The complete task was read at its actual [workspace-root path](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/03_CODEX_OCT13_READONLY_RECONCILIATION.md). No file was moved. The later repair prompt is not authorization to implement it.

All shorthand paths below resolve under `/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace`:

| Alias | Actual directory |
|---|---|
| C | `pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2` — active clarification layer |
| B | `extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE` — complementary base engine |
| R2 | `extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/full_dataset_clarified_v2_fixed_20260903_114642` — saved September clarified run |
| R0 | `extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/full_dataset_20260822_172504` — older base analysis |
| P / S / G | B `src/kbuffer_full/pipeline.py` / `statistics.py` / `plotting.py` |
| R / F | C `scripts/reconcile_sources.py` / `scripts/final_preflight.py` |

Line references describe current local source, not the source certified for an old output. `DESCRIBED` means documented; `IMPLEMENTED` means source exists; `EXECUTED` requires a matching saved stage record and artifact; `VALIDATED` requires checks for that exact output. Neither CSV presence nor a unit-test claim establishes scientific validity. `[TO VERIFY]` denotes a remaining evidentiary question; `PENDING` denotes unfinished work; `FAILED` denotes a recorded failure. No newly validated scientific output is claimed.

## 2. Decision report

| Priority | Conflict and consequence | Current evidence / proposed patch rows |
|---|---|---|
| P0 | The authoritative 45-row inclusion is not enforced end to end. The ledger builder can restore 240515; the manifest applier still expects 46; DAT/calibrated-DAT and cached inputs can bypass current inclusion. | Sections 4 and 9; P01–P07 in patch matrix. |
| P0 | Unverified historical transformations can be labelled successful mM and selected ahead of PXP stored K. 250424 VH is explicitly calibration-blocked. Waveform usability is insufficient calibration evidence. | Sections 6–7; P10–P14. |
| P0 | Current smoothing preflight is an unconditional PASS, while genuine waveform/calibration failure must remain failure or recorded missingness. Noise alone is not grounds for biological exclusion. | F:38–48; section 7; P15–P17. |
| P1 | Preflight requires 250424 VH 2.5 Hz contrary to current policy. Three valid protocols may meet coverage while the current 2.5-Hz-normalized load remains uncomputable. | F:34–36; R:109–114; section 8; P18–P19. |
| P1 | Source-priority configuration is not consumed as an executable policy; PXP choice, calibration segment schema and source provenance are incomplete. | Sections 5–6; P08–P13. |
| P1 | Producer filenames do not match base statistics consumers; a passed preflight would still not establish a complete statistical run. | Section 9; P23–P26. |
| P1 | Small current tests do not cover policy/branch/cache/interface failures; scientific reference exports remain incomplete. | Sections 8–10; P20–P28. |
| P2 | Historical package metadata, source baseline, path pointer and documentation require reconciliation without erasing historical evidence. | Sections 3 and 11; P29–P32. |

P0 means a defect can violate inclusion or falsely imply measurement acceptance. P1 blocks reproducible interpretation/execution. These are review priorities, not permissions to patch or reinterpret existing results.

## 3. Actual local version and historical comparison

The sole Git root is the workspace root; branch `pipeline2-finalization`; HEAD `141b83c0fd34ee4594c77ba9e6425a35654633fe` (`pipeline2: baseline before analysis finalization`, 2026-10-09 01:56:31 +0200). Exactly 11 setup/reference files are tracked, **not the scientific packages**. `AGENTS.md` already had a six-line October authority addition before this audit. The index was unchanged/empty of staged changes. The exact tracked list, initial status, 88-file proposed baseline and future staging instructions are in the [Git source allowlist](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/handover/PIPELINE2_GIT_SOURCE_ALLOWLIST.md).

C `VERSION.json` reports `2026-09-02-source-reconciled-v2`; B `__init__.py` reports `2026.08.21`, while P/S contain stage-specific version strings. These labels are not a Git identity for the modified working trees. C's runner invokes B `bin/kbuffer`, which prepends B `src` to `PYTHONPATH` and uses the selected shell Python; C's DAT/calibration scripts also use its bundled local engine. The two layers are complementary. Runtime package/dependency reproducibility is not certified by their version strings or an old `/Users/tng/...` doctor record.

Every regular member of both requested ZIPs was compared in memory against its actual unpacked counterpart. No overlay or extraction occurred. The **complete file-by-file matrix of all 61 members**, changed-file hashes and six active-only hashes is in the allowlist appendix.

| Package | ZIP SHA-256 | Byte comparison |
|---|---|---|
| C | `ffcc490c627908b50d56a7290cab062013347c6edd877c70e1dee5d31ddbddde` | 33 members; 30 unchanged, 3 changed, none missing; 4 active-only backup files. |
| B | `2db8f0e268c415f862f2dce1caa3fc2d69f526e3be1707276395692bb10f72a0` | 28 members; 27 unchanged, 1 changed, none missing; active-only manual-QC backup and doctor JSON. |

| Active file | Local change relative to ZIP | October interpretation |
|---|---|---|
| C `config/Cohort_Final.csv:32` | 240515 Include True→False, exclusion reason added. | Correct final inclusion decision; preserve. |
| C `tests/test_clarified_v2.py:40` | Epileptic ZT8 count 9→8. | Correct count, incomplete exact-ID/branch exclusion coverage. |
| C `scripts/final_preflight.py:8,34–48` | Count 9→8; removed 240515 rescue checks; more robust smoothing token mapping; smoothing changed to unconditional PASS. | Cohort/rescue changes align; blanket smoothing PASS does not prove measurement validity. |
| B `config/manual_qc.csv` | Removed blanket 230925 VH 10Hz30 oscillation exclusion; now header-only. | Aligns with no automatic noise exclusion; does not validate restored traces or invalidate real threshold failures. |

All other common files are byte-identical, including the stale builder, manifest applier, segment consumer, cache logic and producer/consumer interface. Archive identity is evidence of persistence, not correctness. C README, `config/LEDGER_SUMMARY.json`, `LAST_AMBIGUITY_CHECK.json`, `docs/FINAL_AMBIGUITY_AUDIT.md`, historical workbook and related documents still describe 46/old rescue obligations. The five October 9 audits also predate the author decision. Their requests to resolve 45 versus 46 or restore 240515 are now superseded; their still-present technical defects are not resolved by that policy change. Preserve old records and label them as historical in later current-status documentation.

## 4. Cohort reconciliation and actual rows

Direct CSV comparison on `(Condition, ZT, DateCode)` found the same 47 candidate keys in the October ledger and C `Cohort_Final.csv`, with **zero differences** between `FinalPrimaryInclude` and live `Include`. The six included counts are Control 7/8/6 and Epileptic 6/8/10. Both named exclusions are False. These are **policy/manifest facts**, not counts of validated numerical observations.

Expected hierarchy: Condition → ZT → identified animal/date proxy → region → protocol → technical repeat. The approved design gives 43 paired-region candidates plus two singles, hence 88 expected regions and 352 theoretical primary protocol slots per domain. Actual usable measurements are fewer and require QC. 240516 is VH-only; 250128 is DH-only. Date IDs and any cross-ZT reuse still need independent biological identity verification. No trial/file count was used as biological n.

| Layer | Observed state | Current conflict |
|---|---|---|
| October ledger / live cohort CSV | 47 candidates / 45 included, exact key agreement | Correct decision inputs. |
| C `build_clarified_ledger.py:76–82,129` | Rebuilds Include from old ledger dates; only 250401 special exclusion; retains 240515 rescue requirement | A future rebuild can undo approved exclusion. |
| C `apply_clarified_ledger.py:16–23,116–118` | Expects Epileptic ZT8=9 | The current 45-row input cannot satisfy this old expected-count gate. |
| C `final_preflight.py:8,16–20` | Expects 45; checks counts and 250401, not exact approved key set or explicit 240515 absence | Count-preserving wrong membership can evade this gate. |
| C test:38–41 | Checks counts and only 250401 exclusion | Does not establish all-branch 240515 exclusion. |
| C summary JSONs | `Included=46` / `PrimaryIncludedAnimals=46` | Stale policy metadata, not current execution evidence. |
| R2 source-path registry | 47 candidate audit rows; historical Include permits 240515 | A candidate audit may retain exclusions, but must identify and enforce current policy before primary use. |
| R2 stage summaries | PXP 46 successful; DAT 46 included; calibration provenance 46; reconciled 46 included | Coherent historical 46-cohort lineage, not the October 45-cohort execution. |

R2 stored rows were counted directly, without recomputing features:

| R2 table | Total rows | Control ZT3 250401 | Epileptic ZT8 240515 |
|---|---:|---:|---:|
| `00_preflight/cohort_manifest.csv` | 47 | 1 candidate | 1 candidate |
| `01_pxp_extracted/all_trace_features.csv` | 1782 | 0 | 30 |
| `01_pxp_extracted/all_protocol_features.csv` | 881 | 0 | 16 |
| `01_dat_raw/dat_trace_features.csv` | 698 | 0 | 16 |
| `01_dat_calibrated/calibrated_dat_trace_features.csv` | 522 | 0 | 3 |
| `01_extracted_clarified/all_trace_features.csv` | 1431 | 0 | 27 |
| `01_extracted_clarified/all_protocol_features.csv` | 709 | 0 | 12 |
| `01_extracted_clarified/source_selection_audit.csv` | 1788 | 0 | 35 |
| `01_extracted_clarified/protocol_coverage_and_robustness_eligibility.csv` | 180 | 0 | 4 |

The audit table includes candidate/100-Hz entries; its row count is not selected primary n. Old caches contain 240515 in R2 and both excluded animals in R0. Preserve them as historical data, but never accept them as current primary rows.

R:149–151 filters **only PXP** candidates against included IDs. R:161–174 loads raw DAT and calibrated DAT without the same filter; the sole 240515 interrupted-trial exclusion at157–158 is not whole-animal exclusion. `calibrate_dat_from_history.py:113–131` has no authoritative manifest argument. P:477–480 concatenates every cached `trial_features.csv`, irrespective of the current inclusion list. These are concrete re-entry paths, even if a fresh correctly filtered DAT extraction would omit the excluded animals. All stage boundaries need exact identity validation, not trust in an upstream count.

## 5. PXP selection and source priority

All 47 authoritative PXP paths exist under their October `SourceFolderRelative` folders in `Kabeer_data/`. Their names agree with live `FinalPXP`. This verifies path existence, not waveform identity or content validity.

| Animal | Authority / live override and FinalPXP | Stale SelectedPXP |
|---|---|---|
| Control ZT8 240213 | `Redo_Experiment_13.pxp` | `240213_Experiment.pxp` |
| Control ZT8 240214 | `Redo_Experiment_14.pxp` | `240214_Experiment.pxp` |

P:342–344 actually selects `PXPOverride` first, otherwise `SelectedPXP`; it does **not** read `FinalPXP`. The populated approved overrides protect these two cases in the nominal current path. This audit does not claim the wrong file was demonstrably read for them. It identifies risk if the override is lost, supplied only through FinalPXP, or mishandled as a null/string. C apply:84 also uses naive string/null handling. A final-file contract must reject conflicting or absent authoritative paths and record the file actually opened, rather than trust a correct displayed FinalPXP. The source-path audit's DAT/ABF availability allowance at apply:95–104 does not prove the required PXP consumer can run.

C `config/Source_Priority.csv` describes raw DAT → event-aligned ABF → PXP raw, and calibration PXP history/stored K → RLT → calibration ABF → voltage only. The runner:63–92 never passes this table to a selector. R hard-codes raw ranks at168 and calibrated ranks at174, with calibrated DAT preferred to stored PXP. No ABF candidate input is supplied; `audit_abf_sources.py` inventories metadata rather than extracts/alines validated evoked ABF waveforms. Thus ABF/RLT existence or inventory success is not IMPLEMENTED/EXECUTED recovery in the automatic primary route. No format substitution is authorized by this audit.

## 6. Calibration fidelity and the exceptional cases

### Shared calibration/source defects

`Calibration_Segments.csv` declares `ProtocolID`, `Repeat`, `SeriesRange`, `CalibrationID`, `Action`. `choose_equation` in C `calibrate_dat_from_history.py:47–68` first chooses the first exact history match, then reads the nonexistent `Protocols` field, does not implement the actual segment's repeat/sensor/series behavior and leaves `segment` unused. Keys do not fully distinguish condition/ZT/animal. Old 240515 rescue rules remain historical and must not be invoked for the current primary cohort.

C `extract_calibration_provenance.py:42–49` does not preserve a numerator scale such as `exp(1000*V/142)` in its exponential representation; application at calibration:90 assumes `exp(x/TauV)`. This is a latent supported-expression defect, not proof that every saved transform used that expression. Multiple history equations are not reconciled for ambiguity. Zeroing records are loaded at125 but not used to establish the historical voltage origin before applying the nonlinear equation to newly baseline-adjusted DAT at148–151. Source-symbol, sensor, date, native-unit, gain and zero-reference checks are missing. Prior October 9 findings about contradictory history candidates and negative reconstructed baselines remain unresolved; no new transforms were computed here.

DAT:365 selects channels, but output391–407 omits the chosen channel/native unit and labels raw `Units="V"`. C engine:1600 accepts labels containing `V`, including mV;1602–1607 uses channel/sampling heuristics. LFP verification at DAT:371–373 is not part of `usable` at386. Calibration:165–174 can label a transformed waveform `mM`, `SUCCESS` and usable without independent calibration validity. A good transient cannot certify correct concentration units or historical sensor correspondence.

### 250424 VH — calibration-blocked, not excluded

The authoritative preferred sensor record is K2 `25424003.abf`. Selective reading of [Notebook_24-Apr-2025.docx](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/Kabeer_data/Epileptic%20Experiment/ZT15/250424/Notebook_24-Apr-2025.docx) `word/document.xml` paragraphs21–22 says the sensor was calibrated twice in002/003, that003 seems more correct, and that VH used K2 made April10; paragraph1 separately describes a dorsal K2 made April18. Sampling at10kHz is not sensor identity.

Existing R2 `01_abf_audit/abf_source_inventory.csv` adds a source-role question: CSV record200 labels25424003 `UNCLASSIFIED`, with VH/K2/conditioning/barium tags; record199 labels25424002 `CALIBRATION` with concentration plateaus. Both files exist. The tag-keyword classifier cannot settle segment identity. This discrepancy warrants targeted inspection of preferred003 and its relevant segment, **not substitution of002**.

| Saved/reference item | Existing value/evidence | Interpretation |
|---|---|---|
| R2 calibrated-DAT record518 | VH10Hz30 repeat1 PeakAmplitude `0.019684631893920154` | Reconciled trace record1399 still `USABLE_SELECTED`, DAT_PLUS_HISTORICAL_CALIBRATION. |
| R2 calibrated-DAT record519 | VH10Hz10 repeat2 PeakAmplitude `0.024740562809106484` | Reconciled trace record1398 likewise selected usable. |
| October historical anchors | Corresponding peaks `0.31254` and `0.16053` mM; equation `32.1071*exp(V/0.937823)-28.6695` | Historical comparison targets, not validated new measurements. |
| Other historical anchors | 10Hz10 repeat1 `0.38194`;10Hz30 repeat2 `0.23189` mM | Retain exact identity and denominator when comparing later. |
| Existing PXP records1143/1147 | Stored-K10Hz10r1 `0.2927993317679815`;10Hz30r1 `0.3528585793172932`; automated usable | Investigation candidates, not automatic replacement/certification. |
| R2 raw VH coverage | 5Hz20/10Hz10/10Hz30 exist; raw5Hz repeats1/2 usable; stored calibrated5Hz/2.5 absent; raw2.5 fails thresholds | Three-protocol raw coverage does not establish valid mM or a normalized load slope. |

CSV record references throughout this document mean logical CSV rows counting the header as row1; they are not necessarily physical text lines when cells contain newlines. The ledger's 84.59% and93.70% differences are **author-provided historical comparison claims**, not independently recalculated percentages in this audit. No calibration/source was changed to force agreement. Required later work is source identity, same-sensor PXP raw/stored relationship, native units/gain, voltage origin, alignment and historical-equation verification; only then determine whether5Hz is valid. Never invent2.5Hz.

### 230925 VH10Hz30 — unresolved waveform validity

The local PXP, DAT and notebook exist, as do230926 calibration ABFs/RLT. Selective230925 notebook text describes oscillation at the end of first10Hz30 and a second10Hz30.230926 notebook states the K2 sensor was the same as the preceding day, supporting the author's historical calibration linkage. Source existence and shared sensor provenance do not prove the desired trial's usable landmarks.

R2 `01_pxp_extracted/all_trace_features.csv` records273–276 contain both repeats/domains of230925VH10Hz30, all manually EXCLUDE for noise; automated usability is False/True/True/True. R2 DAT record7 (repeat2) independently reports `PRIMARY_THRESHOLD_FAILURE`, unusable strict/extension flags and failed smoothing despite `LFPStimVerified=True`. Reconciled records12–13/732–733 are `NO_USABLE_CANDIDATE`; both-domain coverage lacks10Hz30. Thus the old gap combines a superseded manual exclusion with a real numerical failure. Header-only current manual QC must not convert every candidate to valid.

R2 calibration equations records17/19 attach VH destination metadata to expressions referencing DH waves;20/21 contain VH-source expressions with the same coefficients. Parser coefficients alone cannot validate wave identity. Later targeted selection must preserve230926 provenance and verify source symbols, stimulus alignment, baseline/drift, landmarks and smoothing for each candidate. Noise annotation alone does not exclude the animal; measurement failures remain visible.

## 7. QC, booleans and required sensitivities

One usable trial is allowed and implemented by R:72–105; no two-trial minimum should be imposed on a protocol. Duplicate technical keys still need validation: `TechnicalRepeatCount=len(g)` can disagree with unique RepeatIDs. Repeatability needs multiple independent technical recordings and is separate from biological sample size.

Usability is broader than full per-metric validity. Tau fit quality, direct threshold availability, AUC/baseline issues and calibration validity need explicit outcome-specific missingness/gates. Retaining an animal does not authorize use of all its metrics. F:34–36 checks only row presence for250424 recovery; F:29–32 trusts supplied coverage flags. Fresh preflight should independently verify the rows underpinning its counts and status.

F:38–48 examines noisy usable DAT_RAW rows only, maps some smoothing tokens, then calls `check(True, "SMOOTHING_STABILITY", ...)` regardless of result. This is not evidence of a completed sensitivity. Required distinction: a notebook noise label retains the candidate with documented sensitivity; absent/invalid landmarks, channel/alignment failure or invalid calibration remain failure/missingness. Rules must cover selected PXP/calibrated sources as appropriate, not only the DAT subset. Scope and per-metric eligibility must remain explicit even if a warning is nonblocking.

| Case | Current evidence | Still pending |
|---|---|---|
| 230925,250505,250506 oscillation | Notes/QC metadata and some smoothing diagnostics exist | Selected-source processing sensitivity and outcome-specific failure handling. No blanket biological exclusion. |
| 250506 VH | Layer metadata marks stratum oriens nearCA2; F:50 checks recorded label | Actual layer sensitivity comparison and its inclusion/count provenance. |
| 250415 | Approved selected full PXP; missing notebook; F:52 checks inclusion | Recorded leave-one-animal-out effects on approved outcomes, not just label/inclusion presence. |
| 240516 /250128 | Known missing regions retained in ledger/coverage | Marginal inclusion without invented paired DH/VH contrasts. |
| 100Hz | Separate PXP conditioning file; primary filtering in R/robustness | Negative fixtures across all consumers so100Hz cannot count as a primary load point. |

Boolean hazards are conditional on CSV dtype and ingress; homogeneous True/False CSVs may currently parse correctly. The defects are not evidence that every saved False was treated as True. Current examples: C apply:79, F:16 and R normalize:40 use `.astype(bool)`; calibration:129 uses `bool(...)`; object string `"False"` and NaN can behave incorrectly. DAT:282–284, ABF:46, provenance:72–73 and S:145/215/237/499 use raw fillna/masks without a shared parser. P `_bool`:71–76 tokenizes some values but extraction:464 uses missing Include default True and unknown strings silently False. Require canonical explicit true/false tokens, controlled missing rules and rejection of malformed values at every ingress; no truthiness fallback. Tests must include mixed strings/booleans, whitespace, nulls and unknown tokens.

## 8. EF, load, statistical unit and exports

The engines retain a reciprocal legacy EF while exporting the canonical rate ratio. For compatible trace definitions, accumulation=`0.5*Peak/RiseTime_25_75`, clearance=`0.5*Peak/DecayTime_75_25`, hence `EF_AccumulationOverClearance=DecayTime/RiseTime`. The older engine `EF` is rise-duration/decay-duration; explicit legacy aliases must prevent accidental reuse. The canonical ratio describes rise-to-clearance balance, not a universal ranking of homeostatic quality. Existing tests do not establish the full waveform→aggregate→statistics direction contract; the canonical and reciprocal aliases require explicit known-answer regression fixtures.

Finite positive EF is required for logs. S:47–52 explicitly drops nonfinite/nonpositive values; R:96–104 checks positive after dropna but needs finite validation (infinity is not NaN). R aggregates EF geometrically but times/rates mostly arithmetically; a ratio of mean times is not generally the geometric mean of per-trace EF. Preserve both the formula and level of aggregation in the schema. `T1e_Direct_s` is a threshold time, `TauDecay_s` an exponential-fit estimate; their validity and interpretation differ. Peak/rate units remain V/V·s⁻¹ in voltage and mM/mM·s⁻¹ only for validated concentration; EF is dimensionless and durations are seconds.

R:109–114 defines load as within-animal/region/domain peak divided by its2.5Hz peak. It is observed relative amplitude, not nominal pulse count, frequency or absolute extracellular K. C `analyze_robustness_non100hz.py:25–33` fits logEF on log(relative peak), needs≥3 distinct positive valid protocols and computes signed slope, absolute slope, R² and four-point leave-one-protocol-out diagnostics. Equal/nonfinite x-values and duplicates need explicit handling. Coverage eligibility must not substitute for estimability.

**250424 VH exposes an unresolved estimator boundary:** R2 raw coverage marks3 protocols eligible, but all its protocol-table relative loads are blank because2.5 is missing. The existing fitter then has zero usable normalized load points. Current policy accepts3 valid protocols without forcing2.5, so separate `CoverageEligible` from `SlopeEstimable`. A changed normalization/load estimator requires an explicit scientific decision; the safe default is recorded non-estimability, never fabricated2.5 or a plausible slope.

S:238–277 computes healthy-reference recovery residuals conditioned on relative amplitude; cross-validation/stratification differ by component. S:283–285 defines vulnerability as minus the resilience-versus-load slope. These are fitted tissue associations, not identified astrocyte mechanisms. Absolute amplitude/clearance scaling and its calibration validity cannot be inferred from relative-peak fits. The earlier output registry remains the detailed inventory; this audit does not compute new comparisons.

Technical trials are aggregated to animal-region-protocol before primary inference. Animal scalar bootstraps in S:58–67 preserve biological n after aggregation; DH/VH contrasts use common AnimalID, and Control/Epileptic cohorts are independent. This is not a nested technical-trial bootstrap. Animal identity/cross-ZT independence remains provisional; inferential strata must be verified, not assumed from dates. S:111–129 separates bootstrapped group geometric-mean/median CIs from a parametric lognormal new-animal PI using `sqrt(1+1/n)`. SD, SE, CI, PI and Bayesian credible/predictive intervals must remain explicitly named. Existing cross-ZT robust/clustered regression does not prove every handoff small-N resampling claim. Multiplicity adjustment is not established for every nominal p-value; per-family documentation is required before final interpretation.

## 9. Caches and producer/consumer contracts

P:327–331 fingerprints raw path, size, mtime, **the manifest row**, timing/QC path strings and a version label. Manifest changes are therefore not wholly omitted. The fingerprint does omit raw content hashes, timing/QC content hashes, actual code content and the external October/source/segment/calibration-policy content. P:477–480 reads all cached trial tables and silently skips read exceptions; excluded/stale rows can survive independently of the per-animal fingerprint check. No complete current-run cache allowlist or final identity validation is established. Preserve historical caches; later reject mismatches and use a new authorized run root, never delete them to conceal provenance.

| Interface | Producer / input | Consumer / problem |
|---|---|---|
| Domain files | R:186–189 writes `RawVoltage_Reconciled_{trace,protocol}_features.csv` and `HistoricalCalibratedK_Reconciled_{trace,protocol}_features.csv` | B cli:66–74 looks only for `VoltagePXP_*` and `ExactHistoricalK_*`; G cross-domain does likewise. The runner:102–103 sends the renamed directory to this consumer. |
| Domain labels | R preserves domain labels VoltagePXP/ExactHistoricalK while raw sources may be DAT/PXP | A domain label alone must not imply the actual source was PXP or a calibration was validated. Retain source/domain/unit/calibration columns. |
| Trace/protocol schemas | R emits all-trace/all-protocol rows and flags; calibrated selection uses waveform flags | Consumer must validate required fields, finite/positive metrics, unique keys, current cohort and calibration before statistics. Missing files/columns need diagnostic failure, not empty success. |
| Coverage→preflight | Precomputed `Primary10Hz30Available`/`RobustnessEligible` | Must agree with actual valid rows, missing regions, source/calibration validity and exact cohort. |
| Downstream phenotype | Older tables include balance/recovery/robustness components | Full absolute peak/rise/clearance/decay/tau/AUC/undershoot plus domain/units/QC/calibration/run provenance are not a complete current export contract. Preserve column names or version a crosswalk. |
| Run lifecycle | Runner:35,40 creates/reuses supplied directory;110–114 records provenance only after analysis | No empty-run guard; a failure can precede provenance capture. Do not reuse old directories or let stale expected filenames satisfy a new run. |

R2 `02_analysis`, `02_analysis_smoke` and `03_robustness_clarified` are empty. R0 has analysis tables/summary recording20,000 bootstraps, seed20260821 and both domains. These are older-cohort results, not current45-animal outputs. The [October 9 output registry](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/handover/PIPELINE2_OUTPUT_REGISTRY.md) inventories them in detail; retain it as historical evidence.

## 10. Saved execution versus current completion

R2 has matching stage summaries and saved tables for PXP extraction, DAT extraction, calibration provenance/application, ABF inventory and reconciliation: **EXECUTED historically**, with the defects/limits above. Its [saved preflight status](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/full_dataset_clarified_v2_fixed_20260903_114642/01_final_preflight/FINAL_PREFLIGHT_STATUS.json) is `NO_GO`,18 checks,11 passed,7 failed. It was not changed.

| Historical failed check | October 13 interpretation |
|---|---|
| Primary10Hz30 coverage | 230925VH still needs targeted waveform/source validation. |
| Robustness minimum3 | 240515-related deficiency no longer belongs to the primary cohort;250424 concentration validity/coverage still unresolved. |
| 240515 K1 5Hz and2.5Hz | Obsolete primary rescue obligations; exclusion must be enforced, not rescue rerun. |
| 250424 calibrated5Hz | Valid recovery is pending, calibration remains blocked. |
| 250424 calibrated2.5Hz | Mandatory2.5 requirement is superseded; missingness must not be invented away. |
| Smoothing stability | Reclassify annotation versus real failure using explicit criteria and selected-source sensitivity; unconditional PASS is insufficient. |

Current code has not been executed on the October cohort. Final concentration validation, exceptional-case QC, sensitivity analyses, producer/consumer integration, final statistics/reference exports and downstream phenotype contract remain **PENDING**. No conclusion that fewer historical failed gates implies GO is justified.

Existing tests cover protocol parsing/scan behavior, simple calibration expression parsing, one-trial aggregation, a three-protocol fit, cohort counts and primary-protocol constants. Static/compile checks and narrow historical test summaries cannot certify source selection, the45-key contract, all-branch exclusion, calibration segments, false booleans, stale caches, warning/failure separation or end-to-end outputs. The new [regression test plan](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/handover/PIPELINE2_REGRESSION_TEST_PLAN.md) specifies deterministic positive/negative fixtures and future acceptance criteria; no test execution is asserted by this audit.

## 11. Ordered completion boundary

1. Review these five documents and the exact source-only allowlist. Separately authorize the scientific source/config/test/document baseline in the existing repository; preserve defects as observed before repairs.
2. Separately authorize the smallest repair: exact cohort/boolean ingress and exclusion at every branch/cache boundary, with tiny deterministic fixtures and no recordings or statistics. Current valid cohort CSV should remain unchanged; regenerate no scientific outputs.
3. Review bounded source/calibration/QC/cache-provenance and producer/consumer-contract repairs, retaining explicit blocked/missing states. A planned fixture PASS is never a real-data GO.
4. Separately verify230925VH10Hz30 and250424VH preferredK2/source relationship with narrowly approved raw reads and candidate diagnostics. Preserve failures; decide any estimator change separately.
5. Only after contract tests and scientific review, authorize a new versioned bounded preflight with exact inputs/command. Review it before any full statistics, sensitivity or publication/reference export run.

The [patch matrix](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/handover/PIPELINE2_OCT13_PATCH_MATRIX.csv) enumerates necessary updates and approval/output implications; the [next bounded action](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/handover/PIPELINE2_NEXT_BOUNDED_ACTION.md) fixes the next task's stop conditions. This audit ends here; implementation, staging and scientific-code baseline commitment require separate author authorization.

## 12. Documentation verification and final Git status

The requested outputs contain32 proposed patch rows,63 uniquely identified planned fixtures and an88-path source-baseline proposal. CSV parsing and artifact-tool cell/CSV round trips passed; required cells, patch sequence, referenced test IDs, local links and allowlisted path existence were checked. These checks validate the documents, not scientific measurements or unexecuted tests.

A recursive workspace size/mtime comparison with the pre-audit snapshot detected exactly the five requested new documents, no removed files and no changes to pre-existing files. Raw content was not mass-read or rehashed for this check. The staged diff remains empty. `git diff --stat` still reports only the pre-existing author change:

```text
 AGENTS.md | 6 ++++++
 1 file changed, 6 insertions(+)
```

The inspected textual `git diff -- AGENTS.md` adds the current October authority section, the two exclusion decisions and the read-only task/package pointers; this audit did not create or alter that diff. Scientific package trees remain untracked, so ordinary `git diff` cannot yet compare them to HEAD. The separate ZIP comparison supplies historical byte evidence.

Final `git status --short` after all five documents were created:

```text
 M AGENTS.md
?? 03_CODEX_OCT13_READONLY_RECONCILIATION.md
?? 04_CODEX_REGRESSION_REPAIR_AFTER_APPROVAL.md
?? Kabeer_data/
?? Kabeer_data_essential/
?? "Pipeline2_Oct13_Addendum (1)/"
?? Pipline2_original_promt.pdf
?? extra-analysis/
?? handover/PIPELINE2_ANALYSIS_STATUS.md
?? handover/PIPELINE2_COMPLETION_PLAN.md
?? handover/PIPELINE2_GIT_SOURCE_ALLOWLIST.md
?? handover/PIPELINE2_NEXT_BOUNDED_ACTION.md
?? handover/PIPELINE2_OCT13_PATCH_MATRIX.csv
?? handover/PIPELINE2_OCT13_RECONCILIATION_AUDIT.md
?? handover/PIPELINE2_OUTPUT_REGISTRY.md
?? handover/PIPELINE2_REGRESSION_TEST_PLAN.md
?? handover/PIPELINE2_REPOSITORY_MAP.md
?? handover/PIPELINE2_SCIENTIFIC_AUDIT.md
?? pipeline/
?? updated_handover/
```

Only the five new reconciliation-document entries were introduced by this task. Stop for author review; no staging, commits, repairs or scientific execution follow automatically.
