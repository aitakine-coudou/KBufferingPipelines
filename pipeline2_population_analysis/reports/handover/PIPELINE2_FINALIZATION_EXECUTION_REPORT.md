# Pipeline 2 finalization execution report — R2

**Outcome: EXECUTED PROVISIONAL VOLTAGE ANALYSIS; scientific preflight NO_GO.** This is not a fully validated 45-animal concentration analysis. Work stopped at the physical calibration and measurement limits below.

Branch **codex/pipeline2-finalization-r2**, HEAD **f6cb982c1e89e240dbfece595fd2b0e745a4eb2c**; protected baseline **00e47d1**, tag **pipeline2-pre-oct13-repair**. Changes remain unstaged and uncommitted. Original raw content, October authority/configuration decisions and historical outputs were not edited. Scientific formulas, calibration equations, source-ranking order and QC thresholds were not changed.

Fresh run: [pipeline2_r2_20261014T212325Z](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_r2_20261014T212325Z). **R** below means that exact directory. New isolated runtime: /Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/.venv-r2; system Python unchanged. Production Python 3.12.11, NumPy 2.5.4, pandas 2.3.3, SciPy 1.18.1, statsmodels 0.15.0, scikit-learn 1.9.1, pyabf 2.3.8. [Exact package versions](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_r2_20261014T212325Z/provenance/environment_freeze.txt).

## 1. Executed stages and commands

[Actual commands, UTC timestamps and exit codes](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_r2_20261014T212325Z/provenance/EXECUTED_COMMANDS.md) and [machine-readable command log](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_r2_20261014T212325Z/provenance/commands.jsonl) preserve executed argv and failures. Each stage has its own log. Target diagnostic argv is in each target's EXECUTION.json. Exact temporary helper snapshots and their run-path-pointer contract are retained in R/provenance/execution_helpers/. Replays require another new output root.

| Command entry point | Actual result; output under R |
|---|---|
| kbuffer_full scan; apply_clarified_ledger.py | 47 candidates; exact 45 included + 2 excluded; zero authoritative source ambiguity/path failures. 00_preflight/ |
| kbuffer_full.run_lifecycle start | New-run environment/source/Git provenance; no historical cache reuse. |
| extract_dat_primary_protocols.py | 682 candidates, 675 successful software extractions. 01_dat_raw/; **not admitted measurements**. |
| kbuffer_full extract | 45 successful animal extractions, zero animal failures; 1,752 intermediate traces / 867 protocol rows including stored K and nonprimary protocols. 01_pxp_extracted/ |
| extract_calibration_provenance.py | Initial parser yielded zero expressions; superseded attempt preserved. Supported Igor quote/parenthesis repair yielded 876 expressions, 466 zero operations, 42 animals. 01_calibration_provenance_v2/ |
| audit_abf_sources.py | 204 ABF candidates: 203 metadata reads, 1 failure. Tag role labels are not calibration certification. 01_abf_audit/ |
| audit_dat_channel_admission_r2.py | 675 unverified-channel rejections + 7 source-metadata failures; zero admitted DAT rows. 01_dat_channel_admitted/ |
| calibrate_dat_from_history.py | All 682 source rejections audited; zero calibrated rows. Unsupported physical transfer blocked before arithmetic. 01_dat_calibrated/ |
| reconcile_sources.py | 704 primary voltage candidates, 659 usable traces, 346 animal-region-protocol aggregates; all admitted sources PXP_RAW_FALLBACK. 874 unvalidated stored-K candidates quarantined. 01_extracted_clarified/ |
| final_preflight.py | Exit 2 / NO_GO; 20 of 23 checks pass, 3 fail, 1 nonblocking warning. 01_final_preflight/ |
| Independent numerical verifier | All 25 numeric aggregate columns reproduced; positive primary landmarks and EF rate/timing/log identities verified for 659 usable traces. |
| analyze_provisional_r2.py | Smoke B=500, full B=20,000; seed 20260902, Bayesian reference draws 50,000. 02_provisional_smoke/; 02_provisional_analysis/ |
| analyze_robustness_non100hz.py | 86 animal-region slopes, minimum 3 protocols; matches base slopes numerically. 03_robustness_provisional/ |
| Existing statistics.primary_contrasts | B=20,000, seed 20260902; missing-notebook, layer and same-trial binomial EF sensitivities. 04_provisional_sensitivities/ |

DAT extraction was already running when the channel defect was found. Its executed pre-repair source snapshot is retained under R/provenance/executed_sources/. Every row passed through channel admission before reconciliation. The repaired producer now rejects unverified channels before waveform analysis; the original attempt was not hidden.

Input SHA256 covers **411 files / 24,424,772,306 bytes**: 45 authoritative PXP, 90 DAT, 44 notebooks, 204 ABF, 28 RLT candidates. Hashing does not prove every candidate was scientifically processed. All 45 opened PXP paths match the manifest. Initial stat warnings on 130 files were ctime-only; repeated SHA256 matched and second-read stats were stable. Both evidence records remain; the ctime cause is unconfirmed. No raw content edits were made.

## 2. Tests and validation limits

**103 passed, 1 failed, 0 skipped**: [merged final evidence](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_r2_20261014T212325Z/provenance/FINAL_TEST_RESULTS_MERGED.json). Suites ran in separate processes to isolate R1 numerical mocks.

| Suite | Passed | Failed |
|---|---:|---:|
| Base / existing Clarified / R1 COH-BOOL-CACHE | 5 / 6 / 30 | 0 |
| ABF metadata / calibration admission / DAT channel | 3 / 6 / 9 | 0 |
| Interfaces / statistics / PXP source | 8 / 9 / 6 | 0 |
| QC contracts / provisional exports | 16 / 5 | 0 |
| Existing manifold nested-reference leakage | 0 | 1 |

Red evidence covers filename/schema mismatches, reused-run writes, unknown calibration/channel admission, missing-region statistics errors, ineffective source selection, unconditional smoothing PASS and incomplete source-rejection auditing. Final calibration six-test evidence supersedes the earlier five-test batch; both logs remain. Required Boolean fields reject missing/malformed values; optional unknown flags remain NA and cannot grant usability or calibration. R1's 30 partly mocked tests alone do not validate numerical science.

The retained manifold test shows held-out recovery outcomes influencing reference-derived values used in their distance. It is neither skipped nor suppressed. The provisional path **does not compute the manifold**; its phenotype field stays NA and table 09 is absent. Other component estimators remain unchanged and provisional.

[Independent numerical checks](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_r2_20261014T212325Z/01_final_preflight/INDEPENDENT_NUMERIC_CHECK.json) establish this run's aggregation/EF contracts, not physical concentration or optional-metric validity. [Final output checks](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_r2_20261014T212325Z/provenance/FINAL_OUTPUT_VERIFICATION.json) confirm identities, exclusions, paired n, provisional labels and agreement of 86 robustness slopes.

## 3. Cohort and actual n

Final 45 animals: Control ZT3/8/15 **7/8/6**; Epileptic **6/8/10**. Control ZT3 250401 and Epileptic ZT8 240515 are absent. Epileptic ZT15 250402 retains its legitimate 250401_ZT15_Pilo_Experiment.pxp alias. Biological n is animal; technical repeats are aggregated. One usable trial remains sufficient. Only the four authorized non-100-Hz protocols enter primary analysis.

Design: 88 animal-region cells / 43 possible pairs. Executed 10Hz30 primary: **45 unique animals, 87 animal-region observations, 42 actual DH/VH pairs**. Missing primary cell: Epileptic ZT15 250403 VH. Control/Epileptic comparisons remain independent.

| ZT | Control DH | Control VH | Epileptic DH | Epileptic VH |
|---|---:|---:|---:|---:|
| 3 | 7 | 7 | 5 | 6 |
| 8 | 8 | 8 | 8 | 7 |
| 15 | 6 | 6 | 10 | 9 |

| Primary metric | Finite animal-region n | Evidence |
|---|---:|---|
| EF, log(EF), voltage peak, rise/clearance rates, rise/decay times | 87 each | Positive landmarks, provisional primary QC; not mM certification |
| Direct t1/e, fitted tau, exposure, normalized AUC | 87 each | Finite only; metric-specific validity PENDING |
| Undershoot ratio | 85 | Finite only; metric-specific validity PENDING |
| Robustness, primary resilience, vulnerability | 85 each in primary phenotype | Finite provisional components |
| Healthy manifold distance | 0 | Not computed; failing regression |
| Validated concentration metrics | 0 | Physical calibration unverified |

These are region-level observations, **not 87 independent animals**. Exact per-stratum animal n/missingness: [audit/15](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_r2_20261014T212325Z/02_provisional_analysis/audit/15_primary_sample_sizes.csv), [audit/16](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_r2_20261014T212325Z/02_provisional_analysis/audit/16_per_metric_valid_n.csv). Optional/derived NMetricValidatedAnimals remains NA; NAnimals/NFiniteAnimals count finite values only. Audit/17 preserves fit quality, observation-window/censoring and QC evidence. Across protocols: 346 core aggregates and 86 region-level robustness slopes, with 85 intersecting primary observations. Missing 2.5-Hz normalizers: **250211 VH and 250424 VH**; no alternate denominator.

## 4. Target recordings and NO_GO

**230925 VH 10Hz30:** PXP repeat 1 retains a missing-decay threshold failure. Repeat 2 is usable with REVIEW flags: rise 2.388678 s, decay 10.844126 s, EF 4.539803; binomial delta logEF 0.000235. LFP trains align to 10–40 s. Existing PXP fallback plus one-trial admissibility recover provisional voltage coverage. Stored K matches the later VH equation; an earlier history line incorrectly referenced DH. K2 provenance is supported, but gain/zero transfer and physical mM remain uncertified. [Evidence and plots](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_r2_20261014T212325Z/targeted_230925/FINDINGS.md).

**250424 VH:** preferred 25424003.abf is a 4,660.992 s VH physiology recording with K2/conditioning/barium tags, without an attributable known-concentration segment. This conflicts with the notebook. 25424002.abf has a concentration staircase but **was not substituted**. Stored K matches the historical exponential equation to float32 rounding; computation fidelity does not certify physical calibration. Four anchors were preserved without fitting. The DAT heuristic chose generic Adc-2 although Adc-3 matches PXP much more closely; no silent channel replacement. Native PXP has **three valid voltage protocols** (5Hz20, 10Hz10, 10Hz30); both 2.5-Hz repeats fail thresholds. Coverage passes for voltage; existing relative-to-2.5-Hz slope stays nonestimable. [Evidence and plots](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_r2_20261014T212325Z/targeted_250424_allchannels/FINDINGS.md).

**250403 VH:** both 10Hz30 PXP repeats retain PRIMARY_THRESHOLD_FAILURE with missing decay crossings. [Actual failure evidence](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_r2_20261014T212325Z/01_final_preflight/250403_VH_pxp_primary_gap_evidence.csv).

[Preflight NO_GO](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_r2_20261014T212325Z/01_final_preflight/FINAL_PREFLIGHT_STATUS.json):
- PRIMARY_10HZ30_COVERAGE: 88 concentration cells plus one voltage cell unavailable.
- ROBUSTNESS_MIN_3_PROTOCOLS: 88 concentration cells unavailable.
- 250424_CALIBRATED_MIN3: zero validated concentration protocols.

All 88 voltage cells have at least three valid protocols. Separate slope warning: 88 concentration plus two voltage nonestimable cells. The legacy summary name MajorRawGaps=89 includes concentration gaps; it is not 89 raw-voltage failures. Noise alone is nonblocking; selected noisy observations have finite stable smoothing evidence. Genuine measurement thresholds were retained.

## 5. Scientific products

[Full analysis tables](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_r2_20261014T212325Z/02_provisional_analysis/tables) preserve established filenames: 01 technical repeat pairs/summary; 02 primary animal phenotypes; 03 frequentist and 03b Bayesian reference distributions; 04 exact contrasts; 05 biological variability; 06 robustness slopes; 07 resilience residuals and 07b healthy reference models; 08 vulnerability; 10 integrated phenotype vectors; 11 component summaries; 12 condition tests, 12b interactions and 12c variance decomposition; 13 leave-one-animal-out; 14 multi-ZT model. The exact CSV filenames and hashes are in RUN_SUMMARY.json. Optional eligibility remains pending; this is not a complete validated downstream phenotype contract.

Every analysis CSV is **PROVISIONAL_VOLTAGE_ONLY**. Peak/exposure/clearance use V, V·s and V/s, not concentration units. Mean CIs, biological/model-based prediction intervals and Bayesian credible/predictive intervals retain separate fields.

[Robustness diagnostics](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_r2_20261014T212325Z/03_robustness_provisional) include R², protocol leave-one-out slopes, group summaries and interactions. The unchanged producer's SUCCESS means computational completion only; README, PROVISIONAL_STATUS.json and every CSV explicitly identify provisional scientific status. Metadata additions preserved numerical columns.

[EF sensitivities](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_r2_20261014T212325Z/04_provisional_sensitivities): baseline 45 animals/87 regions; without 250415 = 44/85; without 250506 VH = 45/86; binomial on the same admitted trials = 45/87. No rejected trial rescued. Maximum absolute change in contrast log effect: 0.044868, 0.040843, 0.000463 respectively. No direction reversals; all 15 Holm-adjusted EF contrast P values ≥0.215410 in each scenario. This does not establish equivalence, optional-metric validity or concentration validity.

Versioned crosswalk **pipeline2-branches-v1** maps RawVoltage_Reconciled trace/protocol filenames to VoltagePXP, and HistoricalCalibratedK_Reconciled to ExactHistoricalK. Producer and legacy base names are accepted only when unambiguous. Domains/units, source/calibration flags, keys and repeat counts are checked. Empty concentration exports retain headers but are not valid analysis branches. Provisional execution explicitly selects VoltagePXP.

## 6. Outstanding scientific/reproducibility blockers

Concentration sensor/channel/gain/zero provenance is unverified; stored equation agreement cannot replace it. Preferred 250424 calibration identity, generic DAT channel mapping, 250403 VH primary coverage and two missing normalizers remain unresolved. Optional metrics require specific eligibility checks; source-type consistency does not independently certify voltage gain consistency. Manifold cross-fitting fails and remains uncomputed. Broader stimulus validation and a full physical downstream phenotype contract remain incomplete. Cross-ZT identity relies on the accepted ledger. RLT contents were hashed, not decoded; converted 250121/K1 20.25 Baseline.rlt.abf fails the ABF reader. CACHE-01 fingerprints remain unrepaired, safely bypassed here with a new run and recorded hashes. No historical cache reuse.

## 7. Git review inventory

Tracked diff: **15 files, 449 insertions, 198 deletions**. New source/test files: 15; this report: 1. All unstaged. [Final review evidence](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_r2_20261014T212325Z/provenance/git_review_final) contains full status, tracked stat, exact inventory, source hashes and textual diff including new source/tests/report. Git diff --check is clean. Existing untracked raw/archive/old-run files remain outside this change set; the isolated environment and new run are separate generated artifacts. .gitignore was unchanged.

| Status | Exact changed file |
|---|---|
| Modified | [extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/requirements.txt](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/requirements.txt) |
| Modified | [extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/cli.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/cli.py) |
| Modified | [extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/ingress.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/ingress.py) |
| Modified | [extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/pipeline.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/pipeline.py) |
| Modified | [extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/plotting.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/plotting.py) |
| Modified | [extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/statistics.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/statistics.py) |
| Modified | [pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/run_clarified_full_dataset.sh](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/run_clarified_full_dataset.sh) |
| Modified | [pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/audit_abf_sources.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/audit_abf_sources.py) |
| Modified | [pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/calibrate_dat_from_history.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/calibrate_dat_from_history.py) |
| Modified | [pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/extract_calibration_provenance.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/extract_calibration_provenance.py) |
| Modified | [pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/extract_dat_primary_protocols.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/extract_dat_primary_protocols.py) |
| Modified | [pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/final_preflight.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/final_preflight.py) |
| Modified | [pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/reconcile_sources.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/reconcile_sources.py) |
| Modified | [pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_clarified_v2.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_clarified_v2.py) |
| Modified | [pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_cohort_ingress_r1.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_cohort_ingress_r1.py) |
| New | [extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/interfaces.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/interfaces.py) |
| New | [extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/run_lifecycle.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/run_lifecycle.py) |
| New | [pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/analyze_provisional_r2.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/analyze_provisional_r2.py) |
| New | [pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/audit_dat_channel_admission_r2.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/audit_dat_channel_admission_r2.py) |
| New | [pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/diagnose_230925_r2.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/diagnose_230925_r2.py) |
| New | [pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/diagnose_250424_r2.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/diagnose_250424_r2.py) |
| New | [pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_dat_channel_admission_r2.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_dat_channel_admission_r2.py) |
| New | [pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_r2_abf_metadata.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_r2_abf_metadata.py) |
| New | [pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_r2_calibration_gate.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_r2_calibration_gate.py) |
| New | [pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_r2_interfaces.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_r2_interfaces.py) |
| New | [pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_r2_provisional.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_r2_provisional.py) |
| New | [pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_r2_pxp_source.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_r2_pxp_source.py) |
| New | [pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_r2_qc_contracts.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_r2_qc_contracts.py) |
| New | [pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_r2_reference_limitations.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_r2_reference_limitations.py) |
| New | [pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_r2_statistics.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_r2_statistics.py) |
| New | [handover/PIPELINE2_FINALIZATION_EXECUTION_REPORT.md](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/handover/PIPELINE2_FINALIZATION_EXECUTION_REPORT.md) |
