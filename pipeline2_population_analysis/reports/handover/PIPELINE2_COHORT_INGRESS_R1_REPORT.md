# Pipeline 2 — cohort ingress R1 implementation report

Prepared 2026-10-14. **IMPLEMENTED and fixture-VALIDATED for P01–P07 and the scoped P27–P28 requirements only. Uncommitted and unstaged; awaiting author review. No scientific GO.**

**Supplemental correction:** the author-identified optional-Boolean production-schema regression is corrected below. Current suite: **30/30 methods pass**. The initial 26-method R1 evidence is retained as historical evidence; it did not exercise the mixed producer schemas. Only the helper, its regression suite and this report changed in the supplemental task. See “Supplemental optional-Boolean correction” for the focused diff and red/green results.

## Repository and scope

Existing repository: `/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace`.

- Branch: `codex/cohort-ingress-r1`.
- HEAD: `00e47d1634f17dd5dbd5e8605134197ace0d08cb` (`pipeline2: scientific source baseline before October 13 repairs`).
- Protected tag `pipeline2-pre-oct13-repair` resolves to that same commit. `git merge-base --is-ancestor 00e47d1 HEAD` returned 0.
- No baseline commit, branch creation, staging, commit, merge or push occurred. Index remains empty of changes.
- Thirteen existing tracked files changed; two new Python files and this report were created. No unrelated tracked changes. Existing untracked raw trees, archives, prior runs and backup files remain untracked and untouched.

The current authority and cohort CSV were read, not regenerated. No recording content, historical numerical output, calibration record or historical cache was processed or modified. All test-generated source placeholders, feature tables and caches lived in temporary fixture directories. The full runner was not executed. The only runner edit supplies the newly required calibration-ingress manifest argument.

## Exact files and purpose

All paths below resolve within the existing repository; the links identify the exact files.

| File | Bounded change |
|---|---|
| [pipeline.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/pipeline.py) | Strict scalar Boolean parsing; full manifest admission; direct animal-entry guard; current-status cache admission and rejection audit; aggregation input guard. No feature arithmetic changes. |
| [statistics.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/statistics.py) | Validate trace/protocol identity and flags before statistical functions. No estimator changes. |
| [run_clarified_full_dataset.sh](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/run_clarified_full_dataset.sh) | Pass `--manifest` to calibration ingress; syntax checked only. |
| [analyze_robustness_non100hz.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/analyze_robustness_non100hz.py) | Validate protocol input before fitting. No fit/threshold changes. |
| [apply_clarified_ledger.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/apply_clarified_ledger.py) | Exact authority-based keys and 45-inclusion counts, strict flags and non-truncating identity normalization; retain scan duplicate/key-set checks. |
| [audit_abf_sources.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/audit_abf_sources.py) | Validate manifest before source discovery. |
| [build_clarified_ledger.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/build_clarified_ledger.py) | Derive primary Include from October authority; retain historical KabeerLedgerIncluded provenance; label 240515 excluded. |
| [calibrate_dat_from_history.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/calibrate_dat_from_history.py) | Require manifest and reject inadmissible DAT metadata before equation selection or waveform loading. Equations unchanged. |
| [extract_calibration_provenance.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/extract_calibration_provenance.py) | Validate manifest before source discovery. |
| [extract_dat_primary_protocols.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/extract_dat_primary_protocols.py) | Validate manifest before source discovery. |
| [final_preflight.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/final_preflight.py) | Validate manifest, traces, aggregates and coverage before checks; consume canonically parsed smoothing evidence. Existing scientific gates unchanged. |
| [reconcile_sources.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/reconcile_sources.py) | Validate every input branch, candidate, aggregate and coverage input; strict Boolean normalization; reject excluded rows explicitly rather than silently filtering PXP only. |
| [test_clarified_v2.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_clarified_v2.py) | Only replace impossible one-trial fixture identity a/date1 with included Control_ZT8_240205. Synthetic numerical values and all assertions unchanged. |
| [ingress.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/ingress.py) | NEW shared identity/Boolean/manifest/table admission helper inside the existing base package; no third package. |
| [test_cohort_ingress_r1.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_cohort_ingress_r1.py) | NEW isolated deterministic metadata suite: 30 methods after the optional-schema correction, covering the original contract IDs, four supplemental schema contracts and unchanged CACHE-01 characterization. |

## Admission contracts

### Cohort

The helper reads the frozen October CSV, checks 47 unique candidate identities and the exact two exclusions, and requires every supplied manifest to have exactly those 47 full `(Condition, ZT, DateCode, AnimalID)` keys. Each Include decision must match its authoritative row. Counts alone cannot establish acceptance.

| Condition | ZT3 | ZT8 | ZT15 | Total |
|---|---:|---:|---:|---:|
| Control | 7 | 8 | 6 | 21 |
| Epileptic | 6 | 8 | 10 | 24 |
| Total | 13 | 16 | 16 | 45 |

`Control_ZT3_250401` and `Epileptic_ZT8_240515` are rejected from primary feature inputs regardless of source branch or apparent feature quality. Unknown animals, duplicate keys, inconsistent AnimalID versus condition/ZT/date, missing candidates and count-preserving membership substitutions fail explicitly. Primary tables may contain valid subsets of included animals; this identity contract does not certify measurement completeness.

`Epileptic_ZT15_250402` remains admissible with source filename `250401_ZT15_Pilo_Experiment.pxp`. No filename-substring exclusion is used. Its one-trial aggregate remains valid; adding a second technical repeat changes TechnicalRepeatCount, not the one biological identity. Historical 240515 workbook membership/rescue rules remain as provenance, but cannot restore primary inclusion or trigger primary conversion through the guarded entry points.

Reconciliation validates PXP raw/stored-K, DAT raw and calibrated DAT independently before selection, and validates candidates and aggregates. The direct candidate API also rejects excluded hypothetical ABF candidates. Source ranking and calibration choice are unchanged. Calibration ingress now requires `--manifest` and rejects excluded DAT rows before equation selection or waveform loading. DAT/provenance/ABF entry points validate the complete manifest before finding source files. Statistics and robustness entry points reject invalid identities/flags before numerical functions.

### Boolean grammar and status consistency

Accepted: native/NumPy booleans; numeric 0/1, including 0.0/1.0; trimmed case-insensitive strings `true`, `false`, `1`, `0`. Strings `yes`, `pass`, `included`, `1.0`, other unknown tokens and numeric values outside 0/1 are not accepted.

Missing required values (None, NaN, pandas NA, empty/whitespace) and malformed tokens raise ValueError with the field and row identity. There is no missing-Include fallback, Python truthiness fallback or implicit acceptance of text `False`. Recognized Boolean columns are normalized whenever present. Trace inputs require StrictEvokedSelected and ExtensionUsable; protocol inputs require ExtensionUsable; coverage requires Primary10Hz30Available and RobustnessEligible; manifests require Include. Missing optional PrimaryKUsable, PrimaryUsableAutomated, Use100HzInPrimaryK, SmoothingStabilityPassed, CalibrationValid and CalibrationValidated evidence remains nullable/unknown. An explicit `required=` stage contract overrides this optional allowlist. Other recognized fields retain their strict missing-value behavior. Malformed optional evidence still fails. Unknown evidence is never affirmative; only temporary evidence masks use false for an unknown comparison, without replacing stored NA.

The contract rejects an extraction failure marked usable, ExtensionUsable=true with StrictEvokedSelected=false, and explicitly invalid calibration evidence attached to usable concentration rows. It does **not** invent a CalibrationValid field or validate a calibration when evidence is absent; that remains the later calibration task. Missing smoothing evidence is counted with failures in the existing diagnostic display without being rewritten to true; the pre-existing scientific smoothing gate itself was not repaired or relaxed.

Empty coverage is rejected as completeness evidence. True/false coverage strings are tested through CSV ingress up to the coverage check, with a spy preventing further scientific gates or a GO artifact. Other preflight-positive fixtures stop at the first check. No fixture generates FINAL_PREFLIGHT_STATUS.json.

### Cache admission

The base extractor no longer concatenates all files matching `cache/**/trial_features.csv`. Only TrialCSV paths returned by SUCCESS/CACHED for a currently included manifest animal are considered. Checks require:

1. Current status AnimalID agrees with the requested animal, and TrialCSV names that animal's canonical cache location inside the cache tree.
2. A nonempty current extraction fingerprint agrees with the stored fingerprint file.
3. Cache identity/Boolean/unique trial-key contracts pass; all rows belong to that same animal.
4. Version matches the base feature version; domains belong to the base PXP domains; extraction status is known and consistent with flags.
5. Required aggregation metadata columns are present. Empty, malformed and partial metadata CSVs fail explicitly.

A rejected current cache changes its current extraction status to FAILED and records the reason. `cache_admission_audit.csv` records ADMITTED, REJECTED_CURRENT_CACHE, or REJECTED_NOT_CURRENT_SUCCESS with a path and reason. Unreferenced paths (excluded, orphan or failed-current extraction) are inventoried for rejection without reading their CSV contents. No cache is deleted or repaired. Tests verify the original cache bytes remain identical, one valid current row still passes, rejected rows do not reach aggregate tables, and rejection does not leave a false SUCCESS/CACHED status.

The unchanged base feature Version string is not a new dependency certificate. These metadata checks do not close CACHE-01.

## Initial R1 test execution and red/green evidence (historical)

Only the existing bundled Python runtime was used:

`/Users/aitakinezzati/.cache/codex-runtimes/codex-primary-runtime/dependencies/python/bin/python3`

It provides NumPy 2.3.5 and pandas 2.2.3. The repository .venv interpreter points to a missing `/opt/anaconda3/bin/python3`; the bundled runtime lacks SciPy. No dependencies were installed or environment files changed. The test module supplies fail-fast recording/numerical test doubles for engine/scipy imports and explicitly mocks extraction, calibration selection or downstream functions where needed. A forbidden numerical call raises AssertionError rather than producing fabricated analysis. Real admission code, pandas CSV parsing, source selection and aggregation of preset synthetic features execute. This is metadata-contract validation, not production environment certification or numerical validation.

Run this suite as a separate process, not as support code for unrelated scientific tests: its import-time test doubles intentionally prevent numerical analysis.

```sh
/Users/aitakinezzati/.cache/codex-runtimes/codex-primary-runtime/dependencies/python/bin/python3 -B pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_cohort_ingress_r1.py
```

Execution sequence:

- Before any existing scientific source was changed: 21 methods executed; 44 failed assertion subcases and 13 error subcases. Three methods passed. Log: `/tmp/pipeline2_r1_red.txt`.
- After the first implementation: those same 21 methods passed. Log: `/tmp/pipeline2_r1_green1.txt`.
- Five additional bounded methods and extra cache/alias subcases were added during review. A partial-schema cache test exposed a generic ProtocolFamily KeyError. The cache admission guard was extended to report missing aggregation metadata before aggregation. No assertion was suppressed or weakened.
- For a comparable full red run, the final 26-method suite was replayed against source loaded directly from baseline `00e47d1` into memory with `git show`. This did not replace working files, create a repository, change HEAD or read raw sources. It produced **87 failed assertion subcases and 13 error subcases**: 22 red methods, four already-green methods. Log: `/tmp/pipeline2_r1_red_full.txt`.
- Initial R1 current-source run: **26 methods passed, zero failures/errors, in 0.974 seconds**. Log: `/tmp/pipeline2_r1_green_full.txt`.
- Three existing metadata tests (`test_one_trial_is_aggregated`, `test_100hz_not_primary`, `test_final_ledger_counts`) passed with the same numerical import guards. The fitting/calibration tests in that older file were not run. The changed one-trial fixture has identical feature values/assertions, with an admitted identity.

Red errors were unexpected acceptance reaching a deliberate stop spy or a malformed pandas mask, plus the old 46-animal applier rejection; they were not dependency-import failures. A correctly rejected negative control is a passing test. No expected-failure decorators or skipped assertions were used.

### Initial R1 complete method results

The baseline column below refers to the initial 26-method suite in-memory baseline replay. These historical results predate the author-reviewed optional-field contract correction. Counts are subcase diagnostics, not numbers of independent animals or additional test methods.

| Method | Baseline result | Initial R1 result |
|---|---|---|
| `test_BOOL_01_canonical_true_false_tokens` | 1 assertion failure(s); 0 error(s) | PASS |
| `test_BOOL_02_each_required_flag_names_field_and_identity` | 28 assertion failure(s); 0 error(s) | PASS |
| `test_BOOL_02_required_invalid_tokens_rejected` | 8 assertion failure(s); 0 error(s) | PASS |
| `test_BOOL_03_BOOL_05_CSV_flags_preserve_false_and_unknown` | 1 assertion failure(s); 0 error(s) | PASS |
| `test_BOOL_03_false_strings_at_candidate_and_aggregate_ingress` | 1 assertion failure(s); 0 error(s) | PASS |
| `test_BOOL_04_contradictory_statuses_rejected` | 3 assertion failure(s); 0 error(s) | PASS |
| `test_BOOL_05_empty_and_malformed_coverage_rejected` | 0 assertion failure(s); 2 error(s) | PASS |
| `test_BOOL_05_optional_smoothing_unknown_stays_unknown` | 1 assertion failure(s); 0 error(s) | PASS |
| `test_CACHE_01_characterization_only_dependency_hashes_still_omitted` | PASS — characterizes unresolved dependency omission | PASS |
| `test_CACHE_02_rejects_bad_current_cache_and_preserves_bytes` | 12 assertion failure(s); 0 error(s) | PASS |
| `test_COH_01_applier_accepts_exact_45` | 0 assertion failure(s); 1 error(s) | PASS |
| `test_COH_01_preflight_metadata_reaches_gates_without_running_them` | PASS | PASS |
| `test_COH_02_count_preserving_substitution` | 0 assertion failure(s); 2 error(s) | PASS |
| `test_COH_03_BOOL_02_base_extractor_rejects_manifest_before_reader` | 1 assertion failure(s); 0 error(s) | PASS |
| `test_COH_03_BOOL_02_manifest_entrypoints_reject_before_readers` | 6 assertion failure(s); 3 error(s) | PASS |
| `test_COH_03_BOOL_04_statistics_and_robustness_ingress` | 4 assertion failure(s); 0 error(s) | PASS |
| `test_COH_03_calibration_rejects_before_equation_or_wave_access` | 1 assertion failure(s); 0 error(s) | PASS |
| `test_COH_03_direct_ABF_candidates_aggregates_and_rescue_metadata` | 4 assertion failure(s); 0 error(s) | PASS |
| `test_COH_03_excluded_rejected_in_every_source_branch` | 8 assertion failure(s); 0 error(s) | PASS |
| `test_COH_03_preflight_rejects_excluded_registry_rows` | 0 assertion failure(s); 1 error(s) | PASS |
| `test_COH_03_valid_reconciliation_preserves_domains_and_inclusion` | PASS | PASS |
| `test_COH_04_orphan_and_excluded_cache_rows_never_enter` | 1 assertion failure(s); 0 error(s) | PASS |
| `test_COH_05_duplicate_unknown_and_mismatched_trace_keys` | 6 assertion failure(s); 0 error(s) | PASS |
| `test_COH_05_manifest_identity_errors` | 0 assertion failure(s); 4 error(s) | PASS |
| `test_COH_06_builder_preserves_final_exclusions` | 1 assertion failure(s); 0 error(s) | PASS |
| `test_COH_07_filename_alias_and_one_trial_remain_admissible` | PASS | PASS |

The test family mapping covers COH-01 through COH-07, BOOL-01 through BOOL-05 and CACHE-02. No authorized regression assertion remains failing. CACHE-01's *full dependency contract* remains unsatisfied: its characterization test passes because it detects the known unchanged weak fingerprint, not because reuse has become safe.

### Initial R1 test output

```text
test_BOOL_01_canonical_true_false_tokens (__main__.IngressTests.test_BOOL_01_canonical_true_false_tokens) ... ok
test_BOOL_02_each_required_flag_names_field_and_identity (__main__.IngressTests.test_BOOL_02_each_required_flag_names_field_and_identity) ... ok
test_BOOL_02_required_invalid_tokens_rejected (__main__.IngressTests.test_BOOL_02_required_invalid_tokens_rejected) ... ok
test_BOOL_03_BOOL_05_CSV_flags_preserve_false_and_unknown (__main__.IngressTests.test_BOOL_03_BOOL_05_CSV_flags_preserve_false_and_unknown) ... ok
test_BOOL_03_false_strings_at_candidate_and_aggregate_ingress (__main__.IngressTests.test_BOOL_03_false_strings_at_candidate_and_aggregate_ingress) ... ok
test_BOOL_04_contradictory_statuses_rejected (__main__.IngressTests.test_BOOL_04_contradictory_statuses_rejected) ... ok
test_BOOL_05_empty_and_malformed_coverage_rejected (__main__.IngressTests.test_BOOL_05_empty_and_malformed_coverage_rejected) ... ok
test_BOOL_05_optional_smoothing_unknown_stays_unknown (__main__.IngressTests.test_BOOL_05_optional_smoothing_unknown_stays_unknown) ... ok
test_CACHE_01_characterization_only_dependency_hashes_still_omitted (__main__.IngressTests.test_CACHE_01_characterization_only_dependency_hashes_still_omitted) ... ok
test_CACHE_02_rejects_bad_current_cache_and_preserves_bytes (__main__.IngressTests.test_CACHE_02_rejects_bad_current_cache_and_preserves_bytes) ... ok
test_COH_01_applier_accepts_exact_45 (__main__.IngressTests.test_COH_01_applier_accepts_exact_45) ... ok
test_COH_01_preflight_metadata_reaches_gates_without_running_them (__main__.IngressTests.test_COH_01_preflight_metadata_reaches_gates_without_running_them) ... ok
test_COH_02_count_preserving_substitution (__main__.IngressTests.test_COH_02_count_preserving_substitution) ... ok
test_COH_03_BOOL_02_base_extractor_rejects_manifest_before_reader (__main__.IngressTests.test_COH_03_BOOL_02_base_extractor_rejects_manifest_before_reader) ... ok
test_COH_03_BOOL_02_manifest_entrypoints_reject_before_readers (__main__.IngressTests.test_COH_03_BOOL_02_manifest_entrypoints_reject_before_readers) ... ok
test_COH_03_BOOL_04_statistics_and_robustness_ingress (__main__.IngressTests.test_COH_03_BOOL_04_statistics_and_robustness_ingress) ... ok
test_COH_03_calibration_rejects_before_equation_or_wave_access (__main__.IngressTests.test_COH_03_calibration_rejects_before_equation_or_wave_access) ... ok
test_COH_03_direct_ABF_candidates_aggregates_and_rescue_metadata (__main__.IngressTests.test_COH_03_direct_ABF_candidates_aggregates_and_rescue_metadata) ... ok
test_COH_03_excluded_rejected_in_every_source_branch (__main__.IngressTests.test_COH_03_excluded_rejected_in_every_source_branch) ... ok
test_COH_03_preflight_rejects_excluded_registry_rows (__main__.IngressTests.test_COH_03_preflight_rejects_excluded_registry_rows) ... ok
test_COH_03_valid_reconciliation_preserves_domains_and_inclusion (__main__.IngressTests.test_COH_03_valid_reconciliation_preserves_domains_and_inclusion) ... ok
test_COH_04_orphan_and_excluded_cache_rows_never_enter (__main__.IngressTests.test_COH_04_orphan_and_excluded_cache_rows_never_enter) ... ok
test_COH_05_duplicate_unknown_and_mismatched_trace_keys (__main__.IngressTests.test_COH_05_duplicate_unknown_and_mismatched_trace_keys) ... ok
test_COH_05_manifest_identity_errors (__main__.IngressTests.test_COH_05_manifest_identity_errors) ... ok
test_COH_06_builder_preserves_final_exclusions (__main__.IngressTests.test_COH_06_builder_preserves_final_exclusions) ... ok
test_COH_07_filename_alias_and_one_trial_remain_admissible (__main__.IngressTests.test_COH_07_filename_alias_and_one_trial_remain_admissible) ... ok

----------------------------------------------------------------------
Ran 26 tests in 0.974s

OK
```

## Deferred limitations and scientific status

- **CACHE-01 / P25 remains unresolved.** `_fingerprint` still hashes source path/size/mtime, one manifest row, timing/QC path strings and the existing VERSION. Equal-length source-byte replacement with preserved mtime and changed timing file content leaves the key unchanged in the fixture. Code inspection also shows no content hashes for reader/feature code, QC content, source-priority policy, calibration expressions, zeroing or segment rules, nor the full cohort as a dependency. Exact cohort admission is now enforced separately, but this is not complete cache reproducibility. Production cache reuse is not authorized by these tests.
- Cache schema validation is limited to identity, admission flags, status, version and required aggregation metadata. It does not independently validate numerical features, waveform/calibration provenance or complete producer/consumer schemas. Fresh-run destination handling, old output-file cleanup and full interfaces remain later tasks; no historical outputs were deleted.
- Scientific preflight gates remain pending review/repair, including the known smoothing warning-versus-failure issue, calibration validity and exceptional-protocol requirements. The suite stops before evaluating scientific validity; a valid manifest is not a final 45-animal GO.
- 230925 VH 10Hz30 and 250424 VH were not investigated, recalibrated or resolved. Source priorities, thresholds, kinetics, EF, robustness and statistical methods were not changed.
- The shared helper locates the October ledger through the existing complementary workspace layout. Moving/installing either package independently without that ledger is not supported by this bounded repair. Missing authority fails closed.
- Direct numerical helper functions are not a replacement for the guarded public data-entry paths. Statistical methods and production imports were not validated by this suite; SciPy and the copied environment remain unresolved runtime limitations.
- Identity checks enforce the approved ledger keys; they do not independently establish biological identity across ZTs. Technical replication remains separate from biological n.

## Verification and provenance

Fourteen changed/new Python files parsed successfully without bytecode generation. `bash -n` passed for the modified runner. `git diff --check` and untracked helper/test whitespace checks produced no errors. AST comparison against baseline verified unchanged non-entry-point functions in statistics, calibration, robustness, base extraction, DAT extraction, calibration provenance and ABF metadata scripts, including calibration arithmetic, feature definitions, readers and `_fingerprint`. The only older-test edit is its synthetic identity.

SHA-256 comparison against the pre-repair tracked-file snapshot found exactly the 13 declared tracked changes; every other tracked file remained byte-identical. In particular, AGENTS.md, authority/ledger/reference files, Cohort_Final.csv, all configuration/calibration records and prior audit deliverables were unchanged. No claim is made to have rehashed the raw-data trees; they were not accessed by the tests.

### Frozen inputs

| Input | SHA-256; identical to baseline |
|---|---|
| [AGENTS.md](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/AGENTS.md) | `1e4a0486f3e443224edab1f14397bedbe5f1d20385efdc3597e38e2c10779fd6` |
| [PIPELINE2_AUTHORITY_2026-10-13.md](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/updated_handover/PIPELINE2_AUTHORITY_2026-10-13.md) | `92cceddee614c7195edb190ec8dce69e649c1a7828785f7f5d0b500264db1671` |
| [KABEER_RESOLVED_DATA_LEDGER_2026-10-13.csv](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/updated_handover/KABEER_RESOLVED_DATA_LEDGER_2026-10-13.csv) | `a8609c7205b89eba3258d3e361af422132468fcc1b81f69046ca71ab1a907492` |
| [KABEER_RESOLVED_DATA_LEDGER_2026-10-13.md](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/updated_handover/KABEER_RESOLVED_DATA_LEDGER_2026-10-13.md) | `7b3a0ca3ce212b0bbcd1a5e93188400347c21ac373397c8308733298423bb8d3` |
| [KABEER_HISTORICAL_CALIBRATION_REFERENCES_2026-10-13.csv](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/updated_handover/KABEER_HISTORICAL_CALIBRATION_REFERENCES_2026-10-13.csv) | `d9fe17c3578a2ef03c2ef227be8d64d0be99aa350bc8edd4b27525493d949641` |
| [Cohort_Final.csv](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/config/Cohort_Final.csv) | `dcdacf31b307a2b662f80568ec2aa4c43498eaba6632ff8f41f390d6838735da` |

### Current tested source and test identities (after optional correction)

| File | SHA-256 |
|---|---|
| [pipeline.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/pipeline.py) | `381e61606f2143b9fc70cd0075e38ce31d54f8ed60fe06d0626c81dc7664b38f` |
| [statistics.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/statistics.py) | `e04ee73ba207ef435271ad15e7874346e844f66a99742214f4622f3f07e971c0` |
| [run_clarified_full_dataset.sh](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/run_clarified_full_dataset.sh) | `2adaa30ede258d3aee71a11d300e811d5a0427f1827ab6456faa6553a4636f16` |
| [analyze_robustness_non100hz.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/analyze_robustness_non100hz.py) | `b8f73bde317673a311b0d4f05bad4e920fed62fdaef9d2faa38aa7ae76a18b0f` |
| [apply_clarified_ledger.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/apply_clarified_ledger.py) | `f625a3cd66b9b76971a02e83fa105a552152e56c779cfed855d969214dbfba63` |
| [audit_abf_sources.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/audit_abf_sources.py) | `1cff8e0294f77545758adef548391e1d2354b681ddba4c111073985876b6b07f` |
| [build_clarified_ledger.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/build_clarified_ledger.py) | `4416656d057ec032e9c7baeb05cfacd5fb173e1d950fe019e58dc564963775ba` |
| [calibrate_dat_from_history.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/calibrate_dat_from_history.py) | `8b35945a14fb5e7a7b410efb43aa8fe0f2bb3f1571dad942de8af80851b9dcaf` |
| [extract_calibration_provenance.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/extract_calibration_provenance.py) | `2284819c66e23667f730031c4e4c7714bd7ad06bf8c1523ed3a753e90d5321cd` |
| [extract_dat_primary_protocols.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/extract_dat_primary_protocols.py) | `eb4e7d93834bd865e2fab30af8cf546e1c7b0121b6aa99d88b5e4afbc5efd9b0` |
| [final_preflight.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/final_preflight.py) | `0f4c3921e6e0673ab415f41308ca149e7ccc284afbab40523af650a1443d287a` |
| [reconcile_sources.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/reconcile_sources.py) | `aaa4bccdc5658779e6ac5a4d199dc6130ce45c7f2e30434eb636d1f68d13b581` |
| [test_clarified_v2.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_clarified_v2.py) | `ea5383ace21b4c1a187a5d95c51c36155aeada2b8c6dfe2c49b9d1d8a4e3c515` |
| [ingress.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/ingress.py) | `b90d8bddf4bb086b3b0ee05756c817310579496cc602597b296bc2d9a1f80de7` |
| [test_cohort_ingress_r1.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_cohort_ingress_r1.py) | `eb9101eb0c92865bb5d9e506ccd7615280bf8a2ff41d52c0f1a29ca146fa5c8b` |

### Execution evidence

The temporary logs/diff below are local review aids, not Git candidates. Their outcome summaries and reproduction harness are retained here.

| Evidence | SHA-256 |
|---|---|
| [pipeline2_r1_red.txt](/tmp/pipeline2_r1_red.txt) | `6ca9e0855621692685082d0a383db1c94946435b54b8a402c7ba673570dcfaca` |
| [pipeline2_r1_green1.txt](/tmp/pipeline2_r1_green1.txt) | `7ae4e89ec38c88b79aee098c4caf506f0aafb7806c1ffb543028c138a953283c` |
| [pipeline2_r1_supplemental.txt](/tmp/pipeline2_r1_supplemental.txt) | `c93e1b10d412cb9cd65aee93cb40357a94f34a2266bea9fa11a29149f78d7a1e` |
| [pipeline2_r1_red_full.txt](/tmp/pipeline2_r1_red_full.txt) | `e573e92ab4deba3c23c67fc435deb0d756bf46ec4190792a55f13b32ffab6708` |
| [pipeline2_r1_green_full.txt](/tmp/pipeline2_r1_green_full.txt) | `01ae51e80aafbbfb21b7dd3921a36818ee6117ed2fd2f5b86486bd4ede941738` |
| [pipeline2_cohort_ingress_r1_review.diff](/tmp/pipeline2_cohort_ingress_r1_review.diff) | `0cb6016777ee585128ac674bc70e0d4d90d84afa2e0ad925b5799f6cbff9ed93` |

### Baseline replay reproduction

The initial local replay helper is `/tmp/pipeline2_r1_replay.py`; its executed contents are recorded below. Those historical red counts correspond to the original 26-method test file (SHA-256 `f0c8f65d4e45a093430f492001ca4ddadd9f2cc049689431a3842338a79420bb`), preserved at `/tmp/pipeline2_r1_optional_before/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_cohort_ingress_r1.py`. The current 30-method suite has additional assertions and a corrected required-calibration test context, so rerunning the old helper against the current test file is not a reproduction of those initial counts. No baseline replay was needed for the supplement: its red run used the actual unchanged, uncommitted current R1 helper before correction.

```python
# Read baseline source into memory; never replace working files or create a repository.
import importlib.machinery
from pathlib import Path
import runpy
import subprocess
import sys
ROOT = Path.cwd().resolve()
source_dirs = [ROOT / 'pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts',
               ROOT / 'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src']
original = importlib.machinery.SourceFileLoader.get_code

def baseline_code(loader, fullname):
    path = Path(loader.get_filename(fullname)).resolve()
    if any(path.is_relative_to(folder) for folder in source_dirs):
        relative = path.relative_to(ROOT).as_posix()
        result = subprocess.run(['git', 'show', '00e47d1:' + relative], capture_output=True, check=True)
        return compile(result.stdout, str(path), 'exec')
    return original(loader, fullname)

importlib.machinery.SourceFileLoader.get_code = baseline_code
sys.argv = ['pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_cohort_ingress_r1.py']
runpy.run_path(sys.argv[0], run_name='__main__')
```

The three existing metadata tests were run in a separate process using `runpy.run_path` on the new test module with `run_name='metadata_contract_support'`, then `importlib.util.spec_from_file_location` to load `tests/test_clarified_v2.py`, and a unittest TestSuite containing only the three named methods. No fitting test ran.

## Git review

Full current source/test diffs against protected baseline, including both untracked Python files: [current review diff](/tmp/pipeline2_cohort_ingress_r1_after_optional.diff). The [initial R1 review diff](/tmp/pipeline2_cohort_ingress_r1_review.diff) remains unchanged as historical evidence. Ordinary `git diff` omits untracked additions; they are explicitly inventoried above and included in that review diff. This report is the third new file and is not part of the source/test diff.

`git diff --cached --name-only`: no output (nothing staged).

`git diff --check`: no output (exit 0).

`git diff --stat` (tracked changes only):

```text
 .../src/kbuffer_full/pipeline.py                   | 66 +++++++++++++++++-----
 .../src/kbuffer_full/statistics.py                 |  4 +-
 .../run_clarified_full_dataset.sh                  |  1 +
 .../scripts/analyze_robustness_non100hz.py         |  7 ++-
 .../scripts/apply_clarified_ledger.py              | 24 +++-----
 .../scripts/audit_abf_sources.py                   |  7 ++-
 .../scripts/build_clarified_ledger.py              | 11 +++-
 .../scripts/calibrate_dat_from_history.py          |  8 ++-
 .../scripts/extract_calibration_provenance.py      |  7 ++-
 .../scripts/extract_dat_primary_protocols.py       |  6 +-
 .../scripts/final_preflight.py                     | 15 +++--
 .../scripts/reconcile_sources.py                   | 24 +++++---
 .../tests/test_clarified_v2.py                     |  2 +-
 13 files changed, 132 insertions(+), 50 deletions(-)
```

`git status --short` (including pre-existing untracked material; none of that unrelated material was staged):

```text
 M extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/pipeline.py
 M extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/statistics.py
 M pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/run_clarified_full_dataset.sh
 M pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/analyze_robustness_non100hz.py
 M pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/apply_clarified_ledger.py
 M pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/audit_abf_sources.py
 M pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/build_clarified_ledger.py
 M pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/calibrate_dat_from_history.py
 M pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/extract_calibration_provenance.py
 M pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/extract_dat_primary_protocols.py
 M pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/final_preflight.py
 M pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/reconcile_sources.py
 M pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_clarified_v2.py
?? Kabeer_data/
?? Kabeer_data_essential/
?? Pipline2_original_promt.pdf
?? extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE.zip
?? extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/config/manual_qc.csv.before_230925_restore
?? extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/doctor.json
?? extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/
?? extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full.egg-info/
?? extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/ingress.py
?? extra-analysis/ZT3_CONTROL_PILO_PXP_UPDATED_FULL_ANALYSIS.zip
?? extra-analysis/ZT3_CONTROL_PILO_WITH_250401_UPDATED_ANALYSIS.zip
?? extra-analysis/ZT3_CONTROL_PXP_COMPLETE_DELIVERY.zip
?? handover/PIPELINE2_COHORT_INGRESS_R1_REPORT.md
?? pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2.zip
?? pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/config/Cohort_Final.csv.before_final_policy
?? pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/final_preflight.py.before_boolean_fix
?? pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/final_preflight.py.before_final_policy
?? pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_clarified_v2.py.before_240515_exclusion
?? pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_cohort_ingress_r1.py
?? pipeline/K_BUFFERING_FULL_DATASET_PIPELINE.zip
?? "updated_handover/KABEER_RESOLVED_DATA_LEDGER_2026-10-13 (1).md"
?? updated_handover/Pipeline2_Oct13_Addendum.zip
?? updated_handover/figures_intro.zip
?? updated_handover/intro.tex
?? updated_handover/intro_audit_notes.md
?? updated_handover/intro_preview.pdf
?? updated_handover/synthesis_pieces.pdf
?? updated_handover/synthesis_pieces.tex
```

Initial R1 stopped here for author review; the separately authorized correction is recorded next.

## Supplemental optional-Boolean correction — author review follow-up

### Scope and files

Branch remains `codex/cohort-ingress-r1`, HEAD/tag remain `00e47d1634f17dd5dbd5e8605134197ace0d08cb`. Nothing is staged or committed. This supplement changes exactly:

1. [ingress.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/ingress.py) — optional-versus-required Boolean contract only.
2. [test_cohort_ingress_r1.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_cohort_ingress_r1.py) — reconstructed producer-shape fixtures, four schema regression methods, and the narrowly corrected required-calibration test context.
3. [this report](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/handover/PIPELINE2_COHORT_INGRESS_R1_REPORT.md) — supplemental evidence and current provenance.

SHA-256 comparison with the start-of-supplement snapshot confirms every other tracked/R1 source file is unchanged. In particular, no producer, source-ranking routine, aggregate calculation, calibration equation, QC threshold, preflight gate, cohort decision or cache fingerprint changed in this supplement. The full R1 source/test file list remains the 15 files in “Exact files and purpose,” plus this report (16 total). No new repository files were introduced by the supplement.

### Actual producer evidence

| Producer / consumer | Observed schema / behavior |
|---|---|
| [Base PXP producer](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/pipeline.py:369) | A failed waveform sets `feat={}` and ExtractionStatus=FAILED. StrictEvokedSelected and ExtensionUsable are always emitted. Success contributes PrimaryUsableAutomated through `**feat`; failure omits it. PXP emits neither DAT-specific PrimaryKUsable nor Use100HzInPrimaryK. |
| [DAT producer](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/extract_dat_primary_protocols.py:395) | Successful rows emit PrimaryKUsable and Use100HzInPrimaryK plus `**feat`; failed/manual-excluded/ambiguous rows emit strict=false, extension=false, primary-K=false and omit success-dependent feature flags and Use100HzInPrimaryK. Smoothing evidence is conditional. |
| [Calibrated DAT producer](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/calibrate_dat_from_history.py:168) | Copies input metadata and supplies calibrated-domain/provenance metadata and strict/extension feature flags. It does not independently emit CalibrationValid or CalibrationValidated. Nullable handling of these two fields implements the author's explicit unknown-calibration evidence requirement; it is not a new calibration assessment. |
| [Candidate selection](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/reconcile_sources.py:47) | Existing ranking requires SUCCESS and affirmative strict/extension flags. The correction does not change its order or inputs to ranking. Existing aggregate filters exclude required-false failed rows. |

Fixtures reconstruct the producer metadata/Boolean shapes with fabricated feature values; they do not invoke producers or open recordings. SourceType is added in the fixture where reconciliation normally adds it. Successful and failed rows differ in actual emitted optional columns; DAT failure also omits successful protocol metadata. CSV round trips test the NaNs created by normal heterogeneous concatenation.

### Exact contract correction

`OPTIONAL_FLAGS` is an explicit six-field allowlist: PrimaryKUsable, PrimaryUsableAutomated, Use100HzInPrimaryK, SmoothingStabilityPassed, CalibrationValid and CalibrationValidated. This is not a default that makes every non-required field nullable.

Missing values in those optional fields become pandas NA with nullable Boolean dtype. Entirely absent optional columns are not invented. A field listed in `required=` must exist and contain a valid nonmissing Boolean even when it belongs to the optional allowlist. Include, FinalPrimaryInclude, StrictEvokedSelected, ExtensionUsable and required coverage flags retain strict behavior. All malformed tokens remain errors.

The contradiction check constructs temporary affirmative-evidence masks with `.eq(True).fillna(False)`; original columns keep NA. Explicit CalibrationValid/CalibrationValidated=false still conflicts with an otherwise usable concentration row. Unknown is neither asserted valid nor turned into known-invalid; the helper does not manufacture a validated status, a usable flag, a concentration conversion or a unit label. Known extraction/strict contradictions still reject. Source ranking and scientific validity gates are unchanged.

The original `test_BOOL_02_each_required_flag_names_field_and_identity` classified a missing CalibrationValid value as universally required. For that optional field's missing-value cases only, it now calls `parse_flags(..., required=[field])` to test a genuinely required-stage contract. No negative assertion was removed: missing calibration still rejects when required. Malformed CalibrationValid cases and all other existing strict-field cases still traverse production `R.normalize`. New schema C separately checks required columns/values and required override for all six optional fields; schema D checks missing optional calibration remains NA and explicit false/malformed evidence still rejects.

### Supplemental test results

Command, run from the existing workspace root before and after the correction:

```sh
/Users/aitakinezzati/.cache/codex-runtimes/codex-primary-runtime/dependencies/python/bin/python3 -B pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_cohort_ingress_r1.py
```

The red run used the actual current R1 helper with SHA-256 `8c5a0d7a92bf463c46de600fbce50da2767b4c5eb8fdfe3af131604a21e51b29`, verified byte-identical to the start-of-supplement copy. Tests were added before changing that helper. The same 30-method test file was used for red and green; no assertions changed between them.

| Contract | Current R1 before correction | After correction |
|---|---|---|
| A — mixed PXP/DAT optional Boolean columns, direct and CSV ingress | 2 errors: PrimaryKUsable missing for PXP candidates | PASS: both sources reach ranking; DAT wins shared repeat, PXP fallback wins unshared repeat; PXP optional values remain NA |
| B — valid and failed waveform from one included animal; PXP and DAT shapes | 2 errors: PrimaryUsableAutomated missing for failed rows | PASS: both rows retained; failed row stays unusable; each aggregate contains only the valid repeat with TechnicalRepeatCount=1 |
| C — genuinely required fields, missing columns/malformed values, required override | Existing strict-stage cases passed; 1 assertion failure because required SmoothingStabilityPassed still allowed missing | PASS: all required-stage cases and six explicit optional-field overrides reject clearly |
| D — optional calibration/eligibility evidence never affirmative | 4 errors for missing calibration evidence; 1 failed diagnostic assertion because optional PrimaryKUsable absence masked the extraction-status contradiction | PASS: unknown evidence stays NA, no selected usability/aggregate contribution in voltage or concentration negative controls; false calibration and malformed evidence still reject |
| E — previous COH, BOOL, CACHE-02 suite and unchanged CACHE-01 characterization | All 26 prior methods passed with the documented explicit-required calibration test context | All 26 pass |

**Before correction: 30 methods, 2 failed assertions and 8 errors (1.113 s). After correction: 30 methods, zero failures/errors (1.211 s).** No authorized regression test remains failing. CACHE-01 characterization still records the deferred dependency omission and does not certify reuse. No xfail, skip, suppressed assertion or scientific acceptance-threshold change was introduced.

Full final output:

```text
test_BOOL_01_canonical_true_false_tokens (__main__.IngressTests.test_BOOL_01_canonical_true_false_tokens) ... ok
test_BOOL_02_each_required_flag_names_field_and_identity (__main__.IngressTests.test_BOOL_02_each_required_flag_names_field_and_identity) ... ok
test_BOOL_02_required_invalid_tokens_rejected (__main__.IngressTests.test_BOOL_02_required_invalid_tokens_rejected) ... ok
test_BOOL_03_BOOL_05_CSV_flags_preserve_false_and_unknown (__main__.IngressTests.test_BOOL_03_BOOL_05_CSV_flags_preserve_false_and_unknown) ... ok
test_BOOL_03_false_strings_at_candidate_and_aggregate_ingress (__main__.IngressTests.test_BOOL_03_false_strings_at_candidate_and_aggregate_ingress) ... ok
test_BOOL_04_contradictory_statuses_rejected (__main__.IngressTests.test_BOOL_04_contradictory_statuses_rejected) ... ok
test_BOOL_05_empty_and_malformed_coverage_rejected (__main__.IngressTests.test_BOOL_05_empty_and_malformed_coverage_rejected) ... ok
test_BOOL_05_optional_smoothing_unknown_stays_unknown (__main__.IngressTests.test_BOOL_05_optional_smoothing_unknown_stays_unknown) ... ok
test_CACHE_01_characterization_only_dependency_hashes_still_omitted (__main__.IngressTests.test_CACHE_01_characterization_only_dependency_hashes_still_omitted) ... ok
test_CACHE_02_rejects_bad_current_cache_and_preserves_bytes (__main__.IngressTests.test_CACHE_02_rejects_bad_current_cache_and_preserves_bytes) ... ok
test_COH_01_applier_accepts_exact_45 (__main__.IngressTests.test_COH_01_applier_accepts_exact_45) ... ok
test_COH_01_preflight_metadata_reaches_gates_without_running_them (__main__.IngressTests.test_COH_01_preflight_metadata_reaches_gates_without_running_them) ... ok
test_COH_02_count_preserving_substitution (__main__.IngressTests.test_COH_02_count_preserving_substitution) ... ok
test_COH_03_BOOL_02_base_extractor_rejects_manifest_before_reader (__main__.IngressTests.test_COH_03_BOOL_02_base_extractor_rejects_manifest_before_reader) ... ok
test_COH_03_BOOL_02_manifest_entrypoints_reject_before_readers (__main__.IngressTests.test_COH_03_BOOL_02_manifest_entrypoints_reject_before_readers) ... ok
test_COH_03_BOOL_04_statistics_and_robustness_ingress (__main__.IngressTests.test_COH_03_BOOL_04_statistics_and_robustness_ingress) ... ok
test_COH_03_calibration_rejects_before_equation_or_wave_access (__main__.IngressTests.test_COH_03_calibration_rejects_before_equation_or_wave_access) ... ok
test_COH_03_direct_ABF_candidates_aggregates_and_rescue_metadata (__main__.IngressTests.test_COH_03_direct_ABF_candidates_aggregates_and_rescue_metadata) ... ok
test_COH_03_excluded_rejected_in_every_source_branch (__main__.IngressTests.test_COH_03_excluded_rejected_in_every_source_branch) ... ok
test_COH_03_preflight_rejects_excluded_registry_rows (__main__.IngressTests.test_COH_03_preflight_rejects_excluded_registry_rows) ... ok
test_COH_03_valid_reconciliation_preserves_domains_and_inclusion (__main__.IngressTests.test_COH_03_valid_reconciliation_preserves_domains_and_inclusion) ... ok
test_COH_04_orphan_and_excluded_cache_rows_never_enter (__main__.IngressTests.test_COH_04_orphan_and_excluded_cache_rows_never_enter) ... ok
test_COH_05_duplicate_unknown_and_mismatched_trace_keys (__main__.IngressTests.test_COH_05_duplicate_unknown_and_mismatched_trace_keys) ... ok
test_COH_05_manifest_identity_errors (__main__.IngressTests.test_COH_05_manifest_identity_errors) ... ok
test_COH_06_builder_preserves_final_exclusions (__main__.IngressTests.test_COH_06_builder_preserves_final_exclusions) ... ok
test_COH_07_filename_alias_and_one_trial_remain_admissible (__main__.IngressTests.test_COH_07_filename_alias_and_one_trial_remain_admissible) ... ok
test_SCHEMA_A_mixed_PXP_DAT_optional_columns_reach_ranking (__main__.IngressTests.test_SCHEMA_A_mixed_PXP_DAT_optional_columns_reach_ranking) ... ok
test_SCHEMA_B_success_and_failure_preserve_valid_traces (__main__.IngressTests.test_SCHEMA_B_success_and_failure_preserve_valid_traces) ... ok
test_SCHEMA_C_required_fields_stay_strict_and_override_optional (__main__.IngressTests.test_SCHEMA_C_required_fields_stay_strict_and_override_optional) ... ok
test_SCHEMA_D_optional_unknown_never_provides_affirmative_evidence (__main__.IngressTests.test_SCHEMA_D_optional_unknown_never_provides_affirmative_evidence) ... ok

----------------------------------------------------------------------
Ran 30 tests in 1.211s

OK
```

### Focused red/green diff and evidence

The [focused helper/test diff](/tmp/pipeline2_r1_optional_source_test.diff) compares the reviewed R1 bytes to this correction. The [full current R1 source/test diff](/tmp/pipeline2_cohort_ingress_r1_after_optional.diff) compares all uncommitted source/test changes against `00e47d1`. Both include untracked Python files; ordinary `git diff` alone omits them. The report remains a separate untracked document for review.

Focused production-code diff (complete helper change):

```diff
diff --git a/tmp/pipeline2_r1_optional_before/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/ingress.py b/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/ingress.py
index 43f98c9..00b5b54 100644
--- a/tmp/pipeline2_r1_optional_before/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/ingress.py
+++ b/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/ingress.py
@@ -17,6 +17,10 @@ FLAGS = {"Include", "FinalPrimaryInclude", "TraceUsable", "StrictEvokedSelected"
          "PrimaryKUsable", "PrimaryUsableAutomated", "CalibrationValid", "CalibrationValidated",
          "Primary10Hz30Available", "RobustnessEligible", "SmoothingStabilityPassed",
          "RepeatabilityEligible", "SingleTrialAnimalProtocol", "Use100HzInPrimaryK"}
+# Source-specific and failure-dependent evidence can be absent after table
+# concatenation. Missing evidence stays unknown, unless a stage requires it.
+OPTIONAL_FLAGS = {"PrimaryKUsable", "PrimaryUsableAutomated", "Use100HzInPrimaryK",
+                  "SmoothingStabilityPassed", "CalibrationValid", "CalibrationValidated"}


 def strict_bool(value, *, field="Boolean", key="", optional=False):
@@ -39,16 +43,18 @@ def strict_bool(value, *, field="Boolean", key="", optional=False):

 def parse_flags(frame, required=()):
     d = frame.copy()
-    missing = set(required) - set(d.columns)
+    required = set(required)
+    missing = required - set(d.columns)
     if missing:
         raise ValueError(f"Missing required Boolean columns: {sorted(missing)}")
     for name in sorted(FLAGS & set(d.columns)):
+        optional = name in OPTIONAL_FLAGS and name not in required
         values = [strict_bool(row[name], field=name, key=row.get("AnimalID", i),
-                              optional=name == "SmoothingStabilityPassed") for i, row in d.iterrows()]
-        d[name] = pd.Series(values, index=d.index, dtype="boolean" if name == "SmoothingStabilityPassed" else bool)
+                              optional=optional) for i, row in d.iterrows()]
+        d[name] = pd.Series(values, index=d.index, dtype="boolean" if optional else bool)
     usable = pd.Series(False, index=d.index)
     for name in ("StrictEvokedSelected", "ExtensionUsable", "PrimaryKUsable", "TraceUsable"):
-        if name in d: usable |= d[name]
+        if name in d: usable |= d[name].eq(True).fillna(False)
     if "ExtractionStatus" in d and (usable & d.ExtractionStatus.ne("SUCCESS")).any():
         raise ValueError("Usable row contradicts ExtractionStatus")
     if {"StrictEvokedSelected", "ExtensionUsable"} <= set(d) and (d.ExtensionUsable & ~d.StrictEvokedSelected).any():
@@ -57,7 +63,7 @@ def parse_flags(frame, required=()):
     # assessment for legacy rows remains the later calibration/QC task.
     if "Domain" in d:
         for name in ("CalibrationValid", "CalibrationValidated"):
-            if name in d and (usable & d.Domain.isin(["ExactHistoricalK", "HistoricalCalibratedK_DAT"]) & ~d[name]).any():
+            if name in d and (usable & d.Domain.isin(["ExactHistoricalK", "HistoricalCalibratedK_DAT"]) & d[name].eq(False).fillna(False)).any():
                 raise ValueError(f"Concentration eligibility contradicts {name}")
     return d

```

Evidence identities:

| File | SHA-256 |
|---|---|
| [ingress.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/ingress.py) | `b90d8bddf4bb086b3b0ee05756c817310579496cc602597b296bc2d9a1f80de7` |
| [test_cohort_ingress_r1.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_cohort_ingress_r1.py) | `eb9101eb0c92865bb5d9e506ccd7615280bf8a2ff41d52c0f1a29ca146fa5c8b` |
| [pipeline2_r1_optional_red.txt](/tmp/pipeline2_r1_optional_red.txt) | `b790065675046f213ad3200840e641f42f593cf8781f48e43e5eccd4daeeafcc` |
| [pipeline2_r1_optional_green.txt](/tmp/pipeline2_r1_optional_green.txt) | `d70782e6d728069769eaf8fd942fe53774d1b3b257cbb655d7daa981ea8f5cb9` |
| [pipeline2_r1_optional_source_test.diff](/tmp/pipeline2_r1_optional_source_test.diff) | `721c589b24305fe7caa3b45fdd892c2cf5d3d208d3384cfccdfa3bbed3e6a9e2` |
| [pipeline2_cohort_ingress_r1_after_optional.diff](/tmp/pipeline2_cohort_ingress_r1_after_optional.diff) | `11f7179a40085ff59cadb51488bf284a67a1bfdfecd84aaea9cd8c0af8a924b6` |

Both changed Python files parse successfully. `git diff --check` is clean; the untracked helper/test/report are also checked separately with `git diff --no-index --check`. The index remains empty of staged changes. A separate read-only schema/diff review found no remaining contract blocker and made no edits or raw-data accesses.

### Remaining limits and stop

The optional-Boolean correction is fixture-validated, not a full producer run or scientific validation. In particular, metadata admission can retain a legacy concentration row with independently affirmative required selection flags and unknown/absent calibration evidence, just as legacy rows could omit the calibration evidence column. That does **not** certify its mM values; the helper never promotes unknown calibration to validated. Full calibration admission/assessment remains a separately authorized task. No unknown optional field is used as affirmative evidence in the tested selection or contradiction logic.

The original runtime, CACHE-01, scientific preflight, 230925, 250424, source/interface and statistical limitations remain. No raw recording processing, recalibration, full pipeline, production preflight or downstream analysis occurred. All changes remain unstaged and uncommitted. **STOP for author review.**
