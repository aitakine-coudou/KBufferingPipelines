# Pipeline 2 Git source allowlist — October 13 reconciliation

Audit date: 2026-10-14. This is a proposed, exact source/configuration/test/document baseline for author review. No index, commit, branch, remote, package, raw source or scientific result was changed by this task. The only writes authorized here are the five new reconciliation documents.

## Authority and baseline boundary

The October 13 decision policy fixes 45 included animal/date proxies from 47 candidates. Control ZT3 `250401` and Epileptic ZT8 `240515` are fully excluded from primary analysis. Policy authority is the four exact `updated_handover/` files listed below; they do not certify concentrations or a successful final preflight. The historical September run remains recorded `NO_GO`; old 46-animal package documents and outputs are evidence, not current policy. No baseline commit or test pass may be described as scientific validation.

Preserve the existing repository and its history. A reviewed source baseline must precede later scientific code patches. Author approval for this documentation-only audit does not authorize staging, committing, creating a revision branch, installing packages, or executing the stage commands below. Subsequent approved implementation should use a dedicated `codex/` revision branch and remain uncommitted for author review.

## Observed Git state

- Actual workspace/repository root: `/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace`.
- Branch: `pipeline2-finalization`.
- HEAD: `141b83c0fd34ee4594c77ba9e6425a35654633fe`.
- Commit date: `2026-10-09 01:56:31 +0200`.
- Commit subject: `pipeline2: baseline before analysis finalization`.
- Exactly 11 files are tracked. Scientific code/configuration/tests under both active packages are untracked.
- The tracked working-tree diff at inspection was `AGENTS.md | 6 ++++++`, adding the October 13 authority section. `git diff --cached --stat` was empty. These pre-existing author changes were preserved.
- `AGENTS.md` references `prompts/03_CODEX_OCT13_READONLY_RECONCILIATION.md`, which is absent; the actual task file is at repository root, `03_CODEX_OCT13_READONLY_RECONCILIATION.md`. The allowlist uses the real path. Correcting the pointer is a later reviewed documentation change.

Exact tracked-file list:

```text
.gitignore
AGENTS.md
README_SETUP.md
handover/ORIGINAL_POPULATION_HANDOFF.docx
handover/POPULATION_PIPELINE_HANDOFF.md
prompts/01_CODEX_TAKEOVER.md
prompts/02_NEXT_CONTROLLED_TASK.md
prompts/ChatGPT-Scale Invariance in Biology-20261008-2350.md
prompts/Handoff_pipline2.md
prompts/K-Buffering Population Analysis Pipeline - Handoff Summary.docx
prompts/K_big_picture_Scale_Invariance.md
```

`git status --short` snapshot, before writing this allowlist (new sibling audit documents may appear as other agents finish):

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
?? handover/PIPELINE2_OUTPUT_REGISTRY.md
?? handover/PIPELINE2_REPOSITORY_MAP.md
?? handover/PIPELINE2_SCIENTIFIC_AUDIT.md
?? pipeline/
?? updated_handover/
```

`git diff --stat` and tracked textual diff identify only the authority addition; Git cannot line-diff the still-untracked scientific packages against HEAD. The ZIP content comparison below supplies a separate historical comparison. A future source baseline must record the current bytes, including known defects, before any approved repair.

## Proposed exact baseline allowlist

The following 88 paths are repository-relative, each resolved under the absolute root above. This is an exact file list, not permission to stage parent directories or all untracked files. It includes the 11 already tracked references, two task instructions, four current authority files, five prior audit documents, five new reconciliation documents, and all 61 source/config/test/document members present in the two historical code packages as they exist in the active unpacked trees. No raw recordings, generated run tables, environment directories or ZIP archives are included.

Classification and caveats:

- Current authority: the four `updated_handover/` files in the block. The CSV calibration references are historical comparison anchors, not newly validated mM measurements.
- Active source: `pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/` plus base engine `extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/`, limited to the exact paths below.
- Historical package metadata (`DELIVERY_SHA256SUMS.txt`, VERSION/validation summaries, README/methods/status docs) is baseline-tracked to preserve provenance and expose conflicts. A stale version or checksum manifest is not a current execution certificate. The three changed C files and one changed B file no longer match their archived package content.
- `config/K_BUFFERING_FINAL_CLARIFIED_DATA_LEDGER.xlsx` is a small historical configuration workbook copied by the existing runner. Include its current bytes as source evidence without editing it or granting it authority over the October 13 ledger; its archived/live bytes are identical and retain historical policy. CSV ledgers supply text diffs. The already-tracked DOCX sources remain preserved.
- Five October 9 audits are retained as older evidence. In particular, their references to unresolved 45-versus-46 policy choices are superseded by the October 13 45-animal decision. Do not overwrite them to erase chronology.
- `04_CODEX_REGRESSION_REPAIR_AFTER_APPROVAL.md` is a conditional task template only; putting it in Git does not authorize its implementation.
- The five new reconciliation documents must exist and be reviewed before the future staging block is run. If any path is absent, stop and reconcile the path; do not substitute a directory or broaden the pathspec.

**Future staging recipe — not executed in this audit. Run only after explicit author approval of this exact baseline.** From the repository root, first inspect `git status --short`, `git diff --stat`, and `git diff -- AGENTS.md`. Then this literal-pathspec block is the complete proposed allowlist:

```sh
git --literal-pathspecs add --pathspec-from-file=- <<'PIPELINE2_SOURCE_ALLOWLIST'
.gitignore
AGENTS.md
README_SETUP.md
handover/ORIGINAL_POPULATION_HANDOFF.docx
handover/POPULATION_PIPELINE_HANDOFF.md
prompts/01_CODEX_TAKEOVER.md
prompts/02_NEXT_CONTROLLED_TASK.md
prompts/ChatGPT-Scale Invariance in Biology-20261008-2350.md
prompts/Handoff_pipline2.md
prompts/K-Buffering Population Analysis Pipeline - Handoff Summary.docx
prompts/K_big_picture_Scale_Invariance.md
03_CODEX_OCT13_READONLY_RECONCILIATION.md
04_CODEX_REGRESSION_REPAIR_AFTER_APPROVAL.md
updated_handover/PIPELINE2_AUTHORITY_2026-10-13.md
updated_handover/KABEER_RESOLVED_DATA_LEDGER_2026-10-13.csv
updated_handover/KABEER_RESOLVED_DATA_LEDGER_2026-10-13.md
updated_handover/KABEER_HISTORICAL_CALIBRATION_REFERENCES_2026-10-13.csv
handover/PIPELINE2_REPOSITORY_MAP.md
handover/PIPELINE2_ANALYSIS_STATUS.md
handover/PIPELINE2_SCIENTIFIC_AUDIT.md
handover/PIPELINE2_COMPLETION_PLAN.md
handover/PIPELINE2_OUTPUT_REGISTRY.md
handover/PIPELINE2_OCT13_RECONCILIATION_AUDIT.md
handover/PIPELINE2_OCT13_PATCH_MATRIX.csv
handover/PIPELINE2_GIT_SOURCE_ALLOWLIST.md
handover/PIPELINE2_REGRESSION_TEST_PLAN.md
handover/PIPELINE2_NEXT_BOUNDED_ACTION.md
pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/CHANGELOG.md
pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/DELIVERY_SHA256SUMS.txt
pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/LAST_AMBIGUITY_CHECK.json
pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/README.md
pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/VERSION.json
pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/config/Calibration_Segments.csv
pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/config/Cohort_Final.csv
pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/config/Final_Ambiguity_Audit.csv
pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/config/K_BUFFERING_FINAL_CLARIFIED_DATA_LEDGER.xlsx
pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/config/LEDGER_SUMMARY.json
pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/config/Protocol_Rules.csv
pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/config/QC_Rules.csv
pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/config/Remaining_Human_Clarifications.csv
pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/config/Resolved_Ambiguities.csv
pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/config/Source_Priority.csv
pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/docs/FINAL_AMBIGUITY_AUDIT.md
pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/docs/METHODS_AND_SOURCE_POLICY.md
pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/docs/PIPELINE_VALIDATION.md
pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/docs/RUNBOOK_CLARIFIED_V2.md
pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/engine/k_buffering_local_pipeline.py
pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/requirements_addon.txt
pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/run_clarified_full_dataset.sh
pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/run_tests.sh
pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/analyze_robustness_non100hz.py
pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/apply_clarified_ledger.py
pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/audit_abf_sources.py
pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/build_clarified_ledger.py
pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/calibrate_dat_from_history.py
pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/extract_calibration_provenance.py
pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/extract_dat_primary_protocols.py
pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/final_preflight.py
pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/reconcile_sources.py
pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_clarified_v2.py
extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/DELIVERY_SHA256SUMS.txt
extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/FULL_DATASET_TERMINAL_RUNBOOK.md
extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/README_FULL_DATASET.md
extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/VALIDATION_SUMMARY.json
extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/bin/kbuffer
extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/bootstrap_environment.sh
extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/config/manual_qc.csv
extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/config/manual_qc_template.csv
extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/config/timing_overrides.csv
extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/config/timing_overrides_template.csv
extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/docs/DRIVE_COHORT_REFERENCE.csv
extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/docs/DRIVE_STRUCTURE_AUDIT.md
extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/docs/PIPELINE_VALIDATION.md
extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/docs/REGRESSION_VALIDATION_240319.csv
extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/pyproject.toml
extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/requirements.txt
extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/run_full_dataset.sh
extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/__init__.py
extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/__main__.py
extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/cli.py
extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/igor_pxp_reader.py
extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/local_trace.py
extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/pipeline.py
extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/plotting.py
extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/protocols.py
extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/statistics.py
extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/tests/test_protocols.py
extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/tests/test_scan.py
PIPELINE2_SOURCE_ALLOWLIST
git diff --cached --name-status
git diff --cached --stat
git diff --cached --check
git diff --cached -- AGENTS.md pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/config/Cohort_Final.csv pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/final_preflight.py extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/config/manual_qc.csv
```

After staging is separately authorized, inspect every staged path against the 88-path list and review the staged text/content. Commit only with explicit author approval; no commit command is authorized by this document. Do not use `git add .`, `git add -A`, wildcard directory staging, `git clean`, reset, history rewriting or an archive overlay.

## Exclusions from this source baseline

All exclusions remain on disk read-only. This proposal neither deletes nor moves them. Exact excluded roots and files:

```text
Kabeer_data/
Kabeer_data_essential/
Pipeline2_Oct13_Addendum (1)/
Pipline2_original_promt.pdf
pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2.zip
pipeline/K_BUFFERING_FULL_DATASET_PIPELINE.zip
extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE.zip
extra-analysis/ZT3_CONTROL_PILO_PXP_UPDATED_FULL_ANALYSIS.zip
extra-analysis/ZT3_CONTROL_PILO_WITH_250401_UPDATED_ANALYSIS.zip
extra-analysis/ZT3_CONTROL_PXP_COMPLETE_DELIVERY.zip
extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/
extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/.venv/
extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full.egg-info/
extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/doctor.json
extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/config/manual_qc.csv.before_230925_restore
pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/config/Cohort_Final.csv.before_final_policy
pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/final_preflight.py.before_boolean_fix
pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/final_preflight.py.before_final_policy
pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_clarified_v2.py.before_240515_exclusion
updated_handover/KABEER_RESOLVED_DATA_LEDGER_2026-10-13 (1).md
updated_handover/intro_audit_notes.md
```

`Kabeer_data/results/` is included in the raw-root exclusion; the three dated run directories and every nested `cache/`/`wave_cache/` are included in the `runs/` exclusion. Preserve these scientific artifacts as historical evidence. `doctor.json` describes an older `/Users/tng/...` host and is not a current environment lock. The five `.before_*` backups retain useful local revision evidence but are not active entry points; their hashes are recorded below. The duplicate ledger MD, import/addendum notes and original PDF are retained outside this proposed baseline unless the author separately nominates them as source references.

Generated `__pycache__/`, `.pytest_cache/`, `*.pyc`, `.DS_Store`, Python environment and build metadata are excluded wherever nested. No new data/raw file, unknown extension or unlisted directory is automatically eligible. Current `.gitignore` ignores Python caches/environments but names only generic `data/raw/`, `results/runs/`, and `outputs/generated/`; it does **not** protect the actual raw/run/archive roots above. A narrowly scoped `.gitignore` update should be reviewed separately; this audit did not modify it. Exact staging remains necessary even with ignore rules.

## Byte comparison of historical ZIPs with active packages

Compared each regular archive member in memory against its corresponding active file. No files were unpacked or overlaid, and no timestamp was used as authority. Environment, run and generated cache/build trees are outside this source comparison.

| Package | Archive and SHA-256 | Comparison result |
|---|---|---|
| C | `pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2.zip`; `ffcc490c627908b50d56a7290cab062013347c6edd877c70e1dee5d31ddbddde` (132,023 bytes) | 33 regular members: 30 unchanged, 3 changed, 0 archive-only; 4 additional active backup files. |
| B | `pipeline/K_BUFFERING_FULL_DATASET_PIPELINE.zip`; `2db8f0e268c415f862f2dce1caa3fc2d69f526e3be1707276395692bb10f72a0` (89,647 bytes) | 28 regular members: 27 unchanged, 1 changed, 0 archive-only; 2 additional active files. |

For each row below, the exact ZIP member is `K_BUFFERING_FULL_DATASET_CLARIFIED_V2/<relative path>` for C or `K_BUFFERING_FULL_DATASET_PIPELINE/<relative path>` for B. The corresponding active path is `pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/<relative path>` for C or `extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/<relative path>` for B.

| Package | Relative member/file path | Byte comparison |
|---|---|---|
| C | `CHANGELOG.md` | UNCHANGED |
| C | `DELIVERY_SHA256SUMS.txt` | UNCHANGED |
| C | `LAST_AMBIGUITY_CHECK.json` | UNCHANGED |
| C | `README.md` | UNCHANGED |
| C | `VERSION.json` | UNCHANGED |
| C | `config/Calibration_Segments.csv` | UNCHANGED |
| C | `config/Cohort_Final.csv` | CHANGED |
| C | `config/Final_Ambiguity_Audit.csv` | UNCHANGED |
| C | `config/K_BUFFERING_FINAL_CLARIFIED_DATA_LEDGER.xlsx` | UNCHANGED |
| C | `config/LEDGER_SUMMARY.json` | UNCHANGED |
| C | `config/Protocol_Rules.csv` | UNCHANGED |
| C | `config/QC_Rules.csv` | UNCHANGED |
| C | `config/Remaining_Human_Clarifications.csv` | UNCHANGED |
| C | `config/Resolved_Ambiguities.csv` | UNCHANGED |
| C | `config/Source_Priority.csv` | UNCHANGED |
| C | `docs/FINAL_AMBIGUITY_AUDIT.md` | UNCHANGED |
| C | `docs/METHODS_AND_SOURCE_POLICY.md` | UNCHANGED |
| C | `docs/PIPELINE_VALIDATION.md` | UNCHANGED |
| C | `docs/RUNBOOK_CLARIFIED_V2.md` | UNCHANGED |
| C | `engine/k_buffering_local_pipeline.py` | UNCHANGED |
| C | `requirements_addon.txt` | UNCHANGED |
| C | `run_clarified_full_dataset.sh` | UNCHANGED |
| C | `run_tests.sh` | UNCHANGED |
| C | `scripts/analyze_robustness_non100hz.py` | UNCHANGED |
| C | `scripts/apply_clarified_ledger.py` | UNCHANGED |
| C | `scripts/audit_abf_sources.py` | UNCHANGED |
| C | `scripts/build_clarified_ledger.py` | UNCHANGED |
| C | `scripts/calibrate_dat_from_history.py` | UNCHANGED |
| C | `scripts/extract_calibration_provenance.py` | UNCHANGED |
| C | `scripts/extract_dat_primary_protocols.py` | UNCHANGED |
| C | `scripts/final_preflight.py` | CHANGED |
| C | `scripts/reconcile_sources.py` | UNCHANGED |
| C | `tests/test_clarified_v2.py` | CHANGED |
| B | `DELIVERY_SHA256SUMS.txt` | UNCHANGED |
| B | `FULL_DATASET_TERMINAL_RUNBOOK.md` | UNCHANGED |
| B | `README_FULL_DATASET.md` | UNCHANGED |
| B | `VALIDATION_SUMMARY.json` | UNCHANGED |
| B | `bin/kbuffer` | UNCHANGED |
| B | `bootstrap_environment.sh` | UNCHANGED |
| B | `config/manual_qc.csv` | CHANGED |
| B | `config/manual_qc_template.csv` | UNCHANGED |
| B | `config/timing_overrides.csv` | UNCHANGED |
| B | `config/timing_overrides_template.csv` | UNCHANGED |
| B | `docs/DRIVE_COHORT_REFERENCE.csv` | UNCHANGED |
| B | `docs/DRIVE_STRUCTURE_AUDIT.md` | UNCHANGED |
| B | `docs/PIPELINE_VALIDATION.md` | UNCHANGED |
| B | `docs/REGRESSION_VALIDATION_240319.csv` | UNCHANGED |
| B | `pyproject.toml` | UNCHANGED |
| B | `requirements.txt` | UNCHANGED |
| B | `run_full_dataset.sh` | UNCHANGED |
| B | `src/kbuffer_full/__init__.py` | UNCHANGED |
| B | `src/kbuffer_full/__main__.py` | UNCHANGED |
| B | `src/kbuffer_full/cli.py` | UNCHANGED |
| B | `src/kbuffer_full/igor_pxp_reader.py` | UNCHANGED |
| B | `src/kbuffer_full/local_trace.py` | UNCHANGED |
| B | `src/kbuffer_full/pipeline.py` | UNCHANGED |
| B | `src/kbuffer_full/plotting.py` | UNCHANGED |
| B | `src/kbuffer_full/protocols.py` | UNCHANGED |
| B | `src/kbuffer_full/statistics.py` | UNCHANGED |
| B | `tests/test_protocols.py` | UNCHANGED |
| B | `tests/test_scan.py` | UNCHANGED |

### Changed files and local patch evidence

| File | ZIP SHA-256 | Active SHA-256 | Exact substantive difference |
|---|---|---|---|
| `C/config/Cohort_Final.csv` | `fa19de348e091529ffcd08c3025f5806cee120589ea7e888c1aca35ce1533bfe` | `dcdacf31b307a2b662f80568ec2aa4c43498eaba6632ff8f41f390d6838735da` | Line 32, Epileptic ZT8 240515: Include True→False, final QC exclusion/reason and NOT_APPLICABLE_EXCLUDED; 46→45 included. Historical K4/K1 notes replaced with final exclusion text; provenance version string remains old. |
| `C/scripts/final_preflight.py` | `ea8fe486f4de1da3d16a886435deab068de407c7a15bdbdeab74cc07ee74d81c` | `a34ad8dcbc51784c7076f9e69dbb90fbd4f9c4ef48854026f0df5f4a36ddef2c` | Line 8: expected Epileptic ZT8 9→8. Old K1 rescue/interrupted-trial requirements removed. Current 40–47 parse smoothing booleans robustly, but 48 unconditionally records SMOOTHING_STABILITY as passed with NON_BLOCKING_WARNING; genuine measurement failure must not be certified by this shortcut. Current 34–36 still demand both 250424 low-frequency calibrated protocols, conflicting with October policy that does not force 2.5 Hz. |
| `C/tests/test_clarified_v2.py` | `915896ebefd4fc55cd9ad8849015c533bb76328c9a4f9bc4d8cba61fee3d3d15` | `88828fb4f0d40d189d6ecb7ef7714f9b9d3565a5d7adadb8a9c6da621185afcb` | Line 40: expected Epileptic ZT8 count 9→8; no new explicit 240515 exclusion assertion was added (41 still asserts only 250401). |
| `B/config/manual_qc.csv` | `109b026ccc512bdc4375a75429d7fbd031a4dbdb257df4eee89338ecd46d3dcd` | `7e5ac9dbb5f740d73a34133191c4618b4b857327f6deceda62312d4a4633cd2c` | Old line 2 exclusion of Control ZT3 230925 VH 10Hz_30s all repeats for notebook oscillation removed; active file is header-only. Removal follows no-automatic-noise-exclusion policy but does not recover/validate the missing waveform. |

All other 57 common package files are byte-identical. This includes obsolete 46-animal docs/summary JSONs, calibration-segment rescue rows, and the source producer/consumer/cache logic inspected elsewhere. Their identity to the ZIP proves persistence, not correctness. Package-specific detailed scientific conflicts and proposed repairs belong in `PIPELINE2_OCT13_RECONCILIATION_AUDIT.md` and `PIPELINE2_OCT13_PATCH_MATRIX.csv`.

### Active-only files excluded from the baseline

| Exact active path | Bytes | SHA-256 / relationship |
|---|---:|---|
| `pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/config/Cohort_Final.csv.before_final_policy` | 48315 | `fa19de348e091529ffcd08c3025f5806cee120589ea7e888c1aca35ce1533bfe` |
| `pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/final_preflight.py.before_boolean_fix` | 5504 | `ea8fe486f4de1da3d16a886435deab068de407c7a15bdbdeab74cc07ee74d81c` |
| `pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/final_preflight.py.before_final_policy` | 5735 | `4dadcb0b623a951a02aa04d8f0059b2b16eddd9b7faaae19a4c653f2fbaa333c` |
| `pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_clarified_v2.py.before_240515_exclusion` | 2736 | `915896ebefd4fc55cd9ad8849015c533bb76328c9a4f9bc4d8cba61fee3d3d15` |
| `extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/config/manual_qc.csv.before_230925_restore` | 178 | `109b026ccc512bdc4375a75429d7fbd031a4dbdb257df4eee89338ecd46d3dcd` |
| `extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/doctor.json` | 349 | `5e5050929b470926d5c85b40efb86362b3ab518da432d07af2cb60cfe7a32ad9` |

The cohort `.before_final_policy`, preflight `.before_boolean_fix`, test `.before_240515_exclusion`, and manual-QC `.before_230925_restore` files are byte-identical to their corresponding ZIP members. Preflight `.before_final_policy` is a distinct intermediate patch snapshot. No archive-only source file was missing from either active package.

## Stop boundary

This document records a candidate baseline and future staging procedure only. Preserve source decisions and unresolved scientific failures, review the five new reconciliation deliverables, then obtain specific author approval for the baseline and the first bounded implementation task. No automatic 45-animal GO, full dataset run or calibration certification follows from this inventory.
