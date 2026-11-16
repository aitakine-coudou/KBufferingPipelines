# Pipeline 2 repository map

Audit date: 2026-10-09. Scope: documentation and scientific provenance only. Pipeline 2 means population/tissue extracellular K; Pipeline 1 remains the separate cell-level model. The original handoff is unchanged.

## Root and Git baseline

The actual workspace and Git root are `/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace`. Only one `.git` marker was found beneath this root. Current branch: `pipeline2-finalization`. HEAD: `141b83c` (`pipeline2: baseline before analysis finalization`). No Git operations that change the index, commits, branch, or remotes were performed.

The commit tracks 11 setup/handoff/prompt files, **not the scientific source, configurations, tests, data or runs**. The accepted scientific code baseline required by AGENTS.md has therefore not yet been established. Initial `git status --short` was:

```text
?? Kabeer_data/
?? Pipline2_original_promt.pdf
?? extra-analysis/
?? pipeline/
```

The existing `.gitignore` has example patterns `data/raw/`, `results/runs/`, and `outputs/generated/`; these do not cover the actual raw/run locations. Do not stage an entire untracked tree. Explicit approval and a reviewed source-only allowlist are needed before a baseline commit. The audit's five documents remain uncommitted.

## Actual directory inventory

Paths below are relative to the absolute root above. Counts are filesystem inventories, not animal counts. Byte totals exclude `.venv` and `__pycache__` where applicable; archives are counted as files without expanding their contents.

| Actual location | Observed contents | Role and write policy |
|---|---|---|
| `AGENTS.md`, `prompts/01_CODEX_TAKEOVER.md` | Repository policy and this audit's specification | Read only |
| `handover/` before audit | `POPULATION_PIPELINE_HANDOFF.md`, `ORIGINAL_POPULATION_HANDOFF.docx` | Historical sources, read only; only the five requested new audit documents may be written |
| `prompts/` | Seven files, including expanded handoffs, conceptual/history notes and next-task template | Background/specification, not execution proof; historical chats were not read end-to-end |
| `Kabeer_data/` | 509 files, 27,399,114,764 bytes; `Control Experiment/`, `Epileptic Experiment/`, and additional material | Raw/calibration/notebook/experiment-ledger sources: read only |
| `pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/` | Clarified upgrade source, config, tests, docs, delivery hashes and policy backups | Candidate active layer; not a standalone replacement for the base package; read only this task |
| `pipeline/` as a whole | 39 files, 557,521 bytes including a delivery ZIP | Source/package material, not a new Git root |
| `extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/` | Base source, CLI, environment, configs, tests, delivery validation records, and three run directories | Required dependency of clarified layer; read only |
| `extra-analysis/Kabeer_data_essential/` | Earlier subsets, duplicated raw/calibration material, archives | Historical/reference collection, not automatically the authoritative data root |
| `extra-analysis/` as a whole | 2,648 files, 14,653,566,745 bytes excluding environment/cache; delivery/result ZIPs | Prior outputs and archives: read only |
| `Pipline2_original_promt.pdf` | 772,046 bytes | Historical prompt source, not a run record |

There is no actual root-level `data/`, `results/`, `reports/`, or `tests/` tree of the sort illustrated in README_SETUP.md. Tests and results live inside the two packages. The README_SETUP.md statement that no actual code/data/results were supplied describes the starter, not this populated workspace.

Raw source extension inventory: 57 PXP, 104 DAT, 230 ABF, 29 RLT, 49 DOCX, 7 XLSX, 10 IBW, 7 ITX, plus images, archive and other historical files. The hierarchy audit uses manifest IDs, not these counts.

## Source versions and authority

Use these exact abbreviations throughout this document:

- **B** = `extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE`
- **C** = `pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2`
- **R0** = `B/runs/full_dataset_20260822_172504`
- **R1** = `B/runs/full_dataset_clarified_v2_20260902_221905`
- **R2** = `B/runs/full_dataset_clarified_v2_fixed_20260903_114642`

| Candidate | Declared identity | Observed authority/evidence |
|---|---|---|
| Base package B | `pyproject.toml` version `2026.8.21`; extraction `2026-08-21-full-dataset-pxp-v1`; statistics `2026-08-21-full-dataset-smallN-inference-v2` | R0 has extraction and analysis summaries plus tables and success markers. Legacy completed computation, not approved final clarified analysis |
| Clarified layer C | `VERSION.json`: `2026-09-02-source-reconciled-v2` | Runner requires B. Current source differs from delivered ledger/preflight/test; unchanged version label does not identify the exact policy |
| Common trace engine | `2026-07-22-barium-included-dat-fallback-v1` | `B/src/kbuffer_full/local_trace.py` and `C/engine/k_buffering_local_pipeline.py` have identical SHA-256; wrappers alter canonical aliases and source policy |
| R1 | 46 included date IDs, four-protocol reconciled data | Preprocessing artifacts exist; preflight, analysis, robustness and provenance directories are empty. Stopping cause is not established by a terminal log |
| R2 | 46 included date IDs, four-protocol reconciled data | Saved `01_final_preflight/FINAL_PREFLIGHT_STATUS.json` is `NO_GO` (11/18 passed). Analysis and provenance directories are empty |
| Current policy files | 45 included date IDs | Current C ledger excludes Epileptic ZT8 `240515`; `apply_clarified_ledger.py` still expects 46. No matching completed 45-ID run found |
| Archived ZT3 packages | ZIP-contained earlier studies, including a +250401 branch | Historical candidates only; differing cohorts/calibration branches. See output registry |

**No source found in the task instructions explicitly nominates one of these exact run/policy combinations as the author's accepted final version.** Folder names, timestamps, `fixed`, and historical README claims cannot resolve this. Preserve all candidates until author review.

Read-only delivery-hash comparison found 26/27 base entries matching; the mismatch is `B/config/manual_qc.csv`, now header-only compared with the delivered 230925 VH primary exclusion. Clarified delivery hashes match 29/32 entries; mismatches are `C/config/Cohort_Final.csv`, `C/scripts/final_preflight.py`, and `C/tests/test_clarified_v2.py`. Delivery paths under `/mnt/data/` were mapped by package-relative suffix for comparison, without modifying the checksum lists.

Current SHA-256 anchors (audit observations, not historical execution signatures):

| File | SHA-256 |
|---|---|
| `B/src/kbuffer_full/pipeline.py` | `82b1737f4cf7ce96eb1b12d00e0094b3c08ba8fb5f54b34d3187a830b2b75976` |
| `B/src/kbuffer_full/statistics.py` | `82b97b9c252b8a770ea93680faa61f6857a1054a84c46ee6e2fd6cf400208290` |
| `B/src/kbuffer_full/local_trace.py` and `C/engine/k_buffering_local_pipeline.py` | `6be9c7e428c19aea24f32bffa7bba91fba80d1e42bd3d91bfb4faf15503d7fcd` |
| `B/config/manual_qc.csv` | `7e5ac9dbb5f740d73a34133191c4618b4b857327f6deceda62312d4a4633cd2c` |
| `C/config/Cohort_Final.csv` | `dcdacf31b307a2b662f80568ec2aa4c43498eaba6632ff8f41f390d6838735da` |
| `C/scripts/final_preflight.py` | `a34ad8dcbc51784c7076f9e69dbb90fbd4f9c4ef48854026f0df5f4a36ddef2c` |
| `C/scripts/extract_calibration_provenance.py` | `9ca405db8ef49eb9245f3035be4fee3d1a6b04a21608ce2dfb1e86bb505648b8` |
| `C/scripts/calibrate_dat_from_history.py` | `b8cb5817c291282c556b20c697b17cdaf3f1f284050d0ae9bac30df3a3572843` |
| `C/scripts/reconcile_sources.py` | `ef8630dadf7a451e72aaba123fee67c2b455309f70254ffc330643dbd964fca8` |
| Original handoff DOCX | `ded209058ecd76344af31bd21e7c430b5e12c646357dc4092fd78f4cc57e8c1e` |

Policy backups exist as `C/config/Cohort_Final.csv.before_final_policy`, `C/scripts/final_preflight.py.before_boolean_fix`, `C/scripts/final_preflight.py.before_final_policy`, `C/tests/test_clarified_v2.py.before_240515_exclusion`, and `B/config/manual_qc.csv.before_230925_restore`. They establish differing file content, not who approved it. No project notebooks (`.ipynb`) were found in the unpacked source inventory.

## Entry points, configurations and data flow

| Entry point/source | Function and dependency |
|---|---|
| `B/bin/kbuffer` → `src/kbuffer_full/__main__.py` → `cli.py` | Shell wrapper sets source PYTHONPATH and invokes active `python`; subcommands `doctor`, `scan`, `probe-pxp`, `extract`, `analyze`, `run` |
| `B/run_full_dataset.sh` | Doctor/scan and prints later extraction/analysis commands; not an unconditional full run |
| `B/src/kbuffer_full/pipeline.py` | Date discovery, manifests, timing/QC selection, PXP extraction and trial aggregation |
| `B/src/kbuffer_full/igor_pxp_reader.py`, `protocols.py` | Local PXP reader and standard waveform/protocol-name mapping |
| `B/src/kbuffer_full/local_trace.py` | DAT reader and kinetic processing engine reused by PXP wrapper |
| `B/src/kbuffer_full/statistics.py`, `plotting.py` | Animal-level statistical tables, domain figures and cross-domain comparison |
| `B/config/timing_overrides.csv`, `manual_qc.csv` | Timing and manual exclusion/inclusion; content must be bound to each run |
| `C/run_clarified_full_dataset.sh` | B scan/extract → clarified ledger → DAT extraction → ABF audit → historical equation extraction/application → source reconciliation → gate → smoke/final statistics → non100Hz robustness |
| `C/scripts/apply_clarified_ledger.py`, `build_clarified_ledger.py` | Frozen cohort/source-rule handling; generator and consumer still contain 46-ID assumptions |
| `C/scripts/extract_dat_primary_protocols.py` | DAT four-protocol selection, timing, trial QC, waveform cache, smoothing sensitivity |
| `C/scripts/audit_abf_sources.py` | ABF inventory/header/tag audit; not event-aligned physiological extraction or a full calibration reconstruction |
| `C/scripts/extract_calibration_provenance.py` | Uses OS `strings` to recover PXP-history equations and zeroing commands |
| `C/scripts/calibrate_dat_from_history.py` | Applies selected equations to DAT; scientific defects detailed in scientific audit |
| `C/scripts/reconcile_sources.py` | DAT/PXP selection and one-trial-compatible aggregation; output/CLI filename mismatch remains |
| `C/scripts/final_preflight.py` | Current 45-ID policy and weakened smoothing gate; differs from R2 saved 46-ID gate |
| `C/scripts/analyze_robustness_non100hz.py` | Minimum-three-of-four protocol robustness with leave-one-protocol-out diagnostics; no executed clarified output found |

C configuration includes `Cohort_Final.csv`, `Calibration_Segments.csv`, `Protocol_Rules.csv`, `QC_Rules.csv`, `Source_Priority.csv`, `Resolved_Ambiguities.csv`, `Final_Ambiguity_Audit.csv`, `Remaining_Human_Clarifications.csv`, `LEDGER_SUMMARY.json`, and `K_BUFFERING_FINAL_CLARIFIED_DATA_LEDGER.xlsx`. These are not mutually synchronized: summary/docs still describe 46 while live cohort CSV has 45. The existence of a config row does not prove its rule is consumed by code.

No formal downstream schema validator or versioned phenotype schema was located. Contracts currently reside in hard-coded columns, CSV headers, protocol mappings and documentation. In particular C emits `RawVoltage_Reconciled_*`/`HistoricalCalibratedK_Reconciled_*`, while B `cli.py:66-69` requires `VoltagePXP_*`/`ExactHistoricalK_*`. Both clarified run directories lack the latter aliases.

## Environment and reproducibility

B `pyproject.toml` requires Python ≥3.10 and lower-bounded numpy, pandas, scipy, matplotlib, statsmodels, scikit-learn, python-docx. C `requirements_addon.txt` adds openpyxl and repeats unpinned dependencies. `bootstrap_environment.sh` would install packages and compile sources; it was not run.

A copied environment exists at `B/.venv`, but all its Python links resolve to missing `/opt/anaconda3/bin/python3`. `pyvenv.cfg` records Python 3.12.2 and an old `/Users/tng/...` workspace. `B/doctor.json` instead records Python 3.12.13 and a historical `/Users/tng/.../Kabeer_data` path. Neither certifies a usable environment here. Audit stdlib commands used Python 3.12.11; no package/environment installation or scientific imports were performed. The bundled PXP and DAT reader code exists; live reader functionality remains untested. A production RLT coefficient reader/reconstruction path was not found in the active runner.

R0 summaries record 20,000 bootstrap iterations and seed 20260821; its smoke stage records 500. This is useful execution evidence, but there is no located shell transcript, run-bound source snapshot, complete dependency freeze, or raw-content checksum manifest. R1/R2 `provenance/` directories are empty. C's provenance capture occurs only after statistics, so an early stop leaves no environment snapshot. Its proposed checksum command also includes the provenance directory that contains the checksum output itself; it is not a reliable full raw/code/output signature.

B `pipeline.py:327-331` fingerprints source **path, size, mtime, manifest, timing/QC path strings and version label**, not raw bytes, timing/QC file contents or source code. `extract_dataset:476-480` concatenates all cache trial CSVs without re-filtering to current included IDs. Reusing an output/cache tree can therefore leave stale data after QC/code/inclusion changes. Any future run needs a newly authorized versioned destination and tested cache invalidation; do not overwrite R0/R1/R2.

## Test evidence and audit verification limits

B has five unit tests in `tests/test_protocols.py` and `tests/test_scan.py`. C has six tests in `tests/test_clarified_v2.py`. Delivery validation documents claim earlier passes. `B/VALIDATION_SUMMARY.json` and `B/docs/REGRESSION_VALIDATION_240319.csv` preserve a six-metric, 20-trace comparison with zero recorded differences for one example; they are not validation of every later output or changed policy.

This audit parsed 22 project Python sources/tests with Python `ast.parse` without importing them; all parsed. No unit tests, compileall, PXP conversion, calibration application, stochastic fitting, statistics generation, or plotting were run. Existing tabular artifacts were read with stdlib tools for counts, consistency and provenance checks. Raw recordings were inventoried by path/metadata, not read end-to-end. Archive table members were inspected in memory where needed; raw archives were not unpacked.

The status, output registry, scientific audit and completion plan are the remaining four requested documents in this directory. They distinguish observed artifacts, source implementation, prior execution records and independent validation rather than treating them as equivalent.

## Audit change review

The final workspace comparison found exactly the five requested new `handover/PIPELINE2_*.md` documents, no removed files, and no changes in size or modification time for any pre-existing non-Git file. The original DOCX hash still matches the anchor above. This is a metadata scope check, not a new full raw-content hash validation. All 58 absolute local links in the five documents resolve.

`git status --short` shows the original four untracked entries plus the five new audit documents. `git diff --stat`, tracked textual `git diff`, and staged `git diff --cached --stat` are empty, because the new documents are untracked. Documentation additions were separately reviewed with `git diff --no-index /dev/null <document>`; nothing was staged to make them appear in the tracked diff. No existing code/configuration, calibration, raw recording, output table, plot, or historical handoff was changed.
