# Codex task — Pipeline 2 October 13 policy reconciliation (READ ONLY)

We are continuing the existing **population/tissue K-buffering Pipeline 2** workspace. Do NOT recreate a new project or initialize a second Git repository. The author already has this root opened in Codex:

`Aiti_Pipeline2_Workspace/`

**This is a source-and-policy reconciliation ONLY. No code changes or scientific reanalysis in this task.**

## Required reading (in order)

1. `AGENTS.md` (existing instructions remain active).
2. `updated_handover/PIPELINE2_AUTHORITY_2026-10-13.md`.
3. `updated_handover/KABEER_RESOLVED_DATA_LEDGER_2026-10-13.csv` and `.md`.
4. `updated_handover/KABEER_HISTORICAL_CALIBRATION_REFERENCES_2026-10-13.csv`.
5. Existing `handover/PIPELINE2_REPOSITORY_MAP.md`, `PIPELINE2_ANALYSIS_STATUS.md`, `PIPELINE2_SCIENTIFIC_AUDIT.md`, `PIPELINE2_COMPLETION_PLAN.md`, `PIPELINE2_OUTPUT_REGISTRY.md` (these are older audits, not current policy).
6. Active unpacked code: `pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/` and base engine `extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/`.
7. **Historical/reference** ZIPs: `pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2.zip` and `pipeline/K_BUFFERING_FULL_DATASET_PIPELINE.zip`. Compare their members with the active code; NEVER overwrite active code by unzipping them.
8. The prior clarified run `extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/full_dataset_clarified_v2_fixed_20260903_114642` and its saved NO_GO preflight/QC records, if present.
9. Inspect the on-disk `Kabeer_data/` directory structurally and selectively for the named exceptional cases. Do NOT mass-read/re-extract raw recordings.

## Frozen author decisions

- 47 candidate folders, **45 included**, excluded Control ZT3 `250401` and Epileptic ZT8 `240515` (entire animal).
- Control included by ZT: `7,8,6`; Epileptic included by ZT: `6,8,10`.
- 43 DH/VH-paired candidates plus 2 single-region animals; 88 expected animal-region datasets; 352 theoretical four-protocol slots, NOT validated counts.
- Animal/date is the provisional biological unit; trials are technical repeats. One usable trial suffices per protocol. DH/VH pairing only within a verified common animal.
- Only `2.5Hz_40s`, `5Hz_20s`, `10Hz_10s`, `10Hz_30s` in the primary K analysis; 100 Hz excluded from primary K. Robustness requires >=3 distinct valid primary protocols.
- EF is accumulation over clearance, with exact operational formula and log-eligibility checks. Preserve reciprocal legacy metrics by unambiguous names.
- Raw-source priority, source domains, historical calibration and QC must be verified against the current `Source_Priority.csv`, code and user ledger; do not silently substitute PXP, DAT, ABF or calibration transforms.
- `230925 VH 10Hz30` unresolved; `250424 VH` calibration not validated. Neither can be made to pass by relaxing gates or inventing traces.

## Scientific/technical audit requirements

A. **Git:** report `git status`, `git branch`, last commit, and tracked-file list. Existing initial commit may track only setup documents. Propose a *source-only* allowlist for a reviewed code/config/test baseline commit; do NOT stage/commit in this task.

B. **Version comparison:** create a file-by-file patch matrix for historical ZIPs vs unpacked active code. Identify later local patches (including 45-cohort changes) and obsolete docs. Do NOT infer authority from filenames or mtimes alone.

C. **Cohort:** reconcile `FinalPrimaryInclude` from October CSV with `Cohort_Final.csv`, included source registry, candidate traces, cached data, summary JSONs, tests and preflight expected counts. Explicitly verify `240515` is excluded across ALL branches, even if old calibration rescue rows exist.

D. **PXP selection:** compare `AuthoritativePXPFilename` to `PXPOverride`, `SelectedPXP`, `FinalPXP`, `Source_Priority.csv` and the reader actually invoked. Flag stale `SelectedPXP` for `240213` and `240214` if the runtime could use it incorrectly.

E. **Calibration/segments:** inspect the current `Calibration_Segments.csv` schema and actual consumers for column-name agreement. Preserve historical sensor assignment; check raw voltage domain, equation, sensor, baseline/zeroing, units, channel, trace-time alignment and source-specific validity. Independently isolate the `250424 VH` anomaly and `230925` VH coverage gap. `KABEER_HISTORICAL_CALIBRATION_REFERENCES_2026-10-13.csv` is a reference/check, NOT validated converted output.

F. **Science/QC:** audit one-trial acceptance; per-trace metric validity; QC warning vs actual measurement failure; oscillation sensitivity for `230925`, `250505`, `250506`; `250506 VH` recording layer; `250415` missing notebook and LOAO; missing-region pairing; the four non-100-Hz protocols; >=3 point robustness. Do not silently exclude a whole animal for a noise annotation.

G. **EF/statistics:** identify the true implemented EF convention, reciprocal legacy EF aliases, log behavior, amplitude/clearance units, biological replicate, repeated-trial aggregation, pairing and CI/PI definitions. Do not compute new results.

H. **Caches/interfaces:** inspect cache fingerprints for omissions of cohort, calibration/source policy, code/config/segment-rule hashes, input identity; inspect whether old cached rows can retain excluded animals. Compare clarified producer filenames/columns with base statistics consumers; identify missing or inconsistent required inputs.

I. **Tests:** map what existing tests currently establish and the missing end-to-end regression coverage. Specifically require synthetic fixtures for all points above BEFORE authorizing any full statistical run.

## Deliverables (new documents ONLY)

Create:

1. `handover/PIPELINE2_OCT13_RECONCILIATION_AUDIT.md` — precise conflicts, actual file/line/function evidence, their risk/priority, what is current/pending, no unsupported conclusion.
2. `handover/PIPELINE2_OCT13_PATCH_MATRIX.csv` — one row per necessary update with active file, old-vs-current policy, proposed change, evidence, tests, approval required, and whether a science output would change.
3. `handover/PIPELINE2_GIT_SOURCE_ALLOWLIST.md` — exact source/config/test/docs paths that should be baseline-tracked; exact raw/run/cache/archive directories excluded; stage instructions, NO `git add .`.
4. `handover/PIPELINE2_REGRESSION_TEST_PLAN.md` — small deterministic fixtures, expected PASS/FAIL, end-to-end contract conditions and negative controls.
5. `handover/PIPELINE2_NEXT_BOUNDED_ACTION.md` — smallest concrete safe implementation task, clear stop conditions, and separate later targeted `250424 VH`/`230925 VH` verification.

## Non-negotiable restrictions

- DO NOT modify code, configs, datasets, calibration equations, QC status, old output tables, tests, figures or existing scientific files.
- DO NOT execute the full V2 runner, raw mass extraction, numerical fitting, statistical bootstraps, calibration transforms on the entire cohort or figure generation.
- DO NOT install packages, change env, stage/commit/merge/push Git or rewrite history.
- DO NOT claim a final 45-animal GO; historical clarified preflight is NO_GO and current full rerun is not evidenced.
- DO NOT convert known calibration failures into warnings solely to pass GO. Genuine waveform/calibration failure must remain a failure or recorded missingness.
- Do not start implementation after audit. STOP for author review with `git status --short` and a concise decision report.
