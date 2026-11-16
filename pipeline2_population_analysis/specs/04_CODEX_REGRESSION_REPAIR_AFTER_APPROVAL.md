# Codex task template — ONLY after source baseline commit + author approval

The October 13 policy reconciliation has been reviewed by the author. Work on a new dedicated Git revision branch from a commit that tracks the actual scientific source/config/test baseline, not merely the starter documents.

Read `handover/PIPELINE2_OCT13_RECONCILIATION_AUDIT.md` and implement ONLY the specific approved rows from `handover/PIPELINE2_OCT13_PATCH_MATRIX.csv` identified in the author instruction. Do not interpret this template alone as permission to implement any unapproved row.

Bounded implementation order:

1. Write deterministic end-to-end fixtures for cohort, 45 inclusion/2 exclusion, trial aggregation, 4 primary protocols, >=3 robustness points, missing region, EF ratio/log domain, mixed boolean encodings, source-selection/preflight-to-statistics file/column contracts, cache invalidation, segment exclusions and invalid calibration behavior.
2. Repair only the approved code/config interfaces required to pass those tests.
3. Preserve NO_GO for unresolved scientifically material `250424 VH` calibration and `230925 VH 10Hz30` waveform gaps. No fake data, imputation, conversion, or silent criterion relaxation.
4. Execute ONLY small synthetic fixtures and existing low-cost unit tests. Do not launch raw full-cohort processing or statistics.
5. Record test commands, environment, actual stdout/exit codes, modified files, scientific impact and any failures.
6. Show `git status --short`, `git diff --stat`, and text diffs. Leave ALL edits UNCOMMITTED and STOP for author acceptance/rejection.

Large raw recordings, historical run directories and data archives are READ-ONLY. Never delete, overwrite, auto-format, mass-rename, or reset them. The full dataset run requires a later explicit author-approved command and new versioned run path.
