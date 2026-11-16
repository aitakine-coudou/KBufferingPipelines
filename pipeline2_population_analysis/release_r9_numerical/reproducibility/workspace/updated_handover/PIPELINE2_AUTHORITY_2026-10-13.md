# Pipeline 2 — authoritative 2026-10-13 cohort and provenance policy

**Scope:** Population/tissue extracellular K+ Pipeline 2, not the separate cell-level model Pipeline 1.

This file is an author-decision override for older Pipeline 2 README, audit and run-policy text. It is NOT a validated numerical-output ledger and does not mean final preflight has passed.

## Policy source of truth

Read together, in the exact existing workspace folder `updated_handover/`:

1. `KABEER_RESOLVED_DATA_LEDGER_2026-10-13.csv` — authoritative per-animal inclusion/source/exception decisions.
2. `KABEER_RESOLVED_DATA_LEDGER_2026-10-13.md` — interpretation, counts, unresolved checks.
3. `KABEER_HISTORICAL_CALIBRATION_REFERENCES_2026-10-13.csv` — historical calibration reference values and equations. Comparison anchors, NOT certified mM outputs.

Older Clarified V2 ZIPs, README summaries, run reports and preflight records are versioned historical evidence. Do not treat a `final` filename as later or more authoritative than this policy.

## Confirmed cohort decision

- Candidate date/animal folders: **47**.
- Final included: **45**; excluded completely: **Control ZT3 `250401`** and **Epileptic ZT8 `240515`**.
- Included counts: Control ZT3 **7**, ZT8 **8**, ZT15 **6**; Epileptic ZT3 **6**, ZT8 **8**, ZT15 **10**.
- Expected animal-region observations: **88** (43 paired-region animals and two single-region animals). Four primary protocols imply a theoretical maximum of **352** animal-region-protocol slots; these are NOT certified valid traces.
- One usable technical trial is enough for a given animal-region-protocol estimate; repetitions are not independent biological n.
- DH/VH pairing only within the same identified animal. A date folder is a proxy biological unit pending independent confirmation of animal identity/cross-ZT reuse.

## Primary analysis conventions

- Primary protocols: `2.5Hz_40s`, `5Hz_20s`, `10Hz_10s`, `10Hz_30s`.
- `100Hz_1s` is NOT a primary K/robustness protocol; retain for LFP/conditioning or explicitly named sensitivity analyses.
- Robustness requires **at least 3 distinct valid primary protocols** per animal-region. Missing points are not to be imputed.
- Effective buffering convention: `EF_AC = RiseRate / ClearanceRate = DecayTime_75_25 / RiseTime_25_75` only where the operational rate definitions satisfy that identity. Preserve any reciprocal older EF variable with distinct naming. Log EF only for valid positive values.
- Keep voltage-domain features separate from successfully calibrated `ExactHistoricalK` concentration features. Without validated calibration, do not label measurements mM or mM/s.
- Preserve earlier outputs read-only; no raw-source modification, blind historical-ZIP reinstall, or full dataset run until preflight/contract checks and author review.

## Cases requiring targeted, documented handling

- **Control ZT3 `230925`, VH:** maintain animal, preserve historical 230926 calibration provenance; independently recover/verify primary `10Hz_30s` waveform and QC. No automatic noise exclusion.
- **Epileptic ZT8 `240515`:** fully excluded by later author decision. Older K4/K1 rescue `Calibration_Segments.csv` entries remain historical; the pipeline must not require, regenerate, or re-include them for the primary cohort. Historical candidate/cached data must never silently reintroduce this animal.
- **Epileptic ZT15 `250424`, VH:** included but calibration-blocked. Preferred K2 sensor ABF `25424003.abf` per notebook; mismatched DAT amplitude estimates must NOT be relabelled as validated K. Validate PXP raw/stored K and corresponding sensor equation with provenance; do not force agreement. Recover `5Hz_20s` only if valid. Do not force `2.5Hz_40s`; three valid primary protocols suffice for robustness.
- **Epileptic ZT8 `250505`/`250506`:** noise/oscillation labels require processing sensitivity, not blanket biological exclusion. For `250506` VH, preserve stratum-oriens/near-CA2 layer sensitivity.
- **Epileptic ZT8 `250415`:** include selected full PXP despite missing notebook; sensitivity/leave-one-animal-out comparison needed.
- **Epileptic ZT3 `240516`:** VH only. **Epileptic ZT8 `250128`:** DH only. Include in relevant marginal analyses, not within-animal DH/VH paired contrasts.
- **Control ZT8 `240213`/`240214`:** use `Redo_Experiment_13.pxp` and `Redo_Experiment_14.pxp`; verify the actual consumer uses `FinalPXP` or approved override rather than stale `SelectedPXP` entries.

## Verified source-version conflicts in supplied snapshot

- The unpacked `pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/config/Cohort_Final.csv` **already has 45 included rows** and excludes both `250401` and `240515`.
- The same unpacked package's README, `config/LEDGER_SUMMARY.json`, `LAST_AMBIGUITY_CHECK.json`, `docs/FINAL_AMBIGUITY_AUDIT.md` and some older records still describe the former **46-animal** policy; these cannot be final numerical authority.
- `config/Calibration_Segments.csv` still contains old `240515` rescue lines; preserve as historical records but eliminate them from active primary-cohort requirements.
- The older `pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2.zip` differs from the unpacked working copy in at least `config/Cohort_Final.csv`, `tests/test_clarified_v2.py`, and `scripts/final_preflight.py`. NEVER unpack it over the working code without a reviewed diff.
- The original 2026-10-09 handover audits report a stopped clarified run with `NO_GO`. That is NOT proof of a `GO` or of valid current 45-animal mM features.

## Execution and author-review boundaries

1. **Read-only reconciliation first:** inspect both ZIPs, the unpacked directories, existing run diagnostics, this policy and current data manifests. Write a conflict/patch matrix without editing scientific inputs.
2. **Version-control baseline:** author reviews tracked source/config/test/document files; create a real source baseline commit BEFORE applying any scientific code patch.
3. **Bounded repair + regression tests:** approved code changes stay uncommitted; test cohort/exclusion, calibration segments, source/domain choice, boolean parsing, QC warnings vs failures, cache-key policy, pipeline interface and critical cases with tiny fixtures.
4. **Targeted scientific QC:** independently verify `230925 VH 10Hz30` and `250424 VH` using raw sources. Failure remains visible. No imputation/forced calibration.
5. **Fresh preflight:** author approves bounded fresh run directory and exact command. Only after passing and reviewing it may downstream statistical runs be authorized.
6. **Final statistics:** preserve animal-level units, four protocol definitions, EF direction, load-conditioned interpretations, domain/units and schema. Final deliverables require manifest, independent checks and author approval.

**No automatic `GO`. No indiscriminate `git add .`. No Git history rewriting, blind script/package overlay, source deletion, or reusing mismatched cached results.**
