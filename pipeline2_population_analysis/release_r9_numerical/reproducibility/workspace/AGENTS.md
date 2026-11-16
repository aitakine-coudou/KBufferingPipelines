# AGENTS.md — Population K-buffering analysis (Pipeline 2)

## CURRENT AUTHORITATIVE POLICY — 2026-10-13 (read before all other handovers)

Before any Pipeline 2 work, read `updated_handover/PIPELINE2_AUTHORITY_2026-10-13.md`, `updated_handover/KABEER_RESOLVED_DATA_LEDGER_2026-10-13.csv` and `.md`, and `updated_handover/KABEER_HISTORICAL_CALIBRATION_REFERENCES_2026-10-13.csv`. These establish the final 45-animal source/cohort decision policy but **do not certify** concentration values or a successful final preflight. Exclude Control ZT3 `250401` and Epileptic ZT8 `240515` completely from primary analysis. No automatic GO, no re-introduction from historical caches or 46-cohort runs, and no silent change to calibration/source choice. This October-13 policy takes precedence over earlier V2 README/status summaries; executed raw data/code/test evidence remains the authority for actual measurements and computation.

`prompts/03_CODEX_OCT13_READONLY_RECONCILIATION.md` is the next *read-only* takeover task. Do not implement any patch, run the full dataset, stage/commit Git or overwrite source data without specific later author approval. The base engine is `extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/`; active clarified code is `pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/`; older ZIPs inside `pipeline/` are reference snapshots, never overlays. Preserve the existing `.git` repository and its history.

## Scope and naming

This repository is for the **population/tissue extracellular K+ analysis pipeline**, called **Pipeline 2** by the author. It is distinct from the cell-level reduced astrocyte mechanism/model analysis (Pipeline 1).

The original handoff has a conflicting numbering statement at its end. Preserve the original unmodified as a historical source, but follow the author's present naming convention above. Do not silently transfer model-simulation tasks from Pipeline 1 into this repository.

This pipeline analyzes DH/VH hippocampal extracellular-K recordings in Control and Pilocarpine cohorts at ZT3, ZT8 and ZT15. Primary outcomes include transient kinetics, effective-buffering balance, load dependence, robustness, resilience, vulnerability and reference distributions intended for downstream model comparison.

## Source navigation

For initial scientific takeover, consult `handover/POPULATION_PIPELINE_HANDOFF.md`, then inspect actual scripts, data manifests, calibration records, run configurations, result tables and tests. The handoff is a **specification/summary**, not proof that every analysis has been executed.

Do not read all historical chat logs or raw data end-to-end for unrelated changes. Locate task-relevant evidence first.

## Evidence and execution states

Always distinguish:

- `DESCRIBED`: appears in handoff/documentation;
- `IMPLEMENTED`: code or configuration exists;
- `EXECUTED`: matching command/run log and output exist;
- `VALIDATED`: tests and independent/sanity checks passed for that exact output;
- `PENDING`, `FAILED`, or `[TO VERIFY]`.

A named output table does not establish that it exists. A present script does not establish that it ran. A successful import/unit test does not establish scientific validity.

## Primary experimental hierarchy

Experimental hierarchy: `Condition → ZT → Animal → DH/VH → protocol → technical trial`.

- Biological replicate: **animal**, not technical trial.
- DH and VH are paired **only when measured within the same identified animal**.
- Control and Pilocarpine animals are independent cohorts.
- Check animal identity, possible repeated ZT/protocol structure, missingness and pairing before selecting inferential models.
- Keep technical within-animal variability separate from between-animal biological variability.
- Never infer animal counts from trial or file counts.

## Input authority and calibration

Primary inputs described in the handoff: Igor Pro PXP; historical K-electrode calibration; ABF/RLT calibration records when required; QC/provenance notebooks; DAT as validation/fallback.

Keep **VoltagePXP** and **ExactHistoricalK** as distinct analysis domains with explicit provenance and unit labels. Do not silently convert a voltage-domain result into physiological mM units, or replace an historical calibration with a newer plausible calibration. Identify which sensor/date/animal/protocol each calibration belongs to.

If PXP/ABF/RLT readers or dependencies are missing, report the blocker. Do not substitute unrelated formats or approximate converted data without author approval.

## Core metric rules

The handoff lists: `K_peak`, `RiseTime_25_75`, `DecayTime_75_25`, `RiseRate`, `ClearanceRate`, `t1/e`, decay `tau`, exposure/AUC, undershoot and the EF balance metric.

- Verify exact operational windows, baseline, threshold-crossings, sign, units, smoothing and estimators in code.
- Verify the claimed identity `EF = RiseRate / ClearanceRate = DecayTime_75_25 / RiseTime_25_75` against how both rates are actually implemented; the equality requires compatible definitions.
- EF is a **rise-to-clearance balance**, not an automatic ranking of homeostatic quality.
- Use `log(EF)` only when EF is positive and the transformation is appropriate; report zero/missing/invalid handling.
- Do not treat a threshold crossing as an exponential-fit time constant. Keep `t1/e` and fitted `tau` distinct when their implementation differs.
- Keep absolute K concentration/amplitude in mM and concentration clearance in mM/s only when justified by the calibrated concentration-domain pipeline.

## Load, reserve, and scaling inference

The handoff defines Wallraff-type amplitude-conditioned recovery, Buskila-type absolute clearance scaling, an accumulation-clearance scaling law, robustness, resilience and vulnerability.

Before interpreting them:

- Verify **Load** is explicitly defined for every robustness calculation (protocol drive versus observed K amplitude must not be conflated).
- Verify the exact robustness derivative/slope estimator and animal-level replication.
- Verify the healthy reference and matching strata used for amplitude-conditioned resilience.
- Verify that vulnerability has an operational estimator (not just a conceptual definition) and that signs/directions agree with the source.
- Distinguish fitted associations from causal astrocyte mechanism inference; tissue K dynamics reflect neuronal drive and multiple regulatory processes.
- Do not introduce comparative claims without supported, matched comparisons and correct units/denominators.

## Statistics

- Primary statistical inference is at animal level, with paired DH/VH contrasts only when both regions exist in that animal.
- Do not resample trials as independent biological n.
- Distinguish SD, SE, confidence interval and prediction interval. A CI for a group mean is not a biological prediction interval.
- Record exact hierarchical bootstrap/permutation strata, units, seeds and sample sizes for executed analyses.
- Do not assume nominal p-values have been multiplicity-adjusted unless code/report proves it.
- For sparse within-animal load levels, report unstable estimates or missing derivatives rather than filling them with a plausible number.

## Repository and output discipline

- Treat raw recordings, recovered calibrations, source notebooks, original external reference tables and prior validated results as READ ONLY.
- Never overwrite a prior run directory or calibration record. Write new outputs to a separate versioned run directory only after authorization.
- Never delete files, regenerate the entire pipeline, mass-rename directories or auto-fix data silently.
- For each output table, track input file hashes, transformation script, parameter configuration, calibration branch, QC status, analysis unit and run identity.
- Keep results from different calibration branches comparable but not interchangeable.
- Treat downstream handoff tables as scientific interfaces: preserve exact column names/units when revising, or add an explicitly versioned schema/crosswalk.

## Git and author approval

- One Git repository at the **actual Pipeline 2 code/workspace root**; never create a nested repository by accident.
- Commit the current accepted code/config/test/documentation baseline BEFORE any changes.
- Keep large raw recordings and bulk analysis outputs outside normal Git tracking; retain checksum/manifest files and code/config contracts instead. Never remove or move source data merely for Git.
- Every subsequent change should be in a dedicated revision branch and remain **uncommitted for author review**.
- Show `git status --short`, `git diff --stat`, and relevant textual `git diff` before approval.
- Binary figures/results require new candidate assets plus a visual/source comparison; Git cannot line-diff them.
- Do not stage/commit/merge/push changes without explicit approval. Do not use destructive Git cleanup commands.

## First-session limit

The first Codex run is a **read-only takeover audit**. It may create documentation under `handover/` but must not change existing code, raw inputs, calibrations, scientific result tables or plots. It must not run bulk analysis/recalibration until the author approves an exact bounded plan.

## Completion criterion

Pipeline 2 is considered finalized only when the author-reviewed set of analyses is fully implemented and traceably executed, quality-controlled, summarized at the correct experimental level, tested/sensitivity-checked where required, and exported with reproducible population-reference and downstream phenotype contracts.
