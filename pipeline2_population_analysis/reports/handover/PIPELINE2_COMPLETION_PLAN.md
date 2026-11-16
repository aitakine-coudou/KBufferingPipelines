# Pipeline 2 bounded completion plan

Prepared 2026-10-09. **Proposal only: no implementation or analysis run is authorized by this document.** The current task stops after the five audit documents. Pipeline 2 is not finalized.

## Starting evidence and decisions

Workspace: `/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace`.

- Base package **B**: `extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE` beneath that root.
- Clarified package **C**: `pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2` beneath that root.
- Legacy complete computation **R0**: `B/runs/full_dataset_20260822_172504`.
- Clarified stopped candidate **R2**: `B/runs/full_dataset_clarified_v2_fixed_20260903_114642`.

R0 contains final and smoke tables in both domains, but belongs to the earlier cohort/protocol/source policy. R2 has 46-ID preprocessing artifacts and a recorded `NO_GO`; its final statistics directories are empty. Current source has a 45-ID ledger and different gates, with no matching completed run. Named “final” files, a directory timestamp or a successful unit test cannot settle this authority conflict.

Before the first execution task, the author needs to nominate the accepted **cohort, raw-source priority and QC policy** from the concrete candidates in this audit:

| Decision | Concrete alternatives/evidence |
|---|---|
| 240515 inclusion | Live ledger excludes it for sensor/calibration discontinuity; September snapshots and delivered 46-ID policy include it with late-K1 recovery requirements |
| Source authority | Handoff/base pipeline primarily use PXP; clarified docs/runner prefer DAT plus historical calibration with PXP fallback |
| 230925 / noisy recordings | Current base manual QC is header-only; delivered backup excluded 230925 VH primary. Current final gate makes smoothing instability nonblocking, while methods docs and saved NO_GO treat it as blocking |
| Biological identity/ZT | Dates are proxy IDs. Confirm actual animal membership, within-animal DH/VH and any cross-date/ZT repetition from source records; do not invent a biological n |
| Final scientific scope | Retain the 15 requested families unless the author explicitly narrows them. Decide whether optional Bayesian/manifold extensions are required; do not expand the core scope automatically |

The accepted source/config/test baseline must then be committed **only with explicit author approval of the file allowlist**. Existing HEAD 141b83c tracks setup/handoff material only. Do not `git add .`; keep raw data, archived collections, `.venv`, waveform caches and bulk runs outside normal tracking. Record source/config/checksum contracts instead. All later revisions belong on a dedicated `codex/` revision branch and remain uncommitted for author review, per AGENTS.md. No Git initialization, staging, commit or branch change was done during this audit.

## First single bounded execution task recommended

**Make the approved cohort/source/QC contract and the preflight-to-statistics file interface internally consistent, using small fixtures only.** This is the smallest useful repair before any scientific rerun.

Inputs: nominated policy above; current C ledger/configs, `apply_clarified_ledger.py`, `final_preflight.py`, `reconcile_sources.py`; B `cli.py` and `plotting.py`; existing tests; immutable R2 summaries for comparison.

Allowed scope after approval:

1. Synchronize cohort expectations and machine-readable metadata to the approved 45- or 46-ID policy; preserve the original files in Git/history and prior runs on disk. Do not quietly re-include/exclude an animal or downgrade a failing gate.
2. Make the producer/consumer contract accept the clarified branch files while retaining explicit `SourceType`, domain and units. Use one reviewed compatibility strategy with an explicit crosswalk; do not rename historical outputs.
3. Verify exclusions apply to every source candidate, not only PXP, and that cached/external rows cannot reintroduce an excluded ID. `reconcile_sources.py` currently filters included IDs on its PXP input; DAT candidates also need an explicit contract check if old artifacts are reused.
4. Add focused fixtures for cohort mismatch rejection, missing-region handling, single-trial aggregation, invalid boolean/QC values, source/domain metadata and the four required statistics input files. Confirm unresolved failures remain visible and block according to the approved policy.
5. Establish a usable isolated environment with documented dependency versions; do not reuse the copied broken `.venv` or install silently over it. Environment setup may need a separately approved network/install command.

Acceptance: a tiny synthetic input can reach statistics input discovery without a raw conversion, refit or final analysis; the contract rejects wrong cohorts/units/missing branches; tests and a textual source diff are reviewable. Show `git status --short`, `git diff --stat`, and relevant `git diff`; stop with uncommitted changes. Do not run the full shell runner, scan/re-extract all animals, calibrate recordings, or generate statistics/plots. This task does **not** certify calibration or resolve the saved scientific NO_GO.

No new raw recordings are needed for this first task. It depends on author policy/identity clarification and baseline approval, not on more compute.

## Ordered remaining tasks

Each row is a later bounded task with a review gate. A newly authorized run directory is required before writing scientific outputs. Never overwrite R0, either September directory, raw data, historical calibrations or reference tables.

| Order | Work and exact limit | Acceptance/stop condition | New raw inputs? |
|---|---|---|---|
| **1** | Contract repair described above | Source/QC/cohort decisions explicit, interfaces tested with fixtures, uncommitted diff reviewed | No; author decisions/identity records required |
| **2** | Historical-calibration fidelity repair only. Resolve expression selection, voltage units/numerator scaling, zero reference and operational sensor segments. Start with already-present Control 240220, Control 240325 and Epileptic 250121; include 230925/230926 proxy and 250424 fallback as targeted cases.240515 only if retained | Historical expression semantics preserved; conflicting equations rejected or source-resolved; negative total-baseline labels explained/corrected; representative candidate output compared with stored-wave/history evidence. Synthetic calibration tests plus bounded source comparison, no whole-cohort application | Existing files appear sufficient for diagnosis; missing sensor/offset provenance may require author records. No substitute calibration |
| **3** | Resolve remaining source/QC cases and produce a traceable deterministic extraction candidate for the approved cohort. Begin with 230925 primary,250424 VH, noisy 250505/250506, missing-notebook 250415, added Control 240430/240502; 240515 contingent on inclusion. Reuse existing extracted inputs only after hash/config/code compatibility and current inclusion are demonstrated | Approved primary coverage; per-metric tau/AUC/undershoot eligibility; smoothing and layer/no-notebook sensitivities; explicit missing loads; every source and calibration mapped to animal/protocol/trial. Gate is scientifically reviewed before statistics. Repair cache invalidation/path portability before reuse | Likely no new recordings. Source identity or unresolved historical calibration evidence may be needed; retain explicit missingness if unrecoverable |
| **4** | Complete the missing statistical/phenotype contract using extracted candidate tables. Specify and implement absolute-clearance/amplitude scaling and accumulation-clearance kappa/beta; review relative-vs-absolute burden for resilience; define small-N cross-ZT inference, healthy-reference uncertainty/cross-fitting and multiplicity. Limit changes to these declared gaps and their tests; omit optional manifold unless explicitly retained | Estimands, units, load definitions, animal-level strata, minimum distinct loads and uncertainty methods approved; synthetic known-answer checks; no trial pseudoreplication; complete versioned eleven-component export schema with metadata and QC. Existing columns preserved or mapped explicitly | No, provided extracted metrics and animal identity are adequate. Sparse data may require non-estimable outputs rather than a new fitted value |
| **5** | Run the approved statistical scope on frozen candidate extraction: one bounded low-iteration smoke run, inspect it, then one authorized full run. Record bootstrap/permutation/posterior seeds, iterations, command, input/source/config hashes and environment before execution | Traceable outputs for each required family; matched animal counts; reference overlap/rank; failure handling; independent numerical checks. Perform required animal-LOO, four-vs-five-protocol, source/calibration, smoothing, layer and missing-notebook sensitivity comparisons at approved scope | No additional recordings unless a declared scientific estimand cannot be supported |
| **6** | Certify and package final reference/export artifacts. Validate exact schema, unique keys, units/domain, per-feature n, QC/missingness, all eleven phenotype components, centers/biological SD/CI/PI. Compare candidate tables/figures with their source and historical outputs; obtain author review | Complete versioned downstream contract and reproducibility manifest; candidate visual/source comparison for any new figures; no nominal-p or causal overclaims. Author-approved final set only then marked finalized | No |

Orders 2–3 precede concentration-domain inference. Orders 1–3 must also resolve whether old cached outputs can be reused. Order 4 is specification/implementation on extracted data, not permission to launch speculative model fitting or extend Pipeline 1. Where statistical assumptions cannot be justified at the available animal n, report a descriptive/non-estimable result and its limit instead of forcing a complete numeric vector.

## Required execution/provenance contract

For each later output table, record exact input file hashes and relative source mappings, source/config commit or content hash, full command, effective parameters, calibration branch/sensor/offset policy, inclusion/QC decision, experimental unit, sample sizes and run identity. Separate raw voltage, stored historical PXP K and calibrated-DAT provenance even when legacy labels are retained for compatibility.

Capture environment and source/config snapshots at run start, including failures; the current end-only snapshot is insufficient. Input hashes must include content, not just path/mtime or the path of a config file. Keep raw files where they are; a checksum manifest is sufficient for version control. Never reuse a cache merely because its version string matches.

Preserve the semantics of canonical `EF_AccumulationOverClearance`, positive-only logEF, direct `T1e_Direct_s` versus fitted `TauDecay_s`, baseline-relative concentration excursion, fixed-window exposure and censored/absent undershoot. Keep protocol-drive metadata distinct from measured amplitude. All inferential resampling must operate on actual animal identities with correct region/ZT dependence.

The detailed evidence is in [repository map](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/handover/PIPELINE2_REPOSITORY_MAP.md), [analysis status](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/handover/PIPELINE2_ANALYSIS_STATUS.md), [output registry](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/handover/PIPELINE2_OUTPUT_REGISTRY.md), and [scientific audit](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/handover/PIPELINE2_SCIENTIFIC_AUDIT.md). This plan ends at author review; no execution task has been initiated.
