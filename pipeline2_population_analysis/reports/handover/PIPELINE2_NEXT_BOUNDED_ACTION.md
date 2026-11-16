# Pipeline 2 — next bounded action after October 13 reconciliation

Prepared 2026-10-14. **Proposal only. This audit stops for author review; no implementation or Git action has started.**

The cohort is settled at45 included animals. Do not ask the author to decide45 versus46 again. Control ZT3 250401 and Epileptic ZT8 240515 are fully excluded; source filename substrings must not exclude other animals such as Epileptic ZT15 250402, whose authoritative PXP filename contains250401. The October policy does not certify measurements or a final GO.

## Immediate next task: separately approved scientific source baseline

Review the five reconciliation documents and the exact88 paths in [PIPELINE2_GIT_SOURCE_ALLOWLIST.md](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/handover/PIPELINE2_GIT_SOURCE_ALLOWLIST.md). The current Git commit `141b83c0fd34ee4594c77ba9e6425a35654633fe` tracks11 setup/reference files only. Use the existing repository at `/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace`; do not initialize or overlay anything.

After explicit author authorization, establish a source/config/test/documentation baseline of the **observed current bytes**, including known defects, before scientific code repairs. Review exact staged paths, `git diff --cached --stat` and textual diffs before the separately authorized commit. Raw sources, historical outputs, environments, archives and caches remain unstaged. Exact allowlisting suffices; a proposed `.gitignore` change is a separate reviewed documentation/configuration edit, not an implicit prerequisite or permission to modify it now. No blanket staging, cleanup, history rewrite or new repository.

## Smallest implementation task after that baseline and separate repair approval

**Task: enforce the authoritative cohort and strict Boolean interpretation at all primary input boundaries, and prevent excluded/orphan cached rows from entering new primary tables.**

This is patch-matrix rows P01–P07 and the matching scoped portions of P27–P28. Fix source/metadata admission without recalculating physiological features or changing equations, landmarks, statistical estimators, source priorities or scientific QC thresholds. The current correct45-inclusion cohort CSV and immutable October authority files should remain unchanged. Generated fixture outputs belong only in an isolated temporary test directory.

### Allowed implementation surfaces, after approval

Paths below resolve under the workspace root above. These are a review boundary, not a command to edit every file.

| Surface | Permitted change |
|---|---|
| `pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/build_clarified_ledger.py` | Prevent old membership lists from restoring240515; retain historical membership as provenance. |
| `pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/apply_clarified_ledger.py` | Match exact approved inclusion keys/counts and canonical Boolean ingress; preserve existing duplicate/key-set checks. |
| `pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/reconcile_sources.py` | Enforce current cohort on raw DAT, calibrated DAT, PXP and every accepted primary candidate/output; reject unknown/conflicting identities. |
| `pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/calibrate_dat_from_history.py` and `run_clarified_full_dataset.sh` | Pass and validate the authoritative manifest at calibration ingress; reject excluded input before conversion. No equation arithmetic or runner execution. |
| `pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/final_preflight.py` | Validate exact included keys and absence of excluded/unknown IDs; strict parsing. Do not relax smoothing, calibration or protocol measurement gates in this task. |
| Remaining C entry points `extract_dat_primary_protocols.py`, `extract_calibration_provenance.py`, `audit_abf_sources.py`, `analyze_robustness_non100hz.py` | Only the shared Boolean/identity ingress contract where applicable; no raw reading or fitting during tests. |
| `extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/pipeline.py` | Remove missing-Include default acceptance; validate Boolean/identity status; admit cache rows through the current permitted manifest/status rather than a global filename glob. |
| `extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/statistics.py` | Only strict flag/identity input validation needed for this contract; statistical functions are stubbed in the first suite. |
| C and B `tests/`, plus a minimal shared parser/contract helper if needed | Tiny deterministic fixtures and explicit rejected-row diagnostics using existing dependencies. Record the exact helper path before review; do not create a third package or refactor unrelated algorithms. |

Create a dedicated `codex/` revision branch only in that separately approved implementation task. Changes stay uncommitted for author review. A helper-location decision is routine implementation within this scope; changes to scientific policy or broader package structure are not.

### Test-first acceptance criteria

Use the [regression test plan](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/handover/PIPELINE2_REGRESSION_TEST_PLAN.md), initially `COH-01` through `COH-07`, `BOOL-01` through `BOOL-05` and `CACHE-02`. Characterize the full dependency omissions in `CACHE-01` but defer that larger repair and production reuse to P25. Stub raw readers, calibration arithmetic, fitting, plotting and downstream statistics. Placeholder files are metadata fixtures, never recordings.

1. The exact47 candidate keys yield45 included keys and counts Control7/8/6, Epileptic6/8/10. A count-preserving substitution, duplicate/unknown key or missing required candidate fails explicitly.
2. Neither excluded animal can enter primary selected traces, aggregates, branch outputs, coverage or statistics inputs from PXP, DAT, calibrated DAT, a source registry or a historical cache. Old240515 rescue entries do not require or trigger primary recovery. Rejection/quarantine evidence may identify excluded candidates without counting them as observations.
3. `False` remains false regardless of CSV mixed types/whitespace. Accepted true/false grammar is declared. Required missing or malformed tokens fail with the field and key; optional unknown evidence remains unknown. No Python truthiness fallback, silent inclusion or silent biological exclusion.
4. Cached orphan, excluded, corrupt, duplicate or identity/status-mismatched rows receive explicit rejection diagnostics. Valid current fixture rows still pass. No cache is deleted; no production cache is reused merely because this subset passes.
5. More technical rows never change biological membership. Named source aliases are checked by complete identity, not filename substring. Existing valid one-trial behavior remains intact in fixture-level checks.
6. Tests capture genuine pre-repair failures, then pass under the approved repair. Test reports list command, fixture and source/config/policy identities, expected rejection versus actual failed assertions, and scope. Do not invent a historical red/green result or mark an intended fix as permanently expected-failure to obtain a green suite.

No end-to-end real-data GO can result from these tests. The current correct inclusion table is evidence to enforce, not a scientific output to regenerate. No new bootstrap, reference fit, extraction, calibration transform or plot is needed for this first repair.

### Stop conditions

Stop and report rather than expanding scope if an existing dependency is unavailable; a fixture requires real recording access or numerical conversion; a repair requires choosing a different calibration/source/normalizer; identity conflicts require author scientific judgment; or passing a test would require lowering validity standards. Do not install packages or change the environment. Leave unresolved regression assertions failing and report them; correct rejection of a negative-control input is a passing test. Do not hide failures.

Once the scoped fixtures pass, stop even though larger pipeline defects remain. Present changed paths, concise test evidence, `git status --short`, `git diff --stat`, relevant textual diffs and unresolved risks. Leave all changes uncommitted. **Do not run the full runner, raw extraction, preflight on the production cohort or final statistics as a follow-on.**

## Separate later work, in dependency order

| Later bounded task | Required evidence / stop point |
|---|---|
| Source/QC/calibration and cache contracts (P08–P16,P18–P20,P25) | Implement corresponding `SRC`, `CAL`, `QC`, `MET`, `LOAD`, `CACHE` fixtures before repairs. Consume actual segment schema, preserve expression/zeroing semantics, require validated calibration, distinguish noise warnings from failure, separate coverage from estimability, and hash effective dependencies. Stop for review of software contracts; no real-data certification. |
| Producer/consumer and run/export interfaces (P23–P26) | Stub statistics and validate both domains, exact filenames/schema, unique keys, provenance, calibrated eligibility and fresh output destinations. A valid interface is not a reason to execute the full runner. |
| Targeted230925 VH10Hz30 verification | Separately authorize the exact PXP/DAT/notebook and230926 calibration source reads, versions and candidate diagnostic directory. Check both repeats, waveform identity, shared sensor/source-wave references, baseline, drift, stimulus alignment, crossings and smoothing. Preserve numerical threshold failure despite removal of the blanket noise exclusion. Stop with selected/rejected candidates and reasons; no cohort-wide rerun. |
| Targeted250424 VH calibration verification | Separately authorize inspection of preferred K2 `25424003.abf`, its actual segment role and same-sensor PXP raw/stored-K relationship. Resolve the notebook versus old tag-classifier discrepancy without switching to002 by default. Verify channel, gain, native units, voltage origin and alignment; compare exact historical anchors without forcing equality. Recover5Hz only if valid; never fabricate2.5Hz. Stop with calibration validated or still blocked and traceable candidate evidence. |
| Load estimability decision | Three valid protocols without2.5 satisfy count eligibility, but the current relative-load normalization remains absent. Default to explicit non-estimability; any alternative estimator requires a separate approved scientific specification and tests. |
| Bounded fresh preflight | Only after reviewed contract repairs and targeted QC: author approves exact command, input/config identities and a new versioned run directory. Inspect genuine failures and actual45-cohort/source/metric evidence. Do not manufacture GO by downgrading calibration or landmark failures. Stop for review. |
| Statistics, sensitivities and scientific exports | Only after approved fresh preflight: verify biological identities/design, complete `STAT`/remaining integration tests, then obtain separate authorization for specific analyses. Preserve animal-level sampling/pairing, 250415 LOAO,250506 layer and oscillation sensitivities, EF direction, CI/PI distinctions and versioned reference/phenotype schemas. No automatic mass run. |

No new recordings are proven necessary by this audit. Local files exist for targeted investigation, but existence alone cannot resolve waveform or calibration validity. The saved September `NO_GO` remains unchanged, and final45-animal analyses remain pending.
