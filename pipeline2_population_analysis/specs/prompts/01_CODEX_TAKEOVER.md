# Codex — Pipeline 2 controlled takeover (first run)

You are taking over the finalization of the **population-level extracellular potassium/homeostatic-dynamics analysis**, called **Pipeline 2** by the author.

**This is an AUDIT task, not permission to revise scripts or rerun the pipeline.**

The source handoff is `handover/POPULATION_PIPELINE_HANDOFF.md`; the uploaded original is `handover/ORIGINAL_POPULATION_HANDOFF.docx`. Read `AGENTS.md` and the handoff. The handoff's last paragraph reverses the Pipeline 1 / Pipeline 2 naming used by the author; use Pipeline 2 for the population/tissue K-recording pipeline and Pipeline 1 for the separate cell-level astrocyte model.

## First verify the working repository

- Confirm actual project root and Git status/branch; do not initialize/rewrite a Git repository in this task.
- Inventory the existing code/data/calibration/reports/results folders **as they actually exist**. Never invent paths from the handoff's output basenames.
- Identify the executable entry points, config files, environments, schemas, tests and data dependencies.
- Distinguish current code from archives, failed branches, abandoned notebooks and earlier outputs. A newer timestamp alone does not establish scientific authority.
- Identify the actual current author-nominated analysis/run and its execution provenance. If ambiguous, report candidates and evidence instead of choosing silently.

## Build the experimental hierarchy and calibration map

- Trace sample IDs from Condition → ZT → Animal → DH/VH → stimulus/protocol → technical trial.
- Verify biological animal counts, region pairing, missing region/animal cells, and whether ZT is within- or between-animal for the actual data.
- Locate original Igor PXP and DAT records, ABF/RLT data where applicable, historical electrode calibration, notebooks/QC manifests and mapping between them.
- Identify which computations use `VoltagePXP` and `ExactHistoricalK`; inspect the calibration implementation and units.
- Never overwrite/clean/renormalize raw recordings or historical calibration during this audit.

## Audit every analysis family separately

For each family below, classify as `DESCRIBED`, `IMPLEMENTED`, `EXECUTED`, `VALIDATED`, `PENDING`, `FAILED`, or `[TO VERIFY]`, using concrete file paths and observed evidence:

1. raw PXP inventory/import, trial QC and waveform extraction;
2. historical K-electrode calibration and VoltagePXP/ExactHistoricalK branches;
3. kinetic feature extraction: K peak, 25-75 rise, 75-25 decay, rates, t1/e, fitted tau, AUC/exposure, undershoot;
4. EF definition, sign and log(EF) handling;
5. amplitude-conditioned recovery / Wallraff-type analysis;
6. absolute clearance velocity and amplitude scaling / Buskila-type analysis;
7. accumulation-clearance scaling `Clearance = kappa * RiseRate**beta`;
8. robustness versus loading: exact Load definition and animal-level slope;
9. amplitude-conditioned healthy-reference resilience;
10. vulnerability as a change in resilience with challenge;
11. technical/biological variance, ICC and repeatability;
12. animal-level CI, prediction intervals, leave-one-animal-out sensitivity;
13. paired DH/VH, independent Control/Pilocarpine, Condition x Region x ZT models;
14. calibration-branch agreement and sensitivity;
15. downstream phenotype-vector exports and schema validation.

**Critical:** Do not call an analysis executed just because the handoff lists it. Confirm its output and matching code/config/run record.

## Audit each named output

Check the existence, exact location, row grain, units, calibration branch, code provenance and current status of:

- `02_primary_animal_phenotypes.csv`
- `03_primary_reference_distributions_frequentist.csv`
- `03b_primary_reference_distributions_bayesian.csv`
- `05_biological_variability_comparison.csv`
- `06_animal_robustness_slopes.csv`
- `07_protocol_resilience_residuals.csv`
- `08_animal_vulnerability_slopes.csv`
- `10_integrated_animal_phenotype_vectors.csv`
- `12b_component_region_condition_interactions.csv`
- `14_multiZT_condition_region_model.csv`

For each: existence is not scientific certification. If absent, say absent. If outdated, identify which run produced it.

## Scientific failure-mode checks

- Animal rather than technical trial used as independent inference unit.
- DH and VH paired only with shared animal IDs; independent disease cohorts.
- EF ratio consistent with implemented rise/clearance definitions and threshold windows.
- Positive/missing EF handled correctly in log analysis.
- K units correctly associated with historical calibration; no voltage-domain mM labels.
- `tau` and `t1/e` not equated unless actual definition warrants it.
- Biological SD distinguished from CI and prediction interval.
- Bootstrap/permutation resampling unit and strata checked.
- Matching reference used for amplitude-conditioned resilience; no target/reference leakage.
- Robustness and vulnerability definitions operationalized; sparse loads and missingness accounted for.
- Disease and regional statements separated from causal astrocyte-only mechanistic attribution.
- Any apparent Git/test/plot success not overstated as validation of numerical/statistical content.

## Outputs — documentation only

You may create/update **only the following new documentation files** inside `handover/`:

1. `PIPELINE2_REPOSITORY_MAP.md` — actual directories, entry points, dependencies, which folders are read-only.
2. `PIPELINE2_ANALYSIS_STATUS.md` — implemented/executed/validated status by analysis plus evidence paths.
3. `PIPELINE2_OUTPUT_REGISTRY.md` — each named table, exact path, row grain, units, calibration, status and source.
4. `PIPELINE2_SCIENTIFIC_AUDIT.md` — hierarchy, calibration, statistics, metric formulas, discrepancies and [TO VERIFY].
5. `PIPELINE2_COMPLETION_PLAN.md` — smallest ordered set of bounded tasks to finalize analyses, indicating what can be completed without new raw inputs.

Do NOT:
- edit existing Python/R/Igor scripts, config files, tests or notebook outputs;
- run bulk analysis, stochastic refits, calibrations or PXP conversions;
- create/rewrite phenotype tables or figures;
- replace one calibration branch with the other;
- modify any file in the separate Pipeline 1 repo;
- stage/commit/merge changes;
- launch an unbounded rewrite/refactor;
- assume all ten tables listed in the handoff actually exist.

At the end provide the top blockers, verified current status, exact evidence paths, and the **first single bounded execution task** you recommend. STOP for author review and approval.
