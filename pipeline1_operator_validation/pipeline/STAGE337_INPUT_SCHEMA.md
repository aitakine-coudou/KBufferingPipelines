# Input schema and recovery notes

## Required base config

Use the installed `configs/stage33_local_realized_core.json`, including `output_dir`, `stage2_results` and simulation time step. The new sidecar is generated once and may be edited for explicit paths ONLY before its first preflight. Paths are resolved on the current workstation; the existing /Users/tng compatibility link is supported.

## Expected experimental files

`complete_kpump_features_by_cell_sweep.csv`: cell_id/file_id/file, condition, region, current_na, optionally sweep; seven kinetic features plus peak, plateau_level_mV, stim_end_depolarization_mV and rise_tau_s. Missing secondary feature values remain missing. Cells must contain the six sweep rows. This layer does not invent missing experimental cells or pair cells across treatment conditions.

`complete_uncertainty_registry.pkl`: trusted local pipeline pickle with keys (condition,current,scope), original feature_names order, center, 7×7 cov, acceptance_threshold_primary and acceptance_threshold_cv. Both radii are required for the relevant scopes. No empirical threshold falls back silently to the strict radius.

The original statistical script is checked when present at `source_scripts/astro_kpump_atf_analysis.py`. A missing script is explicitly recorded. The formula implementation was verified against the uploaded original script during package testing; target estimates are recalculated from the actual table on the workstation rather than copied from a slide.

## Required baseline files

- `stage33_realized_core_source_manifest.csv`: source_configuration_id, expected_phenotype, intrinsic_parameter_hash, coverage_tier and all strict eligibility flags. No missing or duplicate source/hash IDs.
- `stage33_frozen_source_current_profiles.csv`: source ID, current, Kbath_middle_mM, epsilon_effective_stim and saved CONTROL kinetic features. Exactly six rows per strict source.

No fitted-control replacement from another numerical time step is used for source slope contrasts.

## Prediction row metadata

- source_configuration_id (or configuration_id);
- expected_phenotype when present must match frozen source metadata;
- target_current_na (or current_na), exactly one of 50,75,100,125,150,175;
- target_condition (or condition);
- operator_family;
- operator_point_id;
- simulation_ok and physical_sanity_pass;
- numerical operator factors, with explicit declared identity defaults for inactive coordinates;
- saved kinetic features.

A point cannot change coordinates across its sources or currents. Missing current/source rows are an incomplete object, not an implicit failure that can be filled from another source. Explicit failed-simulation rows remain in denominators.

Feature aliases are checked for agreement: `V_<name>`, `<name>`, `feature__<name>`, `result_V_<name>`, `result_<name>`. A populated conflict stops rather than choosing silently. Supported condition aliases include CONTROL/CTRL, MFA, BARIUM/MFA_BA/MFA+BA. Region labels must identify DH or VH unambiguously.

The convergence namespace is taken from the saved run summary. If missing and several namespaces exist, the sidecar must identify the desired namespace; do not concatenate all historical runs. In the standard config, convergence expects four sources per phenotype and full-panel datasets expect the manifest counts.

## Experimental traces

Optional `complete_kpump_downsampled_traces.csv.gz`: cell_id/file, region, condition, current_na, t_s, Vm_mV. The experimental feature table supplies baseline_mV and stimulus onset. This allows actual independent-cell overlays rather than labeling a model or mean-curve overlay as raw experimental data.

## Classifier evidence

Known v3.3.6 synchronized bootstrap source-profile tables are scanned. Required semantic fields are source, operator point, condition, classifier, bootstrap expected-region probability, lower-tail profile margin, abstain and, when present, profile weighting. Equal-current weighting is selected explicitly.

No match means NOT_AVAILABLE. It does not reject an acceptance/signature candidate. Different duplicate classifier records are AMBIGUOUS_DUPLICATE. Do not substitute a different point's classifier output.

## Adapter failures

The first new-stage preflight and subsequent rescoring may reveal a schema in the real workstation outputs that is not represented by the uploaded source snapshots. The correct response is to retain the failure receipt and actual table header. Do not modify old data or infer classifications from an ambiguous field to get a PASS.

The additive implementation intentionally fails visibly rather than changing scientific meaning to accommodate an unfamiliar table.
