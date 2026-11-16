# Validation and degeneracy-analysis report

## Scope

This pipeline re-audits the supplied experimental, post-optimization, and mechanistic-classification code and re-simulates the old Optuna databases with decoded categorical parameters, a single feature definition, physical-domain safeguards, covariance-calibrated voltage acceptance, five-part structural robustness, identifiability diagnostics, no-refit pharmacology, retrospective cross-current testing, and explicit degeneracy categories.

Model-predicted extracellular potassium is retained as a latent classifier only because no cell-level experimental K_o variability/function is available.

## Dataset ledger
- CONTROL ATF files/rounds: 9
- Independent CONTROL cells after round aggregation: 6
- Safely simulated database configurations: 180
- Covariance-accepted configurations: 38
- Evaluation ensemble: 101

## Code audit
- **warning: duplicate_definition** - plot_feature_by_file defined 2 times at lines [1654, 1693]
- **warning: duplicate_definition** - plot_feature_group_mean_ci_by_sweep defined 2 times at lines [1756, 1819]
- **warning: duplicate_definition** - plot_all_before_after_files defined 2 times at lines [1932, 1943]
- **warning: duplicate_definition** - plot_all_representative_sweeps defined 2 times at lines [1955, 1977]
- **warning: duplicate_definition** - _second_layer_output_dir defined 2 times at lines [3451, 3546]
- **warning: duplicate_definition** - _prepare_second_layer_df defined 2 times at lines [3458, 3553]
- **warning: duplicate_definition** - _bh_adjust defined 2 times at lines [3468, 3563]
- **warning: duplicate_definition** - _plot_heatmap_from_long defined 2 times at lines [3486, 3581]
- **warning: duplicate_definition** - _plot_signed_heatmap_from_long defined 2 times at lines [3505, 3600]
- **warning: duplicate_definition** - _condition_pair_label defined 2 times at lines [3527, 3622]
- **warning: duplicate_definition** - add defined 3 times at lines [3765, 4013, 4376]
- **warning: not_import_safe** - 59 top-level calls; examples [(252, 'resolve_data_dir'), (260, 'print'), (261, 'print'), (2046, 'main'), (2523, '_find_feature_csv_after_main'), (2525, 'pd.read_csv'), (2526, 'build_threshold_for_good_enough_fits_all_conditions'), (2529, 'threshold_df.to_csv')]
- **warning: hardcoded_colab_paths** - pattern found 6 time(s)
- **warning: automatic_dependency_install** - pattern found 1 time(s)
- **warning: all_conditions_pooled_default** - pattern found 1 time(s)
- **warning: file_as_independent_unit** - pattern found 2 time(s)
- **error: syntax_error** - line 56: from __future__ imports must occur at the beginning of the file
- **warning: not_import_safe** - 68 top-level calls; examples [(161, 'ensure_optuna'), (1238, 'RunConfig'), (1249, 'make_output_dirs'), (1259, 'infer_metadata_from_study_name'), (1271, 'print'), (1272, 'print'), (1273, 'print'), (1274, 'print')]
- **warning: hardcoded_colab_paths** - pattern found 7 time(s)
- **warning: automatic_dependency_install** - pattern found 1 time(s)
- **warning: absolute_Ko_sqrt** - pattern found 1 time(s)
- **warning: ratio_clipping** - pattern found 1 time(s)
- **warning: denominator_clamp** - pattern found 1 time(s)
- **error: syntax_error** - line 139: from __future__ imports must occur at the beginning of the file
- **warning: not_import_safe** - 24 top-level calls; examples [(159, 'matplotlib.use'), (2057, 'next'), (2068, 'next'), (2106, 'OUT_DIR.mkdir'), (2139, 'SimpleNamespace'), (2168, 'print'), (2169, 'print'), (2170, 'print')]
- **warning: hardcoded_colab_paths** - pattern found 7 time(s)
- **warning: automatic_dependency_install** - pattern found 1 time(s)
- **warning: absolute_Ko_sqrt** - pattern found 1 time(s)
- **warning: ratio_clipping** - pattern found 1 time(s)
- **warning: denominator_clamp** - pattern found 1 time(s)
- **warning: objective_fallback_acceptance** - pattern found 1 time(s)
- **critical: categorical_optuna_decode** - Direct SQLite param_value stores categorical indices; switching_function must be decoded from distribution_json.
- **critical: experimental_unit** - Repeated ATF files/rounds from the same biological cell must not be treated as independent cells.
- **critical: feature_definition_mismatch** - Experimental and post-optimization feature extractors use different windows/crossing rules; threshold comparisons are not the same statistic.
- **warning: quantile_phenotype_instability** - 33/67% bins are sample-dependent. Continuous mechanism scores should be primary and labels must pass structural robustness.
- **critical: provisional_not_accepted** - The supplied old characterization rows use acceptance_source=top_objective_no_threshold_csv; they are provisional top-objective candidates, not experimentally threshold-accepted configurations.

## Five degeneracy categories

1. Structural state degeneracy.
2. Parameter redundancy or practical non-identifiability.
3. Observational equivalence at voltage level with divergent latent K_o prediction.
4. Model-internal functional-degeneracy candidate: similar voltage and latent K_o, different robust mechanisms; not yet cell-level biological validation.
5. Different observable function or biological/model heterogeneity.

## Structural robustness
- Y_transform_pass: 1.000
- lambda_voltage_pass: 1.000
- v0_output_stability_pass: 0.921
- alternative_recruitment_pass: 0.990
- robust_mechanism_pass: 0.960
- structural_robust_all_five: 0.921

## Candidate stationary-state classes
- transient: 39
- full_zero_throughput_equilibrium: 36
- projected_asymptotic_NESS: 19
- projected_quasi_stationary: 6
- full_stationary_state_nonzero_flux: 1

## Pairwise classification
- observational_equivalence_hidden_Ko_prediction_divergence: 91
- different_observable_function: 78
- model_internal_functional_degeneracy_candidate_not_cell_level_validated: 58
- parameter_redundancy_or_practical_nonidentifiability: 33

## No-refit pharmacology
- BARIUM, 50 nA: pass fraction 0.000
- BARIUM, 75 nA: pass fraction 0.000
- BARIUM, 100 nA: pass fraction 0.000
- BARIUM, 125 nA: pass fraction 0.000
- BARIUM, 150 nA: pass fraction 0.000
- BARIUM, 175 nA: pass fraction 0.000
- MFA, 50 nA: pass fraction 0.000
- MFA, 75 nA: pass fraction 0.000
- MFA, 100 nA: pass fraction 0.000
- MFA, 125 nA: pass fraction 0.000
- MFA, 150 nA: pass fraction 0.000
- MFA, 175 nA: pass fraction 0.000

## Retrospective cross-current validation
Overall pass fraction: 0.162

## Interpretation boundary

The Kiani-inspired labels are qualitative population-level phenotype analogues only. The current minimal model lacks an explicit Na/K-ATPase state, and Kiani extracellular-potassium data are population-level rather than matched cell-level targets.

## Output map

- tables/: configuration, robustness, identifiability, perturbation, and pairwise results
- figures/: publication-oriented diagnostics
- run_summary.json: provenance and counts