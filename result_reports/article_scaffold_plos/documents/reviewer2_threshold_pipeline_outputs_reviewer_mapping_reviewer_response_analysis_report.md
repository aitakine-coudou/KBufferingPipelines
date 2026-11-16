# Reviewer 2 response analysis report

## Experimental threshold layer

- ATF files parsed: 37

- Feature rows: 220

- Conditions: MFA, MFA_BA, control

- Currents: [50, 75, 100, 125, 150, 175]


## Old-ensemble thresholding layer

- Old configurations screened: 9000

- q05-q95 accepted configurations: 2496

- min-max accepted configurations: 2664

- Minimum pass fraction: 0.75


Acceptance by experiment/current:


| experiment   | condition   |   current_na |   n_screened |   n_accepted_q05q95 |   n_accepted_minmax |   median_pass_fraction_q05q95 |   median_pass_fraction_minmax |
|:-------------|:------------|-------------:|-------------:|--------------------:|--------------------:|------------------------------:|------------------------------:|
| BARIUM       | MFA_BA      |           50 |          500 |                   0 |                   0 |                      0.5      |                      0.5      |
| BARIUM       | MFA_BA      |           75 |          500 |                   0 |                   0 |                      0.25     |                      0.5      |
| BARIUM       | MFA_BA      |          100 |          500 |                   0 |                   0 |                      0.25     |                      0.25     |
| BARIUM       | MFA_BA      |          125 |          500 |                   0 |                   0 |                      0.5      |                      0.5      |
| BARIUM       | MFA_BA      |          150 |          500 |                   0 |                   0 |                      0.375    |                      0.5      |
| BARIUM       | MFA_BA      |          175 |          500 |                   0 |                   0 |                      0.25     |                      0.25     |
| CONTROL      | control     |           50 |          500 |                 203 |                 264 |                      0.625    |                      0.75     |
| CONTROL      | control     |           75 |          500 |                 500 |                 500 |                      0.875    |                      0.875    |
| CONTROL      | control     |          100 |          500 |                 497 |                 500 |                      0.875    |                      0.875    |
| CONTROL      | control     |          125 |          500 |                 500 |                 500 |                      0.75     |                      0.875    |
| CONTROL      | control     |          150 |          500 |                 317 |                 379 |                      0.75     |                      0.75     |
| CONTROL      | control     |          175 |          500 |                  44 |                  66 |                      0.375    |                      0.5      |
| MFA          | MFA         |           50 |          500 |                   6 |                   7 |                      0.5      |                      0.5      |
| MFA          | MFA         |           75 |           12 |                   1 |                   1 |                      0.208333 |                      0.208333 |
| MFA          | MFA         |          100 |          500 |                   0 |                   1 |                      0.5      |                      0.5      |
| MFA          | MFA         |          125 |          500 |                   1 |                   1 |                      0.375    |                      0.375    |
| MFA          | MFA         |          150 |          500 |                 220 |                 229 |                      0.625    |                      0.625    |
| MFA          | MFA         |          175 |          500 |                 207 |                 216 |                      0.625    |                      0.625    |


## Dynamical atlas and virtual perturbation layer

- Accepted configs available to atlas: 2496

- Equilibrium configs attempted: 100

- Virtual perturbation rows: 6183


Virtual perturbation summary:


| variant                            | condition_tested   |   current_na |   n |   mean_pass_fraction |   n_accepted |
|:-----------------------------------|:-------------------|-------------:|----:|---------------------:|-------------:|
| control_base                       | control            |           50 | 203 |             0.786946 |          203 |
| control_base                       | control            |           75 | 500 |             0.847    |          500 |
| control_base                       | control            |          100 | 497 |             0.869467 |          497 |
| control_base                       | control            |          125 | 500 |             0.79675  |          500 |
| control_base                       | control            |          150 | 317 |             0.777997 |          317 |
| control_base                       | control            |          175 |  44 |             0.778409 |           44 |
| virtual_MFA_Ba_pk_gs_0p286_gki_0p1 | MFA_BA             |           50 | 203 |             0.314655 |            0 |
| virtual_MFA_Ba_pk_gs_0p286_gki_0p1 | MFA_BA             |           75 | 500 |             0.36325  |            0 |
| virtual_MFA_Ba_pk_gs_0p286_gki_0p1 | MFA_BA             |          100 | 497 |             0.345573 |            0 |
| virtual_MFA_Ba_pk_gs_0p286_gki_0p1 | MFA_BA             |          125 | 500 |             0.34975  |            0 |
| virtual_MFA_Ba_pk_gs_0p286_gki_0p1 | MFA_BA             |          150 | 315 |             0.440873 |            0 |
| virtual_MFA_Ba_pk_gs_0p286_gki_0p1 | MFA_BA             |          175 |  44 |             0.414773 |            0 |
| virtual_MFA_pk_gs_0p286            | MFA                |           50 | 203 |             0.505542 |           28 |
| virtual_MFA_pk_gs_0p286            | MFA                |           75 | 499 |             0.54509  |           14 |
| virtual_MFA_pk_gs_0p286            | MFA                |          100 | 497 |             0.507545 |            2 |
| virtual_MFA_pk_gs_0p286            | MFA                |          125 | 500 |             0.4315   |            1 |
| virtual_MFA_pk_gs_0p286            | MFA                |          150 | 315 |             0.563889 |           14 |
| virtual_MFA_pk_gs_0p286            | MFA                |          175 |  44 |             0.519886 |            2 |


## Reviewer mapping table


| reviewer_remark                                                                                     | pipeline_response                                                                                                                                                                                                                                        | primary_outputs                                                                                                                                                                                                                                                | status                                                                                                                       |
|:----------------------------------------------------------------------------------------------------|:---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|:---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|:-----------------------------------------------------------------------------------------------------------------------------|
| Degeneracy is underdeveloped; distinguish degeneracy from non-identifiability/sloppiness.           | Operational split: old-ensemble thresholding establishes same-observable acceptance; mechanistic window scores and phenotype tags separate hidden-mode classes; virtual perturbation tests whether accepted classes diverge under MFA/Ba-like operators. | ensemble_thresholding/tables/accepted_trials_q05q95.csv; ensemble_thresholding/tables/accepted_mechanistic_scores_with_phenotypes.csv; dynamical_atlas/tables/virtual_perturbation_predictions.csv; dynamical_atlas/tables/model_class_to_region_alignment.csv | substantially addressed computationally; final manuscript must explicitly define degeneracy vs non-identifiability           |
| Experimental variability/noise/uncertainty are not articulated.                                     | New K-pump ATF traces are converted into sweep/condition/region feature distributions and q05–q95/min–max experimental acceptance thresholds.                                                                                                            | experimental_thresholds/experimental_features_by_trace.csv; experimental_thresholds/experimental_thresholds_condition_current.csv; experimental_thresholds/control_equivalence_tost.csv; experimental_thresholds/perturbation_region_divergence_tests.csv      | addressed; thresholds should be described as empirical prediction bands                                                      |
| How experimental data constrain model beyond membrane traces is unclear.                            | Membrane traces are reduced to multiple kinetic features; old Optuna configurations are re-filtered against the experimental variability manifold instead of using only objective rank.                                                                  | ensemble_thresholding/tables/model_trial_features_thresholded.csv; ensemble_thresholding/tables/acceptance_summary_by_experiment_current.csv; ensemble_thresholding/figures/pass_fraction_q05q95_by_experiment_current.png                                     | addressed within one-observable framework; limitation remains that ionic variables are latent                                |
| Model dynamics are not sufficiently characterized.                                                  | Adds local Jacobian/eigenmode analysis, phase-specific equilibrium searches, frozen-gate comparisons, and parameter transition maps.                                                                                                                     | dynamical_atlas/tables/local_jacobian_eigenmodes.csv; dynamical_atlas/tables/phase_equilibria_eigenmodes.csv; dynamical_atlas/tables/frozen_gate_comparisons.csv; dynamical_atlas/tables/parameter_maps_long.csv                                               | addressed as dynamical-systems characterization; formal AUTO/MATCONT continuation still future work                          |
| Sigmoidal gating of spatial buffering appears ad hoc.                                               | Frozen-gate tests compare dynamic sigmoid, closed ionic gate, and fully open ionic redistribution. Ztheta/Zs parameter maps expose the recruitment surface rather than treating the sigmoid as an unexamined fit device.                                 | dynamical_atlas/tables/frozen_gate_comparisons.csv; dynamical_atlas/figures/frozen_gate_*.png; dynamical_atlas/tables/map_zth_x_zs.csv                                                                                                                         | partly addressed; add model-comparison variants in final revision if time allows                                             |
| Using intracellular K accumulation as proxy for extracellular K is debatable.                       | Pipeline reports this as a falsifiable latent recruitment coordinate; gate endpoint/stim-end/max values are compared to Ko and membrane features, not claimed as direct measurement.                                                                     | ensemble_thresholding/tables/model_trial_features_thresholded.csv; ensemble_thresholding/tables/accepted_mechanistic_scores_with_phenotypes.csv; dynamical_atlas/tables/parameter_maps_long.csv                                                                | partly addressed; manuscript language must be changed to latent-coordinate/proxy wording                                     |
| Separation into local and syncytial K components may raise artifacts.                               | Signed flux budgets, current budgets, dKs activation score, and frozen-gate tests test whether the separation produces distinct dynamical consequences under the same observable threshold.                                                              | ensemble_thresholding/tables/mechanistic_window_scores_all_screened.csv; ensemble_thresholding/figures/mechanistic_mode_plane_Mtot.png; dynamical_atlas/tables/frozen_gate_comparisons.csv                                                                     | substantially addressed as reduced-model latent decomposition, not literal compartments                                      |
| Several parameters appear outside physiological range.                                              | Parameter ranges before/after experimental thresholding quantify how experimental acceptance constrains gKir, Pgap, pk, d, alpha2, zth/zs, and forcing parameters.                                                                                       | ensemble_thresholding/tables/parameter_ranges_before_after.csv; ensemble_thresholding/figures/parameter_ranges_before_after_thresholding.png                                                                                                                   | partly addressed; still needs explicit physiological-prior table in manuscript                                               |
| Different regimes are not experimentally linked to phenotypes/pathways.                             | Accepted hidden-mode classes are matched to experimental region/condition fingerprints through virtual perturbation and class-to-region alignment.                                                                                                       | dynamical_atlas/tables/experimental_region_perturbation_fingerprint.csv; dynamical_atlas/tables/model_class_to_region_alignment.csv; dynamical_atlas/tables/virtual_perturbation_summary.csv                                                                   | partly addressed with current old-ensemble run; stronger after larger ensemble/threshold tuning                              |
| Robustness of degeneracy under perturbations beyond fitted conditions is not systematically tested. | Virtual pharmacology applies MFA-like and MFA+Ba-like parameter operators to accepted control configurations and tests the predicted traces against experimental perturbation thresholds.                                                                | dynamical_atlas/tables/virtual_perturbation_predictions.csv; dynamical_atlas/tables/virtual_perturbation_summary.csv; dynamical_atlas/figures/virtual_pharmacology_pass_fraction.png                                                                           | addressed as first-pass falsification test; current result shows control passes but MFA/Ba virtual operators need refinement |
| Claim that degeneracy ensures extracellular K homeostasis is too strong.                            | Pipeline reframes Ko as model-internal latent output and reports Ko features separately from membrane-fit features; reviewer-facing language should say projection/lower-dimensional manifold, not full homeostasis proof.                               | ensemble_thresholding/tables/model_trial_features_thresholded.csv; dynamical_atlas/tables/parameter_maps_long.csv; dynamical_atlas/figures/map_*_Ko_peak_global_mM.png                                                                                         | partly addressed computationally; requires manuscript claim revision                                                         |
| Figures lack units/legends and are too cluttered.                                                   | Pipeline generates compact heatmaps, parameter-range plots, representative timecourses, mode planes, and maps with units/axis labels for revised composite figures.                                                                                      | experimental_thresholds/figures/*.png; ensemble_thresholding/figures/*.png; dynamical_atlas/figures/*.png                                                                                                                                                      | addressed for new supplement/composite figure generation                                                                     |
| Omitted Na/K-ATPase, Ca, pH, volume, and spatial gradients limit interpretability.                  | Pipeline does not add new mechanisms; it supports a lower-dimensional projection interpretation and explicitly identifies which claims remain limited.                                                                                                   | reviewer_mapping/reviewer_remark_to_pipeline_mapping.csv; reviewer_mapping/reviewer_response_analysis_report.md                                                                                                                                                | not fully addressable without model extension; handled by limitation/reframing                                               |