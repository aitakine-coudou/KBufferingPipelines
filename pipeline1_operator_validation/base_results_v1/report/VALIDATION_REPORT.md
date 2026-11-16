# Validation of the legacy astrocyte-buffering inference pipeline

## Executive conclusion

The old Optuna databases remain scientifically useful, but the configurations must be separated into evidence tiers. The supplied characterization table contained **86 rows marked `good_enough`**, yet all 86 were selected through `top_objective_no_threshold_csv`; they were therefore provisional top-objective candidates rather than experimentally threshold-accepted configurations. In the present re-audit, all 86 were decoded from their original SQLite databases, safely re-simulated, and classified. Of these, **23 also satisfied the new covariance-calibrated voltage criterion**, while **63 remain structurally re-audited provisional candidates**.

The central inference that survives is narrower and stronger: the legacy ensemble contains multiple configurations with experimentally equivalent membrane features and different current/flux balances. This supports candidate **model mechanistic degeneracy** after structural controls. Because no matched cell-level extracellular-potassium variability or equivalence target exists, similarity of predicted $K_o$ is explicitly treated as a model-internal criterion rather than biological validation.

![Pipeline overview](../figures/overview/pipeline_overview.png)

## 1. Inputs and independent experimental units

The K-pump archive contains **9 recording files/rounds** from **6 independent CONTROL cells**: three dorsal and three ventral cells, with repeated rounds for three cells. Repeated files from the same cell are aggregated before covariance estimation. This avoids treating technical/repeated rounds as independent biological replicates.

The old database archive contains 18 Optuna SQLite studies: CONTROL, MFA, and BARIUM at 50, 75, 100, 125, 150, and 175 nA. The validation run screened the top 10 decoded trials per database and then forced inclusion of every old provisional candidate. A publication-scale configuration for 300 trials per database is included but was not executed in this validation bundle because it is substantially more expensive.

### Experimental uncertainty policy

- CONTROL: covariance is estimated from six independent cells after repeated-round aggregation.
- MFA and BARIUM: only one target trace per condition/current is available in the supplied database archive. Their uncertainty is a moving-block bootstrap of a single trace and is labelled **technical only**, not biological variability.
- $K_o$: no cell-level experimental covariance or equivalence profile is available. All $K_o$ pair labels are model-internal predictions.

![CONTROL peak feature](../figures/experimental/experimental_peak_depolarization_mV.png)

## 2. Code validity audit

The three supplied scripts contain useful scientific components but cannot be treated as one validated executable analysis without revision.

### Critical and error-level findings

| file                                              | severity   | issue                       | detail                                                                                                                                                                                            |
|:--------------------------------------------------|:-----------|:----------------------------|:--------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| filtered_basline_sweep.py                         | error      | syntax_error                | line 56: from __future__ imports must occur at the beginning of the file                                                                                                                          |
| unified_astrocyte_k_buffering_characterization.py | error      | syntax_error                | line 139: from __future__ imports must occur at the beginning of the file                                                                                                                         |
| filtered_basline_sweep.py / unified classifier    | critical   | categorical_optuna_decode   | Direct SQLite param_value stores categorical indices; switching_function must be decoded from distribution_json.                                                                                  |
| astro_kpump_atf_analysis.py                       | critical   | experimental_unit           | Repeated ATF files/rounds from the same biological cell must not be treated as independent cells.                                                                                                 |
| filtered_basline_sweep.py                         | critical   | feature_definition_mismatch | Experimental and post-optimization feature extractors use different windows/crossing rules; threshold comparisons are not the same statistic.                                                     |
| legacy candidate table                            | critical   | provisional_not_accepted    | The supplied old characterization rows use acceptance_source=top_objective_no_threshold_csv; they are provisional top-objective candidates, not experimentally threshold-accepted configurations. |

### Interpretation

The experimental script contains conservative artifact repair, explicit QC, plateau-aware landmarks, and a useful repeated-measures statistical layer. Its major problems are duplicate definitions, import-time execution, hard-coded Colab/Drive behavior, pooling repeated rounds as independent files in parts of the statistical analysis, and a mismatch between prose and the final rise-feature implementation.

The post-optimization script reconstructs complete Optuna configurations and re-simulates them, which is appropriate. However, it uses a feature extractor that differs from the experimental extractor, contains a syntax error in its exported `.py` form, reproduces legacy trimming quirks, applies arbitrary feature-fraction/padding rules, and treats separate current-specific databases as if they could establish a single-cell mechanism without cross-current testing.

The unified classifier already improves the mechanistic interpretation by using signed local/spatial flux budgets, separating $d$ from $P_{K,\mathrm{gap}}=dP_K$, and identifying the gate-weighted spatial activation. Its main problems are direct SQLite categorical indices not being decoded, fallback acceptance when thresholds reject all trials, nonphysical concentration clamps, sample-dependent 33/67% phenotype bins, and model/experimental feature-definition mismatch.

![Code audit](../figures/audit/code_audit_counts.png)

## 3. Corrected computational rules

The delivered pipeline applies the following safeguards.

1. **Categorical Optuna decoding.** `switching_function` is decoded from each parameter's `distribution_json`; numeric SQLite indices are never treated as biological values.
2. **Single feature implementation.** Experimental and simulated traces use the same baseline, rise, plateau, decay, undershoot, and return definitions.
3. **Cell-level covariance.** CONTROL repeated rounds are averaged within cell before estimating the Ledoit-Wolf shrinkage covariance.
4. **Bootstrap Mahalanobis acceptance.** For a feature vector $F(\theta)$,
   $$d_F=\sqrt{(F-\mu_F)^\top\Sigma_F^+(F-\mu_F)}.$$
   The acceptance and pairwise-equivalence thresholds are empirical bootstrap quantiles, not fixed percentages.
5. **Physical-domain rejection.** Configurations with nonpositive $K_o$ or $K_a$, nonfinite states, or hard state-bound violations are rejected. The solver does not make an invalid trajectory acceptable by using $\sqrt{|K_o|}$ or silently clipping a Nernst ratio.
6. **Stable GHK evaluation.** The removable singularity is evaluated with an exponential-relative kernel.
7. **Evidence tiers.** `covariance_accepted` is distinct from `legacy_provisional_top_objective_reaudit` in every table and figure.

## 4. Status of every old candidate

All 86 old `good_enough` rows were found in the original databases and safely re-simulated. Their current evidence status is:

| status                       |   n |
|:-----------------------------|----:|
| legacy_provisional_reaudited |  63 |
| covariance_accepted          |  23 |

Their sustained-bath candidate classifications, evaluated using $r_{\mathrm{phys}}$, $r_{\mathrm{gate}}$, and $r_{\mathrm{flux}}$, are:

| candidate_class                    |   n |
|:-----------------------------------|----:|
| full_zero_throughput_equilibrium   |  36 |
| transient                          |  26 |
| projected_asymptotic_NESS          |  18 |
| projected_quasi_stationary         |   5 |
| full_stationary_state_nonzero_flux |   1 |

The measures are

$$r_{\mathrm{phys}}=\left[\left(1000\dot V_a/10\right)^2+\left(1000\dot X\right)^2+\left(1000\dot K_o\right)^2\right]^{1/2},$$

$$r_{\mathrm{gate}}=1000|\dot\chi|,$$

and a throughput-normalized flux imbalance

$$r_{\mathrm{flux}}=\frac{|J_t-J_s|+|J_{\mathrm{source}}/\beta_a-J_s|}{\max(|J_t|,|J_s|,|J_{\mathrm{source}}/\beta_a|,10^{-10})}.$$

The complete per-configuration values are in `legacy_accepted_candidate_full_classification.csv` and `candidate_stationary_state_classification.csv`.

![Legacy candidate classes](../figures/stationarity/legacy_candidate_classification.png)

## 5. Structurally robust mechanism quantities

The primary mechanism vector deliberately emphasizes quantities that remain interpretable under a change of cumulative-state coordinates:

- $Q_{\mathrm{Kir}}=\int |I_{\mathrm{Kir}}|dt$;
- $Q_{\mathrm{gap}}=\int |I_{K,\mathrm{gap}}|dt$;
- $\log_{10}(Q_{\mathrm{Kir}}/Q_{\mathrm{gap}})$;
- mean $V_a-E_K$;
- gap-current fraction of the membrane current budget;
- Kir-current fraction of the membrane current budget.

State-sensitive quantities are retained, but only after explicit robustness testing:

- local uptake and spatial export;
- $dK_s$ activation relative to a fully open gate;
- gate mean/end state;
- spatial export amount;
- delay between electrical gap current and effective spatial redistribution.

## 6. Five-part structural robustness test

Each configuration is tested against:

1. exact $G\leftrightarrow Y$ coordinate equivalence;
2. small positive $\lambda_s$ over the finite pump protocol;
3. perturbations along the former equilibrium-line direction $v_0$;
4. alternative loading closures (`original_signed`, positive-part, and saturating-positive);
5. preservation of the robust mechanism vector and categorical mechanism mode.

| Test | Pass fraction |
|---|---:|
| Exact $Y$ transform | 1.000 |
| Finite-pulse $\lambda_s$ compatibility | 1.000 |
| $v_0$ output stability | 0.921 |
| Alternative recruitment loading | 0.990 |
| Robust mechanism stability | 0.960 |
| All five | 0.921 |

All 38 covariance-accepted configurations passed all five tests. Across all 86 old candidates, 78 passed all five; the failures were concentrated in MFA/BARIUM provisional candidates.

![Five-part robustness](../figures/structural/structural_robust_all_five.png)

## 7. Five distinct degeneracy categories

The pipeline enforces the following inference hierarchy.

1. **Structural state degeneracy:** the same parameters and physical state correspond to different cumulative allocations. This is tested separately through $v_0$ and the $Y$ transformation.
2. **Parameter redundancy or practical non-identifiability:** voltage-equivalent pairs have no substantial separation in robust or state-sensitive mechanism coordinates.
3. **Observational equivalence with latent $K_o$ divergence:** voltage-equivalent pairs predict different $K_o$ behavior. This demonstrates that voltage alone is insufficient, not homeostatic degeneracy.
4. **Model-internal functional-degeneracy candidate:** voltage-equivalent pairs have similar model-predicted $K_o$ and different robust mechanisms. This is not yet cell-level biological validation.
5. **Different observable function:** the voltage feature distance exceeds the bootstrap pairwise threshold.

The pairwise comparison produced:

- Voltage-equivalent with model-predicted $K_o$ divergence: **91 pairs**.
- Different observable voltage function: **78 pairs**.
- Model-internal functional-degeneracy candidates: **58 pairs**.
- Parameter redundancy or practical non-identifiability: **33 pairs**.

Restricting to pairs in which both configurations were covariance accepted gave:

- Voltage-equivalent with model-predicted $K_o$ divergence: **58 pairs**.
- Model-internal functional-degeneracy candidates: **44 pairs**.
- Parameter redundancy or practical non-identifiability: **25 pairs**.

The observable threshold is derived from experimental covariance. Because there is no cell-level $K_o$ covariance and no direct experimental mechanism covariance, $K_o$ and mechanism thresholds remain operational sensitivity parameters. The pipeline therefore exports a complete threshold-sensitivity table rather than presenting one cutoff as biological ground truth.

![Pairwise categories](../figures/pairwise/pairwise_counts.png)

![Threshold sensitivity](../figures/pairwise/pairwise_threshold_sensitivity.png)

### Selected high-separation pairs

1. **BARIUM 100 nA:** BARIUM_100nA_100nA trial 5183 versus BARIUM_100nA_100nA trial 8253; $d_F=3.653$, robust mechanism distance $=8.161$, model-internal $K_o$ distance $=1.375$; tier: `includes_provisional_legacy_reaudit`.

2. **BARIUM 125 nA:** BARIUM_125nA_125nA trial 0 versus BARIUM_125nA_125nA trial 9597; $d_F=3.530$, robust mechanism distance $=7.978$, model-internal $K_o$ distance $=1.910$; tier: `includes_provisional_legacy_reaudit`.

3. **BARIUM 100 nA:** BARIUM_100nA_100nA trial 5183 versus BARIUM_100nA_100nA trial 0; $d_F=4.672$, robust mechanism distance $=7.586$, model-internal $K_o$ distance $=1.129$; tier: `includes_provisional_legacy_reaudit`.

4. **CONTROL 75 nA:** CONTROL_75nA_75nA trial 194 versus CONTROL_75nA_75nA trial 2455; $d_F=0.548$, robust mechanism distance $=5.784$, model-internal $K_o$ distance $=1.870$; tier: `includes_provisional_legacy_reaudit`.

5. **BARIUM 125 nA:** BARIUM_125nA_125nA trial 9597 versus BARIUM_125nA_125nA trial 5258; $d_F=2.983$, robust mechanism distance $=5.668$, model-internal $K_o$ distance $=0.831$; tier: `includes_provisional_legacy_reaudit`.

6. **CONTROL 150 nA:** CONTROL_150nA_150nA trial 2274 versus CONTROL_150nA_150nA trial 1548; $d_F=0.294$, robust mechanism distance $=4.970$, model-internal $K_o$ distance $=1.972$; tier: `both_covariance_accepted`.

Only the final CONTROL 150-nA pair in this demonstration consists of two covariance-accepted configurations; the others include at least one legacy provisional candidate and must be labelled accordingly.

## 8. Identifiability

Local feature sensitivities and feature-space Fisher information matrices were computed for 18 representative configurations, with 11 effective parameters:

$$g_{\mathrm{Kir}},\ P_{K,\mathrm{gap}},\ g_s,\ g_t,\epsilon,\ K_{\mathrm{bath}},\ g_l,\ V_s,\ V_l,\ Z_t,\ Z_s.$$

The median log10 span between the largest and smallest positive FIM eigenvalues was **14.93 decades**. Each 11-parameter FIM had only 7-10 modes above $10^{-12}$, indicating strong sloppiness and practical non-identifiability. Median local feature sensitivity was approximately zero for $g_s$, $Z_t$, and $Z_s$ in the sampled configurations, reflecting closed or saturated recruitment in many trajectories rather than proof that these parameters are biologically irrelevant.

Database profile tables and prediction profiles are also exported. They should be interpreted as retrospective ensemble profiles, not formal likelihood profiles from a joint refit.

![FIM eigenspectra](../figures/identifiability/fim.png)

![Local sensitivities](../figures/identifiability/sensitivities.png)

## 9. No-refit perturbation prediction

CONTROL-inferred configurations were subjected to fixed virtual MFA and barium operators without refitting. None passed the narrow technical single-trace MFA/BARIUM covariance criterion:

| predicted_condition   |   size |   sum |   mean |
|:----------------------|-------:|------:|-------:|
| BARIUM                |     45 |     0 |      0 |
| MFA                   |     45 |     0 |      0 |

This is an informative negative result. The old independent-condition optimization demonstrates flexibility, but the present blocker operators and CONTROL ensembles do not yet provide no-refit pharmacological validation. The conclusion should not be that the model cannot represent the blocker conditions; rather, independent fits cannot be reinterpreted as predictive pharmacology without a calibrated perturbation operator and multi-condition inference.

![No-refit prediction](../figures/no_refit/no_refit.png)

## 10. Retrospective cross-current validation

A subset of configurations was replayed at all six current levels without refitting. The overall pass fractions were:

| experiment   |   size |   sum |   mean |
|:-------------|-------:|------:|-------:|
| BARIUM       |     72 |     0 | 0      |
| CONTROL      |     72 |    34 | 0.4722 |
| MFA          |     66 |     0 | 0      |

CONTROL configurations inferred at 100-175 nA generalized partially to other CONTROL inputs, whereas MFA and BARIUM provisional configurations did not pass the technical target envelopes. This supports the planned future joint multi-current optimization, but the retrospective test already identifies configurations worth carrying forward as warm starts.

![Cross-current validation](../figures/cross_current/cross_current.png)

## 11. Kiani phenotype layer

The Kiani-derived phenotype tags are qualitative population-level analogues only. They are not incorporated into cell-level voltage acceptance and are not used as a cell-level $K_o$ equivalence target. The classifier asks whether an accepted model configuration is directionally consistent with combinations such as low Kir/high coupling/high $K_o$ accumulation or high Kir/lower coupling/lower accumulation. The current model has no explicit Na/K-ATPase state, so undershoot or recovery cannot be assigned molecularly to NKA.

![Kiani-inspired tags](../figures/external_phenotypes/kiani_tags.png)

## 12. Defensible claims from the present legacy analysis

The legacy database supports the following statements:

- the membrane feature data constrain a nonunique parameter ensemble;
- many configuration pairs are voltage-equivalent under cell-derived CONTROL covariance;
- current/flux decompositions differ among some voltage-equivalent pairs;
- these distinctions survive the $Y$ transformation, slow $\lambda_s$, and alternative recruitment closures for most candidates;
- hidden $K_o$ predictions often diverge despite voltage equivalence;
- a subset has similar model-internal $K_o$ predictions and different robust mechanisms, constituting model-internal functional-degeneracy candidates;
- independent-condition fits do not yet constitute no-refit pharmacological prediction;
- severe practical non-identifiability remains and must be separated from mechanism-level degeneracy.

The legacy analysis does **not** yet establish cell-level biological homeostatic degeneracy because no matched cell-level $K_o$ function or covariance is available.

## 13. Recommended manuscript inference language

> Experimental membrane kinetics define an accepted feature region rather than a unique parameter solution. After controlling for cumulative-state redundancy, model-coordinate choice, slow spatial-memory regularization, and recruitment closure, the accepted ensemble contains distinct local-spatial current strategies. Some strategies are observationally equivalent only at the membrane-voltage level and predict different extracellular-potassium trajectories. A smaller subset preserves similar model-internal potassium behavior through different robust current balances and is therefore classified as candidate functional degeneracy within the model. Direct biological validation requires matched cell-level potassium measurements or successful no-refit prediction of an independent perturbation dataset.

## 14. Reproducibility and run levels

- `configs/demo.json`: completed validation run; top 10 trials per DB plus all 86 old candidates.
- `configs/publication_validation.json`: broader top-60 validation configuration.
- `configs/full_publication.json`: 300 trials per DB, 5-ms integration, 2000 bootstrap samples, and uncapped acceptance. Paths must be edited before use.
- Random seed: `86d952e6bfe4` identifies the resolved configuration digest; the explicit seed is stored in `resolved_config.json`.
- Unit tests: 6 core tests pass.

## 15. Output map

- `tables/legacy_accepted_candidate_full_classification.csv`: every old candidate with stationarity and robustness classification.
- `tables/experimental_uncertainty_registry.csv`: target vectors, covariance diagonals, and bootstrap thresholds.
- `tables/accepted_configurations.csv`: covariance-accepted screen.
- `tables/structural_robustness_and_NESS_classification.csv`: five tests and sustained-bath analysis.
- `tables/pairwise_degeneracy_classification.csv`: explicit pair categories.
- `tables/degeneracy_category_registry.csv`: definitions and evidence boundary.
- `tables/local_feature_sensitivities.csv`, `FIM_*`, profiles: identifiability.
- `tables/no_refit_virtual_pharmacology.csv`: no-refit blocker test.
- `tables/retrospective_cross_current_validation.csv`: old-DB generalization test.
- `figures/`: 38 generated figures; see `figure_manifest.csv`.
