# Complete K-pump covariance, perturbation-operator, and stimulation-operator validation

## Purpose and relation to the previous pipeline

This extension retains the complete structural-degeneracy, mechanistic-degeneracy, stationarity, identifiability, pairwise-classification, and no-refit analyses from the preceding validation pipeline. It replaces the provisional experimental-uncertainty layer with the complete DH/VH ZT3 K-pump data and adds region-aware, multidimensional pharmacological operators and a two-dimensional stimulation operator. The old result package is preserved under `base_results_v1/`; the extension never overwrites its evidential labels.

All `.atf` files were treated as independent biological cells, as specified for this analysis. Files containing `old` were excluded. The same feature implementation is applied to experimental and simulated traces.

## Complete experimental dataset

- BARIUM, DH: **6 cells** (36 current-level sweeps).
- BARIUM, VH: **7 cells** (42 current-level sweeps).
- CONTROL, DH: **5 cells** (30 current-level sweeps).
- CONTROL, VH: **4 cells** (24 current-level sweeps).
- MFA, DH: **6 cells** (36 current-level sweeps).
- MFA, VH: **7 cells** (42 current-level sweeps).
- Total: **35 independent cells**, **210 cell-by-current traces**.
- Mean repaired-sample fraction: 0.0011; maximum: 0.0716. The largest fractions correspond to the prespecified long-artifact windows.

The covariance vector contains seven completely observed features: peak depolarization, rise slope, rise time, plateau slope, decay slope, decay time, and undershoot magnitude. `return_slope_mV_per_s` is retained as an auxiliary univariate measure because it is undefined in 32.9% of traces.

## Covariance-calibrated acceptance

For condition `c`, current `j`, and regional scope `r`, the feature vector is evaluated using a Ledoit–Wolf shrinkage covariance model:

```text
d_M(F) = sqrt[(F-mu)^T Sigma^{-1} (F-mu)].
```

The primary threshold is

```text
d_M <= sqrt(chi-square_{0.95, 7}) = 3.7506.
```

Shrinkage is necessary because each regional perturbation group contains only 6–7 cells while the covariance vector contains seven features. Cross-validated bootstrap distances and pairwise bootstrap thresholds are exported as sensitivity diagnostics, but are not used as the primary acceptance cutoff because leave-one-out thresholds were unstable in these small regional samples.

- CONTROL primary acceptance: pooled DH+VH covariance, with separate DH/VH sensitivity models retained.
- MFA and MFA+Ba acceptance: separate DH and VH covariance models.

No cell-level experimental extracellular-potassium equivalence profile is introduced. All hidden `Ko` comparisons remain model-internal.

## Regional kinetic analysis

- CONTROL: 8 regional main-effect or region-by-current terms passed BH q<0.05.
- MFA: 4 regional main-effect or region-by-current terms passed BH q<0.05.
- BARIUM: 8 regional main-effect or region-by-current terms passed BH q<0.05.

The complete-data result does **not** support an unqualified statement that CONTROL regional kinetic profiles are identical. In CONTROL, peak depolarization and plateau slope did not show significant regional terms, but rise slope, rise time, decay slope, decay time, and undershoot contained significant regional effects. The multivariate DH–VH permutation test was significant at every CONTROL current. Thus, pooled CONTROL is retained as a prespecified primary model-acceptance policy, not as proof of full regional equivalence. Region-specific CONTROL sensitivity results are exported.

Under MFA, regional effects were concentrated in peak depolarization and current-dependent peak/rise/decay kinetics. Under MFA+Ba, peak amplitude, rise kinetics, decay-time trend, and undershoot trend showed regional structure. These differences justify the requested region-aware perturbation thresholds.

## Reclassification of the existing evaluation ensemble

- BARIUM, DH_only: 1
- BARIUM, both: 29
- CONTROL, pooled_control: 45
- MFA, DH_only: 4
- MFA, VH_only: 3
- MFA, both: 8
- MFA, neither: 11

These counts concern the 101-configuration validation ensemble retained from the previous pipeline. They are not counts over every trial in the databases.

## Pharmacological operators

The pharmacological layer begins from CONTROL-inferred intrinsic configurations and applies no parameter refitting. The total gap permeability is perturbed as the identifiable product

```text
Pkgap = d * Pk.
```

Two MFA families are evaluated:

1. `gs × Pkgap`, where `gs` and total gap permeability are varied independently.
2. `(gs/gt) × Pkgap`, where the spatial-to-local conversion ratio is varied. To change the ratio by factor `r` without changing its geometric-mean scale, the implementation uses `gs <- gs*sqrt(r)` and `gt <- gt/sqrt(r)`.

The MFA+Ba operator adds `gKir` as a simultaneous third axis. It is a full Cartesian grid, not a sequential MFA fit followed by a one-dimensional Kir fit. Every grid contains the factor 1.0, so unchanged axes and one-parameter perturbations are included.

Validation grid factors:

- MFA `gs` or `gs/gt`: 0.30, 0.50, 0.70, 0.85, 1.00.
- MFA `Pkgap`: 0.10, 0.30, 0.50, 0.70, 0.85, 1.00.
- MFA+Ba `gs` or `gs/gt`: 0.30, 0.50, 0.75, 1.00.
- MFA+Ba `Pkgap`: 0.10, 0.30, 0.50, 0.75, 1.00.
- `gKir` in MFA+Ba: 0.00, 0.10, 0.30, 0.60, 1.00.

The 0.30 coupling-capacity factor is treated as a user-specified biological anchor corresponding to an approximate 70% reduction. It is not inferred from the old MFA databases. The old MFA databases were optimized independently and often contain compensatory increases in `Pk`, `d`, or `Pkgap`; their condition-wise distributions are therefore exported as descriptive priors, not interpreted as direct blocker dose–response estimates.

### Operator results: three evidence tiers

**Per-configuration best grid point (exploratory upper bound).**
- BARIUM, gsOverGt_x_Pkgap_x_gkir, DH: 1/6 configurations had at least one accepted grid point.
- BARIUM, gsOverGt_x_Pkgap_x_gkir, VH: 0/6 configurations had at least one accepted grid point.
- BARIUM, gs_x_Pkgap_x_gkir, DH: 1/6 configurations had at least one accepted grid point.
- BARIUM, gs_x_Pkgap_x_gkir, VH: 0/6 configurations had at least one accepted grid point.
- MFA, gsOverGt_x_Pkgap, DH: 3/6 configurations had at least one accepted grid point.
- MFA, gsOverGt_x_Pkgap, VH: 0/6 configurations had at least one accepted grid point.
- MFA, gs_x_Pkgap, DH: 1/6 configurations had at least one accepted grid point.
- MFA, gs_x_Pkgap, VH: 0/6 configurations had at least one accepted grid point.

**One globally shared operator point across the six source currents.**
- BARIUM, gsOverGt_x_Pkgap_x_gkir, DH: pass fraction 0.167; best gs/gt factor=0.3, Pkgap factor=0.5, gKir factor=0; median normalized distance=2.857.
- BARIUM, gsOverGt_x_Pkgap_x_gkir, VH: pass fraction 0.000; best gs/gt factor=0.3, Pkgap factor=0.3, gKir factor=0; median normalized distance=1.743.
- BARIUM, gsOverGt_x_Pkgap_x_gkir, joint: pass fraction 0.000; best gs/gt factor=0.3, Pkgap factor=0.3, gKir factor=0; median normalized distance=1.743.
- BARIUM, gs_x_Pkgap_x_gkir, DH: pass fraction 0.167; best gs factor=0.3, Pkgap factor=0.5, gKir factor=0; median normalized distance=2.857.
- BARIUM, gs_x_Pkgap_x_gkir, VH: pass fraction 0.000; best gs factor=0.3, Pkgap factor=0.3, gKir factor=0; median normalized distance=1.743.
- BARIUM, gs_x_Pkgap_x_gkir, joint: pass fraction 0.000; best gs factor=0.3, Pkgap factor=0.3, gKir factor=0; median normalized distance=1.743.
- MFA, gsOverGt_x_Pkgap, DH: pass fraction 0.500; best gs/gt factor=0.3, Pkgap factor=1, gKir factor=1; median normalized distance=1.021.
- MFA, gsOverGt_x_Pkgap, VH: pass fraction 0.000; best gs/gt factor=0.3, Pkgap factor=0.1, gKir factor=1; median normalized distance=2.069.
- MFA, gsOverGt_x_Pkgap, joint: pass fraction 0.000; best gs/gt factor=0.3, Pkgap factor=0.1, gKir factor=1; median normalized distance=2.069.
- MFA, gs_x_Pkgap, DH: pass fraction 0.167; best gs factor=0.3, Pkgap factor=0.7, gKir factor=1; median normalized distance=1.150.
- MFA, gs_x_Pkgap, VH: pass fraction 0.000; best gs factor=0.3, Pkgap factor=0.1, gKir factor=1; median normalized distance=2.118.
- MFA, gs_x_Pkgap, joint: pass fraction 0.000; best gs factor=0.3, Pkgap factor=0.1, gKir factor=1; median normalized distance=2.118.

**Leave-one-configuration/current-out shared-operator test.**
- BARIUM, gsOverGt_x_Pkgap_x_gkir, DH: held-out pass fraction 0.000; median held-out normalized distance 4.532.
- BARIUM, gsOverGt_x_Pkgap_x_gkir, VH: held-out pass fraction 0.000; median held-out normalized distance 8.462.
- BARIUM, gsOverGt_x_Pkgap_x_gkir, joint: held-out pass fraction 0.000; median held-out normalized distance 8.462.
- BARIUM, gs_x_Pkgap_x_gkir, DH: held-out pass fraction 0.000; median held-out normalized distance 4.532.
- BARIUM, gs_x_Pkgap_x_gkir, VH: held-out pass fraction 0.000; median held-out normalized distance 8.462.
- BARIUM, gs_x_Pkgap_x_gkir, joint: held-out pass fraction 0.000; median held-out normalized distance 8.462.
- MFA, gsOverGt_x_Pkgap, DH: held-out pass fraction 0.333; median held-out normalized distance 1.041.
- MFA, gsOverGt_x_Pkgap, VH: held-out pass fraction 0.000; median held-out normalized distance 2.069.
- MFA, gsOverGt_x_Pkgap, joint: held-out pass fraction 0.000; median held-out normalized distance 2.069.
- MFA, gs_x_Pkgap, DH: held-out pass fraction 0.167; median held-out normalized distance 1.150.
- MFA, gs_x_Pkgap, VH: held-out pass fraction 0.000; median held-out normalized distance 2.122.
- MFA, gs_x_Pkgap, joint: held-out pass fraction 0.000; median held-out normalized distance 2.122.

The strongest retained result is partial DH compatibility for the MFA `(gs/gt) × Pkgap` operator. No operator family generalized to VH under the current old CONTROL configurations, and no MFA+Ba operator generalized under leave-one-out testing. This is a useful negative result: the richer operator improves falsifiability, but the old independently optimized CONTROL ensembles do not yet provide a region-general predictive pharmacology model.

## Two-dimensional stimulation operator

For target current `j`, the input grid is

```text
Kbath_middle in [Kcal(j)-1, Kcal(j), Kcal(j)+1] mM
epsilon_effective = eps * eps_middle in [q10, median, q90]
```

where the calibrated centers are 6.4, 7.23, 8.2, 9.5, 10.1, and 10.5 mM for 50–175 nA. The epsilon quantiles were recalculated from **all 164,559 completed non-penalty trials** in the 18 supplied databases, not only from the previously screened top trials.

Three levels of cross-current evidence are reported:

1. **Configuration-specific best stimulus point:** an optimistic upper bound.
2. **Global/leave-one-configuration-out stimulus calibration:** the input vector is selected from other configurations and evaluated on the held-out configuration.
3. **Nominal anchor:** calibrated `Kbath` and the grid value nearest the full-database median effective epsilon.

- Configuration-specific upper bound: 6/6 configurations passed all six currents.
- Leave-one-configuration-out: 1/6 passed all six currents; median accepted-current fraction=0.833.
- Nominal anchor: 1/6 passed all six currents; median accepted-current fraction=0.667.

The difference between the configuration-specific upper bound and the held-out/anchor results demonstrates why post-hoc stimulus tuning must not be interpreted as genuine cross-current prediction. Nevertheless, most held-out configurations passed four or five of six currents, indicating that uncertainty in the calibrated input vector explains part—but not all—of the old current-specific fitting problem.

## Interpretation for the degeneracy claim

This complete-data extension does not replace the five-category degeneracy analysis. It strengthens its observable and perturbational layers:

- Structural state degeneracy remains evaluated by the `G<->Y`, `v0`, `lambda_s`, and recruitment-closure tests.
- Parameter redundancy remains distinguished from differences in robust current coordinates.
- Voltage equivalence with divergent model-predicted `Ko` remains an observational-equivalence category, not homeostatic degeneracy.
- Similar model-internal `Ko` with different robust currents remains a candidate functional-degeneracy category only.
- Region-aware perturbation predictions now provide a stricter falsifiability test for mechanistic modes.

Because no matched cell-level `Ko` dataset exists for the K-pump recordings, the covariance thresholds constrain membrane kinetics only. Population-level extracellular-potassium phenotypes can later be incorporated in the generic sustained-source model as an external validation layer, but they should not be used to retroactively define cell-level `Ko` equivalence here.

## Recommended evidential wording

> The complete K-pump dataset defines condition-, current-, and region-aware membrane-kinetic covariance envelopes. Old CONTROL-inferred configurations exhibit partial cross-current generalization after uncertainty in the stimulation vector is represented explicitly. A simultaneous `gs/gt`–`Pkgap` MFA operator reproduces a subset of dorsal perturbation profiles, but neither the MFA operators nor the three-dimensional MFA+Ba operators generalize across ventral profiles in leave-one-configuration-out tests. Thus, the present old-database analysis supports model-internal mechanistic diversity and falsifiable regional predictions, but not yet a universal no-refit pharmacological mapping.

## Reproducibility and execution profiles

Run the full extension with:

```bash
python run_complete_data_pipeline.py --config configs/complete_data_validation.json --resume
```

The validation profile uses one CONTROL source configuration per current, the 5x6 MFA grids, the 4x5x5 MFA+Ba grids, and a 3x3 stimulation grid. `configs/complete_data_full.json` increases the number of source configurations, bootstrap replicates, and grid density. Hard process-level timeouts isolate pathological ODE points so a stiff solve cannot block the batch.

## Principal output tables

- `complete_uncertainty_registry.csv`: pooled/regional centers, thresholds, and feature registry.
- `evaluation_ensemble_complete_data_rescore.csv`: complete-data reclassification of the old evaluation ensemble.
- `MFA_operator_grid_full.csv`, `MFA_Ba_operator_grid_full.csv`: every 2-D/3-D operator simulation.
- `operator_global_shared_best.csv`: one shared operator selected across source currents.
- `operator_leave_one_configuration_out.csv`: held-out operator validation.
- `stimulation_vector_grid_full.csv`: every Kbath-epsilon input simulation.
- `stimulation_leave_one_configuration_out.csv`: held-out stimulation calibration.
- `db_condition_parameter_prior_summary.csv`: quantiles from all completed old DB trials.
- The complete preceding validation pipeline remains under `base_results_v1/`.

## Limitations

1. Regional covariance estimates are based on 4–7 cells per region/condition and therefore require shrinkage; uncertainty remains substantial.
2. Grid-screened in-sample compatibility is not equivalent to a preregistered no-refit prediction. The leave-one-out tables are the stronger evidence tier.
3. Old condition-specific databases were optimized independently and cannot identify a unique molecular blocker operator.
4. The reduced model lacks explicit Na/K-ATPase, sodium, chloride, pH, and volume states.
5. Hidden extracellular-potassium trajectories remain model-internal for the cell-level K-pump analysis.
6. A future joint multi-current and joint-pharmacology optimization is still required for the strongest biological-degeneracy claim.
