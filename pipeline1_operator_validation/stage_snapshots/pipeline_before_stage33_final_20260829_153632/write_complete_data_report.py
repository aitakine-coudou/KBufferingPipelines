#!/usr/bin/env python3
from pathlib import Path
import json
import pandas as pd
import numpy as np

OUT=Path('/mnt/data/astrocyte_degeneracy_v2/results_validation')
T=OUT/'tables'
F=pd.read_csv(T/'complete_kpump_features_by_cell_sweep.csv')
Q=pd.read_csv(T/'complete_kpump_preprocess_qc.csv')
M=pd.read_csv(T/'regional_mixed_model_terms.csv')
P=pd.read_csv(T/'regional_multivariate_permutation_by_current.csv')
E=pd.read_csv(T/'evaluation_ensemble_complete_data_rescore.csv')
OB=pd.read_csv(T/'operator_best_per_configuration_region.csv')
OG=pd.read_csv(T/'operator_global_shared_best.csv')
OA=pd.read_csv(T/'operator_biological_anchor_summary.csv')
OC=pd.read_csv(T/'operator_leave_one_out_summary.csv')
SC=pd.read_csv(T/'stimulation_cross_current_coverage.csv')
SL=pd.read_csv(T/'stimulation_leave_one_out_coverage.csv')
SA=pd.read_csv(T/'stimulation_nominal_anchor_coverage.csv')
SG=pd.read_csv(T/'stimulation_global_shared_best_by_current.csv')
PR=pd.read_csv(T/'db_condition_parameter_prior_summary.csv')
PF=pd.read_csv(T/'db_median_fold_vs_control.csv')
R=pd.read_csv(T/'complete_uncertainty_registry.csv')

cell_counts=F.groupby(['condition','region']).cell_id.nunique()
missing=F[['peak_depolarization_mV','rise_slope_mV_per_s','rise_tau_s','plateau_slope_mV_per_s','decay_slope_mV_per_s','decay_tau_s','undershoot_magnitude_mV','return_slope_mV_per_s']].isna().mean()
acc=E.groupby(['experiment','complete_data_acceptance_class']).size()

lines=[]
a=lines.append
A=lines.extend
A(['# Complete K-pump covariance, perturbation-operator, and stimulation-operator validation','',
'## Purpose and relation to the previous pipeline','',
'This extension retains the complete structural-degeneracy, mechanistic-degeneracy, stationarity, identifiability, pairwise-classification, and no-refit analyses from the preceding validation pipeline. It replaces the provisional experimental-uncertainty layer with the complete DH/VH ZT3 K-pump data and adds region-aware, multidimensional pharmacological operators and a two-dimensional stimulation operator. The old result package is preserved under `base_results_v1/`; the extension never overwrites its evidential labels.','',
'All `.atf` files were treated as independent biological cells, as specified for this analysis. Files containing `old` were excluded. The same feature implementation is applied to experimental and simulated traces.','',
'## Complete experimental dataset',''])
for (c,r),n in cell_counts.items(): a(f'- {c}, {r}: **{n} cells** ({6*n} current-level sweeps).')
a(f'- Total: **{F.cell_id.nunique()} independent cells**, **{len(F)} cell-by-current traces**.')
a(f'- Mean repaired-sample fraction: {Q.fraction_corrected.mean():.4f}; maximum: {Q.fraction_corrected.max():.4f}. The largest fractions correspond to the prespecified long-artifact windows.')
a('')
a('The covariance vector contains seven completely observed features: peak depolarization, rise slope, rise time, plateau slope, decay slope, decay time, and undershoot magnitude. `return_slope_mV_per_s` is retained as an auxiliary univariate measure because it is undefined in {:.1f}% of traces.'.format(100*missing['return_slope_mV_per_s']))
A(['','## Covariance-calibrated acceptance','',
'For condition `c`, current `j`, and regional scope `r`, the feature vector is evaluated using a Ledoit–Wolf shrinkage covariance model:', '',
'```text','d_M(F) = sqrt[(F-mu)^T Sigma^{-1} (F-mu)].','```','',
'The primary threshold is', '',
'```text','d_M <= sqrt(chi-square_{0.95, 7}) = 3.7506.','```','',
'Shrinkage is necessary because each regional perturbation group contains only 6–7 cells while the covariance vector contains seven features. Cross-validated bootstrap distances and pairwise bootstrap thresholds are exported as sensitivity diagnostics, but are not used as the primary acceptance cutoff because leave-one-out thresholds were unstable in these small regional samples.','',
'- CONTROL primary acceptance: pooled DH+VH covariance, with separate DH/VH sensitivity models retained.','- MFA and MFA+Ba acceptance: separate DH and VH covariance models.','',
'No cell-level experimental extracellular-potassium equivalence profile is introduced. All hidden `Ko` comparisons remain model-internal.','',
'## Regional kinetic analysis',''])
for cond in ('CONTROL','MFA','BARIUM'):
    sig=M[(M.condition==cond)&(M.qvalue_bh<.05)]
    a(f'- {cond}: {len(sig)} regional main-effect or region-by-current terms passed BH q<0.05.')
A(['',
'The complete-data result does **not** support an unqualified statement that CONTROL regional kinetic profiles are identical. In CONTROL, peak depolarization and plateau slope did not show significant regional terms, but rise slope, rise time, decay slope, decay time, and undershoot contained significant regional effects. The multivariate DH–VH permutation test was significant at every CONTROL current. Thus, pooled CONTROL is retained as a prespecified primary model-acceptance policy, not as proof of full regional equivalence. Region-specific CONTROL sensitivity results are exported.','',
'Under MFA, regional effects were concentrated in peak depolarization and current-dependent peak/rise/decay kinetics. Under MFA+Ba, peak amplitude, rise kinetics, decay-time trend, and undershoot trend showed regional structure. These differences justify the requested region-aware perturbation thresholds.','',
'## Reclassification of the existing evaluation ensemble',''])
for (cond,cl),n in acc.items():a(f'- {cond}, {cl}: {n}')
A(['',
'These counts concern the 101-configuration validation ensemble retained from the previous pipeline. They are not counts over every trial in the databases.','',
'## Pharmacological operators','',
'The pharmacological layer begins from CONTROL-inferred intrinsic configurations and applies no parameter refitting. The total gap permeability is perturbed as the identifiable product', '',
'```text','Pkgap = d * Pk.','```','',
'Two MFA families are evaluated:', '',
'1. `gs × Pkgap`, where `gs` and total gap permeability are varied independently.','2. `(gs/gt) × Pkgap`, where the spatial-to-local conversion ratio is varied. To change the ratio by factor `r` without changing its geometric-mean scale, the implementation uses `gs <- gs*sqrt(r)` and `gt <- gt/sqrt(r)`.','',
'The MFA+Ba operator adds `gKir` as a simultaneous third axis. It is a full Cartesian grid, not a sequential MFA fit followed by a one-dimensional Kir fit. Every grid contains the factor 1.0, so unchanged axes and one-parameter perturbations are included.','',
'Validation grid factors:', '',
'- MFA `gs` or `gs/gt`: 0.30, 0.50, 0.70, 0.85, 1.00.','- MFA `Pkgap`: 0.10, 0.30, 0.50, 0.70, 0.85, 1.00.','- MFA+Ba `gs` or `gs/gt`: 0.30, 0.50, 0.75, 1.00.','- MFA+Ba `Pkgap`: 0.10, 0.30, 0.50, 0.75, 1.00.','- `gKir` in MFA+Ba: 0.00, 0.10, 0.30, 0.60, 1.00.','',
'The 0.30 coupling-capacity factor is treated as a user-specified biological anchor corresponding to an approximate 70% reduction. It is not inferred from the old MFA databases. The old MFA databases were optimized independently and often contain compensatory increases in `Pk`, `d`, or `Pkgap`; their condition-wise distributions are therefore exported as descriptive priors, not interpreted as direct blocker dose–response estimates.','',
'### Operator results: three evidence tiers','',
'**Per-configuration best grid point (exploratory upper bound).**'])
for (target,fam,region),g in OB.groupby(['target_condition','operator_family','region']):
    a(f'- {target}, {fam}, {region}: {int(g.accepted.sum())}/{len(g)} configurations had at least one accepted grid point.')
A(['','**One globally shared operator point across the six source currents.**'])
for r in OG.itertuples(index=False):
    x=getattr(r,'gs_over_gt_factor',np.nan) if str(r.operator_family).startswith('gsOverGt') else getattr(r,'gs_factor',np.nan)
    xname='gs/gt' if str(r.operator_family).startswith('gsOverGt') else 'gs'
    a(f'- {r.target_condition}, {r.operator_family}, {r.region}: pass fraction {r.pass_fraction:.3f}; best {xname} factor={x:g}, Pkgap factor={r.Pkgap_factor:g}, gKir factor={r.gkir_factor:g}; median normalized distance={r.median_normalized_distance:.3f}.')
A(['','**Leave-one-configuration/current-out shared-operator test.**'])
for r in OC.itertuples(index=False):
    a(f'- {r.target_condition}, {r.operator_family}, {r.region}: held-out pass fraction {r.heldout_pass_fraction:.3f}; median held-out normalized distance {r.heldout_median_normalized_distance:.3f}.')
A(['',
'The strongest retained result is partial DH compatibility for the MFA `(gs/gt) × Pkgap` operator. No operator family generalized to VH under the current old CONTROL configurations, and no MFA+Ba operator generalized under leave-one-out testing. This is a useful negative result: the richer operator improves falsifiability, but the old independently optimized CONTROL ensembles do not yet provide a region-general predictive pharmacology model.','',
'## Two-dimensional stimulation operator','',
'For target current `j`, the input grid is', '',
'```text','Kbath_middle in [Kcal(j)-1, Kcal(j), Kcal(j)+1] mM','epsilon_effective = eps * eps_middle in [q10, median, q90]','```','',
'where the calibrated centers are 6.4, 7.23, 8.2, 9.5, 10.1, and 10.5 mM for 50–175 nA. The epsilon quantiles were recalculated from **all 164,559 completed non-penalty trials** in the 18 supplied databases, not only from the previously screened top trials.','',
'Three levels of cross-current evidence are reported:', '',
'1. **Configuration-specific best stimulus point:** an optimistic upper bound.','2. **Global/leave-one-configuration-out stimulus calibration:** the input vector is selected from other configurations and evaluated on the held-out configuration.','3. **Nominal anchor:** calibrated `Kbath` and the grid value nearest the full-database median effective epsilon.',''])
a(f'- Configuration-specific upper bound: {int(SC.all_six_currents_accepted.sum())}/{len(SC)} configurations passed all six currents.')
a(f'- Leave-one-configuration-out: {int(SL.all_six_currents_accepted.sum())}/{len(SL)} passed all six currents; median accepted-current fraction={SL.fraction_currents_accepted.median():.3f}.')
a(f'- Nominal anchor: {int(SA.all_six_currents_accepted.sum())}/{len(SA)} passed all six currents; median accepted-current fraction={SA.fraction_currents_accepted.median():.3f}.')
A(['',
'The difference between the configuration-specific upper bound and the held-out/anchor results demonstrates why post-hoc stimulus tuning must not be interpreted as genuine cross-current prediction. Nevertheless, most held-out configurations passed four or five of six currents, indicating that uncertainty in the calibrated input vector explains part—but not all—of the old current-specific fitting problem.','',
'## Interpretation for the degeneracy claim','',
'This complete-data extension does not replace the five-category degeneracy analysis. It strengthens its observable and perturbational layers:', '',
'- Structural state degeneracy remains evaluated by the `G<->Y`, `v0`, `lambda_s`, and recruitment-closure tests.','- Parameter redundancy remains distinguished from differences in robust current coordinates.','- Voltage equivalence with divergent model-predicted `Ko` remains an observational-equivalence category, not homeostatic degeneracy.','- Similar model-internal `Ko` with different robust currents remains a candidate functional-degeneracy category only.','- Region-aware perturbation predictions now provide a stricter falsifiability test for mechanistic modes.','',
'Because no matched cell-level `Ko` dataset exists for the K-pump recordings, the covariance thresholds constrain membrane kinetics only. Population-level extracellular-potassium phenotypes can later be incorporated in the generic sustained-source model as an external validation layer, but they should not be used to retroactively define cell-level `Ko` equivalence here.','',
'## Recommended evidential wording','',
'> The complete K-pump dataset defines condition-, current-, and region-aware membrane-kinetic covariance envelopes. Old CONTROL-inferred configurations exhibit partial cross-current generalization after uncertainty in the stimulation vector is represented explicitly. A simultaneous `gs/gt`–`Pkgap` MFA operator reproduces a subset of dorsal perturbation profiles, but neither the MFA operators nor the three-dimensional MFA+Ba operators generalize across ventral profiles in leave-one-configuration-out tests. Thus, the present old-database analysis supports model-internal mechanistic diversity and falsifiable regional predictions, but not yet a universal no-refit pharmacological mapping.','',
'## Reproducibility and execution profiles','',
'Run the full extension with:', '',
'```bash','python run_complete_data_pipeline.py --config configs/complete_data_validation.json --resume','```','',
'The validation profile uses one CONTROL source configuration per current, the 5x6 MFA grids, the 4x5x5 MFA+Ba grids, and a 3x3 stimulation grid. `configs/complete_data_full.json` increases the number of source configurations, bootstrap replicates, and grid density. Hard process-level timeouts isolate pathological ODE points so a stiff solve cannot block the batch.','',
'## Principal output tables','',
'- `complete_uncertainty_registry.csv`: pooled/regional centers, thresholds, and feature registry.','- `evaluation_ensemble_complete_data_rescore.csv`: complete-data reclassification of the old evaluation ensemble.','- `MFA_operator_grid_full.csv`, `MFA_Ba_operator_grid_full.csv`: every 2-D/3-D operator simulation.','- `operator_global_shared_best.csv`: one shared operator selected across source currents.','- `operator_leave_one_configuration_out.csv`: held-out operator validation.','- `stimulation_vector_grid_full.csv`: every Kbath-epsilon input simulation.','- `stimulation_leave_one_configuration_out.csv`: held-out stimulation calibration.','- `db_condition_parameter_prior_summary.csv`: quantiles from all completed old DB trials.','- The complete preceding validation pipeline remains under `base_results_v1/`.','',
'## Limitations','',
'1. Regional covariance estimates are based on 4–7 cells per region/condition and therefore require shrinkage; uncertainty remains substantial.','2. Grid-screened in-sample compatibility is not equivalent to a preregistered no-refit prediction. The leave-one-out tables are the stronger evidence tier.','3. Old condition-specific databases were optimized independently and cannot identify a unique molecular blocker operator.','4. The reduced model lacks explicit Na/K-ATPase, sodium, chloride, pH, and volume states.','5. Hidden extracellular-potassium trajectories remain model-internal for the cell-level K-pump analysis.','6. A future joint multi-current and joint-pharmacology optimization is still required for the strongest biological-degeneracy claim.'])

report='\n'.join(lines)+'\n'
(OUT/'report'/'COMPLETE_DATA_OPERATOR_REPORT.md').write_text(report)
print('wrote',len(report),'characters')
