from pathlib import Path
import json
import numpy as np
import pandas as pd

root=Path.cwd();run=Path('/tmp/pipeline2_r9_current').read_text().strip();run=Path(run);db=run/'05_corrected_database';delivery=run/'10_delivery'
read=lambda p:pd.read_csv(p,dtype={'DateCode':str},low_memory=False)
a=read(db/'animal_protocol_metrics.csv');e=read(db/'per_trial_metric_eligibility.csv');fits=read(db/'animal_challenge_fits.csv')
c=read(db/'protocol_inference/contrasts.csv');cc=read(db/'challenge_inference/contrasts.csv')
ref=read(run/'07_matched_reference/final/protocol_resilience_residuals.csv');v=read(run/'07_matched_reference/final/animal_vulnerability_slopes.csv')
man=read(run/'07_matched_reference/nested_manifold_final/nested_healthy_manifold_distances.csv')
def link(label,p):return f'[{label}]({p})'
def md(d):
 def fmt(v):
  if pd.isna(v):return 'NA'
  if isinstance(v,(float,np.floating)):return f'{v:.4g}'
  return str(v).replace('|','\\|')
 return '| '+' | '.join(map(str,d.columns))+' |\n| '+' | '.join(['---']*len(d.columns))+' |\n'+'\n'.join('| '+' | '.join(fmt(v) for v in row)+' |' for row in d.itertuples(index=False,name=None))

definitions={
'PeakAmplitude':'Positive evoked peak relative to the recording-specific corrected baseline; existing filtered peak median',
'RiseTime_25_75_s':'Time from 25% to75% of that peak on the monotone rise envelope',
'DecayTime_75_25_s':'Time from75% to25% on the monotone post-peak decay envelope',
'AccumulationRate_25_75':'0.5 × peak / rise time',
'ClearanceRate_75_25':'0.5 × peak / decay time; positive clearance magnitude',
'EF_AccumulationOverClearance':'Accumulation rate / clearance rate = decay time / rise time at compatible25–75% definitions',
'LogEF_AccumulationOverClearance':'Natural log of valid positive EF_AC',
'T1e_Direct_s':'Direct post-peak time to peak/e; observed crossing, distinct from fitted tau',
'TauDecay_s':'Existing exponential decay fit; optimizer convergence, ≥8 points and R²≥0.8 required',
'PositiveExposure':'Positive AUC from stimulus onset to stimulus offset+120s; complete fixed window and baseline/end QC',
'PositiveExposurePerPeak_s':'Positive exposure divided by the same eligible peak',
'UndershootPresence':'Observed detection state under the existing return/end/window/threshold QC; animal mean is a technical-trial proportion',
'UndershootMagnitude':'Positive magnitude of detected negative excursion; nondetection is not filled with zero magnitude',
'UndershootPerPeak':'Detected undershoot magnitude divided by valid peak',
'TimeToPeakFromStim_s':'Peak time minus stimulus onset',
'T50_Direct_s':'Direct post-peak time to half peak, under source/peak/window gates',
'BuskilaAccumulationRate_10_90':'0.8 × peak /10–90% rise duration; valid ordered landmarks',
'BuskilaClearanceRate_90_10':'0.8 × peak /90–10% decay duration; valid ordered landmarks',
'PeakOverTau_ClearanceRate':'Peak / admitted fitted tau; separate estimator from direct75–25% clearance',
'NegativeExposureMagnitude':'Existing fixed-window magnitude of negative AUC with full exposure/end QC',
'AUC_NegativePositive_Ratio_Fixed':'Negative AUC magnitude / positive AUC for the same complete fixed window',
'EBF_AccumulationDominance':'(Accumulation rate−clearance rate)/(accumulation rate+clearance rate); bounded(−1,1)',
'ReturnDelayFromPeak_s':'Observed return-to-baseline time minus peak time',
}
dictionary=a[['Domain','Metric','Units']].drop_duplicates();dictionary['OperationalDefinition']=dictionary.Metric.map(definitions)
assert dictionary.OperationalDefinition.notna().all();dictionary['QCContract']='per_trial_metric_eligibility.csv; source and metric gates required'
dictionary.to_csv(delivery/'metric_dictionary.csv',index=False)
coverage=a[a.Eligible].groupby(['Metric','Domain']).size().unstack().reindex(definitions).reset_index().fillna(0)
coverage.columns=['Metric','H: estimable /352','V: estimable /352']
primary=c[c.MultiplicityFamily.str.startswith('PRIMARY')&c.ContrastType.eq('CONDITION')].copy()
primary['Epileptic/Control EF']=primary.Ratio.map(lambda x:f'{x:.3f}')
primary['Pointwise95%CI']=primary.apply(lambda r:f'{r.RatioCI95Low:.3f}–{r.RatioCI95High:.3f}',axis=1)
primary['n(E/C)']=primary.CellN_JSON.map(lambda x:'/'.join(str(n) for n in json.loads(x).values()))
primary=primary[['Domain','ZT','Region','n(E/C)','Epileptic/Control EF','Pointwise95%CI','AdjustedP']]
fitcounts=fits.assign(Estimable=fits.FitStatus.eq('ESTIMATED')).groupby(['Model','Domain']).Estimable.sum().unstack().reset_index()
fitcounts.columns=['Model','H: estimable /88','V: estimable /88']
refcounts=[]
for domain in ['HistoricalAppliedK','VoltagePXP']:
 q=ref[ref.Domain.eq(domain)];vv=v[v.Domain.eq(domain)];m=man[man.Domain.eq(domain)]
 refcounts.append({'Domain':domain,'Resilience supported /352':int(q.PrimaryEligible.sum()),'Out of load support':int(q.ReferenceStatus.str.contains('OUTSIDE').sum()),'Target missing':int(q.ReferenceStatus.str.contains('TARGET_METRIC_MISSING').sum()),'Vulnerability /88':int(vv.VulnerabilityStatus.eq('ESTIMATED').sum()),'Nested distance /88':int(m.HealthyManifoldDistance.notna().sum())})

# Effect-change sensitivity is kept separate from waveform-unit differences.
sc=read(run/'06_sensitivities/final/sensitivity_contrasts.csv')
base=pd.concat([c[c.Metric.eq('EF_AccumulationOverClearance')],cc],ignore_index=True)
keys=['Domain','ProtocolID','Metric','ZT','ZT_A','ZT_B','Condition','Region','ContrastType','Contrast']
comparison=sc.merge(base[keys+['Estimate','AdjustedP']],on=keys,how='left',validate='many_to_one',suffixes=('_Sensitivity','_Main'))
comparison['PointEstimateChange']=comparison.Estimate_Sensitivity-comparison.Estimate_Main
comparison.to_csv(delivery/'sensitivity_contrast_changes.csv',index=False)
p=comparison[comparison.Metric.eq('EF_AccumulationOverClearance')&comparison.ProtocolID.eq('10Hz_30s')&comparison.ContrastType.isin(['CONDITION','PAIRED_REGION','CONDITION_REGION'])]
sens=p.groupby(['Sensitivity','Domain']).agg(MaxAbsoluteLogEffectChange=('PointEstimateChange',lambda x:x.abs().max()),MinimumAdjustedP=('AdjustedP_Sensitivity','min')).reset_index()
sens.to_csv(delivery/'primary_EF_sensitivity_digest.csv',index=False)
# Point changes between initial and final versions are source effects; exact
# numerical p-value changes are documented separately and never mixed with them.
old=read(run/'04_advanced_database/animal_protocol_metrics.csv')
sourceimpact=a.merge(old[keys[:0]+['Domain','Condition','ZT','AnimalID','Region','ProtocolID','Metric','Value','NTrials']],on=['Domain','Condition','ZT','AnimalID','Region','ProtocolID','Metric'],validate='one_to_one',suffixes=('_Final','_Initial'))
sourceimpact['ValueChange']=sourceimpact.Value_Final-sourceimpact.Value_Initial
sourceimpact[sourceimpact.NTrials_Final.ne(sourceimpact.NTrials_Initial)|sourceimpact.ValueChange.abs().gt(1e-12)].to_csv(delivery/'source_adjudication_aggregate_changes.csv',index=False)

report=f'''# Pipeline 2 — full advanced population analysis, R9

**2026-10-17. Run `{run.name}`.** Author review is pending. All45 included animals are represented in the database. The supported numerical analysis has been executed in separate voltage and historical-transformation domains. This is **not physical mM certification or a final45-animal GO**.

## Principal deliverables and execution state

The principal result is the {link('animal–region–protocol metric database',db/'animal_protocol_metrics.csv')}, containing **16,192 records for23 scalar metrics ×352 potential protocol slots ×2 domains**. There are **15,183 estimable records and1,009 explicit non-estimable records**. These are metric/slot counts, not biological n. The {link('complete phenotype vectors with healthy references',delivery/'animal_region_phenotype_vectors_with_references.csv')} contain176 rows:88 animal-regions in each domain. The {link('trial source/QC database',delivery/'trial_source_qc_database.csv')} contains704 voltage and700 historical trial records, and the {link('metric dictionary',delivery/'metric_dictionary.csv')} defines all23 endpoints and their units.

The final analysis input is `03_supported_extension/`; scalar/challenge inference is in `05_corrected_database/`; healthy references are in `07_matched_reference/final/`; nested distances are in `07_matched_reference/nested_manifold_final/`. The earlier `04_advanced_database/` and `07_matched_reference/main/` are retained initial diagnostic versions and must not be substituted for these final outputs. A floating-point exact-test defect and resolved source crosswalks required the final version. No earlier scientific run was overwritten.

| Component | State and scope |
| --- | --- |
| Cohort/source decisions | EXECUTED; exactly45 included animals,88 regions, four primary protocols; exclusions enforced |
| Trial kinetics and metric-specific QC | EXECUTED and independently checked in V/hKU; original ZT3 numeric measurements and5,600 core eligibility entries preserved |
| Animal scalar database and six challenge fits | EXECUTED; one valid technical trial sufficient;1022/1056 challenge fits estimable |
| Group/interaction inference and variability | EXECUTED; animal unit, paired regions, separate ZT cohorts, declared multiplicity families |
| Matched healthy resilience/vulnerability | EXECUTED WITH QUALIFICATIONS; load support and sparse-reference uncertainty restrict admission |
| Nested multivariate healthy distance | EXECUTED, EXPLORATORY;32/176 distances estimable, no group significance certificate |
| Physical ΔK, absolute resting K, physical clearance in mM/s | NOT CERTIFIED; not exported under physical concentration labels |

## Cohort, source identity and scientific provenance

The design is Control ZT3/8/15 **7/8/6** animals and Epileptic ZT3/8/15 **6/8/10**. Control ZT3 `250401` and Epileptic ZT8 `240515` remain completely excluded. Epileptic ZT15 `250402` is retained despite its filename containing250401. Sham240430/240502 are Control, pre-barium only. There are43 potential DH/VH pairs and two single-region animals:240516 VH only and250128 DH only. A date-folder identity remains the biological-unit proxy; cross-ZT reuse is not assumed without independent animal evidence.

Source reconstruction is subordinate to the advanced analysis, not its endpoint. The {link('source appendix',run/'SOURCE_DECISIONS.md')} gives exact lineage and evidence. Important current decisions are:

- The accepted R6/R7 transformations,230925 genuine-repeat recovery and corrected mixed-input derived waveform are retained. Preserved copies, superseded outputs and duplicate acquisitions do not count independently. The250127 prefactor/double-division restrictions remain metric-specific and conservative.
- Control240213 VH10Hz30 repeat2 duplicates repeat1 and is rejected in both domains. Control240228 historical VH10Hz10 repeat1 uses repeat2 input and is rejected, while its voltage repeat1 and historical repeat2 remain.
- Folder relocations for240205/240312, exact DAT-backed prior states for240220,240404 source identity, four misnamed DH5Hz20 imports, and250415's explicit selected-label2/acquisition3 crosswalk were resolved without fitting gains to tissue peaks or Excel.
- For250211, DAT plus the fixed established export and recorded divide-by-ten reproduce20 voltage and20 historical comparison waves. The genuine prior VH10Hz10 repeat1 voltage replaces the subsequently overwritten final PXP state; the unchanged original K output is restored subject to metric QC. Original PXP operations and wrong final state remain in the audit.
- **One voltage and22 historical source states remain rejected.** The latter include the duplicate/wrong-repeat cases and20 strict replay/input failures. All16 historical240325 waves remain excluded because the recorded Smooth60 behavior is unresolved. This leaves that animal's historical metrics missing while its supported voltage measurements remain available. Historical analyses have44 animals with at least one usable metric; the full45 remain represented.
- All59 PXP parser warnings were classified as zero-point, header-only Average/PS1 waves in LFP folders. They do not affect recognized primary K/voltage waves. The reader and warnings are preserved.

For250424 VH,10-Hz stored outputs reproduce the recorded K2 transformation. Primary historical5-Hz and2.5-Hz slots remain missing. A separately versioned {link('conditional5-Hz candidate',run/'qualified_250424_shape_candidate/candidate_metric_qc_and_invariance.csv')} reports strict shape diagnostics, with **all primary Eligible fields false**. The historical input zero/filter state is not established. Five conditional metrics pass per repeat; repeat1 logEF and repeat2 tau fail strict numerical invariance. Amplitude, absolute rates and exposure magnitude are not admitted, and no third historical load point is fabricated to obtain robustness.

Historical replay, correct source identity, per-metric usability and physical calibration are separate states. The main source ledger preserves acquisition parents and hashes; each aggregate carries metric-specific selected-trial provenance JSON. Reused R7 source/epoch/expression schemas are explicitly crosswalked, including the genuine DAT parent rather than treating PXP context as its producer.

## Measurements and actual availability

Primary responses use the recording-specific pre-stimulus baseline and established drift correction. The nonlinear historical transformation precedes baseline-relative feature extraction. A fixed subtraction of3.5 is never used as the evoked-response convention, and no historical Smooth operation is applied twice. Native sampling is preserved.

The existing pipeline uses the −20 to−1s baseline relative to onset, robust drift correction, Hampel/median processing and1.5-Hz Butterworth filtering; peak/landmark definitions and QC thresholds are unchanged. Core SNR is at least5. Tau additionally requires convergence, at least8 fit points and R²≥0.8. Fixed exposure requires the full onset→offset+120s window and end-state/baseline QC. Direct t1/e is not a fitted tau. Nondetected undershoot magnitude remains missing; observed presence is separately estimable. Supplemental metrics expose existing producer features with their source/core/endpoint gates; no new waveform estimator was introduced.

The following counts are animal–region–protocol slots, each with at least one eligible technical trial, out of352 per domain. {link('Per-stratum animal n, technical counts and animal IDs',delivery/'actual_metric_sample_sizes.csv')} are authoritative for individual comparisons.

{md(coverage)}

Technical trials are aggregated within animal/region/protocol and metric: geometric mean for EF_AC, arithmetic mean for other scalar endpoints. **2,531 estimable metric slots use one valid trial**. They contribute one animal observation and have no invented within-animal technical variance. For model fitting, predictor and response use exactly the same eligible technical trial IDs. Technical SD/SE and log-SD are exported; raw-EF SD is dispersion of raw repeats, not a CI around the geometric EF center.

## EF, kinetics and population inference

EF_AC is accumulation/clearance = decay75–25 time/rise25–75 time when the compatible rate definitions hold. This identity was independently verified in1295 eligible trials. EF is a kinetic balance; a lower EF alone does not demonstrate better homeostatic function. Each group comparison uses logEF, and effects below are geometric-mean ratios. Other metrics use their declared raw scale.

The primary family is five within-ZT contrasts at each of three ZTs: condition within DH/VH, paired VH−DH within each condition, and their condition×region interaction. **All15 per domain undergo Holm adjustment. None passes0.05**; minimum adjusted P is0.2154 in voltage and0.2273 in historical units. These data do not establish equivalence or absence of effects.

{md(primary)}

The listed confidence intervals are pointwise animal-bootstrap intervals, not Holm-adjusted simultaneous intervals; an interval excluding1 is not a corrected significance claim. Disease/control EF point ratios are lower in all six strata in both domains, with wide uncertainty. Interpret them alongside rise/decay/absolute-rate components and domain/source sensitivity, not as an automatic healthy-versus-impaired ranking.

All23 metrics/four protocols yield7728 declared protocol contrasts. They include within-ZT effects and condition×ZT, region×ZT and condition×region×ZT contrasts. Cross-ZT cells are independent; regional terms first use within-animal VH−DH differences. Secondary protocol/metric contrasts share their declared within-domain BH family. No secondary protocol contrast and no challenge contrast passes its stated BH0.05 family in the final analysis. Correlated domains/families are not advertised as one experiment-wide correction.

The {link('population inference methods',run/'provenance/POPULATION_INFERENCE_METHODS.txt')} specify20,000 animal bootstrap draws, SHA-derived stable seeds from20261017, exact label/sign enumeration up to100,000 allocations, otherwise100,000 Monte Carlo draws with plus-one correction. Four-cell interaction inference uses a centered stratified animal bootstrap; raw-label exchangeability is not claimed for an interaction null with main effects. Qualified HC3/animal-cluster sensitivities, standardized effects, Cliff's delta, complete-animal influence and secondary50,000-draw logEF posteriors are exported. Model assumptions and sparse cells remain explicit.

## Challenge responses, robustness and scaling

Load means **observed baseline-relative peak**, not stimulation frequency or a mandatory2.5-Hz denominator. Each animal-region model is a centered log–log OLS fit with an intercept, at least3 distinct valid protocols and nonzero predictor variation. Fits have only3–4 challenge points; their conditional model CI and exact empirical technical-trial bootstrap sensitivity do not substitute for biological replication.

{md(fitcounts)}

The models estimate signed EF–peak slope; its absolute magnitude as EF-load sensitivity; clearance75–25 versus peak; clearance75–25 versus accumulation25–75; direct t1/e versus peak; clearance90–10 versus peak; and clearance90–10 versus accumulation10–90. Across-protocol SD(logEF) is separately reported. Lower absolute EF slope indicates invariance to the observed challenges, not proven global homeostatic quality. Coefficients at reference load depend on the stated unit; log slopes do not remove uncertainty about nonlinear calibration or source versions.

The {link('challenge fit table',db/'animal_challenge_fits.csv')} retains model status, actual protocols, predictor range, slope/conditional CI, fit R² and leave-one-protocol-out diagnostics. Animal-level challenge inference exports672 declared contrasts. None passes its BH family. The disease-related directions and uncertainty are shown in the figures; fits are associations in tissue dynamics, not causal identification of an astrocyte mechanism.

## Healthy references, resilience, vulnerability and multivariate phenotype

References are exactly matched to **Domain ×ZT ×Region ×Protocol**. Across healthy animals in each stratum, log(t1/e) is regressed on log(actual peak). Control targets are held out; Epileptic targets use an equal-training-size ensemble of healthy leave-one-out fits. The target must fall within every required original training load range for primary admission. No out-of-support observation is silently extrapolated into a primary phenotype.

Resilience = predicted log(t1/e)−observed log(t1/e): positive values mean faster recovery than the fitted matched response at that load. Vulnerability = the negative slope of resilience against logload, requiring at least3 supported protocols. Positive vulnerability denotes deterioration of this relative recovery residual with increasing load. No arbitrary composite score is used. Multi-protocol challenge references separately report deviation from Control and empirical percentile at matched ZT/region.

{md(pd.DataFrame(refcounts))}

There are1368 estimable conditional matched challenge-reference components out of1408;40 target components are unavailable. Sparse support is a scientific limitation, not a reason to broaden matching strata or admit extrapolation. Extrapolation predictions remain separately labelled diagnostic columns.

Reference uncertainty uses shared Control-animal resampling across regions/protocols, reference refitting and coupled healthy-target/reference weights. Epileptic animals are resampled independently at the same biological level. Final group outputs have23 interval-bearing contrasts,21 single-animal point-only contrasts and16 empty contrasts. Cells with n<2 have no population CI. The {link('reference interval quality table',run/'07_matched_reference/final/reference_interval_quality.csv')} gives valid/failed bootstrap refit fractions. Six interval-bearing contrasts have low estimable-refit fractions; some historical ZT15 calculations use only2460/20000 valid draws. These percentile intervals are **conditional on estimable refits**, not guaranteed unconditional95% coverage. No reference P values, multiplicity-adjusted discoveries or significance claims are assigned.

The nested multivariate extension keeps the existing three-feature estimator: logEF, nested recovery residual and log(exposure/peak), robust median/MAD scaling and Ledoit–Wolf distance. The outer omitted animal is excluded from all inner recovery fits and covariance training. Every required fold must be supported, have at least4 independent complete vectors and full empirical3D rank. Only32 distances are estimable;120 fail nested load support,13 lack target features and11 lack enough complete training vectors. They are exploratory point distances; outer-fold spread is not a biological CI, and no group significance inference is supplied. The legacy non-nested manifold remains unsafe and is not used.

## Variability, uncertainty and sensitivity

Technical repeatability is stratified by domain/condition/ZT/region/protocol/metric. Valid repeat blocks determine within-animal variance, ICC(1,1) with an unbalanced effective repeat count, and Bland–Altman comparisons. Negative ICC values are preserved. Between-animal SD, its animal-bootstrap interval, group-center CI and model-based new-animal prediction interval are distinct outputs. A descriptive method-of-moments biological variance subtracts technical variance/repeat count and exposes any negative raw estimate before display truncation. Normal-model intervals that exceed nonnegative/bounded support are not admitted in the preferred downstream PI columns; no endpoints are clipped to appear plausible.

The {link('six sensitivity analyses',run/'06_sensitivities/final/sensitivity_coverage.csv')} cover250506 VH layer omission,250415 animal omission,230925 DH2.5 repeat1-only, omission of the recovered230925 DH10 repeat2, metric-specific matched-domain technical trials, and noisy-animal binomial100 voltage processing. The main cohort/outputs are preserved. Their full effects/sample sizes are in {link('sensitivity contrast changes',delivery/'sensitivity_contrast_changes.csv')}; {link('primary EF effect-change digest',delivery/'primary_EF_sensitivity_digest.csv')} reports maximum changes on the log-effect scale. The matched-domain comparison separates waveform/recorded-processing differences on common eligible trials from selection and aggregation effects. V and hKU amplitudes are not directly subtracted or presented as calibration errors.

All48 noisy voltage trials from230925/250505/250506 were reprocessed at native sampling with the existing binomial100 sensitivity. Forty-one had complete stable core comparisons; seven lacked valid core metrics, and none was labelled unstable among complete comparisons. All536 originally eligible core metrics remained eligible; eight alternative-only passes were explicitly not rescued. Maximum eligible changes were9.525% peak,3.635% EF,9.507% rise duration,4.121% decay duration and1.479% tau. This is an executed processing sensitivity, not a claim that historical Smooth or the physical sensor calibration has been revalidated.

Strict historical waveform precision failures remain failures. The21-case original diagnostic has294 metric comparisons;18 finite candidates change zero metric-QC decisions, with maximum ΔEF0.020556, Δdecay0.311761s, Δtau0.101151s and Δpeak0.005340hKU. One previously absent250211 input was subsequently recovered; the20 remaining strict failures remain excluded. No wave assertion was weakened or explained away as a global gain correction.

## Verification, reproducibility and remaining limits

The final selected scientific suite passed **152 tests and20 subtests**, including existing metric, historical and challenge numerical contracts. Isolated ingress regressions passed **30 tests and154 subtests**. The known legacy manifold leakage oracle was also run and **still fails unsuppressed**; R9 uses the new nested implementation with independent target-perturbation tests instead. These are selected-suite results, not a claim that every legacy repository test or old runner is green.

The independent {link('final database validation',run/'08_independent_validation/FINAL_VALIDATION_COMPLETE.json')} passes cohort/grid checks, all16192 aggregates, common-trial selection, source lineage, actual inference n/cells, all six NumPy challenge estimators and multiplicity. Maximum aggregate discrepancy is2.84e−14, slope/intercept discrepancy1.76e−12, and multiplicity discrepancy1.04e−13. Separate {link('reference validation',run/'08_independent_validation/FINAL_REFERENCE_VALIDATION.json')} reproduces327 supported residuals, actual explicit-clone bootstrap checks and382 nested covariance folds to below4.5e−13. These checks validate the declared numerical interfaces; they do not establish physical calibration or causal biology.

A genuine numerical defect was detected before delivery: one exact permutation test returned an impossible zero because observed raw means and centered subset arithmetic rounded differently. A real-data assertion and translated/scaled fixtures failed first. The correction computes observed and permuted statistics through the same operations and uses operation-scale floating comparison bounds; it does not floor p values. The real test becomes1/1716. Inference was rerun in05; no final finite p is zero. The initial apparent secondary discovery disappears under the corrected declared family. R7 expression/source fields and aggregate provenance shadows were also corrected through explicit metadata crosswalks and independently checked, without altering accepted ZT3 scientific values.

Remaining limits are concrete:

1. Physical solution/plateau definitions and transfer from calibration K_raw/K_ref to zeroed experimental Kext remain unresolved; the two exact acquisition questions in the {link('preserved231003 physical-reference report',root/'handover/PIPELINE2_231003_PHYSICAL_REFERENCE_R7_REPORT.md')} remain. Historical numerical reproduction is not physical ΔK or absolute resting K certification.
2. Source failures, missing historical low-frequency250424 outputs, the250127 edits and sparse reference support restrict metric-specific n. No biological animal is silently removed, but a complete45-animal validated physical concentration result is unavailable.
3. Sparse healthy samples yield substantial unsupported loads and nonidentifiable bootstrap refits. Conditional reference intervals, covariance point distances and raw voltage cross-sensor amplitudes require their stated qualifications.
4. Challenge fits have few load levels; measurement error, historical processing, heterogeneous sensors and tissue drive can affect slopes. Animal-level observational associations do not isolate astrocyte mechanisms.
5. Cross-ZT identity is independent by the current folder-based policy; independent proof of reused animals would require a revised dependence model. Legacy cache fingerprint and non-nested reference limitations are not silently certified by the fresh R9 execution.

The {link('versioned downstream contract',delivery/'DOWNSTREAM_CONTRACT.json')} requires explicit domain/unit/eligibility opt-in. No legacy interface, calibration record, raw file, old run or source snapshot was overwritten. Exact commands, input hashes, code/test snapshots, seeds, environment, preservation checks and focused task diffs accompany the delivery. All work remains **unstaged and uncommitted** for author review; no merge or push was performed.

## Figures

{link('Primary historical EF',run/'09_figures/main/primary_EF_HistoricalAppliedK.png')}; {link('primary voltage EF',run/'09_figures/main/primary_EF_VoltagePXP.png')}; {link('historical challenge phenotypes',run/'09_figures/main/challenge_phenotypes_HistoricalAppliedK.png')}; {link('actual per-metric animal n',run/'09_figures/main/animal_n_HistoricalAppliedK.png')}. Companion PDFs, paired regional plots, variability/repeatability, load-support, reference and sensitivity figures are in `09_figures/`. Points represent animals, with explicit n and uncertainty labels.
'''
path=root/'handover/PIPELINE2_FULL_ADVANCED_R9_REPORT.md';path.write_text(report)
(run/'README.md').write_text(f'# Pipeline 2 full advanced analysis R9\n\nStart with {link("scientific report",path)}.\n\nFinal primary sources:03_supported_extension. Final database/inference:05_corrected_database. Matched references:07_matched_reference/final. Exploratory nested distances:07_matched_reference/nested_manifold_final. Delivery interfaces:10_delivery. Figures:09_figures.\n\n04_advanced_database and07_matched_reference/main are retained initial diagnostics; do not use as final. Physical mM and resting K are not certified. No automatic45-animal GO. All modifications are unstaged/uncommitted.\n')
print(path);print('REPORT_WORDS',len(report.split()));print('PRIMARY_SENSITIVITY\n'+sens.to_string(index=False))
