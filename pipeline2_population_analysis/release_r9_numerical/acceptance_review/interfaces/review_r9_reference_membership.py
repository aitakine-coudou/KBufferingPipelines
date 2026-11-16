"""Exact actual membership/support/bootstrap labelling audit of frozen R9."""
from pathlib import Path
import json,hashlib
import numpy as np,pandas as pd
ROOT=Path.cwd();R9=ROOT/'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_full_advanced_r9_20261017T183242Z';OUT=Path(Path('/tmp/pipeline2_acceptance_current').read_text().strip())/'interfaces';ID=['Domain','Condition','ZT','AnimalID','Region'];SK=['Domain','ZT','Region','ProtocolID']
def rd(p):return pd.read_csv(p,dtype={'AnimalID':str,'DateCode':str})
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
r=rd(R9/'07_matched_reference/final/protocol_resilience_residuals.csv');folds=rd(R9/'07_matched_reference/final/healthy_reference_target_folds.csv');models=rd(R9/'07_matched_reference/final/healthy_reference_models.csv');v=rd(R9/'07_matched_reference/final/animal_vulnerability_slopes.csv');groups=rd(R9/'07_matched_reference/final/matched_reference_group_contrasts.csv');nf=rd(R9/'07_matched_reference/nested_manifold_final/nested_healthy_manifold_outer_folds.csv');m=rd(R9/'07_matched_reference/nested_manifold_final/nested_healthy_manifold_distances.csv');quality=rd(R9/'10_delivery/reference_interval_quality.csv');a=rd(R9/'05_corrected_database/animal_protocol_metrics.csv');t=rd(R9/'05_corrected_database/trial_features.csv')
ctrl={key:q[q.Condition.eq('Control')&q.LogLoad.notna()&q.LogT1e.notna()].set_index('AnimalID') for key,q in r.groupby(SK)};model_lookup=models.set_index('ModelID');target_lookup=r.set_index('ReferenceRowID');nfold=0
for row in folds.itertuples():
 key=tuple(getattr(row,k) for k in SK);q=ctrl[key];ids=set(json.loads(row.TrainingAnimalIDsJSON));wanted=set(q.index)-{row.OmittedAnimalID};assert ids==wanted and len(ids)==row.NTraining==len(q)-1
 target=target_lookup.loc[row.ReferenceRowID];assert target.AnimalID==row.TargetAnimalID and target.Condition==row.TargetCondition
 assert all(target[k]==getattr(row,k) for k in SK)
 if row.TargetCondition=='Control':assert row.OmittedAnimalID==row.TargetAnimalID and row.TargetAnimalID not in ids
 else:assert row.TargetAnimalID not in ids
 model=model_lookup.loc[row.ModelID];assert set(json.loads(model.TrainingAnimalIDsJSON))==ids and model.NTraining==len(ids)
 assert all(model[k]==getattr(row,k) for k in SK)
 if ids:
  lo=q.loc[list(ids)].LogLoad.min();hi=q.loc[list(ids)].LogLoad.max();assert np.isclose(lo,row.TrainingLogLoadMin) and np.isclose(hi,row.TrainingLogLoadMax)
  supported=model.Status=='ESTIMATED' and lo-1e-13<=row.TargetLogLoad<=hi+1e-13;assert bool(row.InTrainingLoadSupport)==bool(supported)
 nfold+=1
for row in r.itertuples():
 fs=folds[folds.ReferenceRowID.eq(row.ReferenceRowID)]
 if not np.isfinite([row.LogLoad,row.LogT1e]).all():assert not row.PrimaryEligible;continue
 q=ctrl[tuple(getattr(row,k) for k in SK)]
 assert len(fs)==(1 if row.Condition=='Control' else len(q))
 assert bool(row.PrimaryEligible)==bool(len(fs) and fs.ReferenceModelStatus.eq('ESTIMATED').all() and fs.InTrainingLoadSupport.all())
 if not row.PrimaryEligible:assert np.isnan(row.ResilienceResidual)
# Shared counts are keyed by source identity, not trial or independent region.
schedule=json.loads((R9/'07_matched_reference/final/healthy_animal_bootstrap_schedule.json').read_text())
with np.load(R9/'07_matched_reference/final/healthy_animal_bootstrap_counts.npz') as arrays:
 for item in schedule:
  ids=item['AnimalIDs'];wanted=sorted(r[r.Domain.eq(item['Domain'])&r.ZT.eq(item['ZT'])&r.Condition.eq('Control')].AnimalID.unique());assert ids==wanted;counts=arrays[item['ArrayKey']];assert counts.shape==(20000,len(ids)) and np.all(counts.sum(axis=1)==len(ids))
# Nested covariance inputs cannot include the outer target directly or inside
# any inner recovery reference: allowed controls exclude it before inner fit.
for row in nf.itertuples():
 q=ctrl[(row.Domain,row.ZT,row.Region,'10Hz_30s')];allowed=set(json.loads(row.RecoveryReferenceAllowedAnimalIDsJSON));complete=set(json.loads(row.CompleteTrainingAnimalIDsJSON));assert allowed==set(q.index)-{row.OuterOmittedAnimalID};assert complete<=allowed;assert len(complete)==row.NCompleteTrainingVectors;assert row.InnerTrainingAnimalsPerRecoveryFit==len(q)-2
 if row.TargetCondition=='Control':assert row.TargetAnimalID==row.OuterOmittedAnimalID and row.TargetAnimalID not in allowed and row.TargetAnimalID not in complete
 if row.CovarianceReferenceStatus=='ESTIMATED':assert row.NCompleteTrainingVectors>=4 and row.TrainingVectorRank==3
for row in m.itertuples():
 q=nf[nf.Domain.eq(row.Domain)&nf.ZT.eq(row.ZT)&nf.Region.eq(row.Region)&nf.TargetAnimalID.eq(row.AnimalID)]
 if np.isfinite(row.HealthyManifoldDistance):assert len(q)==row.NRequiredOuterFolds and q.FoldStatus.eq('ESTIMATED').all() and np.isclose(row.HealthyManifoldDistance,q.OuterDistance.median())
# N=1 intervals are conditional diagnostics only; no ordinary population CI.
small=groups.InferenceStatus.str.contains('N_LT_2');assert groups.loc[small,['CI95Low','CI95High']].isna().all().all();assert groups.PValue.isna().all()
expected_quality=[]
for file in ['protocol_resilience_residuals.csv','animal_vulnerability_slopes.csv','matched_reference_group_contrasts.csv','matched_challenge_healthy_reference.csv']:
 source=rd(R9/'07_matched_reference/final'/file);q=quality[quality.SourceTable.eq(file)].sort_values('SourceTableRow');assert len(source)==len(q);assert np.array_equal(q.SourceTableRow.to_numpy(),np.arange(len(source)));assert np.array_equal(q.ValidBootstrapDraws.to_numpy(),source.BootstrapValidDraws.to_numpy());assert np.allclose(q.ValidFraction,source.BootstrapValidDraws/source.BootstrapRequestedDraws);assert q.CoverageCaveat.str.contains('Not a guaranteed unconditional 95%',regex=False).all()
# Baseline/calibration order is reviewed from the exact final source snapshot
# and executed-source hashes; no baseline is recomputed from a recording here.
snap=R9/'provenance/source_final_snapshot';paths={name:snap/'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full'/name for name in ['pipeline.py','local_trace.py']};pipeline=paths['pipeline.py'].read_text();local=paths['local_trace.py'].read_text();ex=snap/'pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/extract_population_r9.py';extract=ex.read_text();assert 'baseline_start_s = max(0.0, onset - 20.0)' in pipeline and 'baseline_end_s = max(cfg.baseline_start_s + 1.0, onset - 1.0)' in pipeline;assert local.index('baseline_value = float(np.median(working[baseline_mask]))')<local.index('baseline_corrected = working - baseline_value')<local.index('analysis = denoise_signal(baseline_corrected');assert 'feature_row(t,a,cfg)' in extract.replace(' ','');assert 'FINAL_STORED_K_NO_HISTORICAL_SMOOTH_REAPPLIED' in extract
baseline={}
for domain,q in t.groupby('Domain'):
 field='BaselineValue_hKU' if domain=='HistoricalAppliedK' else 'BaselineValue_sensorV';x=q[field].dropna();baseline[domain]=dict(FiniteBaselineRows=len(x),UniqueBaselineValues=x.nunique(),BaselineMinimum=x.min(),BaselineMaximum=x.max(),OnsetValues=sorted(q.StimOnset_s.dropna().unique()))
assert baseline['HistoricalAppliedK']['UniqueBaselineValues']>100
primary_counts=r[r.ProtocolID.eq('10Hz_30s')].groupby(['Domain','Condition','ZT','Region']).PrimaryEligible.sum().reset_index(name='NAnimals');primary_counts.to_csv(OUT/'REFERENCE_PRIMARY_ACTUAL_N.csv',index=False)
v.assign(Eligible=v.VulnerabilityStatus.eq('ESTIMATED')).groupby(['Domain','Condition','ZT','Region']).Eligible.sum().reset_index(name='NAnimals').to_csv(OUT/'VULNERABILITY_ACTUAL_N.csv',index=False)
report=dict(Status='PASS_WITH_EXPLICIT_CONDITIONAL_INFERENCE_LIMITS',ActualRecoveryFoldsChecked=nfold,ReferenceModelsChecked=len(models),NestedOuterFoldsChecked=len(nf),NestedDistanceRows=len(m),SupportedResiduals=int(r.PrimaryEligible.sum()),VulnerabilityEstimates=int(v.VulnerabilityStatus.eq('ESTIMATED').sum()),EstimableNestedDistances=int(m.HealthyManifoldDistance.notna().sum()),GroupNLessThan2PopulationCIUnavailable=int(small.sum()),ReferenceQualityRowsChecked=len(quality),ControlBootstrapSchedulesChecked=len(schedule),NoSelfAndExactStrata=True,BaselineAndOrderEvidence='Static exact-executed-source review plus row metadata; no independent raw-baseline re-extraction',BaselineMetadata=baseline,ReviewedSourceHashes={str(p):sha(p) for p in list(paths.values())+[ex]},PhysicalCertification=False)
(OUT/'R9_REFERENCE_MEMBERSHIP_BASELINE_ACCEPTANCE.json').write_text(json.dumps(report,indent=2,default=str));print(json.dumps(report,indent=2,default=str))
