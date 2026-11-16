from pathlib import Path
import json,hashlib
import numpy as np,pandas as pd
from sklearn.covariance import LedoitWolf
run=Path('extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_full_advanced_r9_20261017T183242Z');p=run/'07_matched_reference/final';db=run/'05_corrected_database'
r=pd.read_csv(p/'protocol_resilience_residuals.csv');v=pd.read_csv(p/'animal_vulnerability_slopes.csv');folds=pd.read_csv(run/'07_matched_reference/nested_manifold_final/nested_healthy_manifold_outer_folds.csv');m=pd.read_csv(run/'07_matched_reference/nested_manifold_final/nested_healthy_manifold_distances.csv')
def fit(q):
 x=q.LogLoad.to_numpy(float);y=q.LogT1e.to_numpy(float)
 if len(q)<3 or np.ptp(x)<1e-13:return None
 return np.linalg.lstsq(np.column_stack([np.ones(len(q)),x]),y,rcond=None)[0]
def predict(target,train):
 b=fit(train)
 if b is None:return np.nan,False
 return float(b[0]+b[1]*target.LogLoad),bool(train.LogLoad.min()-1e-13<=target.LogLoad<=train.LogLoad.max()+1e-13)
maxres=0.;maxv=0.;maxboot=0.;nc=0
for key,q in r.groupby(['Domain','ZT','Region','ProtocolID']):
 ctrl=q[q.Condition.eq('Control')&q.LogLoad.notna()&q.LogT1e.notna()]
 for row in q.itertuples():
  if not np.isfinite([row.LogLoad,row.LogT1e]).all():assert not row.PrimaryEligible;continue
  needed=[row.AnimalID] if row.Condition=='Control' else ctrl.AnimalID.tolist();values=[];supported=[]
  for omitted in needed:
   prediction,support=predict(row,ctrl[ctrl.AnimalID.ne(omitted)]);values.append(prediction);supported.append(support)
  good=bool(needed and all(supported))
  assert bool(row.PrimaryEligible)==good
  if good:
   expected=np.mean(values)-row.LogT1e;maxres=max(maxres,abs(expected-row.ResilienceResidual));assert np.isclose(expected,row.ResilienceResidual,rtol=1e-10,atol=1e-11);nc+=1
for row in v.itertuples():
 q=r[r.Domain.eq(row.Domain)&r.AnimalID.eq(row.AnimalID)&r.Region.eq(row.Region)&r.PrimaryEligible]
 if len(q)<3:assert np.isnan(row.VulnerabilitySlope);continue
 x=q.LogLoad.to_numpy();y=q.ResilienceResidual.to_numpy();xc=x-x.mean();expected=-float(xc@(y-y.mean())/(xc@xc));maxv=max(maxv,abs(expected-row.VulnerabilitySlope));assert np.isclose(expected,row.VulnerabilitySlope,rtol=1e-10,atol=1e-11)
# Independently reconstruct actual bootstrap draws by explicitly cloning animals.
with np.load(p/'reference_uncertainty_draws.npz') as a:draws=a['resilience'].copy()
counts={}
with np.load(p/'healthy_animal_bootstrap_counts.npz') as a:
 for s in json.loads((p/'healthy_animal_bootstrap_schedule.json').read_text()):counts[(s['Domain'],s['ZT'])]=(s['AnimalIDs'],a[s['ArrayKey']].copy())
nb=0
for (domain,zt,condition),q in r[r.PrimaryEligible].groupby(['Domain','ZT','Condition']):
 row=q.iloc[0];idx=int(row.ReferenceRowID);good=np.flatnonzero(np.isfinite(draws[:,idx]));
 if not len(good):continue
 draw=int(good[0]);ids,w=counts[(domain,zt)];ctrl=r[r.Domain.eq(domain)&r.ZT.eq(zt)&r.Region.eq(row.Region)&r.ProtocolID.eq(row.ProtocolID)&r.Condition.eq('Control')&r.LogLoad.notna()&r.LogT1e.notna()].set_index('AnimalID');needed=[row.AnimalID] if condition=='Control' else list(ctrl.index);pred=[];weights=[]
 for omitted in needed:
  omitcount=w[draw,ids.index(omitted)]
  if condition=='Epileptic' and omitcount==0:continue
  train=ctrl[ctrl.index!=omitted];repeat=w[draw,[ids.index(a) for a in train.index]];x=np.repeat(train.LogLoad.to_numpy(),repeat);y=np.repeat(train.LogT1e.to_numpy(),repeat);b=np.linalg.lstsq(np.column_stack([np.ones(len(x)),x]),y,rcond=None)[0];pred.append(b[0]+b[1]*row.LogLoad);weights.append(1 if condition=='Control' else omitcount)
 expected=np.average(pred,weights=weights)-row.LogT1e;maxboot=max(maxboot,abs(expected-draws[draw,idx]));assert np.isclose(expected,draws[draw,idx],rtol=1e-9,atol=1e-10);nb+=1
# Rebuild all nested covariance features without importing the production module.
a=pd.read_csv(db/'animal_protocol_metrics.csv');a=a[a.ProtocolID.eq('10Hz_30s')&a.Metric.isin(['EF_AccumulationOverClearance','PositiveExposurePerPeak_s'])];a=a.pivot(index=['Domain','ZT','AnimalID','Region'],columns='Metric',values='Value');primary=r[r.ProtocolID.eq('10Hz_30s')];maxcenter=maxcov=maxdistance=0.;covcount=0
cache={}
for row in folds.itertuples():
 key=(row.Domain,row.ZT,row.Region,row.OuterOmittedAnimalID)
 if key not in cache:
  ctrl=primary[primary.Domain.eq(row.Domain)&primary.ZT.eq(row.ZT)&primary.Region.eq(row.Region)&primary.Condition.eq('Control')&primary.LogLoad.notna()&primary.LogT1e.notna()];allowed=ctrl[ctrl.AnimalID.ne(row.OuterOmittedAnimalID)];values=[];training=[];models=[]
  for member in allowed.itertuples():
   tr=allowed[allowed.AnimalID.ne(member.AnimalID)];bb=fit(tr);models.append((bb,tr.LogLoad.min(),tr.LogLoad.max()));prediction,supported=predict(member,tr);raw=a.loc[(row.Domain,row.ZT,member.AnimalID,row.Region)];ef=raw['EF_AccumulationOverClearance'];exp=raw['PositiveExposurePerPeak_s']
   if supported and np.isfinite([ef,exp]).all() and min(ef,exp)>0:values.append([np.log(ef),prediction-member.LogT1e,np.log(exp)]);training.append(member.AnimalID)
  X=np.asarray(values);state=None
  if len(X)>=4:
   center=np.median(X,axis=0);scale=np.median(np.abs(X-center),axis=0)*1.4826;scale=np.where(scale>0,scale,X.std(axis=0,ddof=1));Z=(X-center)/scale;model=LedoitWolf().fit(Z);state=(center,scale,model.location_,model.covariance_)
  cache[key]=(training,state,models)
 training,state,models=cache[key];assert training==json.loads(row.CompleteTrainingAnimalIDsJSON)
 if row.CovarianceReferenceStatus=='ESTIMATED':
  assert state is not None;center,scale,loc,cov=state;maxcenter=max(maxcenter,float(np.max(np.abs(center-np.array(json.loads(row.TrainingFeatureCenterJSON))))));maxcov=max(maxcov,float(np.max(np.abs(cov-np.array(json.loads(row.TrainingCovarianceJSON))))));assert np.allclose(center,json.loads(row.TrainingFeatureCenterJSON),rtol=1e-9,atol=1e-10);assert np.allclose(cov,json.loads(row.TrainingCovarianceJSON),rtol=1e-9,atol=1e-10);covcount+=1
  if np.isfinite(row.OuterDistance):
   target=primary[primary.Domain.eq(row.Domain)&primary.AnimalID.eq(row.TargetAnimalID)&primary.Region.eq(row.Region)].iloc[0];residual=np.mean([b[0]+b[1]*target.LogLoad for b,lo,hi in models])-target.LogT1e;raw=a.loc[(row.Domain,row.ZT,row.TargetAnimalID,row.Region)];z=(np.array([np.log(raw['EF_AccumulationOverClearance']),residual,np.log(raw['PositiveExposurePerPeak_s'])])-center)/scale-loc;distance=float(np.sqrt(z@np.linalg.inv(cov)@z));maxdistance=max(maxdistance,abs(distance-row.OuterDistance));assert np.isclose(distance,row.OuterDistance,rtol=1e-9,atol=1e-10)
report=dict(Status='PASS',IndependentlyCheckedSupportedResiliencePoints=nc,MaximumResilienceError=maxres,MaximumVulnerabilityError=maxv,ExplicitCloneBootstrapChecks=nb,MaximumBootstrapPredictionError=maxboot,NestedCovarianceFoldChecks=covcount,MaximumNestedCenterError=maxcenter,MaximumNestedCovarianceError=maxcov,MaximumNestedDistanceError=maxdistance,ProductionReferenceOrManifoldFunctionsImported=False,RawRecordingsRead=False,PhysicalCertification=False)
(Path(Path('/tmp/pipeline2_acceptance_current').read_text().strip())/'interfaces/R9_REEXECUTED_REFERENCE_VALIDATION.json').write_text(json.dumps(report,indent=2));print(json.dumps(report,indent=2))
