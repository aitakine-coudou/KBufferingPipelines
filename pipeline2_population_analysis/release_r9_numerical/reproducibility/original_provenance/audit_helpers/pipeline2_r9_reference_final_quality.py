from pathlib import Path
import json,hashlib
import pandas as pd,numpy as np
run=Path(Path('/tmp/pipeline2_r9_current').read_text().strip());p=run/'07_matched_reference/final';rows=[]
files=[('protocol_resilience_residuals.csv','ResilienceResidual'),('animal_vulnerability_slopes.csv','VulnerabilitySlope'),('matched_reference_group_contrasts.csv','GroupContrast'),('matched_challenge_healthy_reference.csv','ChallengeControlReference')]
for file,metric in files:
 d=pd.read_csv(p/file)
 for i,r in d.iterrows():
  valid=int(r.BootstrapValidDraws);requested=int(r.BootstrapRequestedDraws);fraction=valid/requested if requested else np.nan
  row={k:r[k] for k in ['Domain','Condition','ZT','AnimalID','Region','ProtocolID','Metric','Contrast'] if k in r}
  row.update(SourceTable=file,SourceTableRow=i,ReferenceEndpoint=metric,ValidBootstrapDraws=valid,RequestedBootstrapDraws=requested,ValidFraction=fraction,IntervalPrecisionStatus='AT_LEAST_80_PERCENT_ESTIMABLE_REFITS' if fraction>=.8 else 'QUALIFIED_LOW_ESTIMABLE_REFIT_FRACTION',IntervalInterpretation='Percentiles conditional on estimable reference resamples; failure fraction is not hidden or redrawn',CoverageCaveat='Not a guaranteed unconditional 95% interval; sparse reference identifiability, target measurement and physical calibration uncertainty remain',MetadataOnly=True)
  rows.append(row)
q=pd.DataFrame(rows);q.to_csv(p/'reference_interval_quality.csv',index=False)
r=pd.read_csv(p/'protocol_resilience_residuals.csv');v=pd.read_csv(p/'animal_vulnerability_slopes.csv');g=pd.read_csv(p/'matched_reference_group_contrasts.csv');m=pd.read_csv(run/'07_matched_reference/nested_manifold_final/nested_healthy_manifold_distances.csv')
report=dict(FinalReferenceDirectory=str(p),IndependentNumericalValidation=str(run/'08_independent_validation/FINAL_VALIDATION_COMPLETE.json'),ResilienceByDomain=r.groupby(['Domain','ReferenceStatus']).size().to_dict(),VulnerabilityByDomain=v.groupby(['Domain','VulnerabilityStatus']).size().to_dict(),ManifoldByDomain=m.groupby(['Domain','ManifoldStatus']).size().to_dict(),GroupInferenceStates=g.InferenceStatus.value_counts().to_dict(),NoPhysicalCertification=True,NoReferencePValues=bool(g.PValue.isna().all()))
# JSON serialisable list records for exact keyed counts.
report={k:([dict(Key=list(kk),N=int(vv)) for kk,vv in value.items()] if isinstance(value,dict) and any(isinstance(kk,tuple) for kk in value) else value) for k,value in report.items()}
(p/'REFERENCE_RESULT_SUMMARY.json').write_text(json.dumps(report,indent=2));print(json.dumps(report,indent=2))
