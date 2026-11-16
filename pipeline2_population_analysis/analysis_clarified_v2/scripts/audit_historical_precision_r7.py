#!/usr/bin/env python3
"""Endpoint impact of accepted R6 literal reconstruction, retaining strict failures."""
from pathlib import Path
import argparse,json,sys
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[3];BASE=ROOT/'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE';sys.path.insert(0,str(BASE/'src'))
from kbuffer_full import pipeline as p
from kbuffer_full.protocols import parse_standard_wave_name
from kbuffer_full.metric_eligibility import METRICS
from kbuffer_full.historical_zt3 import historical_metric_eligibility


def main():
 ap=argparse.ArgumentParser();ap.add_argument('--output',type=Path,required=True);args=ap.parse_args();args.output.mkdir(exist_ok=False)
 r6=BASE/'runs/pipeline2_applied_calibration_r6_20261015T191034Z';folder=r6/'09_231003_acquisition_chain_precision';check=pd.read_csv(folder/'acquisition_to_PXP_to_K_validation.csv');z=np.load(folder/'waveform_checks.npz',allow_pickle=False);rows=[]
 for name in sorted(k.removeprefix('PRINTED_LITERAL_ZERO__').removesuffix('__stored') for k in z.files if k.startswith('PRINTED_LITERAL_ZERO__K_') and k.endswith('__stored')):
  key=parse_standard_wave_name(name);intensity=name=='K_DH_10Hz30_320A'
  if not intensity and (key is None or key.protocol_id=='100Hz_1s'):continue
  pid=key.protocol_id if key else '10Hz_30s';region=key.region if key else 'DH';rep=key.repeat if key else 1
  stored=z['PRINTED_LITERAL_ZERO__'+name+'__stored'];literal=z['PRINTED_LITERAL_ZERO__'+name+'__prediction'];t=np.arange(len(stored))/100;cfg=p.make_config(ROOT/'Kabeer_data',args.output,30.,pid)
  state=check[check.Mode.eq('POINT_INDEX_ZERO')&check.Wave.eq('root:'+name)].iloc[0]
  arrays=[('LITERAL_PRINTED_ZERO',literal)]
  pointkey='POINT_INDEX_ZERO__'+name+'__prediction'
  if pointkey in z:arrays.append(('STRICT_POINT_RECONSTRUCTED',z[pointkey]))
  observed=p.feature_row(t,stored,cfg)
  identity=dict(Condition='Control',ZT=3,DateCode='231003',AnimalID='Control_ZT3_231003',Region=region,ProtocolID=pid if not intensity else 'INTENSITY_320A_DIAGNOSTIC_ONLY',Repeat=rep,Domain='HistoricalAppliedK',Units='hKU',HistoricalTransformationReproduced=True,DerivedTransformationVerified=False,SourceIdentityVerified=True,PhysicalCalibrationValidated=False,CalibrationValid=False,SourceDecision='VALID_R6_STORED',ExtractionStatus='SUCCESS',ManualQCAction='')
  observed_e=historical_metric_eligibility(pd.DataFrame([identity|observed])).set_index('Metric')
  for method,y in arrays:
   f=p.feature_row(t,y,cfg);e=historical_metric_eligibility(pd.DataFrame([identity|f])).set_index('Metric')
   for metric in METRICS:
    a=observed_e.loc[metric,'Value'];b=e.loc[metric,'Value'];delta=b-a
    rows.append(dict(Wave=name,Method=method,Metric=metric,Units=observed_e.loc[metric,'Units'],StoredValue=a,SensitivityValue=b,Difference=delta,RelativeDifference=delta/a if np.isfinite(a) and a!=0 else np.nan,StoredMetricQC=bool(observed_e.loc[metric,'Eligible']),SensitivityMetricQC=bool(e.loc[metric,'Eligible']),MetricQCChanged=bool(e.loc[metric,'Eligible']!=observed_e.loc[metric,'Eligible']),StrictPointAssertionStatus='R6_UNRESOLVED_PRECISION_FAILURE' if not state.WithinExistingTolerance else 'R6_POINT_RECONSTRUCTED',OriginalStrictError=state.Errors,PrimaryProtocol=not intensity,SelectedForPrimaryAnalysis=False,PhysicalCalibrationValidated=False))
 d=pd.DataFrame(rows);d.to_csv(args.output/'precision_endpoint_impact.csv',index=False)
 failures=check[check.RequiredForStoredK&check.Mode.eq('POINT_INDEX_ZERO')&~check.WithinExistingTolerance];assert set(failures.Wave)=={'root:DH_10Hz30_2_K','root:DH_Asd_320A_K','root:K_DH_10Hz30_2','root:K_DH_10Hz30_320A'}
 failures.to_csv(args.output/'strict_failures_preserved.csv',index=False)
 summary=d.groupby(['StrictPointAssertionStatus','Method','Metric','Units'],dropna=False).agg(NWaves=('Wave','nunique'),MaxAbsoluteDifference=('Difference',lambda a:float(np.nanmax(abs(a))) if a.notna().any() else np.nan),MaxAbsoluteRelativeDifference=('RelativeDifference',lambda a:float(np.nanmax(abs(a))) if a.notna().any() else np.nan),QCChanges=('MetricQCChanged','sum')).reset_index();summary.to_csv(args.output/'precision_endpoint_summary.csv',index=False)
 print(json.dumps(dict(PrimaryWaves=int(d[d.PrimaryProtocol].Wave.nunique()),AdditionalIntensityDiagnostics=int(d[~d.PrimaryProtocol].Wave.nunique()),StrictFailureChainsPreserved=2,QCChanges=int(d.MetricQCChanged.sum()),GlobalGainProblemInferred=False),indent=2))
if __name__=='__main__':main()
