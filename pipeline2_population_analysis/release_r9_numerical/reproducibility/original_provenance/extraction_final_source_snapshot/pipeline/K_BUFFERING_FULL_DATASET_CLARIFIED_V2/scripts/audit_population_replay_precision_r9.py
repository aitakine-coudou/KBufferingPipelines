#!/usr/bin/env python3
"""Endpoint impact of strict failed historical replays; diagnostic only.

No stored waveform, coefficient, tolerance, QC threshold or admission changes.
Missing input states remain NA rather than receiving an invented waveform.
"""
from pathlib import Path
import argparse,json,sys
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[3];BASE=ROOT/'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE'
sys.path.insert(0,str(BASE/'src'))
from extract_population_r9 import read_source,resolve_history_output,public,sha
from kbuffer_full.applied_calibration import Journal
from kbuffer_full import pipeline as p
from kbuffer_full.historical_zt3 import historical_metric_eligibility
from kbuffer_full.metric_eligibility import METRICS


def diagnostic_eligibility(row):
 d=pd.DataFrame([row]);d['HistoricalTransformationReproduced']=False;d['DerivedTransformationVerified']=True;d['SourceIdentityVerified']=True;d['SourceVerified']=True;d['SourceDecision']='EXPLICIT_REPLAY_DIAGNOSTIC_ONLY';d['PhysicalCalibrationValidated']=False;d['CalibrationValid']=False;d['PhysicalAdmission']=False
 return historical_metric_eligibility(d,allowed_zts=(3,8,15)).set_index('Metric')


def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);args=ap.parse_args();out=args.output;out.mkdir(exist_ok=False)
 replays=pd.read_csv(args.input/'per_wave_reconstruction.csv',dtype={'DateCode':str});failed=replays[~replays.HistoricalTransformationReproduced].copy();h=pd.read_csv(args.input/'historical_trial_features.csv',dtype={'DateCode':str});timing=p.load_timing_overrides(BASE/'config/timing_overrides.csv');rows=[];inputs=[]
 for animal,g in failed.groupby('AnimalID'):
  subset=h[h.AnimalID.eq(animal)];path=Path(subset.PXPFile.iloc[0]);inputs.append(dict(Path=str(path),SHA256=sha(path),Role='UNCHANGED_PXP'))
  finite=g.MaxAbsoluteError.notna().any();waves=meta=objects=j=None
  if finite:
   waves,meta,objects,history,_,_=read_source(path);j=Journal(history);j.use_inferred_smooth100_box7x10();j.anchor(waves);j.solve()
  for ref in g.to_dict('records'):
   item=subset[subset.Region.eq(ref['Region'])&subset.ProtocolID.eq(ref['ProtocolID'])&subset.Repeat.eq(ref['Repeat'])].iloc[0].to_dict();ident={k:item[k] for k in ['Condition','ZT','DateCode','AnimalID','Region','ProtocolID','Repeat']}
   stored_qc=diagnostic_eligibility(item);candidate_qc=None;state='MISSING_REQUIRED_HISTORICAL_INPUT_NO_NUMERICAL_CANDIDATE';prediction=None
   if finite:
    resolved,_=resolve_history_output(ref['OutputWave'],j);result=j.reconstruct(resolved);prediction=result['Values'];obj=objects[ref['OutputWave']]
    if prediction is not None:
     cfg=p.make_config(ROOT/'Kabeer_data',out,float(item['StimOnset_s']),item['ProtocolID']);features=p.feature_row(obj.x_values(),prediction,cfg);candidate=public(pd.DataFrame([{**item,**features}])).iloc[0].to_dict();candidate_qc=diagnostic_eligibility(candidate);state='STRICT_REPLAY_FAILED_NUMERICAL_DIAGNOSTIC_ONLY'
   for metric in METRICS:
    a=stored_qc.loc[metric,'Value'];b=candidate_qc.loc[metric,'Value'] if candidate_qc is not None else np.nan
    err=b-a if np.isfinite(a) and np.isfinite(b) else np.nan
    rows.append(ident|dict(Metric=metric,Units=stored_qc.loc[metric,'Units'],StoredValue=a,ReplayCandidateValue=b,SignedDifference=err,AbsoluteDifference=abs(err),RelativeDifference=err/abs(a) if np.isfinite(a) and a!=0 else np.nan,StoredMetricQCPassed=bool(stored_qc.loc[metric,'MetricQCPassed']),ReplayCandidateMetricQCPassed=bool(candidate_qc.loc[metric,'MetricQCPassed']) if candidate_qc is not None else pd.NA,QCDecisionChanged=bool(stored_qc.loc[metric,'MetricQCPassed']!=candidate_qc.loc[metric,'MetricQCPassed']) if candidate_qc is not None else pd.NA,StrictHistoricalWaveformReproductionPassed=False,OriginalMainHistoricalAdmission=False,ReplayCandidatePrimaryAdmission=False,Status=state,CalibrationExpression=ref['CalibrationExpression'],HistoryEvent=ref['HistoryEvent'],PXPFile=str(path),PXPFileSHA256=inputs[-1]['SHA256'],OutputWave=ref['OutputWave'],WaveMaxAbsoluteError=ref['MaxAbsoluteError'],WaveRMSE=ref['RMSE']))
 d=pd.DataFrame(rows);d.to_csv(out/'strict_replay_endpoint_impact.csv',index=False);failed.to_csv(out/'strict_replay_failed_wave_ledger.csv',index=False);pd.DataFrame(inputs).to_csv(out/'input_sha256.csv',index=False)
 finite=d[d.ReplayCandidateValue.notna()];summary=dict(FailedWaves=len(failed),FiniteMismatchingWaves=int(failed.MaxAbsoluteError.notna().sum()),UnavailableInputStates=int(failed.MaxAbsoluteError.isna().sum()),EndpointRows=len(d),QCChanges=int(finite.QCDecisionChanged.fillna(False).sum()),NoThresholdOrToleranceChanges=True,NoPrimaryAdmissionChanged=True,AllPhysicalAdmission=False)
 (out/'STATUS.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2));print(finite.groupby('Metric').AbsoluteDifference.max().to_string())

if __name__=='__main__':main()
