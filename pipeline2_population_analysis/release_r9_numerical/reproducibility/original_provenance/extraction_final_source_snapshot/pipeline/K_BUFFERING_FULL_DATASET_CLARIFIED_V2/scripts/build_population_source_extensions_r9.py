#!/usr/bin/env python3
"""Separate evidence-supported source crosswalks and optional 250424 shape-only K.

Frozen population extraction is an input, never overwritten. No coefficients,
physical admission, original trial values or QC thresholds are changed.
"""
from pathlib import Path
import argparse,json,re,sys
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[3];BASE=ROOT/'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE';sys.path.insert(0,str(BASE/'src'))
from extract_population_r9 import sha,array_sha,public
from kbuffer_full import pipeline as p
from kbuffer_full.metric_eligibility import metric_eligibility
from kbuffer_full.historical_zt3 import historical_metric_eligibility,INVARIANT


def crosswalk_identity(row,headers):
 """Only the named, independently inspected acquisition tuples may map."""
 date=str(row['DateCode']);region=row['Region'];pid=row['ProtocolID'];rep=int(row['Repeat'])
 if date in {'240312','240325'} and region=='DH' and pid=='5Hz_20s':count={1:16,2:20}.get(rep);label='5Hz20sec';acqrep=rep
 elif date=='250415' and region=='DH' and pid=='10Hz_30s' and rep==2:count=19;label='train10Hz30sec';acqrep=3
 else:return None
 q=headers[headers.Animal.astype(str).eq(date)&headers.SeriesCount.eq(count)&headers.SeriesLabel.eq(label)&headers.Group.eq(1)&headers.Sweep.eq(1)&headers.TraceOrdinal.eq(2)&headers.ADC.eq(3)&headers.Units.eq('V')]
 if len(q)!=1:return None
 return dict(AcquisitionSeriesCount=count,AcquisitionRepeat=acqrep,SelectedPXPRepeatLabel=rep,
  SourceIdentityCrosswalk='5Hz40_IMPORT_FILENAME_TYPO;DAQ_AND_NOTEBOOK_5Hz20' if date!='250415' else 'PXP_REPEAT2_IS_DISTINCT_THIRD_ACQUISITION_SERIES19',RawAcquisitionFile=q.Path.iloc[0])


def shape_invariance(a,b):
 """Existing R7 strict comparison, with unknown/failed endpoints excluded."""
 def number(row,name):
  if name=='UndershootPresence':
   value=row.get('UndershootPresent',None)
   return np.nan if value is None or pd.isna(value) else float(value)
  return float(row.get(name,np.nan))
 rows=[]
 for metric in sorted(INVARIANT):
  x=number(a,metric);y=number(b,metric)
  same=bool(np.isfinite(x) and np.isfinite(y) and np.isclose(x,y,rtol=1e-5,atol=1e-7))
  rows.append(dict(Metric=metric,CurrentZeroValue=x,FixedPlus0p01VDiagnosticValue=y,InvariantWithinR7Tolerance=same,rtol=1e-5,atol=1e-7))
 return rows


def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--evidence',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);ap.add_argument('--derive-250424-shape',action='store_true');ap.add_argument('--recover-250211',type=Path);args=ap.parse_args();out=args.output;out.mkdir(exist_ok=False)
 headers=pd.read_csv(args.evidence/'DAT_identity_headers.csv',dtype={'Animal':str});inputhash=pd.read_csv(args.evidence/'input_sha256.csv',dtype={'Animal':str})
 for item in inputhash.to_dict('records'):
  if sha(item['Path'])!=item['SHA256']:raise ValueError('Source crosswalk evidence changed')
 V=pd.read_csv(args.input/'voltage_trial_features.csv',dtype={'DateCode':str});replacements=[];decisions=[]
 for item in V.to_dict('records'):
  proof=crosswalk_identity(item,headers)
  if proof is None:continue
  if item['SourceVerified']:raise ValueError('Crosswalk would replace already eligible source unexpectedly')
  item.update(proof);item.update(SourceVerified=True,SourceChannelValidated=True,CommonVoltageCoordinateVerified=True,FinalReadIdentityVerified=True,OriginalFinalReadIdentityVerified=False,SourceDecision='EVIDENCE_ADJUDICATED_EXPLICIT_ACQUISITION_CROSSWALK',SourceVerificationScope='EXACT_HISTORY_TUPLE_PLUS_DAT_LABEL_ADC_UNITS;NOTEBOOK_IF_PRESENT')
  replacements.append(item);decisions.append({k:item.get(k) for k in ['Condition','ZT','DateCode','AnimalID','Region','ProtocolID','Repeat','Domain','PXPFile','PXPWave','SourceWaveSHA256','SourceDecision','SourceIdentityCrosswalk','AcquisitionRepeat','SelectedPXPRepeatLabel','AcquisitionSeriesCount','RawAcquisitionFile']})
 restored_h=[];restored_he=[]
 if args.recover_250211:
  proof=pd.read_csv(args.recover_250211/'DAT_PXP_fixed_export_checks.csv');assert len(proof[proof.Role.eq('VOLTAGE_HELD_OUT_FIXED_G9_CHECK')])>=4 and proof.WithinR6Tolerance.all()
  for record in pd.read_csv(args.recover_250211/'input_sha256.csv').to_dict('records'):
   if sha(record['Path'])!=record['SHA256']:raise ValueError('Prior-state recovery input changed')
  z=np.load(args.recover_250211/'250211_genuine_VH10Hz10_r1_at_assignment.npz');v=z['voltage'];t=z['time'];sel=V[V.AnimalID.eq('Epileptic_ZT15_250211')&V.Region.eq('VH')&V.ProtocolID.eq('10Hz_10s')&V.Repeat.eq(1)];assert len(sel)==1;item=sel.iloc[0].to_dict()
  cfg=p.make_config(ROOT/'Kabeer_data',out,float(item['StimOnset_s']),'10Hz_10s');feat=p.feature_row(t,v,cfg);item.update(feat);item.update(PXPWave='R9:250211:VH10Hz10:r1:GENUINE_DAT_BEFORE_WRONG_REPEAT_OVERWRITE',SourceVerified=True,SourceIdentityVerified=True,SourceType='DAT_RAW',SourceChannelValidated=True,CommonVoltageCoordinateVerified=True,SourceDecision='GENUINE_HISTORICAL_ASSIGNMENT_VOLTAGE_RECOVERED_FROM_DAT',SourceWaveSHA256=array_sha(v),SourceVerificationScope='EXACT_DAT_IMPORT_SERIES6_TRACE2_ADC3_FIXED_G9_RECORDED_DIV10_20_HELDOUT_CHECKS',SourceFile=str(ROOT/'Kabeer_data/Epileptic Experiment/ZT15/250211/slice1_VHC.dat'),SourceSHA256=sha(ROOT/'Kabeer_data/Epileptic Experiment/ZT15/250211/slice1_VHC.dat'),OriginalObservedPXPWave=sel.PXPWave.iloc[0],RawPXPUnits=pd.NA,StrictEvokedSelected=bool(feat.get('PrimaryUsableAutomated',False)),ExtensionUsable=bool(feat.get('PrimaryUsableAutomated',False)))
  replacements.append(item)
  hh=pd.read_csv(args.input/'historical_trial_features.csv',dtype={'DateCode':str});hh=hh[hh.AnimalID.eq('Epileptic_ZT15_250211')&hh.Region.eq('VH')&hh.ProtocolID.eq('10Hz_10s')&hh.Repeat.eq(1)].copy();assert len(hh)==1
  hh['HistoricalTransformationReproduced']=True;hh['DerivedTransformationVerified']=False;hh['HistoricalTransformationSupported']=True;hh['SourceIdentityVerified']=True;hh['SourceVerified']=True;hh['SourceDecision']='RECOVERED_RECORDED_ASSIGNMENT_INPUT_EXACT_DAT_IDENTITY';hh['HistoricalTransformationState']='REPRODUCED_RECORDED_PROCESSING_AFTER_PRIOR_INPUT_RECOVERY';hh['InputStateRecoveryEvidence']=str(args.recover_250211);restored_h.append(hh);restored_he.append(historical_metric_eligibility(hh,allowed_zts=(3,8,15)))
  np.savez_compressed(out/'250211_genuine_voltage_at_assignment.npz',voltage=v,time=t,historical_stored=z['historical'])
  decisions.append({k:item.get(k) for k in ['Condition','ZT','DateCode','AnimalID','Region','ProtocolID','Repeat','Domain','SourceDecision','PXPWave','SourceWaveSHA256','SourceFile','SourceVerificationScope']})
 rv=pd.DataFrame(replacements);ev=metric_eligibility(rv,allowed_zts=(3,8,15));ev['MetricQCPassed']=ev.Eligible;ev['PhysicalAdmission']=False;ev['PhysicalCalibrationValidated']=False
 rv.to_csv(out/'replacement_voltage_trial_features.csv',index=False);ev.to_csv(out/'replacement_voltage_per_trial_metric_eligibility.csv',index=False);pd.DataFrame(decisions).to_csv(out/'source_identity_crosswalk_ledger.csv',index=False)
 if restored_h:
  pd.concat(restored_h).to_csv(out/'restored_historical_trial_features.csv',index=False);pd.concat(restored_he).to_csv(out/'restored_historical_metric_eligibility.csv',index=False)
 shape=[];shape_e=[];diagnostics=[];arrays={}
 if args.derive_250424_shape:
  animal='Epileptic_ZT15_250424';z=np.load(args.input/'animals'/animal/'selected_waveforms.npz');cand=V[V.AnimalID.eq(animal)&V.Region.eq('VH')&V.ProtocolID.eq('5Hz_20s')];assert len(cand)==2
  gains=headers[headers.Animal.eq('250424')&headers.SeriesCount.isin([4,8,10,14,18,20])]
  if not gains.ADC.eq(3).all() or not gains.Units.eq('V').all() or not gains.SamplingHz.eq(10000).all() or gains.Header.nunique()!=1:raise ValueError('Same-session acquisition channel/units/gain evidence absent')
  for item in cand.to_dict('records'):
   rep=int(item['Repeat']);v=z[f'VoltagePXP__VH__5Hz_20s__{rep}'];t=z[f'VoltagePXP__VH__5Hz_20s__{rep}__time'];k=(32.1071*np.exp(v/.937823)-28.6695).astype(np.float32).astype(float);shift=(32.1071*np.exp((v+.01)/.937823)-28.6695).astype(np.float32).astype(float)
   cfg=p.make_config(ROOT/'Kabeer_data',out,float(item['StimOnset_s']),'5Hz_20s');feat=p.feature_row(t,k,cfg);alt=p.feature_row(t,shift,cfg);checks=shape_invariance(feat,alt);diagnostics.extend(dict(AnimalID=animal,Region='VH',ProtocolID='5Hz_20s',Repeat=rep,**x) for x in checks)
   new={**item,**feat};new.update(Domain='HistoricalAppliedK',Units='hKU',SourceType='PXP_HISTORICAL_DERIVED',SourceScaleID='HISTORICAL:250424:VH:hKU',PXPWave=f'R9:250424:VH5Hz20:r{rep}:SHAPE_ONLY_UNKNOWN_ZERO',ParentPXPVoltageWave=item['PXPWave'],SourceWaveSHA256=array_sha(k),SourceVerified=True,SourceIdentityVerified=True,HistoricalTransformationReproduced=False,DerivedTransformationVerified=True,HistoricalTransformationSupported=True,HistoricalTransformationState='NEW_DERIVED_SAME_SESSION_K2_EXPRESSION_UNKNOWN_ZERO',SourceDecision='250424_VH_5HZ_ZERO_UNKNOWN_SHAPE_ONLY',DerivationQualification='QUALIFIED_SHAPE_DERIVATION_EXPRESSION_APPLICATION_ONLY;DAT_TRANSFER_NOT_VALIDATED',PreBariumVerified=True,SensorIdentityEvidence='Notebook24-Apr2025:Slice2Ventral,newK2madeApril10;ADC3,V,10kHz;identicalscaler/rangeallVH',CalibrationCandidateABF=str(ROOT/'Kabeer_data/Epileptic Experiment/ZT15/250424/25424003.abf'),CalibrationSourceFile=item['PXPFile'],CalibrationExpression='32.1071*exp(V/0.937823)-28.6695',HistoryEvent='Same-session VH sensor assignments L419,421,423,425; no original5Hzassignment',AnalysisInputState='SEPARATE_DERIVED_WAVEFORM_NO_HISTORICAL_SMOOTH_REAPPLIED',PhysicalCalibrationValidated=False,CalibrationValid=False,PhysicalAdmission=False,PhysicalValidationUncertainty='ACQUISITION_FILTER_TRANSFER_UNRESOLVED;ADDITIVE_ZERO_UNKNOWN;NO_PHYSICAL_mM',StrictEvokedSelected=bool(feat.get('PrimaryUsableAutomated',False)),ExtensionUsable=bool(feat.get('PrimaryUsableAutomated',False)))
   dd=public(pd.DataFrame([new]));ee=historical_metric_eligibility(dd,allowed_zts=(3,8,15));allowed={x['Metric'] for x in checks if x['InvariantWithinR7Tolerance']};block=~ee.Metric.isin(allowed);ee.loc[block,'Eligible']=False;ee.loc[block,'EligibilityStatus']='INELIGIBLE_UNKNOWN_INPUT_ZERO';ee.loc[block,'Reason']='ZERO_UNKNOWN_SHAPE_ONLY_OR_NUMERICAL_INVARIANCE_FAILED';ee['CalibrationTransferPhysicalValidated']=False
   # Public candidate evidence cannot pass primary HistoricalAppliedK ingress.
   ee['ConditionalShapeMetricEligible']=ee.Eligible;ee['ConditionalEligibilityReason']=ee.Reason;ee['Eligible']=False;ee['PrimaryAdmission']=False;ee['HistoricalSourceAdmission']=False;ee['HistoricalInputStateEstablished']=False;ee['SourceVerified']=False;ee['HistoricalTransformationSupported']=False;ee['Domain']='QualifiedHistoricalCandidate';ee['Reason']='CONDITIONAL_EXPRESSION_APPLICATION_ONLY_NOT_PRIMARY';ee['EligibilityStatus']='CANDIDATE_ONLY_NOT_ADMITTED'
   dd['SourceVerified']=False;dd['HistoricalTransformationSupported']=False;dd['PrimaryAdmission']=False;dd['HistoricalSourceAdmission']=False;dd['HistoricalInputStateEstablished']=False;dd['Domain']='QualifiedHistoricalCandidate'
   shape.append(dd);shape_e.append(ee);arrays[f'VH5Hz20r{rep}__derived']=k;arrays[f'VH5Hz20r{rep}__time']=t;arrays[f'VH5Hz20r{rep}__fixed_0p01V_diagnostic']=shift
 if shape:
  pd.concat(shape).to_csv(out/'derived_250424_shape_only_trial_features.csv',index=False);pd.concat(shape_e).to_csv(out/'derived_250424_shape_only_metric_eligibility.csv',index=False);pd.DataFrame(diagnostics).to_csv(out/'250424_fixed_affine_invariance_diagnostics.csv',index=False);np.savez_compressed(out/'250424_separate_derived_waveforms.npz',**arrays)
 pd.DataFrame(inputhash).to_csv(out/'input_sha256.csv',index=False);summary=dict(ReplacementVoltageTrials=len(rv),ExistingSourceWaveformValuesModified=False,MetadataOnlyCrosswalkTrials=5,RecoveredVoltageFeaturesRecomputed=bool(args.recover_250211),RestoredHistoricalPriorInputTrials=len(restored_h),New250424HistoricalDerivedTrials=len(shape),Main02Overwritten=False,NoPhysicalCalibrationAdmission=True,UnknownZeroNeverUsedForAmplitudeOrLoadModels=True)
 (out/'STATUS.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2))

if __name__=='__main__':main()
