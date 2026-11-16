from pathlib import Path
import sys,json,hashlib,re
import numpy as np,pandas as pd
root=Path(__file__).resolve().parents[3];base=root/'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE';scripts=root/'pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts';sys.path.insert(0,str(base/'src'));sys.path.insert(0,str(scripts))
from kbuffer_full import pipeline as p
from kbuffer_full.protocols import parse_standard_wave_name,PROTOCOLS
from kbuffer_full.historical_zt3 import source_repair_polynomial,INVARIANT
from kbuffer_full.applied_calibration import Journal,evaluate
from kbuffer_full.ingress import validate_manifest
from reconstruct_applied_calibration import inspect_file
import argparse
ap=argparse.ArgumentParser(description='Accepted R6 transformations with authorized R7 source adjudication; no physical mM admission');ap.add_argument('--run',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);args=ap.parse_args();run=args.run;out=args.output;out.mkdir(exist_ok=False)
r4=base/'runs/pipeline2_zt3_r4_20261015T081047Z';r6=base/'runs/pipeline2_applied_calibration_r6_20261015T191034Z';vrows=pd.read_csv(r4/'01_extraction/trace_features.csv',dtype={'DateCode':str});reference=pd.read_csv(r6/'14_delivery/per_wave_applied_calibration.csv');reference=reference[reference.PrimaryProtocol];timing=p.load_timing_overrides(base/'config/timing_overrides.csv');qc=p.load_manual_qc(base/'config/manual_qc.csv');manifest=validate_manifest(pd.read_csv(root/'pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/config/Cohort_Final.csv',dtype={'DateCode':str}));manifest=manifest[manifest.Include & manifest.ZT.eq(3)].set_index('AnimalID')
H=[];ledger=[];lineage=[];diagnostics=[];alternative=[];inputs=[];wavearrays={};kmap={};metadata={};processing=[]
r6detail=json.loads((r6/'14_delivery/per_wave_detailed_lineage.json').read_text())
for animal in sorted(manifest.index):
 row=manifest.loc[animal].to_dict();row['AnimalID']=animal;path,_,_=p._authoritative_pxp(root/'Kabeer_data',row);waves,meta,history,_=inspect_file(path);journal=Journal(history);journal.use_inferred_smooth100_box7x10();journal.anchor(waves);journal.solve();inputs.append(dict(Path=str(path),SHA256=hashlib.sha256(path.read_bytes()).hexdigest(),Role='AUTHORITATIVE_PXP'))
 for ref in reference[reference.AnimalID.eq(animal)].to_dict('records'):
  output=ref['OutputWave'];key=parse_standard_wave_name(output.split(':')[-1]);pid=key.protocol_id;rep=key.repeat;region=key.region;date=str(row['DateCode']);condition=row['Condition'];ident=dict(Condition=condition,ZT=3,DateCode=date,AnimalID=animal,Region=region,ProtocolID=pid,Repeat=rep)
  selectedv=vrows[(vrows.AnimalID.eq(animal)) & vrows.Region.eq(region)&vrows.ProtocolID.eq(pid)&vrows.Repeat.eq(rep)]
  cfg=p.make_config(root/'Kabeer_data',out,timing.get((condition,3,date,region,pid),float(row.get('DefaultStimOnset_s',30))),pid)
  stored=waves[output].astype(float);md=meta[output];fs=md['SamplingHz'];t=np.arange(len(stored))/fs
  k=stored;state='VALID_R6_STORED';reproduced=True;derived=False;source=True;originalaccepted=True;originalreason='R6_REPRODUCED_CORRECT_IDENTITY';newid=output;parent='';v=None
  if date=='230925' and region=='DH' and pid=='10Hz_10s' and rep==2:
   z=np.load(run/'03_230925_recovery/230925_DH10Hz10_repeat2_recovery.npz');v=z['recovered_voltage'];k=source_repair_polynomial(v,source_identity_verified=True).astype(np.float32).astype(float);t=z['time'];state='AUTHORIZED_ACQUISITION_RECOVERY';reproduced=False;derived=True;originalaccepted=False;originalreason='REJECT_DUPLICATE_OF_REPEAT1';newid='R7:Control230925:DH10Hz10:r2:GENUINE_DAT_SERIES9';parent='DAT slice1_DHC.dat group1 series9 sweep1 trace2 ADC3; G9 validated on 5 other DH waves; history L334 offset +0.0195103'
   feat=p.feature_row(t,v,cfg);action,reason=p._manual_qc_action(qc,condition,3,date,region,pid,rep)
   first=vrows[(vrows.AnimalID.eq(animal))&vrows.Region.eq(region)&vrows.ProtocolID.eq(pid)&vrows.Repeat.eq(1)].iloc[0].to_dict();first.update(ident);first.update(feat);first.update(PXPWave='R7_RECOVERED_DAT_SERIES9',SourceType='DAT_RAW',SourceChannelValidated=True,CommonVoltageCoordinateVerified=True,SourceVerified=True,ExtractionStatus='SUCCESS',ExtractionError='',ManualQCAction=action or '',ManualQCReason=reason or '',StrictEvokedSelected=bool(feat.get('PrimaryUsableAutomated',False)),ExtensionUsable=bool(feat.get('PrimaryUsableAutomated',False)),SourceRenameEvidence='PXP history imports group1_series9_sweep1_trace2; notebook 009 second10Hz10',SourceSelectionReason='AUTHORIZED_R7_GENUINE_ACQUISITION_RECOVERY',PXPWaveCandidates='',SourceWaveSHA256=hashlib.sha256(v.tobytes()).hexdigest(),SourceVerificationScope='DAT_IDENTITY_PLUS_5_HELD_OUT_PXP_VOLTAGE_CHECKS',SourceScaleID='PXP:230925:DH:V')
   vrows=pd.concat([vrows,pd.DataFrame([first])],ignore_index=True);selectedv=pd.DataFrame([first]);wavearrays[newid+'__voltage']=v
  elif date=='230925' and region=='DH' and pid=='2.5Hz_40s' and rep==2:
   v=waves['root:DH_2_5Hz40_2_K'].astype(float);k=source_repair_polynomial(v,source_identity_verified=True).astype(np.float32).astype(float);state='AUTHORIZED_SOURCE_REPAIR';reproduced=False;derived=True;originalaccepted=False;originalreason='REJECT_MIXED_REPEAT_INPUTS';newid='R7:Control230925:DH2.5Hz40:r2:REPEAT2_BOTH_TERMS';parent='root:DH_2_5Hz40_2_K; correct repeated input in 3.5+3.8*V2+63.6*V2^2; original mixed L876 preserved'
  elif animal=='Epileptic_ZT3_250127' and pid=='10Hz_10s' and rep==2:
   state='250127_DH_PREFACTOR_UNRESOLVED' if region=='DH' else '250127_VH_DOUBLE_DIVISION_UNRESOLVED'
  if len(selectedv)!=1:raise ValueError(f'Voltage identity not unique {ident} {len(selectedv)}')
  vx=selectedv.iloc[0].to_dict();action=vx.get('ManualQCAction','');action='' if pd.isna(action) else action
  try:feat=p.feature_row(t,k,cfg);status='SUCCESS';error=''
  except Exception as exc:feat={};status='FAILED';error=repr(exc)
  item={**ident,'Domain':'HistoricalAppliedK','Units':'hKU','SourceType':'PXP_HISTORICAL_APPLIED','SourceScaleID':f'HISTORICAL:{date}:{region}:hKU','SourceVerified':source,'SourceIdentityVerified':source,'HistoricalTransformationReproduced':reproduced,'DerivedTransformationVerified':derived,'HistoricalTransformationSupported':reproduced or derived,'PhysicalCalibrationValidated':False,'CalibrationValid':False,'PhysicalAdmission':False,'HistoricalTransformationState':'R6_REPRODUCED' if reproduced else 'AUTHORIZED_DERIVED_VERIFIED','SourceDecision':state,'PXPFile':str(path),'PXPFileSHA256':inputs[-1]['SHA256'],'PXPWave':newid,'OriginalStoredWave':output,'SourceWaveSHA256':hashlib.sha256(k.tobytes()).hexdigest(),'AnalysisInputState':'FINAL_STORED_K_NO_HISTORICAL_SMOOTH_REAPPLIED' if reproduced else 'NEW_SOURCE_DERIVATION_NO_HISTORICAL_SMOOTH_REAPPLIED','ExtractionStatus':status,'ExtractionError':error,'ManualQCAction':action,'ManualQCReason':vx.get('ManualQCReason',''),'Sham':date in ['240430','240502'],'PreBariumVerified':vx.get('PreBariumVerified',None),'NotebookSensorEvidence':vx.get('NotebookSensorEvidence',None),'ProtocolFamily':PROTOCOLS[pid]['family'],'FrequencyHz':PROTOCOLS[pid]['frequency'],'NominalPulses':PROTOCOLS[pid]['pulses'],'StimDuration_s':PROTOCOLS[pid]['duration'],'StrictEvokedSelected':status=='SUCCESS' and bool(feat.get('PrimaryUsableAutomated',False)),'ExtensionUsable':status=='SUCCESS' and bool(feat.get('PrimaryUsableAutomated',False)),'PrefactorInvarianceVerified':False,**feat}
  # R7 has a distinct metric-QC analysis filter; never replay the historical smoothing on a saved K output.
  item['AnalysisFilter']='EXISTING_R4_HAMPEL_MEDIAN_1.5Hz_BUTTERWORTH;HISTORICAL_FILTER_NOT_REAPPLIED'
  if state=='250127_DH_PREFACTOR_UNRESOLVED':
   # An algebraic invariance diagnostic, not an admitted normalized output.
   diagnostic=(3.5/3.3)*(stored+.0171067)-.0171067;alt=p.feature_row(t,diagnostic,cfg);ok=True
   for metric in sorted(INVARIANT):
    a=feat.get(metric,np.nan);b=alt.get(metric,np.nan)
    if metric=='UndershootPresence':a=float(feat.get('UndershootPresent',False));b=float(alt.get('UndershootPresent',False))
    same=(pd.isna(a) and pd.isna(b)) or (np.isfinite(a) and np.isfinite(b) and np.isclose(a,b,rtol=1e-5,atol=1e-7));ok=ok and bool(same)
    diagnostics.append({**ident,'Metric':metric,'Recorded3p3Value':a,'PositiveAffineDiagnosticValue':b,'InvariantWithinNumericalTolerance':bool(same),'AdmittedCorrection':False})
   item['PrefactorInvarianceVerified']=ok
  if state=='250127_VH_DOUBLE_DIVISION_UNRESOLVED':
   rawname='root:OLD WAVES:VH_10Hz10s_2_K';v=waves[rawname].astype(float);single=v*10;altk=3.5*np.exp(single/.172583)-.0171067;alt=p.feature_row(t,altk,cfg);av=p.feature_row(t,single,cfg)
   alternative.append(dict(item,**{'Candidate':'ONE_RECORDED_DIVISION_REMOVED_SENSITIVITY','SourceDecision':'EVIDENCE_SUPPORTED_SINGLE_DIVISION_SENSITIVITY','DerivedTransformationVerified':True,'HistoricalTransformationReproduced':False,'HistoricalTransformationSupported':True,'HistoricalTransformationState':'NEW_COUNTERFACTUAL_NOT_ORIGINAL','PXPWave':'R7:250127:VH10Hz10:r2:SINGLE_DIVISION_SENSITIVITY',**alt}))
   altv=dict(vx,**av);altv['SourceDecision']='SINGLE_DIVISION_SENSITIVITY';pd.DataFrame([altv]).to_csv(out/'250127_single_division_voltage_sensitivity.csv',index=False)
   wavearrays['250127_VH10Hz10r2_single_division_sensitivity__historical']=altk;wavearrays['250127_VH10Hz10r2_single_division_sensitivity__voltage']=single
  # Factor the matched-domain difference without admitting bad historical sources.
  detail=next(x for x in r6detail if x['AnimalID']==animal and x['OutputWave']==output)
  if v is None:v=waves[vx['PXPWave']].astype(float)
  cal=detail['CalibrationEvents'][-1]
  if derived:
   pointwise=k;atassignment=k
  else:
   if len(cal['InputNames'])!=1:raise ValueError('Unexpected unadjudicated mixed input')
   pointwise=evaluate(cal['NormalizedExpression'],{'v0':v}).astype(np.float32).astype(float)
   atassignment=journal.nodes[cal['NodeID']].value
  for stage,value in [('TRANSFORM_CURRENT_VOLTAGE',pointwise),('HISTORICAL_ASSIGNMENT_PRE_POSTOPS',atassignment),('ORIGINAL_STORED_AUDIT_ONLY',stored)]:
   ff=feat if np.array_equal(value,k) else p.feature_row(t,value,cfg)
   processing.append({**ident,'ProcessingStage':stage,'Domain':'HistoricalAppliedK','Units':'hKU','SourceIdentityVerified':originalaccepted if stage=='ORIGINAL_STORED_AUDIT_ONLY' else True,'PrimaryAnalysisInput':False,'PhysicalCalibrationValidated':False,**ff})
  H.append(item);metadata[(animal,region,pid,rep)]=item
  ledger.append({**ident,'OriginalStoredWave':output,'OriginalHistoricalTransformationReproduced':True,'OriginalSourceIdentityVerified':bool(originalaccepted),'OriginalPrimaryAdmission':bool(originalaccepted and state=='VALID_R6_STORED'),'OriginalDisposition':originalreason,'SelectedWaveIdentity':newid,'SelectedSourceIdentityVerified':source,'SelectedTransformationReproduced':reproduced,'SelectedDerivedTransformationVerified':derived,'SourceDecision':state,'PhysicalCalibrationValidated':False,'PhysicalAdmission':False,'OriginalExpression':ref['CalibrationExpression'],'SelectedExpression':'3.5+3.8*V2+63.6*V2^2' if derived else ref['CalibrationExpression'],'ParentEvidence':parent,'PrefactorInvarianceVerified':item['PrefactorInvarianceVerified']})
  wavearrays[animal+'__'+output.split(':')[-1]+'__selected']=k;wavearrays[animal+'__'+output.split(':')[-1]+'__original']=stored
  if derived:
   lineage.append(dict(AnimalID=animal,Output=newid,OriginalWave=output,OriginalExpression=ref['CalibrationExpression'],OriginalArraySHA256=hashlib.sha256(stored.tobytes()).hexdigest(),SelectedArraySHA256=hashlib.sha256(k.tobytes()).hexdigest(),InputArraySHA256=hashlib.sha256(v.tobytes()).hexdigest(),Parent=parent,Expression='3.5+3.8*V2+63.6*V2^2',OriginalPreserved=True,PhysicalCalibrationValidated=False))
 print(json.dumps(dict(AnimalID=animal,HistoricalFeatures=sum(x['AnimalID']==animal for x in H),Status='EXTRACTED_EXISTING_METRICS')),flush=True)
 pd.DataFrame(H).to_csv(out/'historical_trial_features_internal_progress.csv',index=False)
# Public schema replaces the engine's legacy sensorV quantity names for historical values.
def public(df):
 return df.rename(columns={c:c.replace('_sensorVs','_hKU_s').replace('_sensorV_per_s','_hKU_per_s').replace('_sensorV','_hKU') for c in df if '_sensorV' in c})
public(pd.DataFrame(processing)).to_csv(out/'processing_stage_features.csv',index=False)
public(pd.DataFrame(H)).to_csv(out/'historical_trial_features.csv',index=False);vrows['SourceDecision']=[metadata[(r.AnimalID,r.Region,r.ProtocolID,int(r.Repeat))]['SourceDecision'] for r in vrows.itertuples()];vrows['SourceChannelValidated']=True;vrows['CommonVoltageCoordinateVerified']=True;vrows['PhysicalCalibrationValidated']=False;vrows['CalibrationValid']=False;vrows.to_csv(out/'voltage_trial_features.csv',index=False)
public(pd.DataFrame(alternative)).to_csv(out/'historical_single_division_sensitivity.csv',index=False)
pd.DataFrame(ledger).to_csv(out/'source_decision_ledger.csv',index=False);(out/'corrected_output_lineage.json').write_text(json.dumps(lineage,indent=2));pd.DataFrame(diagnostics).to_csv(out/'250127_prefactor_invariance_diagnostics.csv',index=False);pd.DataFrame(inputs).to_csv(out/'input_sha256.csv',index=False);np.savez_compressed(out/'selected_and_original_waveforms.npz',**wavearrays)
(out/'metric_schema.json').write_text(json.dumps(dict(Domain='HistoricalAppliedK',Units='hKU',PhysicalMeaning='NUMERICAL_HISTORICAL_TRANSFORMATION_OUTPUT_NOT_VALIDATED_mM',LegacyProducerQuantityRename='sensorV -> hKU; sensorVs -> hKU_s; computations unchanged',HistoricalSmoothingApplications=0,ExistingAnalysisFilter='R4 Hampel, median, Butterworth1.5Hz once during metric extraction',BiologicalUnit='animal'),indent=2));print('TOTAL',len(H),len(vrows),'invariance',pd.DataFrame(diagnostics).InvariantWithinNumericalTolerance.all())
