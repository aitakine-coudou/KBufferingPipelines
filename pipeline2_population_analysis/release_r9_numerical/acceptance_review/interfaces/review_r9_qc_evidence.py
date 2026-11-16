"""Independent actual metric gates and evidence contracts; no waveform rerun."""
from pathlib import Path
import json,re,sys,hashlib
import pandas as pd,numpy as np
PRIMARY=['2.5Hz_40s','5Hz_20s','10Hz_10s','10Hz_30s']
ROOT=Path.cwd();R9=ROOT/'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_full_advanced_r9_20261017T183242Z';OUT=Path(Path('/tmp/pipeline2_acceptance_current').read_text().strip())/'interfaces';TK=['Condition','ZT','DateCode','AnimalID','Region','ProtocolID','Repeat','Domain'];G=['Condition','ZT','DateCode','AnimalID','Region','ProtocolID','Domain'];CORE=['PeakAmplitude','RiseTime_25_75_s','DecayTime_75_25_s','AccumulationRate_25_75','ClearanceRate_75_25','EF_AccumulationOverClearance','LogEF_AccumulationOverClearance','T1e_Direct_s','TauDecay_s','PositiveExposure','PositiveExposurePerPeak_s','UndershootPresence','UndershootMagnitude','UndershootPerPeak'];INVAR={'RiseTime_25_75_s','DecayTime_75_25_s','EF_AccumulationOverClearance','LogEF_AccumulationOverClearance','T1e_Direct_s','TauDecay_s','PositiveExposurePerPeak_s','UndershootPresence','UndershootPerPeak'}
def read(p):return pd.read_csv(p,dtype={'DateCode':str,'AnimalID':str,'RepeatIDsUsed':str},low_memory=False)
def flag(x):
 if pd.isna(x) or isinstance(x,str) and not x.strip():return None
 if isinstance(x,str):
  if x.strip().lower() in ['true','1']:return True
  if x.strip().lower() in ['false','0']:return False
  raise AssertionError('Malformed Boolean '+x)
 if x in [0,1]:return bool(x)
 raise AssertionError('Malformed Boolean '+str(x))
def num(r,k):
 try:x=float(r.get(k,np.nan));return x if np.isfinite(x) else np.nan
 except (TypeError,ValueError):return np.nan
t=read(R9/'05_corrected_database/trial_features.csv');e=read(R9/'05_corrected_database/per_trial_metric_eligibility.csv');j=read(R9/'05_corrected_database/joint_challenge_protocols.csv');pivot=e.pivot(index=TK,columns='Metric',values='Eligible');values=e.pivot(index=TK,columns='Metric',values='Value');violations=[];gated=0;proofrows=[]
scale_proof=read(ROOT/'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_historical_zt3_r7_20261015T225308Z/12_final_historical_analysis/250127_voltage_scale_invariance.csv')
verified_scale=set(scale_proof.loc[scale_proof.InvarianceVerified,'Metric'])
for proof in scale_proof.itertuples():
 actual=(flag(proof.OriginalValue)==flag(proof.SingleDivisionSensitivityValue)) if proof.Metric=='UndershootPresence' else np.isclose(float(proof.OriginalValue),float(proof.SingleDivisionSensitivityValue),rtol=1e-5,atol=1e-7)
 assert bool(proof.InvarianceVerified)==bool(actual)
for row in t.to_dict('records'):
 key=tuple(row[k] for k in TK);eligible=pivot.loc[key];n=lambda k:num(row,k);h=row['Domain']=='HistoricalAppliedK';flags=set(str(row.get('AutomatedQCFlags','')).split(';'));source=flag(row.get('SourceVerified')) is True
 if h:source=flag(row.get('SourceIdentityVerified')) is True and (flag(row.get('HistoricalTransformationReproduced')) is True or flag(row.get('DerivedTransformationVerified')) is True)
 common=source and row.get('ExtractionStatus')=='SUCCESS' and row.get('ManualQCAction') not in ['EXCLUDE','EXCLUDE_TRIAL'] and n('RawSNR')>=5 and 'LOW_RAW_SNR' not in flags
 onset,offset,peak,end=n('StimOnset_s'),n('StimOffset_s'),n('PeakTime_s'),n('TraceEnd_s');pa=n('PeakAmplitude')>0 and onset<=peak<=end;rise=pa and onset<=n('RiseLowTime_25_75_s')<n('RiseHighTime_25_75_s')<=peak and n('RiseTime_25_75_s')>0;decay=pa and peak<=n('DecayHighTime_25_75_s')<n('DecayLowTime_25_75_s')<=end and n('DecayTime_75_25_s')>0;rr=rise and n('AccumulationRate_25_75')>0;cc=decay and n('ClearanceRate_75_25')>0
 ef=rr and cc and n('EF_AccumulationOverClearance')>0 and np.isclose(n('EF_AccumulationOverClearance'),n('AccumulationRate_25_75')/n('ClearanceRate_75_25'),rtol=1e-8) and np.isclose(n('EF_AccumulationOverClearance'),n('DecayTime_75_25_s')/n('RiseTime_25_75_s'),rtol=1e-8)
 dt=1/n('SamplingHz') if n('SamplingHz')>0 else 0.;full=n('K_AUC_FixedStart_s')==onset and n('K_AUC_FixedEnd_s')>=offset+120-dt and end>=n('K_AUC_FixedEnd_s');suffix='hKU' if h else 'sensorV';baseline=np.isfinite(n('BaselineValue_'+suffix)) and np.isfinite(n('BaselineSlope_'+suffix+'_per_s'));drift=flag(row.get('BaselineDriftCorrected'));unresolved=flag(row.get('AUC_UnresolvedNegativeEndFlag'));under=flag(row.get('UndershootPresent'));auc=full and baseline and drift is not None and unresolved is False and 'AUC_UNRESOLVED_NEGATIVE_END' not in flags and n('PositiveExposure')>=0;tau=flag(row.get('TauFitConverged')) is True and n('TauFitNPoints')>=8 and n('TauDecay_s')>0 and n('TauFit_R2')>=.8 and peak<=n('TauFitStart_s')<n('TauFitEnd_s')<=end and not flags.intersection({'TAU_FIT_FAILED','TAU_POOR_FIT'});direct=flag(row.get('T1eCrossingObserved')) is True and pa and 0<n('T1e_Direct_s')<=end-peak;observed=full and baseline and unresolved is False and np.isfinite(n('ReturnToBaseline_s')) and n('UndershootThreshold_'+suffix)>0;detected=observed and under is True and n('UndershootMagnitude')>0 and offset<=n('NadirTime_s')<=end
 rules=dict(PeakAmplitude=pa,RiseTime_25_75_s=rise,DecayTime_75_25_s=decay,AccumulationRate_25_75=rr,ClearanceRate_75_25=cc,EF_AccumulationOverClearance=ef,LogEF_AccumulationOverClearance=ef and np.isclose(n('LogEF_AccumulationOverClearance'),np.log(n('EF_AccumulationOverClearance'))) if ef else False,T1e_Direct_s=direct,TauDecay_s=tau,PositiveExposure=auc,PositiveExposurePerPeak_s=auc and pa and n('PositiveExposurePerPeak_s')>=0,UndershootPresence=detected or (observed and under is False),UndershootMagnitude=detected,UndershootPerPeak=detected and pa and n('UndershootPerPeak')>0)
 neg=n('K_AUC_Fixed_NegativeMagnitude_'+('hKU_s' if h else 'sensorVs'));rise90=onset<=n('RiseLowTime_10_90_s')<n('RiseHighTime_10_90_s')<=peak;decay90=peak<=n('DecayHighTime_10_90_s')<n('DecayLowTime_10_90_s')<=end
 rules.update(TimeToPeakFromStim_s=bool(eligible.PeakAmplitude) and 0<=n('TimeToPeakFromStim_s')<=end-onset,T50_Direct_s=bool(eligible.PeakAmplitude) and 0<n('T50_Direct_s')<=end-peak,BuskilaAccumulationRate_10_90=bool(eligible.PeakAmplitude) and rise90 and n('BuskilaAccumulationRate_10_90')>0,BuskilaClearanceRate_90_10=bool(eligible.PeakAmplitude) and decay90 and n('BuskilaClearanceRate_90_10')>0,PeakOverTau_ClearanceRate=bool(eligible.PeakAmplitude) and bool(eligible.TauDecay_s) and n('PeakOverTau_ClearanceRate')>0,NegativeExposureMagnitude=bool(eligible.PositiveExposure) and neg>=0,AUC_NegativePositive_Ratio_Fixed=bool(eligible.PositiveExposure) and n('PositiveExposure')>0 and neg>=0 and n('AUC_NegativePositive_Ratio_Fixed')>=0,EBF_AccumulationDominance=bool(eligible.EF_AccumulationOverClearance) and -1<n('EBF_AccumulationDominance')<1,ReturnDelayFromPeak_s=bool(eligible.PeakAmplitude) and peak<n('ReturnToBaseline_s')<=end)
 for metric,admitted in eligible.items():
  if not admitted:continue
  gated+=1;good=bool(common and rules[metric]);why=[]
  if h and row.get('SourceDecision')=='250127_VH_DOUBLE_DIVISION_UNRESOLVED':good=False;why.append('H_DOUBLE_DIVISION')
  if h and row.get('SourceDecision')=='250127_DH_PREFACTOR_UNRESOLVED' and not(metric in INVAR and flag(row.get('PrefactorInvarianceVerified')) is True):good=False;why.append('H_PREFACTOR')
  if not h and row.get('SourceDecision')=='250127_VH_DOUBLE_DIVISION_UNRESOLVED' and metric not in verified_scale:good=False;why.append('V_DOUBLE_DIVISION_UNVERIFIED_METRIC')
  if metric not in CORE and row.get('SourceDecision') in ['250127_DH_PREFACTOR_UNRESOLVED','250127_VH_DOUBLE_DIVISION_UNRESOLVED']:good=False;why.append('UNVERIFIED_EXTRA_UNDER_SOURCE_EDIT')
  if not good:violations.append({k:row[k] for k in TK}|dict(Metric=metric,CommonGate=common,MetricGate=bool(rules[metric]),Reason=';'.join(why)))
 if eligible.any():
  if h:proof=('ACCEPTED_R7_RECONSTRUCTION_OR_DERIVATION' if int(row['ZT'])==3 else 'FULL_RECORDED_REPLAY_AND_INPUT_IDENTITY')
  else:proof=row.get('SourceVerificationScope')
  proofrows.append({k:row[k] for k in TK}|dict(SourceVerifiedActual=source,ProofClass=proof,SourceDecision=row.get('SourceDecision'),SourceFile=row.get('SourceFile'),SourceSHA256=row.get('SourceSHA256'),SourceWaveSHA256=row.get('SourceWaveSHA256'),FinalReadImports=row.get('FinalReadImports'),SourceRenameEvidence=row.get('SourceRenameEvidence'),ReconstructionStatus=row.get('ReconstructionStatus')))
pd.DataFrame(violations,columns=TK+['Metric','CommonGate','MetricGate','Reason']).to_csv(OUT/'ACTUAL_QC_GATE_VIOLATIONS.csv',index=False);pd.DataFrame(proofrows).to_csv(OUT/'ACTUAL_ADMITTED_SOURCE_EVIDENCE.csv',index=False)
# Verify upstream source proof for every actual joint-model trial selection;
# don't accept the downstream bool(len(selected)) fields as proof themselves.
lookup=t.set_index(TK);badjoint=[];nselected=0;missing_hchannel=0
for row in j.to_dict('records'):
 ids=[int(x) for x in str(row.get('RepeatIDsUsed','')).split(';') if x and x!='nan']
 for repeat in ids:
  key=tuple(row[k] if k!='Repeat' else repeat for k in TK);s=lookup.loc[key];nselected+=1
  proof=(flag(s.SourceIdentityVerified) is True and (flag(s.HistoricalTransformationReproduced) is True or flag(s.DerivedTransformationVerified) is True)) if row['Domain']=='HistoricalAppliedK' else (flag(s.SourceVerified) is True and flag(s.SourceChannelValidated) is True)
  if row['Domain']=='HistoricalAppliedK' and flag(s.SourceChannelValidated) is None:missing_hchannel+=1
  if not proof:badjoint.append({k:row[k] for k in G}|dict(Repeat=repeat,Model=row['Model'],Reason='UPSTREAM_PROOF_MISSING_OR_FALSE'))
pd.DataFrame(badjoint,columns=G+['Repeat','Model','Reason']).to_csv(OUT/'ACTUAL_JOINT_SOURCE_PROOF_VIOLATIONS.csv',index=False)
# An explicit synthetic oracle characterizes the current helper boundary.
sys.path.insert(0,str(ROOT/'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src'))
from kbuffer_full.population_analysis_r9 import joint_model_protocols
rows=[];traces=[]
for i,proto in enumerate(PRIMARY[:3],1):
 base=dict(Condition='Control',ZT=3,DateCode='230925',AnimalID='Control_ZT3_230925',Region='DH',ProtocolID=proto,Repeat=1,Domain='HistoricalAppliedK')
 traces.append(base|dict(SourceType='PXP_HISTORICAL_APPLIED',SourceScaleID='SYNTHETIC',SourceIdentityVerified=False,HistoricalTransformationSupported=False,HistoricalTransformationReproduced=False,DerivedTransformationVerified=False,SourceVerified=False,SourceChannelValidated=False))
 for metric,value,unit in [('PeakAmplitude',float(i),'hKU'),('T1e_Direct_s',float(i+1),'s')]:rows.append(base|dict(Metric=metric,Value=value,Units=unit,Eligible=True,EligibilityStatus='SYNTHETIC',Reason='SYNTHETIC_ONLY'))
oracle=joint_model_protocols(pd.DataFrame(rows),pd.DataFrame(traces),('PeakAmplitude','T1e_Direct_s'),'SYNTHETIC_SOURCE_BOUNDARY');passed=oracle[oracle.NEligibleTrials.gt(0)];unsafe=bool(len(passed)==3 and passed.SourceIdentityVerified.all() and passed.HistoricalTransformationSupported.all())
report=dict(Status='PASS_ACTUAL_MEASUREMENTS_WITH_FUTURE_CONTRACT_RISK' if not violations and not badjoint else 'FAIL_ACTUAL_ADMISSION',ActualAdmittedMetricRowsChecked=gated,ActualQCGateViolations=len(violations),JointSelectedTrialModelInstances=nselected,ActualJointSourceProofViolations=len(badjoint),HistoricalJointInstancesWithUnknownOptionalChannelFlag=missing_hchannel,SyntheticHelperOverstatesProofFromPresence=unsafe,SyntheticOracleScope='Artificial Eligible=true rows contradict their source; exposes unsafe helper input boundary, not a false admission in final R9',OriginalRecordingsReprocessed=False,PhysicalCertification=False,SourceProofLimit='Actual boolean gates were crosschecked with named recorded source evidence; this is not new physical validation or whole-recording extraction')
(OUT/'R9_QC_AND_SOURCE_PROOF_ACCEPTANCE.json').write_text(json.dumps(report,indent=2));print(json.dumps(report,indent=2));assert not violations and not badjoint
