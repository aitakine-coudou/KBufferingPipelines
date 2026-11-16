from pathlib import Path
import sys,json,hashlib,shutil
import numpy as np,pandas as pd
root=Path.cwd();b=root/'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE';sys.path.insert(0,str(b/'src'))
from kbuffer_full.ingress import admit_rows
r=Path(Path('/tmp/pipeline2_r9_current').read_text().strip());old=r/'02_population_adjudicated';sup=r/'source_extensions_supported_final';out=r/'03_supported_extension';out.mkdir(exist_ok=False)
keys=['Condition','ZT','DateCode','AnimalID','Region','ProtocolID','Repeat','Domain'];ekeys=keys+['Metric']
def read(p):return pd.read_csv(p,dtype={'DateCode':str})
def replace(a,new,kk):
 if new.duplicated(kk).any():raise ValueError('Duplicate replacement identity')
 an=set(map(tuple,a[kk].to_numpy()));nn=set(map(tuple,new[kk].to_numpy()))
 if not nn<=an:raise ValueError('Replacement identity notpresent')
 keep=~pd.MultiIndex.from_frame(a[kk]).isin(pd.MultiIndex.from_frame(new[kk]));return pd.concat([a.loc[keep],new],ignore_index=True)
V=read(old/'voltage_trial_features.csv');H=read(old/'historical_trial_features.csv');EV=read(old/'voltage_per_trial_metric_eligibility.csv');EH=read(old/'historical_per_trial_metric_eligibility.csv')
rv=read(sup/'replacement_voltage_trial_features.csv');rh=read(sup/'restored_historical_trial_features.csv');rev=read(sup/'replacement_voltage_per_trial_metric_eligibility.csv');reh=read(sup/'restored_historical_metric_eligibility.csv');assert len(rv)==6 and len(rh)==1
rh['OriginalReconstructionStatus']=rh.ReconstructionStatus;rh['ReconstructionStatus']='REPRODUCED_RECORDED_PROCESSING';rh['InputOrigins']='READ_DAT_FIXED_G9_UNITY_GAIN_VH10Hz10r1_GROUP1_SERIES6_SWEEP1_TRACE2_ADC3;RECORDED_DIVIDE10_L147';rh['SourceVerificationScope']='20_SAME_SESSION_VOLTAGE_AND_K_HELDOUT_CHECKS_FIXED_G9_NO_FITTED_GAIN_OR_ZERO'
V=replace(V,rv,keys);H=replace(H,rh,keys);EV=replace(EV,rev,ekeys);EH=replace(EH,reh,ekeys)
for d in [H,V]:admit_rows(d,kind='trace');assert not d.PhysicalCalibrationValidated.fillna(False).any()
assert len(H)==700 and len(V)==704;assert not H[(H.DateCode=='250424')&H.Region.eq('VH')&H.ProtocolID.isin(['5Hz_20s','2.5Hz_40s'])].shape[0]
V.to_csv(out/'voltage_trial_features.csv',index=False);H.to_csv(out/'historical_trial_features.csv',index=False);EV.to_csv(out/'voltage_per_trial_metric_eligibility.csv',index=False);EH.to_csv(out/'historical_per_trial_metric_eligibility.csv',index=False);E=pd.concat([EH,EV],ignore_index=True);E.to_csv(out/'per_trial_metric_eligibility.csv',index=False)
# The trace is authoritative for changed source metadata. Old ledger adds R7
# original-expression/history/copy-disposition columns without shadowing it.
features=pd.concat([H,V],ignore_index=True);oldledger=read(old/'source_decision_ledger.csv');tracecols=keys+[x for x in features if x not in keys and (x in oldledger or x.startswith(('Source','Historical','Physical','Derived','Original','Acquisition','SelectedPXP','InputState','Calibration')))]
ledger=features[tracecols].copy();extras=[x for x in oldledger if x not in ledger and not x.endswith('_Eligible')];ledger=ledger.merge(oldledger[keys+extras],on=keys,how='left',validate='one_to_one')
for col in ledger:
 if col.endswith('_Eligible'):ledger=ledger.drop(columns=col)
wide=E.pivot(index=keys,columns='Metric',values='Eligible').rename(columns=lambda x:x+'_Eligible').reset_index();ledger=ledger.merge(wide,on=keys,how='left',validate='one_to_one');ledger['RunID']=r.name;ledger.to_csv(out/'source_decision_ledger.csv',index=False)
for f in ['included_manifest.csv','R7_reuse_contract.json','per_wave_reconstruction.csv','wave_candidates.csv']:
 shutil.copyfile(old/f,out/f)
slots=read(old/'expected_protocol_metric_slots.csv')
for ix,row in slots.iterrows():
 q=E[E.AnimalID.eq(row.AnimalID)&E.Region.eq(row.Region)&E.ProtocolID.eq(row.ProtocolID)&E.Domain.eq(row.Domain)&E.Metric.eq(row.Metric)];n=int(q.Eligible.sum());slots.at[ix,'NEligibleTrials']=n;slots.at[ix,'Estimable']=n>0;slots.at[ix,'MissingReason']='' if n else 'NO_SOURCE_WAVE' if row.NObservedTrials==0 else ';'.join(sorted(set(q.loc[~q.Eligible,'Reason'].dropna())))
slots.to_csv(out/'expected_protocol_metric_slots.csv',index=False);design=slots.groupby(['Condition','ZT','DateCode','AnimalID','Region','ProtocolID','Domain'],dropna=False).agg(NObservedTrials=('NObservedTrials','first'),MetricsWithAnyEligibleTrial=('Estimable','sum'),MetricsEvaluated=('Metric','size')).reset_index();design.to_csv(out/'expected_protocol_slots.csv',index=False);shutil.copyfile(old/'expected_trial_slots.csv',out/'expected_trial_slots.csv')
inputs=read(old/'input_sha256.csv');extra=read(sup/'input_sha256.csv');prior=read(r/'250211_prior_input_recovery_evidence/input_sha256.csv');inputs=pd.concat([inputs,extra,prior],ignore_index=True).drop_duplicates(['Path','SHA256']);inputs.to_csv(out/'input_sha256.csv',index=False)
refs={str(x.relative_to(r)):hashlib.sha256(x.read_bytes()).hexdigest() for x in list(sup.glob('replacement*.csv'))+list(sup.glob('restored*.csv'))+[r/'250211_prior_input_recovery_evidence/250211_genuine_VH10Hz10_r1_at_assignment.npz']};(out/'SOURCE_EXTENSION_LINEAGE.json').write_text(json.dumps(dict(Parent=str(old),ParentFrozenManifest=str(r/'provenance/EXTRACTION_TABLES_FROZEN_SHA256.json'),Extensions=refs,ReplacementVoltageRows=6,RestoredHistoricalRows=1,NewH5PrimaryRows=0,QualifiedH5CandidatesExcluded=True,NoOriginalWaveformModified=True),indent=2))
summary=dict(Animals=V.AnimalID.nunique(),VoltageTrials=len(V),HistoricalTrials=len(H),Regions=len(V[['AnimalID','Region']].drop_duplicates()),VoltageSourceFailures=int((~V.SourceVerified).sum()),HistoricalSourceFailures=int((~H.SourceVerified).sum()),H5AndH2p5_250424_NAPrimary=True,PhysicalCalibrationAdmission=False,SourceExtensionRecords=7)
(out/'STATUS.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2));print(E.groupby('Domain').Eligible.sum().to_string())
(r/'provenance/SUPPORTED03_TABLES_FROZEN_SHA256.json').write_text(json.dumps({str(x.relative_to(r)):hashlib.sha256(x.read_bytes()).hexdigest() for x in out.glob('*.csv')},indent=2))
