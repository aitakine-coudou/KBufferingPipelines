"""Read-only final R9 acceptance; every output is under the new review root."""
from pathlib import Path
import hashlib,json,re,sys
import numpy as np,pandas as pd
ROOT=Path.cwd();R9=ROOT/'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_full_advanced_r9_20261017T183242Z';OUT=Path(Path('/tmp/pipeline2_acceptance_current').read_text().strip())/'interfaces';OUT.mkdir(exist_ok=True)
ID=['Domain','Condition','ZT','AnimalID','Region'];TK=['Condition','ZT','DateCode','AnimalID','Region','ProtocolID','Repeat','Domain'];AK=ID+['ProtocolID','Metric'];PRIMARY=['2.5Hz_40s','5Hz_20s','10Hz_10s','10Hz_30s'];CHECKS=[];FINDINGS=[]
def read(path):return pd.read_csv(path,dtype={'AnimalID':str,'DateCode':str,'RepeatIDsUsed':str},low_memory=False)
def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def flag(x):
 if pd.isna(x):return None
 if isinstance(x,str):
  if x.lower().strip() in ['true','1']:return True
  if x.lower().strip() in ['false','0']:return False
  raise AssertionError('Malformed flag '+x)
 if x in [0,1]:return bool(x)
 raise AssertionError('Malformed flag '+str(x))
def equal(a,b,label):
 if len(a)!=len(b):raise AssertionError(label+' length differs')
 if pd.api.types.is_numeric_dtype(a) and pd.api.types.is_numeric_dtype(b):
  aa=np.asarray(a,float);bb=np.asarray(b,float);assert np.allclose(aa,bb,equal_nan=True,rtol=1e-10,atol=1e-11),label+' numeric mismatch'
 else:assert pd.Series(a).reset_index(drop=True).astype('string').fillna('<NA>').equals(pd.Series(b).reset_index(drop=True).astype('string').fillna('<NA>')),label+' text mismatch'
def compare(a,b,keys,columns=None,label='table'):
 assert not a.duplicated(keys).any() and not b.duplicated(keys).any(),label+' duplicate keys'
 a=a.set_index(keys).sort_index();b=b.set_index(keys).sort_index();assert a.index.equals(b.index),label+' key universe differs'
 columns=[c for c in (columns or list(b.columns)) if c not in keys]
 for col in columns:
  assert col in a,label+' missing column '+col
  equal(a[col],b[col],label+'/'+col)
 return len(a)*len(columns)
def section(name,fn):
 try:result=fn();CHECKS.append(dict(Check=name,Status='PASS',Details=result))
 except Exception as exc:CHECKS.append(dict(Check=name,Status='FAIL',Error=str(exc),ErrorType=type(exc).__name__))
a=read(R9/'05_corrected_database/animal_protocol_metrics.csv');t=read(R9/'05_corrected_database/trial_features.csv');e=read(R9/'05_corrected_database/per_trial_metric_eligibility.csv');joint=read(R9/'05_corrected_database/joint_challenge_protocols.csv');c=read(R9/'05_corrected_database/challenge_metric_long.csv');r=read(R9/'07_matched_reference/final/protocol_resilience_residuals.csv');v=read(R9/'07_matched_reference/final/animal_vulnerability_slopes.csv');cr=read(R9/'07_matched_reference/final/matched_challenge_healthy_reference.csv');m=read(R9/'07_matched_reference/nested_manifold_final/nested_healthy_manifold_distances.csv');wide=read(R9/'10_delivery/animal_region_phenotype_vectors_with_references.csv');summary=read(R9/'05_corrected_database/protocol_inference/group_summaries.csv')
def database():
 assert len(a)==16192 and a.Metric.nunique()==23 and int(a.Eligible.sum())==15183
 assert a.AnimalID.nunique()==45 and len(a[ID].drop_duplicates())==176
 assert len(a[~a.Eligible])==1009 and a.loc[~a.Eligible,'MissingReason'].fillna('').str.len().gt(0).all()
 assert set(a.Domain)=={'VoltagePXP','HistoricalAppliedK'} and not a.Units.str.contains('mM',regex=False).any()
 assert not a.PhysicalAdmission.any() and not t.PhysicalAdmission.any()
 for domain,q in a.groupby('Domain'):assert len(q[ID+['ProtocolID']].drop_duplicates())==352
 return dict(Animals=45,AnimalRegionsPerDomain=88,Metrics=23,Slots=16192,Eligible=15183,Missing=1009,OneTrial=int((a.Eligible&a.NTrials.eq(1)).sum()))
section('exact_database_and_missingness',database)
def vectors():
 assert len(wide)==176 and wide.AnimalID.nunique()==45
 cells=0
 for (protocol,metric),q in a.groupby(['ProtocolID','Metric']):
  wanted=q[ID+['Value']].rename(columns={'Value':protocol+'__'+metric});cells+=compare(wide,wanted,ID,list(wanted.columns.difference(ID)),label='scalar_vector')
 for metric,q in c.groupby('Metric'):
  wanted=q[ID+['Value']].rename(columns={'Value':metric});cells+=compare(wide,wanted,ID,[metric],label='challenge_vector')
 for protocol,q in r.groupby('ProtocolID'):
  for field in ['ResilienceResidual','ReferenceStatus','PrimaryEligible','ReferenceUncertaintyCI95Low','ReferenceUncertaintyCI95High']:
   wanted=q[ID+[field]].rename(columns={field:field+'__'+protocol});cells+=compare(wide,wanted,ID,[field+'__'+protocol],label='resilience_vector')
 for field in ['VulnerabilitySlope','VulnerabilityStatus','NProtocolPoints','ProtocolsUsed','ReferenceUncertaintyCI95Low','ReferenceUncertaintyCI95High']:
  cells+=compare(wide,v,ID,[field],label='vulnerability_vector')
 for metric,q in cr.groupby('Metric'):
  for field in ['TargetMinusControlMean','ControlPercentile','ReferenceStatus']:
   target='ChallengeReference_'+field+'__'+metric;wanted=q[ID+[field]].rename(columns={field:target});cells+=compare(wide,wanted,ID,[target],label='challenge_reference_vector')
 for field in ['HealthyManifoldDistance','ManifoldStatus','NestedResilienceResidual','NValidOuterFolds','NRequiredOuterFolds','MinimumCompleteTrainingVectors','MaximumCompleteTrainingVectors']:
  cells+=compare(wide,m,ID,[field],label='nested_vector')
 assert not wide.PhysicalAdmission.any() and not wide.PhysicalCalibrationCertified.any()
 return dict(ComparedScalarAndReferenceCells=cells,VectorRows=len(wide),NoImplicitMissingFill=True)
section('complete_phenotype_vector_interfaces',vectors)
def other_delivery():
 sizes=read(R9/'10_delivery/actual_metric_sample_sizes.csv');keys=['Domain','Condition','ZT','Region','ProtocolID','Metric','Units'];fields=['NAnimals','NMissingAnimals','NTechnicalTrials','AnimalsUsed'];compare(sizes,summary,keys,fields,'sample_size_export')
 primary=a[a.ProtocolID.eq('10Hz_30s')&a.Metric.eq('EF_AccumulationOverClearance')];compare(read(R9/'10_delivery/primary_10Hz30_EF_animal_values.csv'),primary,AK,label='primary_export')
 missing=a[~a.Eligible];compare(read(R9/'10_delivery/nonestimable_animal_protocol_metrics.csv'),missing,AK,['Units','MissingReason','NRecordedTrials','NTrialEligibilityRecords'],'missing_export')
 tq=read(R9/'10_delivery/trial_source_qc_database.csv');compare(tq,t,TK,list(t.columns),'source_qc_export');cnt=e.groupby(TK).Eligible.agg(['sum','size']).reset_index().rename(columns={'sum':'NMetricsEligible','size':'NMetricsEvaluated'});compare(tq,cnt,TK,['NMetricsEligible','NMetricsEvaluated'],'trial_metric_counts')
 quality=read(R9/'10_delivery/reference_interval_quality.csv');original=read(R9/'07_matched_reference/final/reference_interval_quality.csv');compare(quality,original,['SourceTable','SourceTableRow'],label='reference_quality_companion')
 return dict(SampleSizeRows=len(sizes),MissingRows=len(missing),TrialRows=len(tq),ReferenceQualityRows=len(quality))
section('delivery_sample_size_missingness_and_qc_tables',other_delivery)
def preferred_pi():
 d=read(R9/'10_delivery/group_distributions_with_prediction_admission.csv');keys=['Domain','Condition','ZT','Region','ProtocolID','Metric','Units'];compare(d,summary,keys,list(summary.columns),'group_distribution_raw_source')
 bounded=d.Metric.isin(['UndershootPresence','EBF_AccumulationDominance']);nonnegative=~d.Metric.isin(['LogEF_AccumulationOverClearance','EBF_AccumulationDominance']);invalid=bounded|(nonnegative&d.PI95Low.lt(0))|d.PI95Low.isna()|d.PI95High.isna();assert d.loc[invalid,['PreferredPI95Low','PreferredPI95High']].isna().all().all();equal(d.loc[~invalid,'PreferredPI95Low'],d.loc[~invalid,'PI95Low'],'preferred low');equal(d.loc[~invalid,'PreferredPI95High'],d.loc[~invalid,'PI95High'],'preferred high');assert d.loc[invalid,'PredictionAdmissionStatus'].str.startswith(('NOT_ADMITTED','NOT_ESTIMABLE')).all()
 controls=read(R9/'10_delivery/healthy_control_reference_distributions.csv');compare(controls,d[d.Condition.eq('Control')],keys,label='healthy_control_distribution_export')
 # Upper peak-search support is also operationally bounded, although not part
 # of the old generic nonnegative prediction-admission gate.
 q=d[d.Metric.eq('TimeToPeakFromStim_s')].copy();dur={'2.5Hz_40s':40.,'5Hz_20s':20.,'10Hz_10s':10.,'10Hz_30s':30.};q['OperationalMaximum']=q.ProtocolID.map(dur)+15.;bad=q[q.PreferredPI95High.gt(q.OperationalMaximum)]
 if len(bad):bad.to_csv(OUT/'PREFERRED_PI_OPERATIONAL_SUPPORT_EXCEPTIONS.csv',index=False);FINDINGS.append(dict(ID='PI-UPPER-SUPPORT',Class='PREDICTION_INTERFACE_QUALIFICATION',Rows=len(bad),Detail='Preferred normal intervals exceed the feature peak-search upper support; these predictions need additional withholding/qualification, not clipping.'))
 return dict(GroupRows=len(d),PreferredAdmitted=int((~invalid).sum()),Withheld=int(invalid.sum()),OperationalPeakTimeUpperSupportExceptions=len(bad))
section('preferred_prediction_interval_admission',preferred_pi)
def figures():
 idx=read(R9/'09_figures/FINAL_FIGURE_INDEX.csv');assert len(idx)==40 and idx.Figure.nunique()==20 and set(idx.Component)=={'main','reference_v2','sensitivity_v2'}
 records=[]
 for row in idx.itertuples():
  path=Path(row.Path);assert path.is_file() and sha(path)==row.SHA256;records.append(dict(Role='FIGURE',Path=str(path),SHA256=row.SHA256))
 for folder in ['main','reference_v2','sensitivity_v2']:
  for row in read(R9/'09_figures'/folder/'input_sha256.csv').itertuples():
   path=Path(row.Path);assert path.is_file() and sha(path)==row.SHA256;records.append(dict(Role='FIGURE_INPUT',Path=str(path),SHA256=row.SHA256))
  expected=read(R9/'09_figures'/folder/'figure_manifest.csv');assert set(expected.Path)==set(idx[idx.Component.eq(folder)].Path)
 counted=a.groupby(['Domain','ProtocolID','Metric','ZT','Condition','Region']).agg(NAnimals=('Eligible','sum'),NExpected=('AnimalID','nunique')).reset_index();figdata=read(R9/'09_figures/main/actual_metric_animal_n.csv');compare(figdata,counted,['Domain','ProtocolID','Metric','ZT','Condition','Region'],['NAnimals','NExpected'],'figure_actual_n_csv')
 digest=read(R9/'09_figures/sensitivity_v2/primary_EF_contrast_sensitivity.csv');assert set(digest.Sensitivity)=={'MAIN','omit_250506_VH_recording_layer','omit_250415_no_notebook_animal','230925_DH2p5_repeat1_only','230925_DH10_repeat1_only','matched_domain_same_trials','noisy_voltage_binomial100'}
 primary_types=['CONDITION','PAIRED_REGION','CONDITION_REGION']
 all_sensitivity=read(R9/'06_sensitivities/final/sensitivity_contrasts.csv')
 for sensitivity,q in digest.groupby('Sensitivity'):
  source=read(R9/'05_corrected_database/protocol_inference/contrasts.csv') if sensitivity=='MAIN' else all_sensitivity[all_sensitivity.Sensitivity.eq(sensitivity)]
  wanted=source[source.Metric.eq('EF_AccumulationOverClearance')&source.ProtocolID.eq('10Hz_30s')&source.ContrastType.isin(primary_types)]
  compare(q,wanted,['Domain','ProtocolID','Metric','ZT','Region','Condition','ContrastType'],['Estimate','Ratio','RatioCI95Low','RatioCI95High','N_A','N_B','AdjustedP'],'sensitivity_figure_source')
 pd.DataFrame(records).to_csv(OUT/'FIGURE_AND_INPUT_HASH_VERIFICATION.csv',index=False)
 return dict(Figures=20,Assets=len(idx),HashRecords=len(records),ActualNCells=len(figdata))
section('active_figures_and_exact_source_hashes',figures)
def manifests():
 rows=[]
 for file in ['FINAL_TABLE_SHA256.csv','table_interface_sha256.csv']:
  for row in read(R9/'10_delivery'/file).itertuples():
   path=Path(row.Path);path=path if path.is_file() else R9/path;assert path.is_file();actual=sha(path);rows.append(dict(Manifest=file,Path=str(path),ExpectedSHA256=row.SHA256,ActualSHA256=actual,Matches=actual==row.SHA256))
 pd.DataFrame(rows).to_csv(OUT/'TABLE_HASH_VERIFICATION.csv',index=False);bad=[row for row in rows if not row['Matches']]
 assert not bad,'Stale table manifest entries: '+json.dumps(bad[:3])
 return dict(HashEntries=len(rows),AllMatch=True)
section('delivered_table_manifests',manifests)
# Cases where a producer decision string or a legacy final-PXP flag refers to
# an earlier state rather than the currently selected source.
def provenance_companion():
 selected=e[e.Eligible][TK].drop_duplicates().merge(t,on=TK,validate='one_to_one');rows=[]
 for row in selected.to_dict('records'):
  stale=row.get('SourceDecision')=='SOURCE_UNRESOLVED' and flag(row.get('SourceVerified')) is True
  context=(flag(row.get('FinalReadIdentityVerified')) is False and row.get('SourceType')=='DAT_RAW' and flag(row.get('SourceVerified')) is True)
  if stale or context:
   out={k:row[k] for k in TK};out.update(OriginalSourceDecision=row.get('SourceDecision'),OriginalFinalReadIdentityVerified=row.get('FinalReadIdentityVerified'),CurrentSourceType=row.get('SourceType'),CurrentSourceFile=row.get('SourceFile'),CurrentSourceSHA256=row.get('SourceSHA256'),SourceVerificationScope=row.get('SourceVerificationScope'),SourceRenameEvidence=row.get('SourceRenameEvidence'),SourceVerified=row.get('SourceVerified'),SourceChannelValidated=row.get('SourceChannelValidated'),FinalReadImports=row.get('FinalReadImports'),CrosswalkClass='STALE_DECISION_TEXT' if stale else 'ORIGINAL_PXP_CONTEXT_FLAG',EffectiveCurrentSourceDecision='VERIFIED_FINAL_PXP_IMPORT_IDENTITY' if stale else 'VERIFIED_GENUINE_PRIOR_DAT_ASSIGNMENT_INPUT',Interpretation='Current final import identity is independently supported; preserve legacy contradictory text' if stale else 'False final-PXP identity is expected for overwritten PXP state; current producer is genuine recovered DAT',NoOriginalFieldChanged=True)
   if stale:assert flag(row.get('FinalReadIdentityVerified')) is True and flag(row.get('SourceChannelValidated')) is True and bool(row.get('SourceRenameEvidence'))
   if context:assert '20_HELDOUT_CHECKS' in row.get('SourceVerificationScope','')
   rows.append(out)
 pd.DataFrame(rows).to_csv(OUT/'SOURCE_EVIDENCE_CONTEXT_CROSSWALK.csv',index=False)
 return dict(AdmittedSourceTrials=len(selected),StaleDecisionTextRows=sum(x['CrosswalkClass']=='STALE_DECISION_TEXT' for x in rows),ExpectedOriginalPXPContextFlagRows=sum(x['CrosswalkClass']=='ORIGINAL_PXP_CONTEXT_FLAG' for x in rows))
section('current_source_versus_legacy_context_crosswalk',provenance_companion)
result=dict(ReviewScope='Authoritative R9 final05/final07 and active delivery/figures only; R9 unchanged',Checks=CHECKS,Findings=FINDINGS,NoRawProcessing=True,NoR9Writes=True,PhysicalCertification=False)
(OUT/'R9_INTERFACE_ACCEPTANCE.json').write_text(json.dumps(result,indent=2,default=str));print(json.dumps(result,indent=2,default=str))
if any(row['Status']=='FAIL' for row in CHECKS):sys.exit(1)
