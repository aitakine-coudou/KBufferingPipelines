#!/usr/bin/env python3
"""All-45 source-adjudicated extraction; accepted R7 ZT3 rows are immutable inputs.

No physical calibration admission, no old run-cache reuse, no statistics. New
ZT8/15 sensor transforms are replayed with the established R6 Journal; failed
replay/identity remains explicit and cannot become historical eligibility.
"""
from pathlib import Path
import argparse,gc,hashlib,json,re,shutil,sys
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[3]
BASE=ROOT/'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE'
sys.path.insert(0,str(BASE/'src'))
from kbuffer_full import pipeline as p
from kbuffer_full.applied_calibration import Journal
from kbuffer_full.igor_pxp_reader import iter_pxp
from kbuffer_full.protocols import PROTOCOLS,parse_standard_wave_name,WaveKey
from kbuffer_full.ingress import authority,validate_manifest,admit_rows
from kbuffer_full.metric_eligibility import metric_eligibility
from kbuffer_full.historical_zt3 import historical_metric_eligibility
PRIMARY=('2.5Hz_40s','5Hz_20s','10Hz_10s','10Hz_30s')
IDENT=['Condition','ZT','DateCode','AnimalID','Region','ProtocolID','Repeat','Domain']


def sha(path):
 h=hashlib.sha256()
 with Path(path).open('rb') as f:
  for block in iter(lambda:f.read(8*1024*1024),b''):h.update(block)
 return h.hexdigest()


def array_sha(a):return hashlib.sha256(np.ascontiguousarray(a,dtype=float).tobytes()).hexdigest()


def select_candidates(paths,key):
 """Explicit primary-state precedence; tied candidates are never guessed."""
 if len(paths)==1:return paths[0],'UNIQUE_CANDIDATE'
 root=[x for x in paths if x.count(':')==1]
 if key.domain=='ExactHistoricalK' and len(root)==1:return root[0],'UNIQUE_ROOT_OUTPUT'
 old=[x for x in paths if any('old' in part.lower() for part in x.split(':')[1:-1])]
 if key.domain=='VoltagePXP' and len(old)==1:return old[0],'UNIQUE_PRESERVED_RAW_OLD_FOLDER'
 return None,'AMBIGUOUS_COLLIDING_WAVE_IDENTITIES'


def source_identity(names,region,pid,repeat):
 if not names:return False
 for name in names:
  k=parse_standard_wave_name(name.split(':')[-1])
  if k is None or k.domain!='VoltagePXP' or (k.region,k.protocol_id,k.repeat)!=(region,pid,repeat):return False
 return True


def duplicate_identity_blocks(items):
 """Repeated identical arrays cannot supply independent technical identities."""
 groups={};blocked=set()
 for animal,region,pid,repeat,a in items:
  groups.setdefault((animal,region,array_sha(a)),[]).append((animal,region,pid,repeat))
 for group in groups.values():
  if len(group)<2:continue
  if len({x[2] for x in group})==1:
   blocked.update(sorted(group,key=lambda x:x[3])[1:])
  else:blocked.update(group)
 return blocked


def read_source(path):
 waves={};meta={};objects={};hist=[];errors=[];duplicate_full=[]
 for rec in iter_pxp(path):
  if rec['type']=='wave':
   w=rec['wave'];a=np.asarray(w.data)
   if a.ndim==1 and a.size and np.issubdtype(a.dtype,np.number) and (parse_standard_wave_name(w.name) is not None or w.name.startswith('K_')):
    if w.full_path in waves:duplicate_full.append(w.full_path)
    waves[w.full_path]=a;objects[w.full_path]=w
    meta[w.full_path]=dict(Units=w.data_units,AxisUnits=w.axis_units[0],SamplingHz=1/w.axis_delta[0] if w.axis_delta[0]>0 else None)
  elif rec['type']=='history':hist.append(rec['data'].decode('utf8',errors='replace'))
  elif rec['type']=='wave_error':errors.append({k:v for k,v in rec.items() if k!='data'})
 return waves,meta,objects,'\n'.join(hist),errors,set(duplicate_full)


def resolve_history_output(name,journal):
 name=name.removeprefix('root:')
 if name in journal.symbols:return name,'EXACT_HISTORY_PATH'
 candidates=[x for x in journal.symbols if x.split(':')[-1]==name.split(':')[-1]]
 return (candidates[0],'UNIQUE_LEAF_HISTORY_FOLDER_RELOCATION') if len(candidates)==1 else (None,'NO_UNIQUE_HISTORY_OUTPUT')


def rename_imports(leaf,history):
 links={}
 for text in history.splitlines():
  for old,new in re.findall(r"Rename(?:/[^ ]+)?\s+([^,;]+),\s*([^;]+)",text,re.I):
   links.setdefault(new.strip().strip("'\""),[]).append(old.strip().strip("'\""))
 found=[];todo=[leaf];seen=set()
 while todo:
  x=todo.pop()
  if x in seen:continue
  seen.add(x)
  for old in links.get(x,[]):found.append(old);todo.append(old)
 return list(dict.fromkeys(found))


def imported_wave_key(name):
 leaf=name.split(':')[-1].strip("'\"")
 stripped=re.sub(r'_(\d+)_(\d+)_(\d+)_(\d+)$','',leaf)
 return parse_standard_wave_name(stripped if stripped.endswith('_K') else stripped+'_K')


def final_read_identity(reads,key):
 if not reads:return False
 keys=[imported_wave_key(x) for x in reads]
 return all(x is not None and (x.region,x.protocol_id,x.repeat)==(key.region,key.protocol_id,key.repeat) for x in keys)


def voltage_source_evidence(name,key,meta,history,journal):
 leaf=name.split(':')[-1]
 renames=rename_imports(leaf,history)
 resolved,_=resolve_history_output(name,journal)
 r=journal.reconstruct(resolved) if resolved else {};reads=[]
 for i in r.get('AncestorNodes',[]):
  n=journal.nodes[i]
  if n.kind=='READ':reads.append(n.meta.get('ImportName',''))
 imports=list(dict.fromkeys(renames+reads));channels=[]
 for x in imports:
  m=re.search(r'_(\d+)_(\d+)_(\d+)_(\d+)$',x.strip("'\" "))
  if m:channels.append(int(m[4]))
 md=meta[name]
 ok=bool(channels) and set(channels)=={2} and final_read_identity(reads,key) and md['Units']=='V' and md['AxisUnits']=='s' and md['SamplingHz'] and md['SamplingHz']>0
 return dict(SourceVerified=bool(ok),SourceChannelValidated=bool(ok),CommonVoltageCoordinateVerified=bool(ok),
  SourceRenameEvidence=';'.join(imports),Channel='IGOR_EXPORT_TRACE_2' if channels and set(channels)=={2} else 'UNRESOLVED',
  RawPXPUnits=md['Units'],TimeUnits=md['AxisUnits'],SourceVerificationScope='AUTHORITATIVE_PXP_FINAL_READ_IDENTITY_IMPORT_TRACE2_UNITS_TIMEBASE',FinalReadIdentityVerified=final_read_identity(reads,key),FinalReadImports=';'.join(reads))


def historical_record(name,a,key,journal):
 resolved,crosswalk=resolve_history_output(name,journal)
 result=journal.reconstruct(resolved) if resolved else dict(Values=None,CalibrationEvents=[])
 cals=result['CalibrationEvents'];last=cals[-1] if cals else None
 pred=result['Values'];match=False;err=np.nan;rmse=np.nan
 if pred is not None and pred.shape==a.shape:
  e=pred-a;err=float(np.max(np.abs(e)));rmse=float(np.sqrt(np.mean(e*e)));match=bool(np.allclose(pred,a,rtol=3e-6,atol=3e-6))
 identity=source_identity(last['InputNames'],key.region,key.protocol_id,key.repeat) if last else False
 status='REPRODUCED_RECORDED_PROCESSING' if match and last else 'INPUT_STATE_UNRESOLVED' if pred is None else 'MISMATCH_RECORDED_STATE' if last else 'NO_SENSOR_ASSIGNMENT'
 ops=[dict(NodeID=i,Line=journal.nodes[i].line,Kind=journal.nodes[i].kind,Command=journal.nodes[i].command,Metadata=journal.nodes[i].meta) for i in result.get('AncestorNodes',[]) if journal.nodes[i].kind!='READ']
 return dict(HistoricalTransformationReproduced=match and last is not None,DerivedTransformationVerified=False,
  SourceIdentityVerified=identity,HistoricalTransformationSupported=match and last is not None,
  ReconstructionStatus=status,CalibrationExpression=last['Expression'] if last else '',
  HistoryEvent=('L'+str(last['Line'])+':'+last['Command']) if last else '',MaxAbsoluteError=err,RMSE=rmse,
  SourceDecision=status if identity else 'REJECT_IDENTITY_MISMATCH_OR_UNRESOLVED',
  InputNames=';'.join(last['InputNames']) if last else '',
  InputOrigins=';'.join(result.get('Origins',[])),HistoryOutputIdentity=resolved,HistoryOutputCrosswalk=crosswalk),dict(OutputWave=name,CalibrationEvents=cals,Operations=ops,Errors=result.get('Errors',[]))


def seed_fixed_dat_history(journal,path,evidence):
 """Apply established fixed G9 only after same-session held-out checks."""
 from verify_231003_acquisition_mapping import export_filter
 from kbuffer_full.local_trace import PatchMasterFile
 checks=pd.read_csv(evidence/'DAT_PXP_fixed_export_checks.csv',dtype={'Animal':str})
 date=path.parent.name;q=checks[checks.Animal.eq(date)&checks.Role.eq('VOLTAGE_HELD_OUT_FIXED_G9_CHECK')]
 if len(q)<4 or not q.WithinR6Tolerance.all():raise ValueError('Insufficient fixed-export held-out voltage evidence')
 inputs=pd.read_csv(evidence/'input_sha256.csv',dtype={'Animal':str});records=inputs[inputs.Animal.eq(date)].to_dict('records')
 for item in records:
  if sha(item['Path'])!=item['SHA256']:raise ValueError('DAT recovery input changed')
 for item in records:
  f=Path(item['Path'])
  if f.suffix.lower()!='.dat':continue
  region='DH' if 'DHC' in f.name else 'VH'
  with PatchMasterFile(f) as dat:
   for i,n in enumerate(journal.nodes):
    imported=n.meta.get('ImportName','');m=re.search(r'_(\d+)_(\d+)_(\d+)_(\d+)$',imported)
    if n.kind!='READ' or not m or not imported.startswith(region) or int(m[4])!=2:continue
    gi,count,sw,ch=map(int,m.groups());ss=[x for x in dat[gi-1] if int(x.hd['SeSeriesCount'])==count]
    if len(ss)!=1:raise ValueError('Recorded import series notunique')
    tr=ss[0][sw-1][ch-1]
    if tr.value_unit()!='V' or not np.isclose(tr.hd['TrXInterval'],.01):raise ValueError('Recorded import unit/timebase conflict')
    if n.value is None:journal.seed(i,export_filter(tr.values()).astype(np.float32),'READ_DAT_FIXED_G9_HELD_OUT_VERIFIED:'+str(f)+':'+imported)
 return records


def extract_new(row,out,timing,qc,source_evidence=None):
 animal=row['AnimalID'];date=str(row['DateCode']);condition=row['Condition'];zt=int(row['ZT'])
 path,selection,_=p._authoritative_pxp(ROOT/'Kabeer_data',row);ph=sha(path)
 folder=out/'animals'/animal;folder.mkdir(parents=True)
 waves,meta,objects,history,errors,fullcollisions=read_source(path)
 (folder/'history.txt').write_text(history);(folder/'parse_errors.json').write_text(json.dumps(errors,indent=2,default=str))
 journal=Journal(history);journal.use_inferred_smooth100_box7x10();additional_inputs=[]
 if date=='240220' and source_evidence:
  journal.observations={k.removeprefix('root:'):v for k,v in waves.items()};additional_inputs=seed_fixed_dat_history(journal,path,source_evidence);journal.solve()
 else:journal.anchor(waves);journal.solve()
 expected=authority().set_index('AnimalID').loc[animal,'ExpectedRegions'].split(';')
 groups={};candidates=[];rows=[];ledgers=[];replay=[];details=[];arrays={};duplicates=[]
 for name in waves:
  key=parse_standard_wave_name(name.split(':')[-1])
  if key is None:continue
  primary=key.protocol_id in PRIMARY and key.region in expected
  if primary:groups.setdefault(key,[]).append(name)
  else:candidates.append(dict(AnimalID=animal,Wave=name,Domain=key.domain,Region=key.region,ProtocolID=key.protocol_id,Repeat=key.repeat,Selected=False,Reason='NONPRIMARY_OR_UNEXPECTED_REGION'))
 for key,paths in sorted(groups.items(),key=lambda x:str(x[0])):
  selected,reason=select_candidates(paths,key)
  if any(x in fullcollisions for x in paths):selected=None;reason='DUPLICATE_FULL_PATH_RECORD'
  for name in paths:candidates.append(dict(AnimalID=animal,Wave=name,Domain=key.domain,Region=key.region,ProtocolID=key.protocol_id,Repeat=key.repeat,Selected=name==selected,Reason=reason if name==selected or selected is None else 'PRESERVED_OR_SUPERSEDED_COPY'))
  if selected is None:continue
  a=waves[selected].astype(float);w=objects[selected];t=w.x_values()
  duplicates.append((animal,key.region,key.protocol_id,key.repeat,a)) if key.domain=='VoltagePXP' else None
  dom='HistoricalAppliedK' if key.domain=='ExactHistoricalK' else 'VoltagePXP';units='hKU' if dom=='HistoricalAppliedK' else 'V'
  ident=dict(Condition=condition,ZT=zt,DateCode=date,AnimalID=animal,Region=key.region,ProtocolID=key.protocol_id,Repeat=key.repeat,Domain=dom)
  onset=timing.get((condition,zt,date,key.region,key.protocol_id),float(row.get('DefaultStimOnset_s',30)))
  cfg=p.make_config(ROOT/'Kabeer_data',folder,onset,key.protocol_id);action,qreason=p._manual_qc_action(qc,condition,zt,date,key.region,key.protocol_id,key.repeat)
  src=voltage_source_evidence(selected,key,meta,history,journal) if dom=='VoltagePXP' else {}
  if date=='240404' and dom=='VoltagePXP' and key.region=='VH' and key.protocol_id=='10Hz_30s' and source_evidence:
   checks=pd.read_csv(source_evidence/'DAT_PXP_fixed_export_checks.csv',dtype={'Animal':str});q=checks[checks.Animal.eq(date)&checks.Wave.eq(selected)&checks.Role.eq('MISSING_IMPORT_IDENTITY_CHECK')]
   records=pd.read_csv(source_evidence/'input_sha256.csv',dtype={'Animal':str});records=records[records.Animal.eq(date)].to_dict('records')
   for x in records:
    if sha(x['Path'])!=x['SHA256']:raise ValueError('Identity evidence source changed')
   if len(q)==1 and bool(q.WithinR6Tolerance.iloc[0]):
    src.update(SourceVerified=True,SourceChannelValidated=True,CommonVoltageCoordinateVerified=True,Channel='DAT_ADC3_TRACE2',SourceRenameEvidence='DAT group1 series'+str(int(q.SeriesCount.iloc[0]))+' sweep1trace2; NOTEBOOK'+str(int(q.SeriesCount.iloc[0])).zfill(3),SourceVerificationScope='DAT_FIXED_G9_SAME_SESSION_MULTIWAVE_HELDOUT_AND_NOTEBOOK',RawAcquisitionFile=str(path.parent/'slice1_VHC.dat'))
    additional_inputs=records
  if dom=='HistoricalAppliedK':
   src,detail=historical_record(selected,a,key,journal);details.append(detail);src['SourceVerified']=src['SourceIdentityVerified'] and src['HistoricalTransformationReproduced']
   src['Channel']='IGOR_EXPORT_TRACE_2';src['HistoricalTransformationState']=src['ReconstructionStatus']
   if date=='250424' and key.region=='VH':
    src['PhysicalValidationUncertainty']='K2_SENSOR_25424003_ABF_PHYSICAL_TRANSFER_NOT_CERTIFIED;HISTORICAL_ONLY'
    if src['SourceVerified']:src['SourceDecision']='250424_VH_K2_HISTORICAL_CONDITIONAL_NOT_PHYSICAL'
   replay.append(ident|{'OutputWave':selected}|src)
  try:feat=p.feature_row(t,a,cfg);status='SUCCESS';error=''
  except Exception as exc:feat={};status='FAILED';error=f'{type(exc).__name__}: {exc}'
  md=PROTOCOLS[key.protocol_id];strict=status=='SUCCESS' and bool(feat.get('PrimaryUsableAutomated',False)) and action not in {'EXCLUDE','EXCLUDE_TRIAL'}
  data=ident|dict(Units=units,PXPFile=str(path),PXPFileSHA256=ph,PXPWave=selected,SourceFile=str(path),SourceSHA256=ph,
   SourceWaveSHA256=array_sha(a),PXPWaveCandidates=';'.join(paths),SourceSelectionReason=selection+';'+reason,
   SourceType='PXP_HISTORICAL_APPLIED' if dom=='HistoricalAppliedK' else 'PXP_RAW_FALLBACK',
   SourceScaleID=f'HISTORICAL:{date}:{key.region}:hKU' if dom=='HistoricalAppliedK' else f'PXP:{date}:{key.region}:V',
   CalibrationValid=False,PhysicalCalibrationValidated=False,PhysicalAdmission=False,
   ProtocolFamily=md['family'],FrequencyHz=md['frequency'],NominalPulses=md['pulses'],StimDuration_s=md['duration'],
   ExtractionStatus=status,ExtractionError=error,ManualQCAction=action or '',ManualQCReason=qreason or '',
   StrictEvokedSelected=strict,ExtensionUsable=strict,Sham=False,PreBariumVerified=pd.NA,
   PrefactorInvarianceVerified=False,SourceDecision='SOURCE_VERIFIED' if src.get('SourceVerified') else 'SOURCE_UNRESOLVED',
   AnalysisInputState='FINAL_STORED_K_NO_HISTORICAL_SMOOTH_REAPPLIED' if dom=='HistoricalAppliedK' else 'PRESERVED_PXP_VOLTAGE',
   AnalysisFilter='EXISTING_R4_HAMPEL_MEDIAN_1.5Hz_BUTTERWORTH_ONCE',
   RecordingLayer=row.get('RecordingLayer',''),SensitivityFlags=row.get('SensitivityFlags',''),NotebookQCFlags=row.get('NotebookQCFlags',''))|src|feat
  rows.append(data);ledgers.append({k:data.get(k) for k in IDENT+['PXPFile','PXPFileSHA256','PXPWave','SourceWaveSHA256','Units','SourceVerified','SourceIdentityVerified','HistoricalTransformationReproduced','DerivedTransformationVerified','CalibrationExpression','HistoryEvent','ReconstructionStatus','SourceDecision','PhysicalCalibrationValidated','PhysicalAdmission','SourceRenameEvidence','SourceSelectionReason','Channel','InputNames','InputOrigins']})
  arrays[f'{dom}__{key.region}__{key.protocol_id}__{key.repeat}']=a
  arrays[f'{dom}__{key.region}__{key.protocol_id}__{key.repeat}__time']=t
 blocked=duplicate_identity_blocks(duplicates)
 for r in rows:
  ident=(animal,r['Region'],r['ProtocolID'],r['Repeat'])
  if ident in blocked:
   r['SourceVerified']=False;r['SourceDecision']='REJECT_DUPLICATED_TRIAL_ARRAY'
   if r['Domain']=='HistoricalAppliedK':r['SourceIdentityVerified']=False
 for l in ledgers:
  if (animal,l['Region'],l['ProtocolID'],l['Repeat']) in blocked:
   l['SourceVerified']=False;l['SourceDecision']='REJECT_DUPLICATED_TRIAL_ARRAY'
   if l['Domain']=='HistoricalAppliedK':l['SourceIdentityVerified']=False
 np.savez_compressed(folder/'selected_waveforms.npz',**arrays)
 (folder/'detailed_lineage.json').write_text(json.dumps(details,indent=2,default=str))
 pd.DataFrame(rows).to_csv(folder/'trial_features.csv',index=False)
 pd.DataFrame(ledgers).to_csv(folder/'source_decision_ledger.csv',index=False)
 pd.DataFrame(replay).to_csv(folder/'per_wave_reconstruction.csv',index=False)
 pd.DataFrame(candidates).to_csv(folder/'wave_candidates.csv',index=False)
 print(json.dumps(dict(AnimalID=animal,TrialRows=len(rows),Voltage=sum(r['Domain']=='VoltagePXP' for r in rows),Historical=sum(r['Domain']=='HistoricalAppliedK' for r in rows),Reproduced=sum(r.get('HistoricalTransformationReproduced',False) for r in rows),DuplicatedTrialIdentities=len(blocked))),flush=True)
 return rows,ledgers,replay,candidates,[dict(AnimalID=animal,Role='AUTHORITATIVE_PXP',Path=str(path),SHA256=ph)]+[dict(x,AnimalID=animal) for x in additional_inputs],len(errors)


def public(df):
 return df.rename(columns={c:c.replace('_sensorVs','_hKU_s').replace('_sensorV_per_s','_hKU_per_s').replace('_sensorV','_hKU') for c in df if '_sensorV' in c})


def main():
 ap=argparse.ArgumentParser();ap.add_argument('--output',type=Path,required=True);ap.add_argument('--r7',type=Path,required=True);ap.add_argument('--source-evidence',type=Path);ap.add_argument('--reuse-extraction',type=Path);ap.add_argument('--reextract-animals',nargs='*',default=[]);args=ap.parse_args();out=args.output;out.mkdir(parents=True,exist_ok=False)
 manifest=validate_manifest(pd.read_csv(ROOT/'pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/config/Cohort_Final.csv',dtype={'DateCode':str}));manifest=manifest[manifest.Include].copy();assert len(manifest)==45
 manifest.to_csv(out/'included_manifest.csv',index=False);policy=authority().set_index('AnimalID')
 timing=p.load_timing_overrides(BASE/'config/timing_overrides.csv');qc=p.load_manual_qc(BASE/'config/manual_qc.csv')
 H=pd.read_csv(args.r7/'21_source_interfaces/historical_trial_features.csv',dtype={'DateCode':str});V=pd.read_csv(args.r7/'21_source_interfaces/voltage_trial_features.csv',dtype={'DateCode':str});assert len(H)==len(V)==200
 inputs=[];reused=[]
 for dom,df in [('historical',H),('voltage',V)]:
  path=args.r7/f'21_source_interfaces/{dom}_trial_features.csv';h=sha(path)
  inputs.append(dict(Role='ACCEPTED_R7_FEATURES',Path=str(path),SHA256=h))
  df['ReusedR7FeatureFile']=str(path);df['ReusedR7FeatureFileSHA256']=h
  df['ReusedR7RowSHA256']=[hashlib.sha256(json.dumps(r,sort_keys=True,default=str).encode()).hexdigest() for r in df.to_dict('records')]
  reused.append(dict(Domain=dom,Rows=200,File=str(path),SHA256=h,ScientificFeaturesRecomputed=False))
 (out/'R7_reuse_contract.json').write_text(json.dumps(reused,indent=2))
 (out/'R7_sources').mkdir();shutil.copyfile(args.r7/'11_precision_explicit_trial_features/selected_and_original_waveforms.npz',out/'R7_sources/selected_and_original_waveforms.npz')
 shutil.copyfile(args.r7/'18_delivery/SOURCE_DECISION_LEDGER.csv',out/'R7_sources/SOURCE_DECISION_LEDGER.csv')
 shutil.copyfile(args.r7/'18_delivery/CORRECTED_OUTPUT_LINEAGE.json',out/'R7_sources/CORRECTED_OUTPUT_LINEAGE.json')
 rows=[];ledgers=[];replay=[];candidates=[];errors=0
 for row in manifest[manifest.ZT.ne(3)].to_dict('records'):
  if args.reuse_extraction and row['AnimalID'] not in args.reextract_animals:
   old=args.reuse_extraction/'animals'/row['AnimalID'];newfolder=out/'animals'/row['AnimalID'];newfolder.parent.mkdir(parents=True,exist_ok=True);shutil.copytree(old,newfolder)
   def load(n):
    try:return pd.read_csv(old/n,dtype={'DateCode':str}).to_dict('records')
    except pd.errors.EmptyDataError:return []
   a=load('trial_features.csv');b=load('source_decision_ledger.csv');c=load('per_wave_reconstruction.csv');d=load('wave_candidates.csv')
   savedhistory=(old/'history.txt').read_text();j=Journal(savedhistory)
   for item in a:
    if item['Domain']!='VoltagePXP':continue
    key=WaveKey('VoltagePXP',item['Region'],item['ProtocolID'],int(item['Repeat']));md={item['PXPWave']:dict(Units=item.get('RawPXPUnits','V'),AxisUnits=item.get('TimeUnits','s'),SamplingHz=item.get('SamplingHz'))}
    src=voltage_source_evidence(item['PXPWave'],key,md,savedhistory,j)
    if item.get('SourceDecision')=='REJECT_DUPLICATED_TRIAL_ARRAY':src['SourceVerified']=False
    item.update(src)
    if not src['SourceVerified'] and item.get('SourceDecision')!='REJECT_DUPLICATED_TRIAL_ARRAY':item['SourceDecision']='SOURCE_FINAL_READ_IDENTITY_OR_CHANNEL_UNRESOLVED'
    for ll in b:
     if ll['Domain']=='VoltagePXP' and (ll['Region'],ll['ProtocolID'],ll['Repeat'])==(item['Region'],item['ProtocolID'],item['Repeat']):ll.update({k:item.get(k) for k in ['SourceVerified','SourceDecision','SourceRenameEvidence','SourceVerificationScope','FinalReadIdentityVerified','FinalReadImports']})
   pd.DataFrame(a).to_csv(newfolder/'trial_features.csv',index=False);pd.DataFrame(b).to_csv(newfolder/'source_decision_ledger.csv',index=False)
   e=[x for x in pd.read_csv(args.reuse_extraction/'input_sha256.csv').to_dict('records') if x.get('AnimalID')==row['AnimalID']];f=len(json.loads((old/'parse_errors.json').read_text()))
   for x in e:
    if sha(x['Path'])!=x['SHA256']:raise ValueError('Reused raw input changed')
   print(json.dumps(dict(AnimalID=row['AnimalID'],R9InitialExtractionReused=True)),flush=True)
  else:a,b,c,d,e,f=extract_new(row,out,timing,qc,args.source_evidence)
  rows.extend(a);ledgers.extend(b);replay.extend(c);candidates.extend(d);inputs.extend(e);errors+=f
 new=pd.DataFrame(rows);nh=public(new[new.Domain.eq('HistoricalAppliedK')]);nv=new[new.Domain.eq('VoltagePXP')]
 H=pd.concat([H,nh],ignore_index=True);V=pd.concat([V,nv],ignore_index=True)
 for d in (H,V):
  if d.duplicated(IDENT).any():raise ValueError('Duplicate scientific trial identity')
  if not set(d.AnimalID)<=set(manifest.AnimalID):raise ValueError('Orphan trial')
  if d.PhysicalCalibrationValidated.fillna(False).any():raise ValueError('Unexpected physical admission')
 H.to_csv(out/'historical_trial_features.csv',index=False);V.to_csv(out/'voltage_trial_features.csv',index=False)
 EH=pd.read_csv(args.r7/'12_final_historical_analysis/historical_adjudicated/per_trial_metric_eligibility.csv',dtype={'DateCode':str});EV=pd.read_csv(args.r7/'12_final_historical_analysis/voltage_adjudicated/per_trial_metric_eligibility.csv',dtype={'DateCode':str})
 ehn=historical_metric_eligibility(nh,allowed_zts=(3,8,15));evn=metric_eligibility(nv,allowed_zts=(3,8,15));evn['MetricQCPassed']=evn.Eligible;evn['PhysicalCalibrationValidated']=False;evn['PhysicalAdmission']=False
 EH=pd.concat([EH,ehn],ignore_index=True);EV=pd.concat([EV,evn],ignore_index=True)
 EH.to_csv(out/'historical_per_trial_metric_eligibility.csv',index=False);EV.to_csv(out/'voltage_per_trial_metric_eligibility.csv',index=False)
 pd.concat([EH,EV],ignore_index=True).to_csv(out/'per_trial_metric_eligibility.csv',index=False)
 r7ledger=pd.read_csv(args.r7/'18_delivery/SOURCE_DECISION_LEDGER.csv',dtype={'DateCode':str}).rename(columns={'AnalysisDomain':'Domain'})
 allfeatures=pd.concat([H,V],ignore_index=True)
 ledgerfields=IDENT+['Units','SourceFile','SourceSHA256','PXPFile','PXPFileSHA256','PXPWave','SourceWaveSHA256','SourceType','SourceScaleID','SourceVerified','SourceIdentityVerified','HistoricalTransformationReproduced','DerivedTransformationVerified','SourceDecision','CalibrationExpression','HistoryEvent','HistoricalTransformationState','ReconstructionStatus','SourceSelectionReason','SourceVerificationScope','SourceRenameEvidence','InputNames','InputOrigins','PhysicalCalibrationValidated','PhysicalAdmission','CalibrationValid','RawAcquisitionFile','PhysicalValidationUncertainty','ReusedR7FeatureFile','ReusedR7FeatureFileSHA256','ReusedR7RowSHA256']
 ledger=allfeatures.reindex(columns=ledgerfields)
 extras=[x for x in r7ledger if x not in ledger and x not in IDENT and not x.endswith('_Eligible')]
 ledger=ledger.merge(r7ledger[IDENT+extras],on=IDENT,how='left',validate='one_to_one')
 wide=pd.concat([EH,EV]).pivot(index=IDENT,columns='Metric',values='Eligible').rename(columns=lambda x:x+'_Eligible').reset_index()
 ledger=ledger.merge(wide,on=IDENT,how='left',validate='one_to_one');ledger['RunID']=out.parent.name;ledger.to_csv(out/'source_decision_ledger.csv',index=False)
 pd.DataFrame(replay).to_csv(out/'per_wave_reconstruction.csv',index=False);pd.DataFrame(candidates).to_csv(out/'wave_candidates.csv',index=False);pd.DataFrame(inputs).to_csv(out/'input_sha256.csv',index=False)
 slots=[]
 for row in manifest.to_dict('records'):
  for region in policy.loc[row['AnimalID'],'ExpectedRegions'].split(';'):
   for pid in PRIMARY:
    for dom,d,e in [('HistoricalAppliedK',H,EH),('VoltagePXP',V,EV)]:
     g=d[d.AnimalID.eq(row['AnimalID'])&d.Region.eq(region)&d.ProtocolID.eq(pid)]
     ee=e[e.AnimalID.eq(row['AnimalID'])&e.Region.eq(region)&e.ProtocolID.eq(pid)]
     for metric in sorted(e.Metric.unique()):
      q=ee[ee.Metric.eq(metric)];n=int(q.Eligible.fillna(False).sum())
      slots.append(dict(Condition=row['Condition'],ZT=row['ZT'],DateCode=row['DateCode'],AnimalID=row['AnimalID'],Region=region,ProtocolID=pid,Domain=dom,Metric=metric,NObservedTrials=len(g),NEligibleTrials=n,Estimable=n>=1,MissingReason='' if n else 'NO_SOURCE_WAVE' if not len(g) else ';'.join(sorted(set(q.loc[~q.Eligible.fillna(False),'Reason'].dropna()))) or 'NO_SUPPORTED_METRIC',Value=np.nan if n==0 else 'SEE_ANIMAL_PROTOCOL_AGGREGATION'))
 pd.DataFrame(slots).to_csv(out/'expected_protocol_metric_slots.csv',index=False)
 slotdf=pd.DataFrame(slots)
 design=slotdf.groupby(['Condition','ZT','DateCode','AnimalID','Region','ProtocolID','Domain'],dropna=False).agg(NObservedTrials=('NObservedTrials','first'),MetricsWithAnyEligibleTrial=('Estimable','sum'),MetricsEvaluated=('Metric','size')).reset_index();assert len(design)==704;design.to_csv(out/'expected_protocol_slots.csv',index=False)
 trialslots=[]
 for row in design.to_dict('records'):
  d=H if row['Domain']=='HistoricalAppliedK' else V
  for repeat in (1,2):
   match=d[d.AnimalID.eq(row['AnimalID'])&d.Region.eq(row['Region'])&d.ProtocolID.eq(row['ProtocolID'])&d.Repeat.eq(repeat)]
   trialslots.append({k:row[k] for k in ['Condition','ZT','DateCode','AnimalID','Region','ProtocolID','Domain']}|dict(Repeat=repeat,SourceWaveObserved=len(match)==1,MissingReason='' if len(match)==1 else 'NO_UNAMBIGUOUS_SELECTED_SOURCE_WAVE',Value=np.nan if len(match)==0 else 'SEE_PER_TRIAL_FEATURES'))
 assert len(trialslots)==1408;pd.DataFrame(trialslots).to_csv(out/'expected_trial_slots.csv',index=False)
 summary=dict(Animals=45,AnimalRegions=88,PotentialProtocolsPerDomain=352,PrimaryProtocols=list(PRIMARY),VoltageTrialRows=len(V),HistoricalTrialRows=len(H),R7RowsReusedPerDomain=200,NewHistoricalReproduced=int(nh.HistoricalTransformationReproduced.sum()),NewHistoricalIdentityCorrect=int(nh.SourceIdentityVerified.sum()),PXPParseErrors=errors,PhysicalCalibrationAdmitted=False,ExistingR7FeaturesAndEligibilityRecomputed=False,CalibrationTolerance=dict(rtol=3e-6,atol=3e-6),AnalysisFilterUnchanged=True)
 (out/'STATUS.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2))

if __name__=='__main__':main()
