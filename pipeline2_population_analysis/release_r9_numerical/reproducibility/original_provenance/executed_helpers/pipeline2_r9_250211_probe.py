from pathlib import Path
import sys,json,re
import numpy as np,pandas as pd
root=Path.cwd();b=root/'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE';s=root/'pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts';sys.path[:0]=[str(s),str(b/'src')]
from extract_population_r9 import read_source,sha,resolve_history_output
from verify_231003_acquisition_mapping import export_filter
from kbuffer_full.applied_calibration import Journal
from kbuffer_full.local_trace import PatchMasterFile
from kbuffer_full.protocols import parse_standard_wave_name
from kbuffer_full import pipeline as p
run=Path(Path('/tmp/pipeline2_r9_current').read_text().strip());out=run/'250211_prior_input_recovery_evidence';out.mkdir(exist_ok=False)
rows=[];inputs=[];details=[]
for cond,date in [('Epileptic','250211')]:
 folder=root/'Kabeer_data'/f'{cond} Experiment/ZT15/{date}';pxp=next(folder.glob('*.pxp'));waves,meta,objects,h,errors,collisions=read_source(pxp);j=Journal(h);j.use_inferred_smooth100_box7x10();j.observations={k.removeprefix('root:'):v for k,v in waves.items()};arrays={}
 for region in ['DH','VH']:
  dats=[f for f in folder.glob('*.dat') if ('DHC' if region=='DH' else 'VHC') in f.name]
  if len(dats)!=1:raise ValueError('DATnotunique')
  path=dats[0];inputs.append(dict(Path=str(path),SHA256=sha(path),Role='IDENTITY_MATCHED_DAT_VOLTAGE_ONLY',Animal=date))
  with PatchMasterFile(path) as dat:
   for i,n in enumerate(j.nodes):
    imported=n.meta.get('ImportName','');m=re.search(r'_(\d+)_(\d+)_(\d+)_(\d+)$',imported)
    if n.kind!='READ' or not m or not imported.startswith(region) or int(m[4])!=2:continue
    gi,count,sw,ch=map(int,m.groups());series=[x for x in dat[gi-1] if int(x.hd['SeSeriesCount'])==count]
    if len(series)!=1:continue
    tr=series[0][sw-1][ch-1]
    if tr.value_unit()!='V' or not np.isclose(tr.hd['TrXInterval'],.01):raise ValueError('DATunits/Fsconflict')
    raw=tr.values();value=export_filter(raw).astype(np.float32);j.seed(i,value,'READ_DAT_FIXED_G9_UNITY_GAIN:'+str(path)+':'+imported)
    details.append(dict(Animal=date,NodeID=i,ImportName=imported,Path=str(path),SeriesCount=count,Label=str(series[0].hd['SeLabel']),Group=gi,Sweep=sw,Trace=ch,ADC=tr.hd['TrAdcChannel'],Gain=1,Filter='R6_FIXED_G9_NO_FIT'))
   if date=='240404' and region=='VH':
    # These two final PXP waves have no import in the history. Test the
    # acquisition's explicitly labeled10Hz30series; labels and notebook are
    # recorded separately, no waveform fitted gain/offset.
    for series in dat[0]:
     count=int(series.hd['SeSeriesCount'])
     if count not in (8,14):continue
     tr=series[0][1];rep=1 if count==8 else 2;raw=tr.values();value=export_filter(raw).astype(np.float32).astype(float);arrays[f'VH_10Hz30_{rep}_DAT_G9']=value
     for full,a in waves.items():
      key=parse_standard_wave_name(full.split(':')[-1])
      if key is None or key.domain!='VoltagePXP' or (key.region,key.protocol_id,key.repeat)!=('VH','10Hz_30s',rep) or a.shape!=value.shape:continue
      e=value-a;rows.append(dict(Animal=date,Wave=full,Role='MISSING_IMPORT_IDENTITY_CHECK',SeriesCount=count,SeriesLabel=str(series.hd['SeLabel']),MaxError=float(np.max(abs(e))),RMSE=float(np.sqrt(np.mean(e*e))),MeanError=float(e.mean()),WithinR6Tolerance=bool(np.allclose(value,a,rtol=3e-6,atol=3e-6))))
 j.solve()
 for full,a in waves.items():
  key=parse_standard_wave_name(full.split(':')[-1])
  if key is None:continue
  resolved,crosswalk=resolve_history_output(full,j);n=j.nodes[j.symbols[resolved]] if resolved else None;pred=n.value if n else None
  if pred is None or pred.shape!=a.shape:continue
  e=pred-a;rows.append(dict(Animal=date,Wave=full,Role='CALIBRATION_REPLAY' if key.domain=='ExactHistoricalK' else 'VOLTAGE_HELD_OUT_FIXED_G9_CHECK',MaxError=float(np.max(abs(e))),RMSE=float(np.sqrt(np.mean(e*e))),MeanError=float(e.mean()),WithinR6Tolerance=bool(np.allclose(pred,a,rtol=3e-6,atol=3e-6))))
  arrays[full+'__candidate']=pred;arrays[full+'__stored']=a
 np.savez_compressed(out/(date+'_fixed_G9_replays.npz'),**arrays)
 if date=='250211':
  result=j.reconstruct('K_VH_10Hz10s_1');cal=result['CalibrationEvents'][-1];node=j.nodes[cal['NodeID']].parents[0];v=j.nodes[node].value
  if v is not None:np.savez_compressed(out/'250211_genuine_VH10Hz10_r1_at_assignment.npz',voltage=v,historical=result['Values'],time=np.arange(len(v))/100.)
 notes='\n'.join(p._read_docx_text(f) for f in folder.glob('Notebook*.docx'));(out/(date+'_notebook.txt')).write_text(notes)
 for f in folder.glob('Notebook*.docx'):inputs.append(dict(Path=str(f),SHA256=sha(f),Role='NOTEBOOK',Animal=date))
 print(date,pd.DataFrame(rows)[lambda x:x.Animal.eq(date)].groupby('Role').agg(N=('Wave','size'),Pass=('WithinR6Tolerance','sum'),Max=('MaxError','max')).to_string(),flush=True)
pd.DataFrame(rows).to_csv(out/'DAT_PXP_fixed_export_checks.csv',index=False);pd.DataFrame(details).to_csv(out/'DAT_import_identity.csv',index=False);pd.DataFrame(inputs).to_csv(out/'input_sha256.csv',index=False)
