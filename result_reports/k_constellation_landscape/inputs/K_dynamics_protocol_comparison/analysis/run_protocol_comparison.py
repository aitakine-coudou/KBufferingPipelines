from model_adapter import *
from metrics import dynamical_summary,waveform_metrics
import json,time,hashlib
O=R/'outputs';TR=O/'protocol_traces';TR.mkdir(exist_ok=True)
protocol={'inference':'timing-matched model INPUT SENSITIVITY; no tissue concentration fit',
  'experimental_anchor':'Kiani et al. Glia 2026, Methods 2.3: selected 10 Hz, 30 s train',
  'not_available':'Complete Kabeer train-duration catalogue and raw calibrated recordings are not in the handoff.',
  'prep_s':20,'on_s':30,'post_s':150,'baseline_reservoir_mM':4.8,
  'bath_grid_mM':[5,10,15,20,25],'exchange_grid_per_s':[1,.1,.03,.003],
  'formulations':{'cumulative':{'lambda_per_s':0},'generic_300s':{'lambda_per_s':1/300},'generic_7200s':{'lambda_per_s':1/7200}},
  'native_time_unit':'ms','parameter_changes':'external source only plus named lambda; all intrinsic parameters frozen',
  'source_shapes':'rectangular default; equal-dose front/back loading are explicit 10 s envelope sensitivities, not observed neuronal flux',
  'record_dt_ms':100,'recording_interval_not_solver_step':True,
  'metric_note':'Exact scalar names from handoff; declared interpolation and fit conventions in metrics.py; not the missing original extractor.'}
(R/'PROTOCOL.json').write_text(json.dumps(protocol,indent=2))
alljobs=[]
for mid in ['D1','D2','D3','V1']:
 for ep in [1.,.1,.03,.003]:
  for tau in [np.inf,300.,7200.]:
   alljobs.append((mid,4.8,ep,tau,'no_load'))
   for B in [5.,10.,15.,20.,25.]:
    alljobs.append((mid,B,ep,tau,'pulse'))
    if ep in [1.,.003]:alljobs.append((mid,B,ep,tau,'sustained'))
 for tau in [np.inf,7200.]:
  for shape in ['frontloaded','backloaded']:alljobs.append((mid,10.,.1,tau,shape))
rows=[];errors=[];start=time.monotonic()
for idx,(mid,B,ep,tau,kind) in enumerate(alljobs,1):
 name=f'{mid}_{kind}_B{B:g}_eps{ep:g}_tau{tau:g}'
 dest=TR/(name+'.csv.gz');mp=TR/(name+'.json')
 try:
  if mp.exists() and dest.exists():rec=json.loads(mp.read_text())
  else:
   d,meta=run_protocol(mid,B,ep,tau,kind,dt_ms=100.)
   rec=dynamical_summary(d,meta);rec['record_id']=name
   keep=['t_ms','t_s','V','X','Ko','Ka','T','S','G','Y','IKir','IK','Igap','Ileak','gate','Jt','Js','source','beta','dKo','dX','dT','dY','Kbath','q_excess_mM_per_s']
   d[keep].to_csv(dest,index=False,compression={'method':'gzip','compresslevel':5})
   mp.write_text(json.dumps(rec,indent=2,allow_nan=True))
  rows.append(rec)
 except Exception as exc:
  errors.append(dict(record_id=name,error=repr(exc)));print('ERROR',name,repr(exc),flush=True)
 if idx%24==0:
  pd.DataFrame(rows).to_csv(O/'protocol_comparison_metrics.csv',index=False)
  print(idx,len(alljobs),'elapsed',round(time.monotonic()-start,1),'s',flush=True)
pd.DataFrame(rows).to_csv(O/'protocol_comparison_metrics.csv',index=False)
(O/'simulation_errors.json').write_text(json.dumps(errors,indent=2))
print('COMPLETE',len(rows),'errors',len(errors),'s',time.monotonic()-start,flush=True)
