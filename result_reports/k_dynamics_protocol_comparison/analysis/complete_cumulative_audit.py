"""Complete cumulative (lambda=0) comparison across all five sustained bath levels.
Uses the exact prior-audit driver, same initial state, horizon and model fields.
These hour-scale trajectories are a MECHANISTIC APPENDIX, not a 30-s experiment.
"""
from pathlib import Path
import sys, json, time
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[1]
A=ROOT/'previous_audit/K_Recovery_Balance_Diagnostic'
sys.path.insert(0,str(A/'analysis'))
from run_checks import integrate,inv
O=ROOT/'outputs';TR=O/'cumulative_long';TR.mkdir(exist_ok=True)
rows=[]
for _,m in inv.iterrows():
 for B in [5.,10.,15.,20.,25.]:
  name=f'{m.display_id}_cumulative_B{B:g}_weak'
  dest=TR/(name+'.csv.gz');met=TR/(name+'.json')
  if met.exists():r=json.loads(met.read_text())
  else:
   d,r=integrate(m.sid,B,3e-6,np.inf,36_000_000)
   r.update(display_id=m.display_id,sid=m.sid,phenotype=m.r)
   d.to_csv(dest,index=False,compression={'method':'gzip','compresslevel':5})
   met.write_text(json.dumps(r,indent=2,allow_nan=True))
  rows.append(r)
  print(name,'peak',r['Ko_peak_mM'],'end',r['Ko_end_mM'],'gate',r['gate_end'],'event',r['event'],flush=True)
pd.DataFrame(rows).to_csv(O/'cumulative_sustained_all_loads.csv',index=False)
old=pd.read_csv(A/'outputs/dynamic_checks.csv')
gen=old[(old.group=='weaker_exchange_long_memory')&(old.tau_s==7200)].copy()
joined=pd.DataFrame(rows).merge(gen,on=['display_id','B_mM'],suffixes=('_cum','_gen7200'),validate='one_to_one')
joined.to_csv(O/'sustained_cumulative_generic_all_loads.csv',index=False)
print('DONE',len(rows),flush=True)
