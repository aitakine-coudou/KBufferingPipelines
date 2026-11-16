"""Eight independent, tighter Radau replays of newly added configurations.
These are numerical checks; they do not modify primary trajectories or selection.
"""
from pathlib import Path
import sys,json
import numpy as np,pandas as pd
from concurrent.futures import ProcessPoolExecutor
R=Path(__file__).resolve().parents[1];sys.path.insert(0,str(R/'analysis'))
from run_landscape import M,read_trace,record_name
RAW=pd.read_csv(R/'outputs/landscape_raw_metrics.csv').set_index('record_id')
def check(job):
 mid,tau=job;name=record_name(mid,25.,.1,tau,'pulse');ref=read_trace(RAW.loc[name]);d,meta=M.run_protocol(mid,25.,.1,tau,'pulse',dt_ms=100.,method='Radau',tight=True)
 out={'record_id':name,'solver':'Radau','tighter_tolerances':True,'event':meta['event']}
 for f in ['Ko','Ka','V','gate']:
  out['max_'+f+'_difference']=float(np.max(abs(d[f]-np.interp(d.t_ms,ref.t_ms,ref[f]))))
 return out
if __name__=='__main__':
 jobs=[(m,t) for m in ['D4','D10','V6','V8'] for t in [np.inf,7200.]]
 with ProcessPoolExecutor(max_workers=4) as p:rows=list(p.map(check,jobs))
 d=pd.DataFrame(rows);d.to_csv(R/'outputs/independent_solver_checks.csv',index=False)
 print(d.to_string(index=False))
 assert d.event.eq('none').all()
 assert d.max_Ko_difference.max()<1e-4
