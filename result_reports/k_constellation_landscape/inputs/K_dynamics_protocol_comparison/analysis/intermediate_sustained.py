"""Bounded 600-s uninterrupted-input check at the middle exchange value.
The 600-s horizon is a model persistence diagnostic, not the experimental train.
"""
from model_adapter import *
from metrics import dynamical_summary
import json
O=R/'outputs';P=O/'intermediate_sustained_600s';P.mkdir(exist_ok=True)
rows=[]
for mid in ['D1','D2','D3','V1']:
 for tau in [np.inf,300.,7200.]:
  d,m=run_protocol(mid,25.,.1,tau,'sustained',horizon_ms=600000.,dt_ms=100.)
  r=dynamical_summary(d,m);name=f'{mid}_sustained600_eps0.1_tau{tau:g}';r['record_id']=name
  d.to_csv(P/(name+'.csv.gz'),index=False,compression={'method':'gzip','compresslevel':5});rows.append(r)
  print(name,'peak',r['peak_absolute_mM'],'time',r['t_peak_s'],'last',r['end_absolute_mM'],flush=True)
pd.DataFrame(rows).to_csv(O/'intermediate_sustained_600s.csv',index=False)
