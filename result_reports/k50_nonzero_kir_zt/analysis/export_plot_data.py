"""Downsample saved model outputs for reporting; never integrate an ODE."""
from pathlib import Path
import numpy as np,pandas as pd
R=Path(__file__).resolve().parents[1];O=R/'outputs'
rows=[];grid=np.arange(-20,180.0001,.5)
for gk in [0,5]:
 root=R/f'gK{gk}';d=pd.read_csv(root/'outputs/raw_features.csv')
 d=d[(d.arm=='common')&(d.formulation=='cumulative')&(d.series=='main')&d.load.isin([10.,15.,25.])]
 for _,r in d.iterrows():
  with np.load(root/'trajectories'/(r.record_id+'.npz')) as z:
   a={k:np.interp(grid,z['t_s'],z[k]) for k in ['Ko','V','gate','IKir','IK','Jt','Js']}
   for ii,t in enumerate(grid):rows.append(dict(gk=gk,mid=r.mid,region=r.region,condition=r.condition,load=r.load,t_s=t,**{k:v[ii] for k,v in a.items()}))
pd.DataFrame(rows).to_csv(O/'pharmacology_plot_waveforms.csv.gz',index=False,compression='gzip')
# Matched ZT generic comparison: trajectory differences, not just feature drift.
d=pd.read_csv(O/'ZT_features.csv');d=d[(d.mapping=='dye_to_Pgap')&(d.series=='ZT')]
a=d[d.formulation=='cumulative'].set_index(['mid','gk','ZT','load']);b=d[d.formulation=='generic7200'].set_index(['mid','gk','ZT','load']);out=[]
for key,r in a.iterrows():
 s=b.loc[key]
 with np.load(R/r.trajectory_file) as x,np.load(R/s.trajectory_file) as y:
  err=float(np.max(np.abs(x['Ko']-y['Ko'])))
 out.append(dict(zip(['mid','gk','ZT','load'],key),max_Ko_difference_mM=err,t1e_difference_s=s.t1e-r.t1e,EF_difference=s.EF-r.EF))
pd.DataFrame(out).to_csv(O/'ZT_formulation_comparison.csv',index=False)
print('Reporting waveform rows',len(rows),'ZT coordinate/memory comparisons',len(out))

# Compact region medians for every available ZT viewer combination (all six loads).
zf=pd.read_csv(O/'ZT_features.csv');zf=zf[zf.series.eq('ZT') & zf.load.gt(0)]
med=[]
for key,h in zf.groupby(['gk','mapping','formulation','region','ZT','load']):
 ys=[]
 for _,row in h.iterrows():
  with np.load(R/row.trajectory_file) as z:ys.append(np.interp(grid,z['t_s'],z['Ko']))
 middle=np.median(np.array(ys),axis=0)
 for t,k in zip(grid,middle):med.append(dict(zip(['gk','mapping','formulation','region','ZT','load'],key),t_s=float(t),Ko=float(k)))
pd.DataFrame(med).to_csv(O/'ZT_waveform_medians.csv.gz',index=False,compression='gzip')
print('ZT viewer median rows',len(med))
