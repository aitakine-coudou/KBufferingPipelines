"""ZT-associated static counterfactuals from author-deposited dye-coupling data.
No oscillator is fitted; no same-cell longitudinal experiment is implied.
Kir remains unchanged in the primary mapping. Positive passive-K sensitivity only.
"""
from pathlib import Path
import sys,json,hashlib,math,time,argparse,traceback
from concurrent.futures import ProcessPoolExecutor,as_completed
import numpy as np,pandas as pd
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(R/'gK5/analysis'))
import simulation as sim
T=R/'zt_trajectories';O=R/'outputs';T.mkdir(exist_ok=True)
SOURCE=pd.read_csv(R/'evidence/coupling_group_centers.csv')
RATIOS={(row.Region,int(row.Time)):float(row.ratio_to_ZT3) for _,row in SOURCE.iterrows()}
MAPS=['dye_to_Pgap','dye_to_alphaS','dye_to_Pgap_sqrt']
LOADS=sim.DESIGN['common_input']['bath_mM']
SIG=hashlib.sha256(Path(__file__).read_bytes()+(R/'evidence/Coupling.csv').read_bytes()+(R/'gK5/reference_code/astrodeg/model.py').read_bytes()).hexdigest()

def state_params(j):
 p=sim.params(j['mid'],j['formulation'],0.,1.)
 p['gk']=float(j['gk'])
 r=RATIOS[sim.REG[j['mid']],int(j['ZT'])]
 mapping=j['mapping'];fc=1.;fs=1.;fk=1.
 if mapping in ['dye_to_Pgap','protein_proxy_ZT15']:fc=r
 elif mapping=='dye_to_alphaS':fs=r
 elif mapping=='dye_to_Pgap_sqrt':fc=math.sqrt(r)
 elif mapping=='null':pass
 elif mapping=='Pkgap_half_only':fc=.5
 else:raise ValueError(mapping)
 if mapping=='protein_proxy_ZT15' and j['ZT']==15 and sim.REG[j['mid']]=='VH':fk=1.274
 p['Pkgap']*=fc;p['d']*=fc;p['gs']*=fs;p['gkir']*=fk
 assert p['gkir']>0 and p['gk']>=0
 return p,dict(dye_ratio=r,Pgap_factor=fc,alpha_s_factor=fs,Kir_factor=fk,
    gkir=p['gkir'],gk=p['gk'],Pkgap=p['Pkgap'],alpha1_over_alpha2=p['gt']/p['gs'],T50=p['zth'])

def jobs():
 out=[]
 for mid in sim.COORD.display_id:
  for gk in [0.,5.]:
   for mapping in MAPS:
    for zt in [3,8,15]:
     # Full cumulative; generic sensitivity for primary mapping only.
     forms=['cumulative','generic7200'] if mapping=='dye_to_Pgap' else ['cumulative']
     for form in forms:
      for load in [0.]+LOADS:
       out.append(dict(mid=mid,gk=gk,mapping=mapping,ZT=zt,formulation=form,load=load,prep_s=20.,series='ZT'))
   # Protein abundance to functional coefficient is explicitly hypothetical, end point only.
   for load in [0.]+LOADS:
    out.append(dict(mid=mid,gk=gk,mapping='protein_proxy_ZT15',ZT=15,formulation='cumulative',load=load,prep_s=20.,series='protein_sensitivity'))
    # Pure 50% coupling avoids extra alpha_s/gate changes in inherited MFA mapping.
    out.append(dict(mid=mid,gk=gk,mapping='Pkgap_half_only',ZT=3,formulation='cumulative',load=load,prep_s=20.,series='coupling_only'))
   # Preparation sensitivity, not asserted stationary equilibrium.
   for zt in [3,8,15]:
    for load in [0.,25.]:
     out.append(dict(mid=mid,gk=gk,mapping='dye_to_Pgap',ZT=zt,formulation='cumulative',load=load,prep_s=300.,series='long_preparation'))
 for j in out:j['record_id']=hashlib.sha256(json.dumps({**j,'signature':SIG},sort_keys=True).encode()).hexdigest()[:20]
 return out

def simulate(j,method='LSODA',tight=False,dt=100.):
 p,detail=state_params(j);eps=.1/1000.;B=sim.KO0 if j['load']==0 else float(j['load']);prep=j['prep_s']*1000.
 y=np.array([-89.,0.,sim.KO0,0.]);segs=[];nfev=0;event='none'
 for t0,t1,bath in [(-prep,0.,sim.KO0),(0.,30000.,B),(30000.,180000.,sim.KO0)]:
  sol,event=sim.integrate(p,y,t0,t1,bath,eps,dt=dt,method=method,tight=tight)
  segs.append((sol,bath));y=sol.y[:,-1];nfev+=sol.nfev
  if event!='none':break
 rows=[]
 for sol,bath in segs:
  for t,y in zip(sol.t,sol.y.T):
   c=sim.comp(y,p,bath,eps);c['t_s']=t/1000.;rows.append({k:c[k] for k in sim.KEEP})
 d=pd.DataFrame(rows).drop_duplicates('t_s',keep='last').sort_values('t_s').reset_index(drop=True)
 meta={**j,**detail,'sid':sim.SID[j['mid']],'region':sim.REG[j['mid']],'arm':'common',
  'condition':'ZT'+str(j['ZT']),'bath_mM':B,'eps_on_per_s':.1,'eps_baseline_per_s':.1,
  'source_product_mM_per_s':.1*B,'excess_source_mM_per_s':.1*(B-sim.KO0),
  'duration_s':30.,'horizon_s':180.,'actual_end_s':float(d.t_s.iloc[-1]),'event':event,'nfev':nfev,
  'solver':method,'tight':tight,'output_step_ms':dt,'signature':SIG}
 return d,meta

def execute(j):
 p=T/(j['record_id']+'.json');f=T/(j['record_id']+'.npz')
 try:
  if p.exists() and f.exists():return json.loads(p.read_text()),None
  d,m=simulate(j);r={**m,**sim.features(d,m),'trajectory_file':'zt_trajectories/'+f.name}
  np.savez_compressed(f,**{c:d[c].to_numpy() for c in d});p.write_text(json.dumps(r,indent=2));return r,None
 except Exception as e:return None,{**j,'error':repr(e),'traceback':traceback.format_exc()}

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--workers',type=int,default=4);ap.add_argument('--limit',type=int);a=ap.parse_args()
 jj=jobs();pd.DataFrame(jj).to_csv(O/'ZT_job_manifest.csv',index=False)
 if a.limit:jj=jj[:a.limit]
 print('ZT design records',len(jj),flush=True);start=time.monotonic();errors=[]
 with ProcessPoolExecutor(max_workers=a.workers) as pool:
  for i,f in enumerate(as_completed([pool.submit(execute,j) for j in jj]),1):
   r,e=f.result()
   if e:errors.append(e);print('ERROR',e,flush=True)
   if i%100==0:print(i,'elapsed_s',round(time.monotonic()-start,1),'errors',len(errors),flush=True)
 rows=[]
 for j in jobs():
  f=T/(j['record_id']+'.json')
  if f.exists():rows.append(json.loads(f.read_text()))
 pd.DataFrame(rows).to_csv(O/'ZT_features.csv',index=False)
 (O/'ZT_run_status.json').write_text(json.dumps({'design_records':len(jobs()),'records':len(rows),'errors':errors,'elapsed_s':time.monotonic()-start},indent=2))
 if errors:raise SystemExit(1)
if __name__=='__main__':main()
