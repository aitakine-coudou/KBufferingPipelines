"""Independent solver/coordinate replays; checkpoint every completed comparison.
An exhausted stringent check is recorded and retried in the literal cumulative
coordinates. The scientific production runs are never replaced by this script.
"""
from pathlib import Path
import sys,json,time,dataclasses
import numpy as np,pandas as pd
from scipy.integrate import solve_ivp
R=Path(__file__).resolve().parents[1];sys.path.insert(0,str(R/'gK5/analysis'))
import simulation as sim
import zt_experiment as zt
O=R/'outputs';DEST=O/'independent_numerical_checks.csv';ERR=O/'numerical_check_attempts.json'

def compare(d,m,path):
 with np.load(path) as z:
  k=np.interp(d.t_s,z['t_s'],z['Ko']);v=np.interp(d.t_s,z['t_s'],z['V'])
 return {'max_Ko_error_mM':float(np.max(np.abs(d.Ko-k))), 'max_voltage_error_mV':float(np.max(np.abs(d.V-v))),'event':m['event']}

def literal_G(p,e):
 p=dict(p);p['options']=dataclasses.replace(p['options'],coordinates='G')
 y=np.array([-89.,0.,0.,0.]);rows=[];nfev=0
 for a,b,B,eps in [(-e['prep'],0,sim.KO0,e['eps0']),(0,e['duration'],e['bath'],e['eps_on']),(e['duration'],e['horizon'],sim.KO0,e['eps0'])]:
  pp=dict(p);pp['eps']=eps;pp['options']=dataclasses.replace(pp['options'],constant_bath_mM=B)
  times=np.r_[np.arange(a,b,100.),b];calls=[0]
  def f(t,y):
   calls[0]+=1
   if calls[0]>350000:raise RuntimeError('Literal-G RHS check budget exceeded')
   return sim.rhs(t,y,pp)
  sol=solve_ivp(f,(a,b),y,method='Radau',rtol=1e-9,atol=1e-11,max_step=100.,t_eval=times)
  if not sol.success:raise RuntimeError(sol.message)
  nfev+=sol.nfev;y=sol.y[:,-1]
  for t,s in zip(sol.t,sol.y.T):
   c=sim.components(s,t,pp);rows.append(dict(t_s=t/1000,Ko=c['Ko'],V=c['V']))
 return pd.DataFrame(rows).drop_duplicates('t_s',keep='last'),{'event':'none','nfev':nfev}

def main():
 out=[];attempts=[]
 if DEST.exists():out=pd.read_csv(DEST).to_dict('records')
 if ERR.exists():attempts=json.loads(ERR.read_text())
 done={r['check_id'] for r in out}
 def record(cid,kind,mid,form,d,m,path):
  v=dict(check_id=cid,kind=kind,mid=mid,formulation=form,**compare(d,m,path));out.append(v)
  pd.DataFrame(out).to_csv(DEST,index=False);print(v,flush=True)
 for mid in ['D1','D3','V1','V8']:
  for form in ['cumulative','generic7200']:
   cid=f'pharma:{mid}:{form}'
   if cid in done:continue
   j=sim.job(mid,'common',form,25,'MFA_BA');d,m=sim.simulate(j,method='Radau',tight=True,dt=100.)
   record(cid,'Radau_rtol1e-10',mid,form,d,m,sim.ROOT/'trajectories'/(j['record_id']+'.npz'))
 for mid in ['D1','V1']:
  cid=f'literal:{mid}'
  if cid in done:continue
  j=sim.job(mid,'common','cumulative',25,'MFA');p,c,e=sim.experiment(j);d,m=literal_G(p,e)
  record(cid,'literal_G_Radau_rtol1e-9',mid,'cumulative',d,m,sim.ROOT/'trajectories'/(j['record_id']+'.npz'))
 zz=zt.jobs()
 for mid in ['D1','D3','V1','V8']:
  cid=f'ZT15:{mid}'
  if cid in done:continue
  j=next(j for j in zz if j['mid']==mid and j['gk']==5 and j['mapping']=='dye_to_Pgap' and j['ZT']==15 and j['load']==25 and j['prep_s']==20 and j['formulation']=='cumulative')
  kind='ZT15_Radau_rtol1e-10'
  try:d,m=zt.simulate(j,method='Radau',tight=True)
  except Exception as ex:
   attempts.append(dict(check_id=cid,attempt=kind,status='CHECK_RETRY',error=repr(ex)));ERR.write_text(json.dumps(attempts,indent=2))
   p,_=zt.state_params(j);e=dict(prep=20000.,duration=30000.,horizon=180000.,bath=25.,eps0=.0001,eps_on=.0001)
   d,m=literal_G(p,e);kind='ZT15_literal_G_Radau_rtol1e-9_after_retry'
  record(cid,kind,mid,'cumulative',d,m,zt.T/(j['record_id']+'.npz'))
 ERR.write_text(json.dumps(attempts,indent=2))
 print('COMPLETE',len(out),'settings; check retries',len(attempts),flush=True)
if __name__=='__main__':main()
