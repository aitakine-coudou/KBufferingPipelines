"""Bounded follow-up on the SAME four model cells; no intrinsic parameter edits.
Coordinates (V,X,Ko,T) are an exact rearrangement of the supplied RHS at fixed beta.
Primary purpose: separate supply and relaxation effects; not a physiological fit.
"""
from pathlib import Path
import sys,json,time,hashlib,importlib.metadata
import numpy as np,pandas as pd
from scipy.integrate import solve_ivp
from explore_equilibria import R,I,inv,raw,params,components,KA0,KO0
O=R/'outputs'

def comp(y,p):
 V,X,K,T=y;S=X-T;beta=p['wa']/p['wo'];Y=K-KO0+beta*X
 return components([V,T,S,Y],0,p)

def integrate(sid,B,eps,tau,horizon=36_000_000,method='LSODA',tight=False):
 p=params(sid,B,eps,tau)
 def fun(t,y):
  c=comp(y,p)
  return [c['dV'],c['dX'],c['dKo'],c['dT']]
 def ka_hi(t,y):return KA0+y[1]-400
 ka_hi.direction=1;ka_hi.terminal=True
 def ka_lo(t,y):return KA0+y[1]-50
 ka_lo.direction=-1;ka_lo.terminal=True
 def k_hi(t,y):return y[2]-30
 k_hi.direction=1;k_hi.terminal=True
 def k_lo(t,y):return y[2]-.5
 k_lo.direction=-1;k_lo.terminal=True
 def volt(t,y):return min(y[0]+150,50-y[0])
 volt.direction=-1;volt.terminal=True
 tt=np.unique(np.r_[0,np.geomspace(.001,horizon,2000),np.arange(0,min(horizon,180000)+1,100),horizon])
 start=time.monotonic()
 sol=solve_ivp(fun,(0,horizon),[-89.,0.,KO0,0.],method=method,t_eval=tt,rtol=1e-10 if tight else 1e-8,atol=1e-12 if tight else 1e-10,max_step=50000 if tight else 100000,events=[ka_hi,ka_lo,k_hi,k_lo,volt],dense_output=True)
 if not sol.success:raise RuntimeError(sol.message)
 y=sol.y.T;t=sol.t;names=['Ka_upper400','Ka_lower50','Ko_upper30','Ko_lower0.5','voltage_bounds']
 ev=[]
 for name,et,ey in zip(names,sol.t_events,sol.y_events):
  if len(et):ev.append((name,float(et[0]),ey[0]))
 if ev:
  name,te,ye=ev[0]
  if te>t[-1]:t=np.r_[t,te];y=np.vstack([y,ye])
 else:name='none'
 c=pd.DataFrame([comp(z,p) for z in y]);c.insert(0,'t_ms',t)
 beta=p['wa']/p['wo'];tail=c.iloc[-max(2,int(len(c)*.01)):]
 record={'B_mM':B,'eps_per_ms':eps,'tau_s':tau,'full_horizon':not ev,'t_end_ms':t[-1],'event':name,'Ko_peak_mM':float(c.Ko.max()),'Ko_end_mM':c.Ko.iloc[-1],'Ka_end_mM':c.Ka.iloc[-1],'gate_end':c.gate.iloc[-1],'Jt_end_mM_per_s':1000*c.Jt.iloc[-1],'Js_end_mM_per_s':1000*c.Js.iloc[-1],'supply_end_mM_per_s':1000*c.source.iloc[-1],'ECS_uptake_end_mM_per_s':1000*beta*c.Jt.iloc[-1],'dKo_end_mM_per_s':1000*c.dKo.iloc[-1],'dKa_end_mM_per_s':1000*c.dX.iloc[-1],'dT_end_mM_per_s':1000*c.dT.iloc[-1],'max_gate':c.gate.max(),'solver':method,'tight':tight,'nfev':sol.nfev,'elapsed_s':time.monotonic()-start}
 # Peak following t=0; based on saved times, no claim of exact extremum.
 ip=int(c.Ko.argmax());record['t_peak_ms']=float(t[ip]);record['peak_minus_end_mM']=record['Ko_peak_mM']-record['Ko_end_mM']
 for level,label in [(.5,'half'),(.75,'open')]:
  ix=np.flatnonzero(c.gate>=level);record[f'gate_{label}_first_ms']=float(t[ix[0]]) if len(ix) else np.nan
 return c,record

if __name__=='__main__':
 jobs=[]
 for _,m in inv.iterrows():
  # Matched old/new without any change to bath at 25 or membrane parameters.
  for tau in [np.inf,300,7200]:jobs.append((m,25.,.001,tau,900000,'high_load_same_epsilon'))
  # Candidate sustained-recovery domain, all requested bath concentrations.
  for B in [5.,10.,15.,20.,25.]:jobs.append((m,B,3e-6,7200,36000000,'weaker_exchange_long_memory'))
  # Same weak supply, to isolate lambda=0 from the generic model.
  for tau in [np.inf,300,1800]:jobs.append((m,25.,3e-6,tau,36000000,'weak_exchange_lambda_control'))
  # Intermediate exchange tests can display transient peaks and partial gate states.
  for tau in [300,7200]:jobs.append((m,25.,1e-5,tau,36000000,'intermediate_exchange'))
 rows=[];traces=[]
 for j,(m,B,ep,tau,end,group) in enumerate(jobs,1):
  c,d=integrate(m.sid,B,ep,tau,end)
  for k,v in {'sid':m.sid,'display_id':m.display_id,'phenotype':m.r,'group':group}.items():d[k]=v;c[k]=v
  for k,v in {'B_mM':B,'eps_per_ms':ep,'tau_s':tau}.items():c[k]=v
  rows.append(d);traces.append(c)
  print(j,len(jobs),m.display_id,group,B,ep,tau,'K=',round(d['Ko_end_mM'],6),'peak',round(d['Ko_peak_mM'],6),'chi',round(d['gate_end'],5),'event',d['event'],'s',round(d['elapsed_s'],2),flush=True)
  pd.DataFrame(rows).to_csv(O/'dynamic_checks.csv',index=False)
 pd.concat(traces,ignore_index=True).to_csv(O/'diagnostic_trajectories.csv.gz',index=False)
 print('DONE',len(rows),flush=True)
