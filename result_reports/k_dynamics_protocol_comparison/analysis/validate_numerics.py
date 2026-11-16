from model_adapter import *
from metrics import dynamical_summary
from dataclasses import replace
from scipy.integrate import quad
import json
O=R/'outputs';TR=O/'protocol_traces';records=[]
# Primary illustrative traces: independent implicit method plus tighter time sampling.
for mid in ['D1','D2','D3','V1']:
 for tau in [np.inf,7200.]:
  name=f'{mid}_pulse_B15_eps0.1_tau{tau:g}'
  orig=pd.read_csv(TR/(name+'.csv.gz'))
  new,meta=run_protocol(mid,15,.1,tau,'pulse',method='Radau',tight=True,dt_ms=20.)
  dif=float(np.max(np.abs(orig.Ko-np.interp(orig.t_ms,new.t_ms,new.Ko))))
  met=dynamical_summary(new,meta)
  old=json.loads((TR/(name+'.json')).read_text())
  records.append(dict(test='Radau_tighter_sampling',record_id=name,max_Ko_difference_mM=dif,
       rise_interval_difference_s=met['RiseTime_25_75_s']-old['RiseTime_25_75_s'],
       decay_interval_difference_s=met['DecayTime_75_25_s']-old['DecayTime_75_25_s']))
  print(records[-1],flush=True)
# Raw G-coordinate replay is the original cumulative model, not another new RHS.
for mid in ['D1','D2','D3','V1']:
 p=parameters(mid,eps_per_s=.1,tau_s=np.inf)
 p['options']=replace(p['options'],coordinates='G')
 y=np.array([-89.,0.,0.,0.]);allT=[];allY=[]
 for lo,hi,B in [(-20000.,0.,4.8),(0.,30000.,15.),(30000.,180000.,4.8)]:
  p['options']=replace(p['options'],constant_bath_mM=B)
  tt=np.arange(lo,hi+50,100.)
  sol=solve_ivp(lambda t,y:rhs(t,y,p),(lo,hi),y,method='LSODA',t_eval=tt,rtol=1e-10,atol=1e-12,max_step=100.)
  assert sol.success
  allT.extend(sol.t.tolist());allY.extend(sol.y.T.tolist());y=sol.y[:,-1]
 b=p['wa']/p['wo'];z=np.array(allY);tt=np.array(allT);ko=4.8-b*z[:,1]+z[:,3]
 q=pd.DataFrame({'t_ms':tt,'Ko':ko}).drop_duplicates('t_ms',keep='last')
 name=f'{mid}_pulse_B15_eps0.1_tauinf';orig=pd.read_csv(TR/(name+'.csv.gz'))
 records.append(dict(test='literal_original_G_coordinates',record_id=name,
      max_Ko_difference_mM=float(np.max(abs(orig.Ko-np.interp(orig.t_ms,q.t_ms,q.Ko))))))
 print(records[-1],flush=True)
# Algebraic coordinate and explicitly sourced-input equivalence at generic test states.
for mid in ['D1','D2','D3','V1']:
 for tau in [np.inf,300.,7200.]:
  p=parameters(mid,.1,tau);y=np.array([-80.,3.,7.,20.]);beta=p['wa']/p['wo'];V,X,K,T=y
  Y=K-4.8+beta*X;S=X-T;B=15.
  p['options']=replace(p['options'],constant_bath_mM=B)
  f0=rhs(0.,[V,T,S,Y],p);fp=np.array([f0[0],f0[1]+f0[2],f0[3]-beta*(f0[1]+f0[2]),f0[1]])
  f1=np.array(derivative(0,y,p,lambda t:B))
  records.append(dict(test='physical_coordinate_RHS',record_id=f'{mid}_{tau}',max_RHS_error=float(max(abs(f0))) if False else float(max(abs(fp-f1)))))
  c=component(y,p,B)
  # units per native millisecond, then multiplied only in exported flux columns
  q=p['eps']*(B-4.8);expr=q-p['eps']*(K-4.8)-beta*c['Jt']
  records.append(dict(test='bath_equals_explicit_source_plus_baseline_exchange',record_id=f'{mid}_{tau}',max_RHS_error=abs(expr-c['dKo'])))
# Same integrated excess input for the three 30s envelopes.
A=.1*(10-4.8);D=30.;tau=10.;normal=D/(tau*(-np.expm1(-D/tau)))
for typ,fun in [('rect',lambda t:A),('front',lambda t:A*normal*np.exp(-t/tau)),('back',lambda t:A*normal*np.exp(-(D-t)/tau))]:
 dose=quad(fun,0,D,epsabs=1e-12,epsrel=1e-12)[0]
 records.append(dict(test='equal_prescribed_excess_dose',record_id=typ,dose_mM=dose,dose_error_mM=abs(dose-A*D)))
pd.DataFrame(records).to_csv(O/'new_numerical_checks.csv',index=False)
print('DONE',len(records),flush=True)
