"""Explicit prescribed K-release pulse with a SEPARATE basal exchange term.
No neuronal population is simulated. q(t) is an uncalibrated input hypothesis.
Input addition is exactly algebraically equivalent to B_eff=4.8+q/epsilon,
NOT a claim that the physical bath is raised to that equivalent value.
"""
from model_adapter import *
from metrics import dynamical_summary
import json
O=R/'outputs';TR=O/'source_pulse_traces';TR.mkdir(exist_ok=True)

def run_source(mid,rate=.52,eps=.003,tau=np.inf):
 p=parameters(mid,eps,tau);times=np.arange(-20000,180000+50,100.)
 pre,ev=solve_segment(p,[-89.,0.,4.8,0.],-20000,0.,lambda t:4.8,times[times<=0])
 y=pre.y[:,-1];segs=[(pre,0.)]
 for lo,hi,qq in [(0.,30000.,rate),(30000.,180000.,0.)]:
  def fun(t,y,qq=qq):
   f=np.array(derivative(t,y,p,lambda t:4.8));f[2]+=qq/1000.;return f
  tt=times[(times>=lo)&(times<=hi)]
  sol=solve_ivp(fun,(lo,hi),y,method='LSODA',t_eval=tt,rtol=1e-8,atol=1e-10,max_step=250.,events=events())
  assert sol.success
  if sol.status==1:raise RuntimeError('Source pulse hit screening event')
  segs.append((sol,qq));y=sol.y[:,-1]
 rows=[]
 for sol,qq in segs:
  for t,y in zip(sol.t,sol.y.T):
   c=component(y,p,4.8);c['source']+=qq/1000;c['dKo']+=qq/1000;c['dY']+=qq/1000
   c['q_excess_mM_per_s']=qq;c['t_ms']=t;c['t_s']=t/1000
   rows.append(c)
 d=pd.DataFrame(rows).drop_duplicates('t_ms',keep='last').reset_index(drop=True)
 name=f'{mid}_source_q{rate:g}_eps{eps:g}_tau{tau:g}'
 meta=dict(record_id=name,display_id=mid,sid=SID[mid],phenotype=INVENTORY.set_index('display_id').loc[mid,'r'],
   kind='prescribed_K_release_30s',q_on_mM_per_s=rate,prescribed_dose_mM=rate*30,
   eps_per_s=eps,tau_s=tau,on_ms=30000.,prep_ms=20000.,end_ms=180000.,requested_end_ms=180000.,
   event='none',source_inference='uncalibrated rectangular mean-release hypothesis',nfev=sum(sol.nfev for sol,_ in segs),solver='LSODA')
 return d,dynamical_summary(d,meta)
if __name__=='__main__':
 rows=[]
 for mid in ['D1','D2','D3','V1']:
  for eps in [.003,.1]:
   for tau in [np.inf,7200.]:
    for q in [.26,.52,1.02]:
     name=f'{mid}_source_q{q:g}_eps{eps:g}_tau{tau:g}'
     d,m=run_source(mid,q,eps,tau);d.to_csv(TR/(name+'.csv.gz'),index=False,compression={'method':'gzip','compresslevel':5})
     (TR/(name+'.json')).write_text(json.dumps(m,indent=2,allow_nan=True));rows.append(m)
     print(name,m['metric_status'],'EF',m['EF'],flush=True)
 pd.DataFrame(rows).to_csv(O/'prescribed_source_metrics.csv',index=False)
 print('DONE',len(rows),flush=True)
