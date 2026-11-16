"""Verify saved stationary-flow examples and quantify recruitment prerequisites.
No sweep is claimed exhaustive; no phase boundary is inferred from one inequality.
"""
from model_adapter import *
import json
O=R/'outputs';A=R/'previous_audit/K_Recovery_Balance_Diagnostic'
base=pd.read_csv(A/'outputs/verified_flow_equilibria.csv')
rows=[]
for _,row in base.iterrows():
 p=parameters(row.display_id,eps_per_s=row.eps_per_ms*1000,tau_s=row.tau_s)
 y=np.array([row.V_mV,row.X_mM,row.Ko_mM,row.T_mM])
 f=lambda x:np.asarray(derivative(0,x,p,lambda t:row.B_mM))
 J=jacobian(f,y);ev=np.linalg.eigvals(J);ep=np.linalg.eigvals(J[:3,:3]);c=component(y,p,row.B_mM)
 rec=dict(display_id=row.display_id,Ko_mM=c['Ko'],Ka_mM=c['Ka'],gate=c['gate'],
   gate_derivative=c['gate_deriv'],rhs_residual=np.linalg.norm(f(y)),
   full_max_real_eig_per_s=float(max(ev.real)*1000),
   physical_frozen_gate_max_real_eig_per_s=float(max(ep.real)*1000),
   physical_frozen_gate_slow_time_s=float(-1/(max(ep.real)*1000)) if max(ep.real)<0 else np.nan,
   memory_time_s=row.tau_s,description='physical block is exact only at zero gate derivative; otherwise frozen-gate diagnostic')
 for j,x in enumerate(sorted(ev,key=lambda x:x.real)):
  rec[f'full_eigen_{j}_real_per_s']=float(x.real*1000);rec[f'full_eigen_{j}_imag_per_s']=float(x.imag*1000)
 rows.append(rec)
pd.DataFrame(rows).to_csv(O/'stationary_physical_timescales.csv',index=False)
# Memory gate loading needed; dynamic values are added by later postprocessor.
rows=[]
for mid in ['D1','D2','D3','V1']:
 p=parameters(mid);a=p['zth']+np.log(3)/p['zs'];
 rows.append(dict(display_id=mid,T_half_mM=p['zth'],T_75_mM=a,
                  local_conversion_per_current=p['gt']*SIGMA/(p['wa']*F),
                  spatial_conversion=p['gs']*SIGMA/(p['wa']*F),beta=p['wa']/p['wo'],
                  # Conservative raw-initial no-prep bound before irreversible K lower screening.
                  cumulative_T_upper_30s_weak25_from_original_initial_mM=(.003*(25-.5)*30+4.8-.5)/(p['wa']/p['wo'])))
pd.DataFrame(rows).to_csv(O/'recruitment_prerequisites.csv',index=False)
print(pd.DataFrame(rows).to_string(index=False));print(pd.DataFrame(base)[['display_id','Ko_mM']])
