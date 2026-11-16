from run_checks import *
from scalar_equilibrium import scalar_roots
from astrodeg.model import rhs, jacobian,F,SIGMA
D=pd.read_csv(O/'dynamic_checks.csv');tr=pd.read_csv(O/'diagnostic_trajectories.csv.gz')
checks=[];main=[];roots=[];lower=[]
for _,m in inv.iterrows():
 p=params(m.sid,25,3e-6,7200);beta=p['wa']/p['wo']
 cand=scalar_roots(p)
 st=[r for r in cand if max(r[2].real)<0 and 50<r[0]['Ka']<400]
 if len(st)!=1:raise RuntimeError((m.display_id,'expected one stable physical comparison root',len(st)))
 c,y,e=st[0]
 T75=p['zth']+np.log(3)/p['zs'];tau75=max(0,T75-c['X'])/(1000*c['Jt'])
 roots.append({'display_id':m.display_id,'phenotype':m.r,'B_mM':25,'eps_per_ms':3e-6,'tau_s':7200,'V_mV':c['V'],'Ka_mM':c['Ka'],'Ko_mM':c['Ko'],'X_mM':c['X'],'T_mM':c['T'],'S_mM':c['S'],'gate':c['gate'],'Jt_mM_per_s':1000*c['Jt'],'Js_mM_per_s':1000*c['Js'],'bath_supply_mM_per_s':1000*c['source'],'ECS_uptake_mM_per_s':1000*beta*c['Jt'],'full_rhs_residual':np.linalg.norm(rhs(0,y,p)),'max_real_eigenvalue_per_ms':max(e.real),'required_tau_for_chi_ge_0p75_s':tau75})
 G=.04*p['Pkgap']*F*KA0;va=(G*p['Vs']+p['gl']*p['Vl'])/(G+p['gl']);kA=KA0*np.exp(va/25.7)
 lower.append({'display_id':m.display_id,'Vs_mV':p['Vs'],'Vl_mV':p['Vl'],'zero_loading_network_conductance':G,'leak_conductance':p['gl'],'V_A_mV':va,'positive_flow_lower_bound_Ko_mM':kA})
 # Matched primary examples at B=25; exact endpoint against independent root.
 base=tr[(tr.display_id==m.display_id)&(tr.group=='weaker_exchange_long_memory')&(tr.B_mM==25)].copy()
 record=D[(D.display_id==m.display_id)&D.group.eq('weaker_exchange_long_memory')&D.B_mM.eq(25)].iloc[0].to_dict();record['root_Ko_mM']=c['Ko'];record['endpoint_minus_root_mM']=record['Ko_end_mM']-c['Ko'];main.append(record)
 for method,tight in ([('LSODA',True)] if m.display_id=='V1' else [('LSODA',True),('Radau',True)]):
  test,d=integrate(m.sid,25,3e-6,7200,36_000_000,method,tight)
  assert np.allclose(base.t_ms,test.t_ms)
  checks.append({'display_id':m.display_id,'test':method+'_tighter_vs_primary','max_abs_Ko_mM':float(np.max(np.abs(base.Ko.to_numpy()-test.Ko.to_numpy()))),'max_abs_Ka_mM':float(np.max(np.abs(base.Ka.to_numpy()-test.Ka.to_numpy()))),'max_abs_gate':float(np.max(np.abs(base.gate.to_numpy()-test.gate.to_numpy())))})
  print('validation',m.display_id,method,checks[-1],flush=True)
 # Compare original and rearranged vector fields algebraically on sampled actual trajectory.
 transform=np.array([[1,0,0,0],[0,1,1,0],[0,-beta,-beta,1],[0,1,0,0]])
 errors=[]
 for _,q in base.iloc[::max(1,len(base)//100)].iterrows():
  original=np.array([q['V'],q['T'],q['S'],q['Y']]);out=rhs(0,original,p);target=np.array([q.dV,q.dX,q.dKo,q.dT]);errors.append(np.max(np.abs(transform@out-target)))
 checks.append({'display_id':m.display_id,'test':'exact_physical_coordinate_RHS','max_abs_RHS_error':max(errors)})
 # At original high supply, lambda=0 and lambda=1/300: matched-time trajectory check.
 a=tr[(tr.display_id==m.display_id)&tr.group.eq('high_load_same_epsilon')&np.isinf(tr.tau_s)]
 b=tr[(tr.display_id==m.display_id)&tr.group.eq('high_load_same_epsilon')&tr.tau_s.eq(300)]
 cmp=b[b.t_ms<=a.t_ms.max()];ka=np.interp(cmp.t_ms,a.t_ms,a.Ko)
 checks.append({'display_id':m.display_id,'test':'cumulative_vs_generic_original_high_supply','max_abs_Ko_mM':float(np.max(np.abs(cmp.Ko-ka)))})
pd.DataFrame(main).to_csv(O/'recovery_example_summary.csv',index=False)
pd.DataFrame(roots).to_csv(O/'verified_flow_equilibria.csv',index=False)
pd.DataFrame(lower).to_csv(O/'positive_throughflow_K_lower_bounds.csv',index=False)
pd.DataFrame(checks).to_csv(O/'validation_checks.csv',index=False)
print('SUMMARY ROOTS\n',pd.DataFrame(roots).to_string(index=False))
print('CHECKS\n',pd.DataFrame(checks).to_string(index=False))
