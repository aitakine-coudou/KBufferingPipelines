from model_adapter import *
from metrics import waveform_metrics,crossing
from scipy.integrate import trapezoid
import json
O=R/'outputs';TR=O/'protocol_traces'
d=pd.read_csv(O/'protocol_comparison_metrics.csv')
checks=[];diffrows=[];effects=[];budgets=[]
# Compare completed short-epoch trajectories across model versions, one record per pair.
for _,x in d[d.kind!='no_load'].iterrows():
    q=pd.read_csv(TR/(x.record_id+'.csv.gz'))
    basename=f'{x.display_id}_no_load_B4.8_eps{x.eps_per_s:g}_tau{x.tau_s:g}'
    b=pd.read_csv(TR/(basename+'.csv.gz'))
    q['delta_no_load']=q.Ko-np.interp(q.t_ms,b.t_ms,b.Ko)
    a=waveform_metrics(q,series='delta_no_load',baseline=0.,on_s=x.on_ms/1000)
    effects.append(dict(record_id=x.record_id,display_id=x.display_id,kind=x.kind,
      bath_target_mM=x.bath_target_mM,eps_per_s=x.eps_per_s,tau_s=x.tau_s,
      baseline_drift_over_epoch_mM=float(b.Ko.iloc[-1]-np.interp(0,b.t_ms,b.Ko)),**a))
    if x.tau_s!=np.inf:
        cn=f'{x.display_id}_{x.kind}_B{x.bath_target_mM:g}_eps{x.eps_per_s:g}_tauinf'
        c=pd.read_csv(TR/(cn+'.csv.gz'))
        dt={z:float(np.max(np.abs(q[z]-np.interp(q.t_ms,c.t_ms,c[z])))) for z in ['Ko','V','Ka','gate']}
        win=(q.t_ms>=0)&(q.t_ms<=30000)
        diffrows.append(dict(record_id=x.record_id,display_id=x.display_id,kind=x.kind,
          bath_target_mM=x.bath_target_mM,eps_per_s=x.eps_per_s,tau_s=x.tau_s,
          max_Ko_difference_mM=dt['Ko'],max_V_difference_mV=dt['V'],max_Ka_difference_mM=dt['Ka'],
          max_gate_difference=dt['gate'],max_Ko_difference_during30s_mM=float(np.max(abs(q.loc[win,'Ko']-np.interp(q.loc[win,'t_ms'],c.t_ms,c.Ko))))))
    if x.kind=='pulse' and np.isfinite(x.decay75_s) and np.isfinite(x.decay25_s):
        ts=np.linspace(x.decay75_s,x.decay25_s,401)
        bath_washout=-trapezoid(np.interp(ts,q.t_s,q.source)*1000,ts)
        celluptake=trapezoid(np.interp(ts,q.t_s,q.beta*q.Jt)*1000,ts)
        kdrop=np.interp(ts[0],q.t_s,q.Ko)-np.interp(ts[-1],q.t_s,q.Ko)
        budgets.append(dict(record_id=x.record_id,display_id=x.display_id,bath_target_mM=x.bath_target_mM,
          eps_per_s=x.eps_per_s,tau_s=x.tau_s,recovery75_25_Kdrop_mM=kdrop,
          reservoir_removal_mM=bath_washout,local_uptake_mM=celluptake,
          reservoir_fraction=bath_washout/kdrop,local_fraction=celluptake/kdrop,
          quadrature_residual_mM=kdrop-bath_washout-celluptake))
    # Direct numerical balance identities from the stored series.
    checks.append(dict(record_id=x.record_id,
      ecs_identity_max_abs=float(np.max(np.abs(q.dKo-q.source+q.beta*q.Jt))),
      cell_identity_max_abs=float(np.max(np.abs(q.dX-q.Jt+q.Js))),
      physical_Ko_identity_max_abs=float(np.max(np.abs(q.Ko-(4.8-q.beta*q.X+q.Y))))))
pd.DataFrame(effects).to_csv(O/'matched_no_load_effect_metrics.csv',index=False)
pd.DataFrame(diffrows).to_csv(O/'cumulative_generic_differences.csv',index=False)
pd.DataFrame(budgets).to_csv(O/'post_off_flux_budgets.csv',index=False)
pd.DataFrame(checks).to_csv(O/'saved_balance_checks.csv',index=False)
# Main example and complete primary epoch inventory.
ex=d[(d.kind=='pulse')&(d.eps_per_s==.1)&(d.bath_target_mM==15)]
ex.to_csv(O/'main_30s_example.csv',index=False)
# Scope-aware recruitment check: do not pool baselines, versions or input shapes.
q=d[(d.kind=='pulse')&(d.tau_s==np.inf)]
r=q.groupby(['display_id','eps_per_s']).agg(max_gate30=('gate30','max'),max_T30=('T30_mM','max'),max_peak=('K_peak_mM','max')).reset_index()
r.to_csv(O/'30s_recruitment_coverage.csv',index=False)
# Exploratory model scaling: x is controlled input excess rate, not output amplitude.
# Baseline drift / nearly zero-amplitude cases remain marked, not treated as healthy references.
sc=[]
for (mid,eps,tau),g in d[d.kind.eq('pulse')&d.metric_status.eq('COMPLETE')&d.K_peak_mM.gt(.05)].groupby(['display_id','eps_per_s','tau_s']):
  if len(g)<3:continue
  load=eps*(g.bath_target_mM.to_numpy()-4.8)
  slope,intercept=np.polyfit(np.log(load),np.log(g.EF),1)
  beta,logkap=np.polyfit(np.log(g.RiseRate_mM_per_s),np.log(g.ClearanceRate_mM_per_s),1)
  sc.append(dict(display_id=mid,eps_per_s=eps,tau_s=tau,n_loads=len(g),
      absolute_logEF_vs_log_input_slope=abs(slope),signed_logEF_vs_log_input_slope=slope,
      clearance_vs_rise_exponent=beta,kappa=float(np.exp(logkap)),
      scope='descriptive selected-model input-grid sensitivity; no animal inference or healthy reference'))
pd.DataFrame(sc).to_csv(O/'model_scaling_descriptive.csv',index=False)
print('Postprocessed',len(effects),'stimulated records,',len(diffrows),'version contrasts; no new integrations')
