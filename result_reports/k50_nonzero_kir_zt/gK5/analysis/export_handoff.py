"""Export a readable per-model dashboard. No integrations or new acceptance rules."""
from pathlib import Path
import numpy as np,pandas as pd
R=Path(__file__).resolve().parents[1];O=R/'outputs'
coord=pd.read_csv(R/'inputs/model_coordinates.csv').set_index('display_id')
d=pd.read_csv(O/'analysis_features.csv');d=d[d.series.eq('main')&d.arm.eq('common')&d.formulation.eq('cumulative')]
s=pd.read_csv(O/'load_robustness_slopes.csv');s=s[s.arm.eq('common')&s.formulation.eq('cumulative')].set_index(['mid','condition'])
p=pd.read_csv(O/'paired_profile_displacement.csv');p=p[p.arm.eq('common')&p.formulation.eq('cumulative')]
ref=pd.read_csv(O/'model_reference_recovery.csv');ref=ref[ref.arm.eq('common')&ref.formulation.eq('cumulative')&ref.reference.eq('absolute_amplitude')]
v=pd.read_csv(O/'model_reference_vulnerability.csv');v=v[v.arm.eq('common')&v.formulation.eq('cumulative')&v.reference.eq('absolute_amplitude')&v.support.eq('within_support_only')]
rows=[]
for mid in coord.index:
 for q in ['CONTROL','MFA','MFA_BA']:
  g=d[d.mid.eq(mid)&d.condition.eq(q)].sort_values('load');h=g[g.load.eq(25)].iloc[0];sl=s.loc[(mid,q)]
  row={'model_id':mid,'original_configuration_id':coord.loc[mid,'sid'],'region':coord.loc[mid,'phenotype'],'condition':q,
   'arm':'common_30s_fixed_exchange_0p1_per_s','formulation':'cumulative','n_loads':len(g),'n_original_region':12 if coord.loc[mid,'phenotype']=='DH' else 8,
   'n_valid_EF':int(g.phi.notna().sum()),'EF_geometric_mean_over_valid_loads':float(np.exp(g.phi.mean())) if g.phi.notna().any() else np.nan,
   'signed_EF_log_amplitude_slope':sl.b_EF_peak,'absolute_EF_log_amplitude_slope':sl.abs_b_EF_peak,
   'signed_EF_log_input_slope':sl.b_EF_input,'absolute_EF_log_input_slope':sl.abs_b_EF_input,
   'high_load_peak_mM':h.absolute_peak,'high_load_t1e_s':h.t1e,'high_load_exposure_mM_s':h.AUC,'high_load_EF':h.EF,
   'high_load_endpoint_residual_mM':h.residual,'high_load_signed_local_recovery_fraction':h.recovery_local_fraction,
   'six_load_burden_distance_from_own_control':0. if q=='CONTROL' else float(p[p.mid.eq(mid)&p.condition.eq(q)&p.block.eq('burden')&p.domain.eq('six')].distance.iloc[0]),
   'high_five_recovery_distance_from_own_control':0. if q=='CONTROL' else float(p[p.mid.eq(mid)&p.condition.eq(q)&p.block.eq('recovery')&p.domain.eq('high5')].distance.iloc[0]),
   'experimental_reference_resilience':'NOT_CALCULATED_HEALTHY_REFERENCE_NOT_SUPPLIED'}
  z=ref[ref.mid.eq(mid)&ref.condition.eq(q)];supported=z[z.within_training_same_region_load_amplitude]
  row['model_reference_recovery_n_observed']=len(z);row['model_reference_recovery_n_in_support']=len(supported)
  row['mean_model_reference_residual_in_support']=float(supported.recovery_residual.mean()) if len(supported) else np.nan
  vv=v[v.mid.eq(mid)&v.condition.eq(q)];row['model_reference_vulnerability_in_support']=float(vv.vulnerability.iloc[0]) if len(vv) else np.nan
  rows.append(row)
pd.DataFrame(rows).to_csv(O/'Per_Model_Primary_Dashboard.csv',index=False)
print('Wrote60 model-condition records; identities and all missingness retained.')
