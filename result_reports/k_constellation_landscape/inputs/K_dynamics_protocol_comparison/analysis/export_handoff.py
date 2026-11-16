"""Export a dimensional model-waveform handoff, not experimental acceptance."""
from pathlib import Path
import pandas as pd,numpy as np
R=Path(__file__).resolve().parents[1];O=R/'outputs'
a=pd.read_csv(O/'protocol_comparison_metrics.csv');a=a[a.kind=='pulse'].copy()
b=pd.read_csv(O/'prescribed_source_metrics.csv')
d=pd.concat([a,b],ignore_index=True,sort=False)
rename={'K_peak_mM':'K_peak_mM_above_baseline','RiseTime_25_75_s':'RiseTime_25_75_s','DecayTime_75_25_s':'DecayTime_75_25_s'}
d=d.rename(columns=rename)
d['Condition']='CONTROL_intrinsic_model'
d['observation_domain']='model_concentration'
d['population_match_status']='NOT_EVALUATED_NO_POPULATION_TARGET_TABLES'
d['exact_experimental_extractor_status']='TO_VERIFY_NOT_PROVIDED'
d['healthy_reference_resilience']=np.nan;d['healthy_reference_vulnerability']=np.nan
cols=['record_id','sid','display_id','phenotype','Condition','kind','eps_per_s','tau_s','bath_target_mM','q_on_mM_per_s','on_ms',
 'baseline_mM','peak_absolute_mM','K_peak_mM_above_baseline','RiseTime_25_75_s','DecayTime_75_25_s','RiseRate_mM_per_s','ClearanceRate_mM_per_s','EF','t1e_from_peak_s','tau_logfit_75_25_s','tau_logfit_R2','AUC_positive_mM_s','AUC_signed_mM_s','undershoot_mM','metric_status','decay_starts_during_drive','gate30','observation_domain','population_match_status','exact_experimental_extractor_status','healthy_reference_resilience','healthy_reference_vulnerability']
d[[c for c in cols if c in d]].to_csv(O/'model_metric_handoff.csv',index=False)
print('Exported',len(d),'model-waveform rows; no biological significance or acceptance assigned.')
