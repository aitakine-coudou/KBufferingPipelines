from pathlib import Path
import sys,json,hashlib
import numpy as np,pandas as pd
R=Path(__file__).resolve().parents[1];O=R/'outputs'
sys.path.insert(0,str(R/'analysis'))
from model_adapter import parameters,INVENTORY,RAW,SID
from metrics import waveform_metrics

def data():return pd.read_csv(O/'protocol_comparison_metrics.csv')

def test_source_files_preserved():
 for _,r in pd.read_csv(R/'SOURCE_MANIFEST.csv').iterrows():
  assert hashlib.sha256((R/r.path).read_bytes()).hexdigest()==r.sha256

def test_intrinsic_inventory():
 assert len(INVENTORY)==4
 assert INVENTORY.r.value_counts().to_dict()=={'DH':3,'VH':1}
 for mid in SID:
  a=parameters(mid,1,np.inf);b=parameters(mid,.003,7200)
  assert all(a[k]==b[k] for k in a if k not in ['eps','options'])

def test_protocols_and_counts():
 d=data();assert len(d)==424
 assert d.groupby('kind').size().to_dict()=={'backloaded':8,'frontloaded':8,'no_load':48,'pulse':240,'sustained':120}
 assert d.event.eq('none').all() and d.end_ms.eq(180000).all()
 assert set(d[d.kind!='no_load'].bath_target_mM)=={5,10,15,20,25}
 assert d.on_ms.eq(30000).all()
 assert json.loads((O/'simulation_errors.json').read_text())==[]

def test_explicit_source_runs():
 d=pd.read_csv(O/'prescribed_source_metrics.csv')
 assert len(d)==48 and d.event.eq('none').all()
 assert set(d.eps_per_s)=={.003,.1} and set(d.q_on_mM_per_s)=={.26,.52,1.02}
 assert np.allclose(d.prescribed_dose_mM,d.q_on_mM_per_s*30)

def test_all_cumulative_sustained_loads():
 d=pd.read_csv(O/'cumulative_sustained_all_loads.csv')
 assert len(d)==20 and np.isinf(d.tau_s).all() and d.full_horizon.all()
 j=pd.read_csv(O/'sustained_cumulative_generic_all_loads.csv')
 assert max(abs(j.Ko_end_mM_cum-j.Ko_end_mM_gen7200))<1e-5

def test_30s_does_not_create_D1_D3_recruitment():
 d=data();d=d[(d.kind=='pulse')&d.display_id.isin(['D1','D3'])]
 assert d.gate30.max()<1e-8
 # One distinct DH model does recruit at the intermediate 25-mM pulse.
 z=data();z=z[(z.kind=='pulse')&(z.display_id=='D2')&(z.bath_target_mM==25)&(z.eps_per_s==.1)&np.isinf(z.tau_s)].iloc[0]
 assert 25<z.gate_half_first_s<27 and z.gate30>.99

def test_generic_short_epoch_difference():
 d=pd.read_csv(O/'cumulative_generic_differences.csv')
 d=d[d.kind=='pulse']
 assert d.max_Ko_difference_during30s_mM.max()<.0013
 assert d.max_Ko_difference_mM.max()<.015

def test_missing_metric_not_fabricated():
 d=data();p=d[d.kind=='pulse']
 assert p.EF.isna().any()
 assert p[p.metric_status!='COMPLETE'].EF.isna().all()
 assert np.isfinite(p[p.metric_status=='COMPLETE'].EF).all()

def test_ef_exact_ratio():
 d=data();d=d[d.metric_status=='COMPLETE']
 assert np.allclose(d.EF,d.DecayTime_75_25_s/d.RiseTime_25_75_s)
 assert np.allclose(d.EF,d.RiseRate_mM_per_s/d.ClearanceRate_mM_per_s)

def test_aggregate_source_timing_effect():
 d=data();d=d[(d.display_id=='D1')&(d.eps_per_s==.1)&(d.bath_target_mM==10)&np.isinf(d.tau_s)].set_index('kind')
 assert d.loc['frontloaded','EF']>14 and d.loc['pulse','EF']<1.2 and d.loc['backloaded','EF']<.3
 assert bool(d.loc['frontloaded','decay_starts_during_drive'])

def test_raw_G_coordinate_and_numerical_replays():
 d=pd.read_csv(O/'new_numerical_checks.csv')
 assert len(d)==39
 assert d[d.test=='literal_original_G_coordinates'].max_Ko_difference_mM.max()<1e-5
 n=d[d.test=='Radau_tighter_sampling'];assert len(n)==8
 assert n.max_Ko_difference_mM.max()<1e-5
 assert n.rise_interval_difference_s.abs().max()<.05
 assert n.decay_interval_difference_s.abs().max()<.05

def test_algebraic_and_dose_checks():
 d=pd.read_csv(O/'new_numerical_checks.csv')
 q=d[d.test.isin(['physical_coordinate_RHS','bath_equals_explicit_source_plus_baseline_exchange'])]
 assert q.max_RHS_error.max()<1e-10
 q=d[d.test=='equal_prescribed_excess_dose']
 assert np.allclose(q.dose_mM,15.6) and q.dose_error_mM.max()<1e-10

def test_saved_balance_identities():
 d=pd.read_csv(O/'saved_balance_checks.csv')
 assert len(d)==376
 assert d.ecs_identity_max_abs.max()<1e-10
 assert d.cell_identity_max_abs.max()<1e-10
 assert d.physical_Ko_identity_max_abs.max()<1e-8

def test_stationary_physical_spectrum():
 d=pd.read_csv(O/'stationary_physical_timescales.csv')
 assert len(d)==4 and d.rhs_residual.max()<1e-10
 assert d.gate_derivative.eq(0).all()
 assert (d.full_max_real_eig_per_s<0).all()
 assert (d.physical_frozen_gate_slow_time_s<200).all()
 assert (d.physical_frozen_gate_slow_time_s>5).all()

def test_finite_time_budget_bound():
 d=pd.read_csv(O/'recruitment_prerequisites.csv')
 dh=d[d.display_id.str.startswith('D')]
 assert (dh.cumulative_T_upper_30s_weak25_from_original_initial_mM<dh.T_half_mM).all()

def test_no_load_exposes_baseline_drift():
 d=pd.read_csv(O/'matched_no_load_effect_metrics.csv')
 z=d[(d.kind=='pulse')&(d.eps_per_s==.1)&(d.bath_target_mM==15)&np.isinf(d.tau_s)].set_index('display_id')
 assert z.loc['D1','baseline_drift_over_epoch_mM']<-.4
 assert z.loc['D3','baseline_drift_over_epoch_mM']>.1
 # Counterfactual subtraction is a separate diagnostic, not the raw phenotype.
 assert z.loc['D1','EF']>5

def test_input_removal_not_all_astrocytic_clearance():
 b=pd.read_csv(O/'post_off_flux_budgets.csv')
 z=b[(b.eps_per_s==.1)&(b.bath_target_mM==15)&np.isinf(b.tau_s)].set_index('display_id')
 assert z.loc['D1','local_fraction']<0
 assert z.loc['V1','local_fraction']>.8
 assert z.quadrature_residual_mM.abs().max()<.001

def test_metric_implementation_known_synthetic_example():
 t=np.r_[np.linspace(-5,0,51)[:-1],np.linspace(0,30,301)]
 # Linear rise to 10 at t=10, then linear decline to 0 at t=30; baseline 3.
 y=3+np.where(t<0,0,np.where(t<=10,t,15-.5*t))
 f=waveform_metrics(pd.DataFrame({'t_s':t,'Ko':y}),on_s=10)
 assert abs(f['RiseTime_25_75_s']-5)<1e-10
 assert abs(f['DecayTime_75_25_s']-10)<1e-10
 assert abs(f['EF']-2)<1e-10


def test_intermediate_continuous_supply_scope():
 d=pd.read_csv(O/'intermediate_sustained_600s.csv')
 assert len(d)==12 and d.end_ms.eq(600000).all() and d.event.eq('none').all()
 c=d[np.isinf(d.tau_s)].set_index('display_id')
 assert 150<c.loc['D1','t_peak_s']<160
 assert 80<c.loc['D3','t_peak_s']<90
 assert c.loc['D2','peak_at_end']
 assert c.loc['D1','end_absolute_mM']>13 and c.loc['D3','end_absolute_mM']>14
