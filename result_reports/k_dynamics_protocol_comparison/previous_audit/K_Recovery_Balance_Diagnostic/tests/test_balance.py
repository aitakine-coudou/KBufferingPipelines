from pathlib import Path
import sys
import numpy as np,pandas as pd
R=Path(__file__).resolve().parents[1];sys.path.insert(0,str(R/'analysis'))
from explore_equilibria import inv,raw,params,components,rhs
O=R/'outputs'
def test_frozen_inventory():
 assert len(inv)==4 and inv.r.value_counts().to_dict()=={'DH':3,'VH':1}
 assert set(inv.display_id)=={'D1','D2','D3','V1'}
def test_declared_protocols():
 d=pd.read_csv(O/'dynamic_checks.csv')
 assert len(d)==52
 assert set(d.B_mM)=={5.,10.,15.,20.,25.}
 assert set(d.eps_per_ms)=={1e-3,1e-5,3e-6}
 assert d.group.eq('weaker_exchange_long_memory').sum()==20
 assert d[d.group.eq('weaker_exchange_long_memory')].full_horizon.all()
def test_only_external_exchange_and_declared_memory_change():
 for sid in inv.sid:
  a=params(sid,25,.001,300);b=params(sid,25,3e-6,7200)
  assert all(a[k]==b[k] for k in a if k not in ['options','eps'])
def test_stable_full_rhs_equilibria():
 q=pd.read_csv(O/'verified_flow_equilibria.csv')
 assert len(q)==4
 assert (q.full_rhs_residual<1e-11).all()
 assert (q.max_real_eigenvalue_per_ms<0).all()
 assert (q.gate>.999).all()
 assert np.allclose(q.Jt_mM_per_s,q.Js_mM_per_s,atol=1e-10)
 assert np.allclose(q.bath_supply_mM_per_s,q.ECS_uptake_mM_per_s,atol=1e-10)
def test_trajectories_reach_predicted_concentrations():
 q=pd.read_csv(O/'recovery_example_summary.csv')
 assert (q.endpoint_minus_root_mM.abs()<1e-6).all()
 assert (q.dKo_end_mM_per_s.abs()<1e-8).all()
 assert (q.dKa_end_mM_per_s.abs()<1e-8).all()
 assert (q[q.display_id.isin(['D1','D2','D3'])].peak_minus_end_mM>.5).all()
def test_direct_and_indirect_balances():
 q=pd.read_csv(O/'diagnostic_trajectories.csv.gz')
 assert np.max(np.abs(q.dKo-(q.source-q.beta*q.Jt)))<1e-12
 assert np.max(np.abs(q.dX-(q.Jt-q.Js)))<1e-12
 assert np.max(np.abs(q.dY-(q.source-q.beta*q.Js)))<1e-12
 assert np.max(np.abs(q['T']+q['S']-q.X))<1e-8
 assert np.max(np.abs(q.Ko-(4.8-q.beta*q.X+q.Y)))<1e-8
def test_numerical_checks():
 q=pd.read_csv(O/'validation_checks.csv')
 alg=q[q.test.eq('exact_physical_coordinate_RHS')]
 assert len(alg)==4 and (alg.max_abs_RHS_error<1e-10).all()
 tight=q[q.test.str.contains('tighter')]
 assert len(tight)==7 and (tight.max_abs_Ko_mM<5e-6).all()
def test_cumulative_does_not_recover_at_original_high_supply():
 q=pd.read_csv(O/'dynamic_checks.csv')
 q=q[q.group.eq('high_load_same_epsilon')]
 assert len(q)==12 and (q.Ko_end_mM>20).all()
 assert set(q[q.display_id.eq('D2')].event)=={'Ka_upper400'}
def test_memory_near_recruitment_is_not_neutral():
 q=pd.read_csv(O/'dynamic_checks.csv')
 old=q[q.display_id.eq('D3')&q.eps_per_ms.eq(3e-6)&q.tau_s.eq(300)&q.B_mM.eq(25)].iloc[0]
 new=q[q.display_id.eq('D3')&q.eps_per_ms.eq(3e-6)&q.tau_s.eq(7200)&q.B_mM.eq(25)].iloc[0]
 assert old.Ko_end_mM>8 and old.gate_end<.1
 assert new.Ko_end_mM<5 and new.gate_end>.999

def test_lower_bound_is_not_a_universal_baseline():
 q=pd.read_csv(O/'positive_throughflow_K_lower_bounds.csv').set_index('display_id')
 assert q.loc['D1','positive_flow_lower_bound_Ko_mM']>6
 assert q.loc['D2','positive_flow_lower_bound_Ko_mM']>6
 assert q.loc['D3','positive_flow_lower_bound_Ko_mM']<4.8
 assert q.loc['V1','positive_flow_lower_bound_Ko_mM']<4.8
