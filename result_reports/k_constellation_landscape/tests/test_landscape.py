from pathlib import Path
import json,hashlib,re
import numpy as np,pandas as pd
import fitz
R=Path(__file__).resolve().parents[1];O=R/'outputs'
C=pd.read_csv(O/'parameter_coordinates.csv');D=pd.read_csv(O/'landscape_features.csv');P=pd.read_csv(O/'primary_finite_comparison.csv')

def test_input_hashes_preserved():
 for r in pd.read_csv(R/'INPUT_MANIFEST.csv').itertuples():
  assert hashlib.sha256((R/r.path).read_bytes()).hexdigest()==r.sha256

def test_actual_runtime_ratio_not_cached_ratio():
 assert np.allclose(C.alpha1_over_alpha2,C['gt']/C.gs,atol=1e-12,rtol=1e-12)
 assert np.allclose(C.alpha1,C['gt']*1600/(C.wa*96485))
 assert np.allclose(C.alpha2,C.gs*1600/(C.wa*96485))
 assert np.allclose(C.log10_alpha1_over_alpha2,np.log10(C.alpha1_over_alpha2))

def test_twenty_unique_models_with_four_fixed_ids():
 assert len(C)==20 and C.sid.nunique()==20 and C.display_id.nunique()==20
 assert C.phenotype.value_counts().to_dict()=={'DH':12,'VH':8}
 assert set(C[C.selected_four].display_id)=={'D1','D2','D3','V1'}
 assert C.set_index('display_id').loc['D1','sid']=='S33_11d6cd87c1fc82f5683d'
 assert C.set_index('display_id').loc['V1','sid']=='CONTROL_175nA_CONTROL_175nA_trial234'

def test_signed_midpoints_and_positive_log_axes():
 assert C.gate_midpoint_mM.min()<0<C.gate_midpoint_mM.max()
 assert (C.gKir_native>0).all() and (C.alpha1_over_alpha2>0).all()

def test_run_coverage_and_reuse():
 r=json.loads((O/'run_summary.json').read_text());assert r['records']==1360
 assert r['reused_records']==272 and r['new_records']==1088 and r['errors']==0
 assert D.kind.value_counts().to_dict()=={'pulse':800,'sustained':400,'no_load':160}
 assert D.record_id.nunique()==1360
 assert D.groupby('display_id').size().eq(68).all()

def test_fixed_matched_inputs_within_each_family():
 for _,g in D.groupby(['kind','eps_per_s','formulation','bath_target_mM']):
  assert g.sid.nunique()==20
  for c in ['on_ms','prep_ms','requested_end_ms']:assert g[c].nunique()==1
 assert D.prep_ms.eq(20000).all() and D.requested_end_ms.eq(180000).all()
 assert np.allclose(D.input_product_mM_per_s,D.eps_per_s*D.bath_target_mM)
 assert np.allclose(D.prescribed_excess_source_mM_per_s,D.eps_per_s*(D.bath_target_mM-4.8))

def test_no_model_relabelling_or_refit():
 src=R/'inputs/K_dynamics_protocol_comparison/sources/model_cells.csv'
 m=pd.read_csv(src).set_index('sid')
 for r in C.itertuples():
  a=m.loc[r.sid]
  assert r.phenotype==a['r']
  assert r.gKir_native==a['gki'] and r.gate_midpoint_mM==a['zth']
  assert np.isclose(r.Pkgap_runtime,a['pk']*a['d'])

def test_no_invented_poststim_tau_for_sustained_or_sham():
 assert D[D.kind!='pulse'].Tau_decay_s.isna().all()
 assert D[D.kind!='pulse'].t1e_s.isna().all()
 assert P.Tau_decay_s.notna().sum()==82 and P.t1e_s.notna().sum()==87
 assert P[P.decay_starts_during_drive].Tau_decay_s.isna().all()

def test_available_tau_preserves_declared_fitted_value():
 g=D[D.Tau_decay_s.notna()]
 assert np.allclose(g.Tau_decay_s,g.tau_logfit_75_25_s)
 assert (g.decay75_s>=30-1e-8).all()
 assert P.fit_below_R2_0p9_flag.sum()==5
 assert P[P.fit_below_R2_0p9_flag].Tau_decay_s.notna().all()

def test_direct_recovery_is_not_interchangeable_with_fit():
 p=P[P.bath_target_mM.eq(25)].set_index('display_id')
 assert p.loc['V1','Tau_decay_s']<p.loc['D1','Tau_decay_s']
 assert p.loc['V1','t1e_s']>p.loc['D1','t1e_s']
 assert p.loc['V1','t1e_s']>p.loc['D2','t1e_s']

def test_finite_endpoint_not_asymptote_or_baseline():
 assert np.allclose(D.Ko_end_mM,D.end_absolute_mM)
 assert np.allclose(D.Ko_end_minus_prestim_mM,D.Ko_end_mM-D.baseline_mM)
 assert not np.allclose(P.Ko_end_mM,P.baseline_mM)

def test_reference_values_reused():
 p=P[P.bath_target_mM.eq(25)].set_index('display_id')
 assert np.allclose([p.loc[x,'Ko_peak_mM'] for x in ['D1','D2','D3','V1']],
                    [11.07115277065312,11.14507283132512,15.260195282627112,12.465318723952809],atol=1e-10)

def test_physical_balance_and_bounds():
 b=pd.read_csv(O/'saved_balance_checks.csv')
 assert b[['ecs_balance_error','cell_balance_error']].to_numpy().max()<1e-10
 assert b.coordinate_Ko_error.max()<1e-9
 assert D.window_complete.all() and D.event.eq('none').all()

def test_independent_solver_checks():
 n=pd.read_csv(O/'independent_solver_checks.csv')
 assert len(n)==8 and n.event.eq('none').all()
 assert n.max_Ko_difference.max()<1e-5 and n.max_V_difference.max()<1e-4

def test_cluster_scope_and_fixed_order():
 assert sorted(C.parameter_row_order)==list(range(20))
 assert sorted(C.response_row_order)==list(range(20))
 s=json.loads((O/'analysis_summary.json').read_text())
 assert s['parameter_clustering']['k']==2
 assert s['response_clustering']['k']==5
 assert s['parameter_vs_response_cluster_ARI']<1
 assert 'no missing values imputed' in s['response_cluster_inputs']
 assert 'no independent-pair' in s['pairwise_correlation_no_p']

def test_common_colour_scale_and_source_identity_manifest():
 m=pd.read_csv(R/'figures/figure_manifest.csv');assert len(m)==31
 cols=json.loads((R/'figures/identity_colours.json').read_text())
 assert len(set(cols.values()))==20 and set(cols)==set(C.display_id)
 for r in m.itertuples():
  p=R/r.pdf;assert p.exists() and p.with_suffix('.png').exists()
  assert hashlib.sha256(p.read_bytes()).hexdigest()==r.sha256

def test_atlas_page_counts_and_text():
 for f,n in [('Four_Model_3D_Constellations.pdf',3),('Twenty_Model_3D_Constellations.pdf',3),('Twenty_Model_Load_Response_Maps.pdf',7),('K_Constellation_Supplement.pdf',18)]:
  d=fitz.open(R/f);assert len(d)==n
  assert all(len(p.get_text().strip())>70 for p in d)
  assert not any('\ufffd' in p.get_text() for p in d)

def test_offline_browser_controls_and_fallback():
 b=json.loads((R/'BROWSER_CHECKS.json').read_text());assert b['page_errors']==[]
 assert b['checks'][0]['table_rows']==4 and b['checks'][1]['table_rows']==20
 assert b['checks'][3]['grey_squares']==100
 s=(R/'K_Constellation_Explorer.html').read_text()
 assert '<script src=' not in s and 'SVG fallback' in s and '__DATA__' not in s
 assert 'model ratio' in (R/'analysis/plot_landscape.py').read_text() or 'gt/gs' in s

def test_latest_population_contract_preserved():
 s=(R/'inputs/pipline2_handoff_for_pipline1.md').read_text()
 for term in ['2.5 Hz','40 s','100 Hz','1 s','ResilienceResidual','VulnerabilitySlope','Natural logarithms']:
  assert term in s
 # No healthy reference is fit to this model ensemble.
 assert 'ResilienceResidual' not in D.columns and 'VulnerabilitySlope' not in D.columns

def test_final_report_and_compact_exports():
 doc=fitz.open(R/'K_Constellation_Landscape_Report.pdf')
 assert len(doc)==10
 text='\n'.join(p.get_text() for p in doc)
 assert '\ufffd' not in text and '1,088' in text and '1,360' in text
 assert len(pd.read_csv(O/'Key_K_Features_20_Models.csv'))==100
 assert len(pd.read_csv(O/'Key_K_Features_4_Models.csv'))==20
