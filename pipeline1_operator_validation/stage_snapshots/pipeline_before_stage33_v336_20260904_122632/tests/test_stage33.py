from __future__ import annotations

from pathlib import Path
import json
import numpy as np
import pandas as pd

from stage33.config import Stage33Config
from stage33.phenotypes import dh_high_current_retention, vh_low_current_recruitment, coverage_tier, profile_gate_summary
from stage33.enrichment import DH_FAMILIES, synthesis_points
from stage33.stimulation import regularized_path
from stage33.operators import FAMILIES, family_registry, global_sobol_points, score_operator_points
from stage33.classifier import loo_classifier
from stage33.io import intrinsic_hash


def cfg(tmp_path: Path) -> Stage33Config:
    return Stage33Config(stage2_results=str(tmp_path/'s2'),stage3_results=str(tmp_path/'s3'),stage31_32_results=str(tmp_path/'s31'),output_dir=str(tmp_path/'out'))


def test_config_digest_stable(tmp_path):
    c=cfg(tmp_path);assert c.digest()==c.digest();assert c.dh_challenge_currents_na==[150,175];assert c.vh_low_currents_na==[50,75]


def test_dh_gate_retention_requires_local_and_suppressed():
    good={'stim_gate_end':.1,'stim_dKs_activation_score':.1,'stim_log10_local_uptake_over_spatial_export':1.0,'stim_current_log10_kir_over_gap':1.0}
    bad={**good,'stim_gate_end':.8}
    assert dh_high_current_retention(good,.25,.25);assert not dh_high_current_retention(bad,.25,.25)


def test_vh_low_current_requires_open_recruitment():
    good={'stim_gate_end':.95,'stim_dKs_activation_score':.8,'stim_log10_local_uptake_over_spatial_export':0.0,'stim_current_log10_kir_over_gap':0.0}
    bad={**good,'stim_dKs_activation_score':.1}
    assert vh_low_current_recruitment(good,.75,.5);assert not vh_low_current_recruitment(bad,.75,.5)


def test_dh_synthesis_supports_large_midpoint_shift(tmp_path):
    c=cfg(tmp_path);family=[f for f in DH_FAMILIES if 'T50' in f.name][0];points=synthesis_points(c,family,128,1);assert points.gate_midpoint_shift_mM.max()>80;assert points.gki_factor.min()>=1


def test_coverage_tiers():
    assert coverage_tier(6).startswith('CORE');assert coverage_tier(5).startswith('BROAD');assert coverage_tier(4).startswith('INTERMEDIATE');assert coverage_tier(2).startswith('LOCAL');assert coverage_tier(0).startswith('REJECTED')


def test_regularized_path_prefers_six_accepted(tmp_path):
    c=cfg(tmp_path);rows=[]
    for current in c.currents_na:
        for idx in range(2):
            rows.append({'source_configuration_id':'s','target_current_na':current,'stimulation_point_id':f'{current}:{idx}','Kbath_middle_mM':6+idx,'nominal_Kbath_middle_mM':6,'epsilon_effective_stim':1e-3*(idx+1),'nominal_epsilon_effective_stim':1e-3,'accepted':idx==0,'normalized_distance':.8 if idx==0 else .2})
    selected=regularized_path(pd.DataFrame(rows),c);assert len(selected)==6;assert selected.accepted.all()


def test_profile_gate_summary_current_aware(tmp_path):
    c=cfg(tmp_path);rows=[]
    for current in c.currents_na:
        rows.append({'target_current_na':current,'stim_gate_end':.1,'stim_dKs_activation_score':.1,'stim_log10_local_uptake_over_spatial_export':1.0,'stim_current_log10_kir_over_gap':1.0})
    out=profile_gate_summary(pd.DataFrame(rows),'DH',c.dh_challenge_currents_na,c.vh_low_currents_na,.25,.25,.75,.5,5);assert out['profile_gate_policy_pass'];assert out['dh_high_current_gate_retention_count']==2


def test_operator_catalogue_nested_and_no_rectification():
    r=family_registry();assert len(r)==12;assert r.target_condition.eq('MFA').sum()==6;assert r.target_condition.eq('BARIUM').sum()==6;assert not r.kir_rectification_is_changed.any();assert all('gki_factor' in f.active for f in FAMILIES if f.target_condition=='BARIUM')


def test_barium_gki_sobol_is_log_resolved(tmp_path):
    c=cfg(tmp_path);f=[x for x in FAMILIES if x.target_condition=='BARIUM'][0];p=global_sobol_points(c,f,256,4);assert p.gki_factor.min()<.01;assert p.gki_factor.max()>.5


def test_operator_scoring_uses_weaker_phenotype():
    rows=[]
    for phenotype,passes in [('DH',8),('VH',2)]:
        for i in range(10):
            rows.append({
                    "source_configuration_id": f"{phenotype}_{i}",'operator_family':'f','operator_point_id':'p','target_condition':'MFA','target_current_na':50,'expected_phenotype':phenotype,'expected_region_accepted':i<passes,'other_region_accepted':False,'expected_region_specific':i<passes,'wrong_region_only':False,'joint_accepted':False,'simulation_ok':True,'expected_region_normalized_distance':.8,'regional_closeness_margin':.2,'post_operator_direction_fraction':1.0,'Pkgap_factor':.3,'alpha_s_factor':1.0,'rho_alpha_factor':.3,'gate_midpoint_shift_mM':0,'gate_slope_factor':1,'gki_factor':1,'operator_point_type':'x'})
    s=score_operator_points(pd.DataFrame(rows)).iloc[0];assert abs(s.balanced_expected_pass_fraction-.2)<1e-12


def test_intrinsic_hash_excludes_stim_when_coordinates_exclude_it():
    a={'gki':1,'pk':2,'K_bath_value_middle':6};b={**a,'K_bath_value_middle':10};assert intrinsic_hash(a,['gki','pk'])==intrinsic_hash(b,['gki','pk'])


def test_loo_classifier_synthetic_regions():
    rows=[]
    features=['peak_depolarization_mV','rise_slope_mV_per_s','rise_tau_s','plateau_slope_mV_per_s','decay_slope_mV_per_s','decay_tau_s','undershoot_magnitude_mV']
    rng=np.random.default_rng(1)
    for region,center in [('DH',0),('VH',5)]:
        for i in range(6):
            row={'condition':'MFA','current_na':50,'region':region,'cell_id':f'{region}{i}'};row.update({f:center+rng.normal(0,.1) for f in features});rows.append(row)
    out=loo_classifier(pd.DataFrame(rows),features,True);assert out.correct.mean()>.9


def test_runtime_stimulation_overrides_are_forwarded(monkeypatch):
    import stage33.runtime as rt
    captured = {}
    def fake_simulate(params, options, **kwargs):
        captured['options'] = options; captured['kwargs'] = kwargs
        return {'fake': True}
    monkeypatch.setattr(rt, 'simulate', fake_simulate)
    out = rt._call_simulate({'Kbath_middle_mM': 9.1, 'epsilon_effective_stim': 0.0032}, 'CONTROL', 125, 50.0)
    assert out['fake']
    assert abs(captured['options'].kbath_middle_override - 9.1) < 1e-12
    assert abs(captured['options'].epsilon_stim_override - 0.0032) < 1e-12
    assert captured['options'].use_nominal_kbath is False
    assert captured['kwargs']['current_na'] == 125


def test_effective_rho_operator_preserves_geometric_mean():
    from stage33.runtime import apply_effective_operator
    row={'gs':8.0,'gt':2.0,'pk':1e-4,'d':1.0,'gki':10.0,'zth':1.0,'zs':1.0,'w_a':2000.0}
    out=apply_effective_operator(row, {'rho_alpha_factor':4.0})
    assert abs(out['gs']*out['gt'] - row['gs']*row['gt']) < 1e-10
    assert abs((out['gs']/out['gt']) / (row['gs']/row['gt']) - 4.0) < 1e-10


def test_effective_alpha_operator_uses_alpha_coordinate():
    from stage33.runtime import apply_effective_operator
    from stage3.coordinates import coordinate_value
    row={'gs':8.0,'gt':2.0,'pk':1e-4,'d':1.0,'gki':10.0,'zth':1.0,'zs':1.0,'w_a':4000.0}
    base=coordinate_value(row,'alpha_s')
    out=apply_effective_operator(row, {'alpha_s_factor':0.25})
    assert abs(coordinate_value(out,'alpha_s')/base - .25) < 1e-10
    assert out['gt'] == row['gt']


def test_stage31_loader_recognizes_final_schema(tmp_path):
    from stage33.loaders import load_stage31_sources
    root=tmp_path/'s31'; (root/'x').mkdir(parents=True)
    pd.DataFrame({
        'source_configuration_id':['a','b'],
        'baseline_expected_region':['DH','VH'],
        'source_origin_group':['orig','synthetic'],
    }).to_csv(root/'x'/'stage31_source_library.csv', index=False)
    c=Stage33Config(stage2_results=str(tmp_path/'s2'),stage3_results=str(tmp_path/'s3'),stage31_32_results=str(root),output_dir=str(tmp_path/'out'))
    out=load_stage31_sources(c)
    assert out['expected_phenotype'].tolist()==['DH','VH']
    assert out['configuration_id'].tolist()==['a','b']
    assert 'parent_configuration_id' in out


def test_intrinsic_hash_registry_includes_baseline_eps_and_gate_family():
    from stage33.stimulation import INTRINSIC_HASH_COLUMNS
    assert 'eps' in INTRINSIC_HASH_COLUMNS
    assert 'switching_function' in INTRINSIC_HASH_COLUMNS
    assert 'K_bath_value_middle' not in INTRINSIC_HASH_COLUMNS
    assert 'eps_middle' not in INTRINSIC_HASH_COLUMNS


def test_structural_worker_forces_requested_current_and_preserves_stage33_id(monkeypatch, tmp_path):
    import stage33.structural as st
    import astrodeg.pipeline as ap
    c=cfg(tmp_path)
    dummy={('CONTROL',175,'POOLED'):{'target':np.zeros(7),'cov':np.eye(7),'threshold':3.75,'pairwise_threshold':3.75,'source':'x'}}
    monkeypatch.setattr(st,'load_stage2_registry',lambda _cfg: dummy)
    monkeypatch.setattr(st,'_resolved_stage2_config',lambda _cfg: {})
    seen={}
    def worker(payload):
        r,u,*rest=payload; seen['row']=r; seen['u']=u
        return {'configuration_id':'legacy_wrong','current_na':r['current_na'],'structural_robust_all_five':True,'error':''}
    monkeypatch.setattr(ap,'structural_worker',worker)
    row={'configuration_id':'S33_keep_me','db_file':'x.db','trial_number':1,'experiment':'CONTROL','current_na':50}
    out=st.structural_one(c,row,175)
    assert seen['row']['current_na']==175
    assert seen['u']['feature_names']==list(c.feature_names)
    assert out['configuration_id']=='S33_keep_me'
    assert out['current_na']==175


def test_maximin_selector_without_path_cost_column(tmp_path):
    from stage33.sources import _maximin_with_parent_cap
    frame=pd.DataFrame({
        'source_configuration_id':['a','b','c'],
        'parent_configuration_id':['p1','p2','p3'],
        'gki':[1.,2.,3.],'pk':[1e-4,2e-4,3e-4],'d':[1.,1.,1.],
        'gs':[1.,2.,3.],'gt':[3.,2.,1.],'zth':[1.,2.,3.],'zs':[.1,.2,.3], 'w_a':[2000.]*3,
    })
    out=_maximin_with_parent_cap(frame,2,1,0.0)
    assert len(out)==2


def test_weak_fim_subspace_uses_effective6_modes():
    from stage33.confirmation import _weak_subspace, FIM_EFFECTIVE_COORDS
    source={'gki':1.,'pk':1e-4,'d':1.,'gs':2.,'gt':2.,'zth':1.,'zs':.2,'w_a':2000.}
    manifest=pd.DataFrame([{**source,'configuration_id':'r1','experiment':'CONTROL'}])
    eig=pd.DataFrame({'configuration_id':['r1']*6,'mode':[1,2,3,4,5,6],'eigenvalue':[10,1,.1,1e-8,1e-10,1e-12]})
    rows=[]
    for mode in range(1,7):
        for j,cname in enumerate(FIM_EFFECTIVE_COORDS):
            rows.append({'configuration_id':'r1','mode':mode,'coordinate':cname,'loading':1.0 if j==(mode-1)%6 else 0.0})
    loadings=pd.DataFrame(rows)
    basis, refs=_weak_subspace(source,loadings,eig,manifest)
    assert basis.shape[0]==6
    assert basis.shape[1]>=2
    assert refs


def test_vh_structural_empty_shortlist_is_graceful(tmp_path):
    import stage33.structural as st
    c=cfg(tmp_path)
    paths=c.ensure_dirs()
    pd.DataFrame({'configuration_id': pd.Series(dtype='object')}).to_csv(
        paths['tables']/'stage33_VH_structural_shortlist_pilot.csv', index=False
    )
    out=st.run_vh_enrichment_structural(c,'pilot',limit=2)
    assert out['skipped'] is True
    assert out['n_candidates']==0
    validation=pd.read_csv(paths['tables']/'stage33_VH_structural_validation_pilot.csv')
    robust=pd.read_csv(paths['tables']/'stage33_VH_structurally_robust_candidates_pilot.csv')
    assert len(validation)==0 and 'configuration_id' in validation.columns
    assert len(robust)==0 and 'structural_robust_all_five' in robust.columns


def test_dh_structural_empty_shortlist_is_graceful(tmp_path):
    import stage33.structural as st
    c=cfg(tmp_path)
    paths=c.ensure_dirs()
    pd.DataFrame({
        'configuration_id': pd.Series(dtype='object'),
        'origin_current_na': pd.Series(dtype='float64'),
    }).to_csv(paths['tables']/'stage33_DH_structural_shortlist_pilot.csv', index=False)
    out=st.run_enrichment_structural(c,'pilot',limit=2)
    assert out['skipped'] is True
    assert out['n_candidates']==0
    validation=pd.read_csv(paths['tables']/'stage33_DH_structural_validation_pilot.csv')
    assert len(validation)==0 and 'structural_robust_all_five' in validation.columns


def test_profile_structural_empty_core_set_is_graceful(monkeypatch, tmp_path):
    import stage33.sources as ss
    c=cfg(tmp_path)
    paths=c.ensure_dirs()
    pd.DataFrame({
        'source_configuration_id':['s1'],
        'coverage_tier':['BROAD_5_OF_6'],
        'profile_gate_policy_pass':[True],
        'physical_pass_all_currents':[True],
    }).to_csv(paths['tables']/'stage33_source_multicurrent_qualification_pilot.csv', index=False)
    pd.DataFrame({
        'source_configuration_id':['s1'],
        'target_current_na':[50],
        'Kbath_middle_mM':[6.4],
        'epsilon_effective_stim':[1e-3],
    }).to_csv(paths['tables']/'stage33_stimulation_regularized_path_pilot.csv', index=False)
    monkeypatch.setattr(ss,'assemble_candidate_pool',lambda *_args, **_kwargs: pd.DataFrame({
        'source_configuration_id':['s1'], 'configuration_id':['s1']
    }))
    out=ss.run_profile_structural(c,'pilot')
    assert out['skipped'] is True
    assert out['n_sources_tested']==0
    final=pd.read_csv(paths['tables']/'stage33_source_multicurrent_structural_qualification_pilot.csv')
    assert len(final)==0
    assert 'profile_structural_all_six' in final.columns
