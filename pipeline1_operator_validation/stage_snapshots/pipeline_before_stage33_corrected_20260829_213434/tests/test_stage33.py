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
            rows.append({'operator_family':'f','operator_point_id':'p','target_condition':'MFA','target_current_na':50,'expected_phenotype':phenotype,'expected_region_accepted':i<passes,'other_region_accepted':False,'expected_region_specific':i<passes,'wrong_region_only':False,'joint_accepted':False,'simulation_ok':True,'expected_region_normalized_distance':.8,'regional_closeness_margin':.2,'post_operator_direction_fraction':1.0,'Pkgap_factor':.3,'alpha_s_factor':1.0,'rho_alpha_factor':.3,'gate_midpoint_shift_mM':0,'gate_slope_factor':1,'gki_factor':1,'operator_point_type':'x'})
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
