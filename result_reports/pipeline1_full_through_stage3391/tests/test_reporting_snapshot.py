from pathlib import Path
import hashlib,json
import numpy as np
import pandas as pd
import pytest
ROOT=Path(__file__).resolve().parents[1]
def read(rel):return pd.read_csv(ROOT/rel,low_memory=False)
@pytest.fixture(scope='module')
def cond():
    return read('inputs/stage339/conditional_BARIUM_summary.csv')
@pytest.fixture(scope='module')
def primary(cond):
    return cond[(cond.lane=='predictive')&(cond.minimum_coverage==6)].copy()

def test_downloaded_inputs_byte_identical_to_registered_files():
    r=read('provenance/drive_source_register.csv')
    assert len(r)==31
    for _,x in r.iterrows():
        p=ROOT/x.relative_path
        assert p.stat().st_size==x.bytes
        assert hashlib.sha256(p.read_bytes()).hexdigest()==x.sha256

def test_catalogue_scope_counts():
    a=read('inputs/stage339/frozen_aliases.csv')
    o=read('inputs/stage339/frozen_operators.csv')
    s=read('inputs/stage339/frozen_scenarios.csv')
    assert (len(a),len(o),len(s))==(80,35,34)
    assert int(s.same_MFA_numerical_operator.sum())==24
    assert ((s.original_DH_n==12)&(s.original_VH_n==8)).sum()==29
    assert ((s.original_DH_n==4)&(s.original_VH_n==4)).sum()==5

def test_conditional_grid_dimensions(cond,primary):
    assert len(cond)==34*13*2*3
    assert len(primary)==34*13
    assert primary.scenario_id.nunique()==34
    assert primary.gamma.nunique()==13

def test_positive_primary_is_twelve_and_only_sampled_gamma(primary):
    good=primary[(primary.DH_joint_success_n>0)&(primary.VH_joint_success_n>0)]
    assert len(good)==12 and good.scenario_id.nunique()==12
    assert set(good.gamma)=={.0003}

def test_nobody_passes_all_frozen_or_original_sources(primary):
    assert not primary.all_frozen_eligible_sources_joint.any()
    assert not primary.all_original_sources_joint.any()

def test_primary_conditional_and_original_formulas(primary):
    for r in ('DH','VH'):
        assert np.allclose(primary[r+'_conditional_joint_fraction'],
            primary[r+'_joint_success_n']/primary[r+'_frozen_MFA_accepted_n'])
        assert np.allclose(primary[r+'_joint_fraction_of_original'],
            primary[r+'_joint_success_n']/primary[r+'_original_n'])
    assert np.allclose(primary.balanced_conditional_joint_fraction,
        np.minimum(primary.DH_conditional_joint_fraction,primary.VH_conditional_joint_fraction))

def test_largest_fraction_has_eight_source_scope(primary):
    x=primary.sort_values('balanced_conditional_joint_fraction',ascending=False).iloc[0]
    assert np.isclose(x.balanced_conditional_joint_fraction,2/3)
    assert (x.DH_original_n,x.VH_original_n)==(4,4)

def test_best_fullpanel_counts(primary):
    d=primary[(primary.DH_original_n==12)&(primary.VH_original_n==8)]
    x=d.sort_values('balanced_conditional_joint_fraction',ascending=False).iloc[0]
    assert np.isclose(x.balanced_conditional_joint_fraction,1/3)
    assert (x.DH_joint_success_n,x.VH_joint_success_n)==(3,1)
    assert min(x.DH_joint_fraction_of_original,x.VH_joint_fraction_of_original)==1/8

def test_strict_unavailable_denominator_is_not_replaced_with_zero(cond):
    d=cond[cond.lane=='strict']
    assert d.VH_frozen_MFA_accepted_n.eq(0).all()
    assert d.VH_conditional_joint_fraction.isna().all()
    assert d.balanced_conditional_joint_fraction.isna().all()

def test_partial_strata_remain_distinct(cond):
    for k,n in [(6,12),(5,21),(4,25)]:
        d=cond[(cond.lane=='predictive')&(cond.minimum_coverage==k)]
        assert d.loc[(d.DH_joint_success_n>0)&(d.VH_joint_success_n>0),'scenario_id'].nunique()==n

def test_peak_and_endpoint_intersection_is_empty(primary):
    d=read('inputs/stage339/BARIUM_peak_second_layer_only.csv')
    d=d[(d.lane=='predictive')&(d.minimum_coverage==6)]
    assert len(d)==442*3
    ok=d.groupby(['scenario_id','gamma']).second_layer_compatible.all().reset_index()
    assert ok.second_layer_compatible.sum()==6
    joined=primary.merge(ok,on=['scenario_id','gamma'],validate='one_to_one')
    assert not ((joined.balanced_conditional_joint_fraction>0)&joined.second_layer_compatible).any()

def test_positive_display_labels_match_raw_scenarios(primary):
    d=read('tables/new/positive_primary_scenarios.csv')
    assert len(d)==12
    for _,r in d.iterrows():
        raw=primary[(primary.scenario_id==r.scenario_id)&(primary.gamma==r.gamma)].iloc[0]
        assert raw.DH_joint_success_n==r.DH_joint_success_n
        assert raw.VH_joint_success_n==r.VH_joint_success_n

def test_manifold_counts_and_denominators():
    e=read('inputs/stage33/stage33_source_manifold_edge_summary.csv')
    a=read('inputs/stage33/stage33_source_manifold_interpolation_audit.csv')
    assert len(e)==84 and len(a)==1260
    summary=json.loads((ROOT/'inputs/stage33/stage33_source_manifold_summary.json').read_text())
    assert summary['n_audited_corridors']==16 and summary['n_structural_tests']==661

def test_reachability_stop_is_not_promoted_to_heavy_result():
    gate=json.loads((ROOT/'inputs/stage338/reachability_gate.json').read_text())
    assert 'STOP_REVIEW_REQUIRED' in str(gate)

def test_all_completion_figures_exist_and_match_manifest():
    d=read('provenance/new_figure_manifest.csv')
    assert len(d)==38 and d.figure_id.nunique()==38
    for _,r in d.iterrows():
        for ext in ['png','pdf','svg']:
            p=ROOT/'figures/new'/(r.figure_id+'.'+ext)
            assert p.is_file() and p.stat().st_size>100
        assert hashlib.sha256((ROOT/r.png).read_bytes()).hexdigest()==r.sha256

def test_no_primary_rules_added_in_conditional_source(cond):
    assert not cond.selection_used_peak_signature.any()
    assert not cond.selection_used_classifier.any()
    assert cond.same_gamma_for_both_regions.all()
