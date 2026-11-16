import json, os
from pathlib import Path
import numpy as np
import pandas as pd
from astrodeg.db import decode_param_value, read_trials
from astrodeg.model import gap_kernel, ModelOptions, simulate
from astrodeg.experimental_complete import parse_experimental_factors, fit_covariance_model, score_feature_vector
from astrodeg.operators import OperatorGridConfig, operator_grid_rows, options_from_operator

DATA=Path("/Users/tng/Documents/GPT_iNTRO_REVISIONS/1st_article_review/Results_figures/final_pipeline/data")

def test_decode():
    d=json.dumps({'name':'CategoricalDistribution','attributes':{'choices':['sigmoid','tanh']}})
    assert decode_param_value(0,d)=='sigmoid'
    assert decode_param_value(1,d)=='tanh'

def test_reader():
    x=read_trials(DATA/'MFA_50nA.db',top_n=30)
    assert len(x)==30
    assert set(x.switching_function.astype(str))<={'sigmoid','tanh','hill'}

def test_gap():
    assert np.isclose(gap_kernel(.2,135,135),27,rtol=1e-10)

def test_transform():
    r=read_trials(DATA/'CONTROL_125nA.db',top_n=1).iloc[0].to_dict()
    a=simulate(r,ModelOptions(coordinates='G'),dt_ms=50)
    b=simulate(r,ModelOptions(coordinates='Y'),dt_ms=50)
    assert np.max(np.abs(a['details']['V']-b['details']['V']))<1e-4
    assert np.max(np.abs(a['details']['Ko']-b['details']['Ko']))<1e-4

def test_v0():
    r=read_trials(DATA/'CONTROL_125nA.db',top_n=1).iloc[0].to_dict()
    a=simulate(r,ModelOptions(),dt_ms=100,q_v0=0)
    b=simulate(r,ModelOptions(),dt_ms=100,q_v0=3)
    for k in ('X','Ko','Ka','V'):
        assert np.isclose(a['details'][k][0],b['details'][k][0])

def test_complete_file_metadata():
    a=parse_experimental_factors('VH_6_MFA_Ba.atf')
    b=parse_experimental_factors('DH_3_MFA.atf')
    assert (a['region'],a['condition'])==('VH','MFA_BA')
    assert (b['region'],b['condition'])==('DH','MFA')

def test_covariance_primary_threshold():
    rng=np.random.default_rng(1);X=rng.normal(size=(8,7))
    m=fit_covariance_model(X,[f'f{i}' for i in range(7)],alpha=.95,bootstrap_reps=50,seed=1)
    assert np.isfinite(m['acceptance_threshold_primary'])
    s=score_feature_vector({f'f{i}':m['center'][i] for i in range(7)},m)
    assert s['accepted'] and s['normalized_distance']<1e-8

def test_operator_grids_are_cartesian_and_include_unchanged_axes():
    cfg=OperatorGridConfig(gs_factors=(.3,1.),gs_over_gt_factors=(.3,1.),pkgap_factors=(.3,1.),gkir_factors=(0.,1.))
    m=operator_grid_rows(cfg,'MFA');b=operator_grid_rows(cfg,'BARIUM')
    assert len(m)==8 and len(b)==16
    assert ((m.gs_factor==1)&(m.Pkgap_factor==1)).any()
    assert ((b.gs_factor==1)&(b.Pkgap_factor==1)&(b.gkir_factor==1)).any()

def test_ratio_operator_changes_ratio_by_requested_factor():
    cfg=OperatorGridConfig()
    row={'operator_family':'gsOverGt_x_Pkgap','gs_factor':1.,'gs_over_gt_factor':.3,'Pkgap_factor':.5,'gkir_factor':1.}
    o=options_from_operator(row,cfg,'MFA')
    assert np.isclose(o.gs_multiplier/o.gt_multiplier,.3)
