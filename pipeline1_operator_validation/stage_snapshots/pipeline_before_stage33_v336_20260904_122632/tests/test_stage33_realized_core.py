from __future__ import annotations
import json
from pathlib import Path
import numpy as np
import pandas as pd

from stage33.config import Stage33Config
from stage33.operators import score_operator_points
from stage33.realized_core import strict_primary_mask, coverage_core_mask, _backup_reason, adopt_realized_core
from stage33.crossvalidation import run_crossvalidated_operator_selection


def _cfg(tmp_path: Path) -> Stage33Config:
    for name in ['s2','s3','s3132','out']:
        (tmp_path/name).mkdir()
    return Stage33Config(str(tmp_path/'s2'),str(tmp_path/'s3'),str(tmp_path/'s3132'),str(tmp_path/'out'),realized_core_mode=True,realized_core_primary_panel='primary')


def test_strict_primary_mask_requires_biology_not_lineage():
    f=pd.DataFrame({
        'coverage_tier':['CORE_6_OF_6']*3,
        'physical_pass_all_currents':[True]*3,
        'profile_gate_policy_pass':[True,True,False],
        'profile_mechanism_consistent':[True,True,True],
        'profile_structural_all_six':[True,True,True],
        'parent_configuration_id':['same','same','other'],
    })
    m=strict_primary_mask(f)
    assert m.tolist()==[True,True,False]


def test_coverage_core_backup_reason_is_explicit():
    row=pd.Series({'profile_gate_policy_pass':False,'profile_mechanism_consistent':True,'profile_structural_all_six':False,'profile_structural_pass_count':0,'profile_structural_error_count':0})
    reason=_backup_reason(row)
    assert 'gate_policy_fail' in reason and 'structural_not_tested' in reason


def test_source_equal_is_primary_and_lineage_weight_is_sensitivity():
    rows=[]
    # Four DH sources from one parent all pass; one DH source from another parent fails.
    # Source-equal DH=0.8, lineage-weighted DH=0.5. VH all pass.
    specs=[('d1','P1','DH',1),('d2','P1','DH',1),('d3','P1','DH',1),('d4','P1','DH',1),('d5','P2','DH',0),('v1','V1','VH',1),('v2','V2','VH',1)]
    for sid,parent,ph,passed in specs:
        rows.append({'operator_family':'F','operator_point_id':'p','target_condition':'MFA','target_current_na':50,'source_configuration_id':sid,'parent_configuration_id':parent,'expected_phenotype':ph,'expected_region_accepted':bool(passed),'simulation_ok':True,'expected_region_specific':bool(passed),'wrong_region_only':False,'joint_accepted':False,'expected_region_normalized_distance':0.5 if passed else 1.2,'regional_closeness_margin':0.2 if passed else -0.2,'post_operator_direction_fraction':1.0})
    sc=score_operator_points(pd.DataFrame(rows)).iloc[0]
    assert abs(sc.DH_expected_pass_fraction-0.8)<1e-12
    assert abs(sc.lineage_weighted_DH_expected_pass_fraction-0.5)<1e-12
    assert sc.primary_weighting=='source_equal'


def test_adopt_realized_core_keeps_all_strict_sources_without_parent_cap(tmp_path, monkeypatch):
    cfg=_cfg(tmp_path); tables=cfg.ensure_dirs()['tables']
    merged=[]
    # 4 DH siblings and 2 VH all strict; one VH coverage-Core backup fails gate.
    for i in range(4):
        merged.append({'source_configuration_id':f'd{i}','configuration_id':f'd{i}','intrinsic_parameter_hash':f'hd{i}','parent_configuration_id':'PD','source_origin':'syn','expected_phenotype':'DH','coverage_tier':'CORE_6_OF_6','physical_pass_all_currents':True,'profile_gate_policy_pass':True,'profile_mechanism_consistent':True,'profile_structural_all_six':True,'gki':1+i,'pk':1e-5,'d':1,'gs':1,'gt':1,'zth':1,'zs':1})
    for i in range(2):
        merged.append({'source_configuration_id':f'v{i}','configuration_id':f'v{i}','intrinsic_parameter_hash':f'hv{i}','parent_configuration_id':f'PV{i}','source_origin':'syn','expected_phenotype':'VH','coverage_tier':'CORE_6_OF_6','physical_pass_all_currents':True,'profile_gate_policy_pass':True,'profile_mechanism_consistent':True,'profile_structural_all_six':True,'gki':2+i,'pk':1e-5,'d':1,'gs':1,'gt':1,'zth':1,'zs':1})
    merged.append({'source_configuration_id':'vb','configuration_id':'vb','intrinsic_parameter_hash':'hvb','parent_configuration_id':'PVB','source_origin':'syn','expected_phenotype':'VH','coverage_tier':'CORE_6_OF_6','physical_pass_all_currents':True,'profile_gate_policy_pass':False,'profile_mechanism_consistent':True,'profile_structural_all_six':False,'profile_structural_pass_count':0,'profile_structural_error_count':0,'gki':5,'pk':1e-5,'d':1,'gs':1,'gt':1,'zth':1,'zs':1})
    merged=pd.DataFrame(merged)
    monkeypatch.setattr('stage33.realized_core._merge_qualification',lambda cfg,profile:(merged,merged,pd.DataFrame()))
    monkeypatch.setattr('stage33.realized_core.build_diversity_audit',lambda cfg,primary,profile:{'n_primary':len(primary)})
    pathrows=[]
    for sid in merged.source_configuration_id:
        for c in [50,75,100,125,150,175]: pathrows.append({'source_configuration_id':sid,'target_current_na':c,'Kbath_middle_mM':5,'epsilon_effective_stim':.001,'accepted':True})
    pd.DataFrame(pathrows).to_csv(tables/'stage33_stimulation_regularized_path_full.csv',index=False)
    out=adopt_realized_core(cfg,'full')
    assert out['n_DH_primary']==4 and out['n_VH_primary']==2
    p=pd.read_csv(tables/'stage33_realized_core_source_manifest.csv')
    assert (p.parent_configuration_id=='PD').sum()==4  # no parent cap
    b=pd.read_csv(tables/'stage33_realized_core_backup_manifest.csv')
    assert set(b.source_configuration_id)=={'vb'}


def _prediction_rows():
    rows=[]
    sources=[('d1','PD1','DH'),('d2','PD1','DH'),('d3','PD2','DH'),('v1','PV1','VH'),('v2','PV2','VH'),('v3','PV3','VH')]
    for family,point in [('F1','p1'),('F2','p2')]:
        for sid,parent,ph in sources:
            for current in [50,75]:
                # F1 generally strong; F2 only source d1 special. This ensures family selection is inside folds.
                passed = (family=='F1') or (family=='F2' and sid=='d1')
                rows.append({'operator_family':family,'operator_point_id':point,'target_condition':'MFA','target_current_na':current,'source_configuration_id':sid,'parent_configuration_id':parent,'source_origin':'x','expected_phenotype':ph,'analysis_panel':'primary','operator_point_type':'global_sobol','expected_region_accepted':passed,'other_region_accepted':False,'simulation_ok':True,'expected_region_specific':passed,'wrong_region_only':False,'joint_accepted':False,'expected_region_normalized_distance':0.5 if passed else 1.5,'other_region_normalized_distance':1.5 if passed else 0.5,'regional_closeness_margin':1.0 if passed else -1.0,'post_operator_direction_fraction':1.0,'Pkgap_factor':.5,'alpha_s_factor':1.,'rho_alpha_factor':1.,'gate_midpoint_shift_mM':0.,'gate_slope_factor':1.,'gki_factor':1.})
    return pd.DataFrame(rows)


def test_crossvalidation_selects_family_inside_each_fold(tmp_path):
    cfg=_cfg(tmp_path); tables=cfg.ensure_dirs()['tables']; cfg.operator_lineage_loo_sensitivity=False
    pred=_prediction_rows(); pred.to_csv(tables/'stage33_operator_predictions_full_primary_final.csv.gz',index=False,compression='gzip')
    out=run_crossvalidated_operator_selection(cfg,'full','primary')
    assert out['n_source_loo_folds']==6
    sel=pd.read_csv(tables/'stage33_crossvalidated_operator_selections.csv')
    assert set(sel.loc[sel.cv_type.eq('leave_one_source_out'),'operator_family'])=={'F1'}


def test_realized_core_fine_search_defaults_are_declared(tmp_path):
    cfg=_cfg(tmp_path)
    assert cfg.realized_core_operator_full_range_points==512
    assert cfg.realized_core_operator_prior_focused_points==512
    assert cfg.realized_core_operator_sobol_max_power==10
    assert cfg.realized_core_operator_refinement_points==64
    assert cfg.realized_core_operator_total_points_by_dimension=={'2':256,'3':512,'4':1024}

def test_user_observed_funnel_classifies_12_8_primary_and_5_30_backups():
    rows=[]
    # DH: 17 coverage-Core, 12 strict. VH: 38 coverage-Core, 8 strict.
    for ph,total,strict in [('DH',17,12),('VH',38,8)]:
        for i in range(total):
            rows.append({'expected_phenotype':ph,'coverage_tier':'CORE_6_OF_6','physical_pass_all_currents':True,'profile_gate_policy_pass':i<strict,'profile_mechanism_consistent':i<strict,'profile_structural_all_six':i<strict})
    f=pd.DataFrame(rows)
    p=strict_primary_mask(f); b=coverage_core_mask(f)&~p
    assert int((p & f.expected_phenotype.eq('DH')).sum())==12
    assert int((p & f.expected_phenotype.eq('VH')).sum())==8
    assert int((b & f.expected_phenotype.eq('DH')).sum())==5
    assert int((b & f.expected_phenotype.eq('VH')).sum())==30
