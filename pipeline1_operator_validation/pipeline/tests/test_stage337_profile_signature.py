from __future__ import annotations

import json
import pickle
from pathlib import Path
from types import SimpleNamespace
import numpy as np
import pandas as pd
import pytest

from stage337.common import *
from stage337.experimental import contrast,gee_slopes,per_cell_slopes,experiment
from stage337.inputs import make_config,preflight,registry,source_panel,normalize_predictions
from stage337.scoring import acceptance,profiles,point_regions,mahal_legacy,scan
from stage337.hypotheses import evaluate_pairs,pairs_for_points,candidate_search,target_map,run_candidates,geometry,ray_loso
from stage337.review import build_review,finalize_visual_review
from stage337.sensitivity import finalists_sensitivity
from stage337.report import report
from stage337.validate import validate
from stage337.replay import lock_mfa,sequential


def dataset(tmp_path,n_sources=2):
    project=tmp_path/'project';pipe=project/'pipeline';(pipe/'configs').mkdir(parents=True);(pipe/'stage33').mkdir()
    s2=tmp_path/'s2';s2.mkdir();out=tmp_path/'results';(out/'tables').mkdir(parents=True)
    rng=np.random.default_rng(5);rows=[]
    for q,r in GROUPS:
        for i in range(4):
            intercept=rng.normal(0,.10);dslope=rng.normal(0,.015)
            shift=(.7 if r=='DH' else .15) if q!='CONTROL' else 0.
            if q=='BARIUM':shift+=.10
            for j,cur in enumerate(CURRENTS,1):
                peak=2+j*(2+shift+dslope)+intercept
                row={'condition':q,'region':r,'cell_id':f'{q}_{r}_{i}','current_na':cur,'sweep':j,
                     'baseline_mV':-80.,'stim_onset_s':10.}
                for f in FEATURES:row[f]=peak if f==SIGNATURES[0] else .01*peak+rng.normal(0,.001)
                row['plateau_level_mV']=-80+.9*peak
                row['stim_end_depolarization_mV']=.9*peak
                rows.append(row)
    exp=pd.DataFrame(rows);exp.to_csv(s2/'complete_kpump_features_by_cell_sweep.csv',index=False)
    reg={}
    for q in ['CONTROL','MFA','BARIUM']:
        for r in ['DH','VH','pooled']:
            for cur in CURRENTS:
                g=exp.loc[exp.condition.eq(q)&exp.current_na.eq(cur)]
                if r!='pooled':g=g.loc[g.region.eq(r)]
                center=g[list(FEATURES)].mean().to_numpy()
                reg[q,cur,r]={'feature_names':FEATURES,'center':center,'cov':np.eye(7)*.8,
                              'median_imputation':center,'acceptance_threshold_primary':3.7506,'acceptance_threshold_cv':6.}
    pickle.dump(reg,open(s2/'complete_uncertainty_registry.pkl','wb'))
    sources=[];baseline=[];raw=[]
    for r in ['DH','VH']:
        for i in range(n_sources):
            sid=f'{r}{i}';sources.append({'source_configuration_id':sid,'expected_phenotype':r,
                  'intrinsic_parameter_hash':sid+'hash','parent_configuration_id':'same_parent_'+r,
                  'coverage_tier':'CORE_6_OF_6','physical_pass_all_currents':True,'profile_gate_policy_pass':True,
                  'profile_mechanism_consistent':True,'profile_structural_all_six':True,'gki':1.})
            for cur in CURRENTS:
                e=exp.loc[exp.condition.eq('CONTROL')&exp.region.eq(r)&exp.current_na.eq(cur)]
                b={'source_configuration_id':sid,'target_current_na':cur,'Kbath_middle_mM':7.,'epsilon_effective_stim':.001}
                for f in set(FEATURES+SIGNATURES):b[f]=e[f].mean()
                baseline.append(b)
                for point,factor in [('a',.5),('b',1.)]:
                    ee=exp.loc[exp.condition.eq('MFA' if point=='a' else 'CONTROL')&exp.region.eq(r)&exp.current_na.eq(cur)]
                    row={'source_configuration_id':sid,'expected_phenotype':r,'target_current_na':cur,
                         'operator_point_id':point,'operator_family':'alphaS_x_Pkgap','target_condition':'MFA',
                         'simulation_ok':True,'physical_sanity_pass':True,**DEFAULTS,'Pkgap_factor':factor,'alpha_s_factor':factor}
                    for f in set(FEATURES+SIGNATURES):row[f]=ee[f].mean()
                    raw.append(row)
    pd.DataFrame(sources).to_csv(out/'tables'/'stage33_realized_core_source_manifest.csv',index=False)
    pd.DataFrame(baseline).to_csv(out/'tables'/'stage33_frozen_source_current_profiles.csv',index=False)
    pd.DataFrame(raw).to_csv(out/'tables'/'stage33_ds_MFA_sensitivity_ray_predictions.csv.gz',index=False,compression='gzip')
    base={'output_dir':str(out),'stage2_results':str(s2),'simulation_dt_ms':20.}
    bp=pipe/'configs'/'base.json';bp.write_text(json.dumps(base))
    cp=pipe/'configs'/'next.json';c=make_config(bp,cp,bootstrap_reps=100)
    c['pair_pool_per_region']=8;atomic_json(c,cp)
    root=Path(c['output_dir']);return c,cp,root,exp,pd.DataFrame(sources),pd.DataFrame(baseline),pd.DataFrame(raw)


@pytest.fixture
def case(tmp_path):return dataset(tmp_path)


def test_boolean_false_string_is_false():
    assert bools(pd.Series(['False','True','0','1',None])).tolist()==[False,True,False,True,False]


def test_unknown_boolean_not_guessed():
    with pytest.raises(ContractError):bools(pd.Series(['not_really']))


def test_independent_conditions_not_paired(case):
    d=normalized_experimental(case[3]);assert d.cluster.nunique()==24
    assert d.groupby('cluster').current.nunique().eq(6).all()


def test_duplicate_experimental_sweep_rejected(case):
    d=case[3]
    with pytest.raises(ContractError):normalized_experimental(pd.concat([d,d.iloc[[0]]]))


def test_sweep_units_verified(case):
    d=case[3].copy();d['sweep']=d.current_na
    with pytest.raises(ContractError):normalized_experimental(d)


def test_balanced_gee_equals_cell_slopes(case):
    d=normalized_experimental(case[3]);s,_,_,_=gee_slopes(d,SIGNATURES[0]);cells=per_cell_slopes(d,SIGNATURES[0])
    assert np.allclose(s,[cells[g].mean() for g in GROUPS],atol=1e-8)


def test_contrast_algebra_for_all_bootstrap_draws():
    s=np.random.default_rng(2).normal(size=(60,6))
    assert np.allclose(contrast(s,'CONTROL_to_BARIUM'),contrast(s,'CONTROL_to_MFA')+contrast(s,'MFA_to_BARIUM'))


def test_contrast_orientation_is_DH_minus_VH():
    s=np.array([1.,2.,3.,2.5,4.,3.5])
    assert np.allclose(contrast(s,'CONTROL_to_MFA'),[2.,.5,1.5])


def test_missing_plateau_not_replaced(case):
    d=case[3].copy();d.loc[d.index[:8],'plateau_level_mV']=np.nan
    n=normalized_experimental(d);assert n.plateau_level_mV.isna().sum()==8
    assert n.peak_depolarization_mV.notna().all()


def test_legacy_finite_subspace_mahal():
    x=np.array([[1.,2.,np.nan],[1.,2.,3.],[np.nan]*3]);mu=np.zeros(3);cov=np.diag([1.,4.,9.])
    d,n=mahal_legacy(x,mu,cov)
    assert np.allclose(d[:2],[np.sqrt(2),np.sqrt(3)])
    assert np.isnan(d[2]) and n.tolist()==[2,3,0]


def test_covariance_feature_order_must_match(case):
    c=case[0];p=Path(c['uncertainty_registry']);r=pickle.load(open(p,'rb'));r['MFA',50,'DH']['feature_names']=tuple(reversed(FEATURES));pickle.dump(r,open(p,'wb'))
    with pytest.raises(ContractError):registry(p)


def test_no_parent_cap_or_distance_filter(case):
    s=source_panel(Path(case[0]['source_manifest']));assert len(s)==4
    assert s.groupby('parent_configuration_id').size().max()==2


def test_bad_baseline_source_not_promoted(case):
    c=case[0];p=Path(c['source_manifest']);d=read(p);d.loc[0,'profile_gate_policy_pass']=False;d.to_csv(p,index=False)
    with pytest.raises(ContractError):source_panel(p)


def test_expected_overlap_is_success(case):
    c=case[0];s=source_panel(Path(c['source_manifest']));d=normalize_predictions(case[6],s,'ray')
    reg=registry(Path(c['uncertainty_registry']))
    # Force equal regional centers, both accepted, to test expected overlap.
    for cur in CURRENTS:reg['MFA',cur,'VH']=reg['MFA',cur,'DH']
    a=acceptance(d,reg);assert a.overlap_predictive.any()
    assert (a.loc[a.overlap_predictive,'expected_predictive']).all()


def test_non_nested_radii_not_assumed(case):
    c=case[0];s=source_panel(Path(c['source_manifest']));d=normalize_predictions(case[6],s,'ray');reg=registry(Path(c['uncertainty_registry']))
    for cur in CURRENTS:
        for r in ['DH','VH']:reg['MFA',cur,r]['acceptance_threshold_cv']=1e-12
    a=acceptance(d,reg)
    assert (a.expected_strict & ~a.expected_predictive).any()


def test_failed_simulations_count_as_fail_not_dropped(case):
    c=case[0];s=source_panel(Path(c['source_manifest']));raw=case[6].copy()
    raw.loc[0,'simulation_ok']=False
    from stage337.inputs import baseline
    a=acceptance(normalize_predictions(raw,s,'ray'),registry(Path(c['uncertainty_registry'])))
    p,_=profiles(a,baseline(Path(c['baseline_profiles']),s));g=p.loc[p.sid.eq('DH0')&p.point.eq('a')]
    assert g.strict_n.iloc[0]<=5
    assert np.isnan(g['delta_'+SIGNATURES[0]].iloc[0])


def test_missing_current_cannot_be_stitched(case):
    c=case[0];s=source_panel(Path(c['source_manifest']));d=normalize_predictions(case[6].iloc[1:],s,'ray')
    from stage337.inputs import baseline
    with pytest.raises(ContractError):profiles(acceptance(d,registry(Path(c['uncertainty_registry']))),baseline(Path(c['baseline_profiles']),s))


def test_operator_cannot_vary_by_current(case):
    c=case[0];s=source_panel(Path(c['source_manifest']));raw=case[6].copy();raw.loc[0,'Pkgap_factor']=.8
    from stage337.inputs import baseline
    with pytest.raises(ContractError):profiles(acceptance(normalize_predictions(raw,s,'ray'),registry(Path(c['uncertainty_registry']))),baseline(Path(c['baseline_profiles']),s))


def test_feature_alias_conflict_rejected():
    d=pd.DataFrame({'peak_depolarization_mV':[1.],'V_peak_depolarization_mV':[2.]})
    with pytest.raises(ContractError):feature(d,'peak_depolarization_mV')


def test_zero_Kir_is_not_a_finite_log_ray(case):
    p=pd.DataFrame([{**{f'DH_{x}':v for x,v in DEFAULTS.items()},**{f'VH_{x}':v for x,v in DEFAULTS.items()},'DH_gki_factor':0.,'VH_gki_factor':0.}])
    g=geometry(p,case[0]);assert not g.ray_geometry_available.iloc[0]


def test_exact_identity_on_any_ray(case):
    p=pd.DataFrame([{**{f'DH_{x}':v for x,v in DEFAULTS.items()},**{f'VH_{x}':v for x,v in DEFAULTS.items()},'DH_Pkgap_factor':.5}])
    g=geometry(p,case[0]);assert g.ray_cosine.iloc[0]==1 and g.exact_identity_VH.iloc[0]


@pytest.fixture
def computed(case):
    c,cp,root,exp,src,b,raw=case
    preflight(c,cp,root);experiment(c,root);scan(c,cp,root);run_candidates(c,root)
    return case


def test_pipeline_smoke_and_resume_contract(computed):
    c,cp,root,*_=computed
    for stage in ['preflight','experiment','rescore','hypotheses']:assert validate(root,stage)['status']=='PASS'
    assert scan(c,cp,root,resume=True)['status']=='PASS'


def test_primary_signature_cannot_use_wrong_changes_that_cancel(computed):
    c,cp,root,*_=computed;targets=target_map(root);joint=json.loads((root/'experimental_multivariate_sensitivity.json').read_text())
    pts=read(root/'mfa_ray_point_regions.csv.gz');d=pts.loc[pts.r.eq('DH')].iloc[[0]].copy();v=pts.loc[pts.r.eq('VH')].iloc[[0]].copy()
    mu_d=targets['CONTROL_to_MFA',SIGNATURES[0],'delta_DH']['estimate'];mu_v=targets['CONTROL_to_MFA',SIGNATURES[0],'delta_VH']['estimate']
    d['delta_'+SIGNATURES[0]]=mu_d+10;v['delta_'+SIGNATURES[0]]=mu_v+10
    scored=evaluate_pairs(pairs_for_points(d,v),targets,'predictive','CONTROL_to_MFA',joint).iloc[0]
    assert scored.peak_delta_DH_minus_VH_compatible
    assert not scored.peak_compatible


def test_classifier_columns_cannot_change_rank(computed):
    c,cp,root,*_=computed;t=target_map(root);j=json.loads((root/'experimental_multivariate_sensitivity.json').read_text())
    pts=read(root/'mfa_ray_point_regions.csv.gz');original,_=candidate_search(pts,c,t,j,'ray')
    pts['classifier_margin']=1e12;pts['wrong_region_only']=-1e50
    changed,_=candidate_search(pts,c,t,j,'ray')
    assert original.candidate_id.tolist()==changed.candidate_id.tolist()


def test_changing_config_after_contract_rejected(computed):
    c,cp,root,*_=computed
    cp.write_text(cp.read_text()+' ')
    with pytest.raises(ContractError):verify_contract(c,cp,root)


def test_changing_old_data_after_contract_rejected(computed):
    c,cp,root,*_=computed
    p=Path(c['experimental_features']);p.write_text(p.read_text()+'\n')
    with pytest.raises(ContractError):verify_contract(c,cp,root)


def test_visual_qc_has_every_source_and_pending_status(computed):
    c,cp,root,*_=computed
    out=build_review(c,root);assert out['status']=='REVIEW_REQUIRED'
    evidence=read(root/'finalist_source_evidence.csv')
    assert evidence.groupby('candidate_id').sid.nunique().eq(4).all()
    assert evidence.visual_decision.eq('PENDING').all()
    assert not bools(evidence.regional_super_match).any()  # no classifier rows fabricated
    assert validate(root,'review')['status']=='PASS'
    d=read(root/'visual_review_decisions.csv');d['visual_decision']='REJECT';d['reviewer']='test';d['reason']='test rejection'
    csv(d,root/'decisions_test.csv');out=finalize_visual_review(root,root/'decisions_test.csv')
    assert out['sources_dropped'] is False and out['n_rejected']==len(evidence)


def test_sensitivity_and_report(computed):
    c,cp,root,*_=computed;build_review(c,root)
    out=finalists_sensitivity(root);assert out['primary_ranking_changed'] is False
    report(c,root);assert validate(root,'report')['status']=='PASS'


def test_ray_source_LOSO_reselects_without_changing_experimental_targets(computed):
    c,cp,root,*_=computed
    # There are only two per phenotype, so the declared min train size rejects LOSO.
    with pytest.raises(ContractError):ray_loso(c,root)


def test_barium_mfa_lock_cannot_reoptimize_after_freeze(computed):
    c,cp,root,*_=computed;reg=read(root/'candidate_registry.csv.gz')
    ids=reg.candidate_id.unique();lock_mfa(c,root,ids[0])
    with pytest.raises(ContractError):lock_mfa(c,root,ids[-1])


def test_zero_kir_sequential_uses_control_reference_and_true_composition(computed,monkeypatch):
    c,cp,root,exp,src,b,raw=computed
    reg=read(root/'candidate_registry.csv.gz');cid=reg.candidate_id.iloc[0];lock_mfa(c,root,cid)
    calls=[]
    class Runtime:
        def set_stimulation(self,p,k,e):return {**p,'Kbath_middle_mM':k,'epsilon_effective_stim':e}
        def apply_effective_operator(self,p,op):
            return {**p,'gki':float(p.get('gki',1))*op.get('gki_factor',1),
                    'Pkgap':p.get('Pkgap',1)*op.get('Pkgap_factor',1)}
        def simulate_metrics(self,p,q,cur,dt):
            calls.append((q,p['gki'],p['Pkgap'],cur))
            i=CURRENTS.index(cur);peak=2+(i+1)*(2+.1*p['Pkgap']+.01*p['gki'])
            md={f:peak if f==SIGNATURES[0] else peak*.01 for f in FEATURES}
            md.update({'plateau_level_mV':peak-80,'stim_end_depolarization_mV':peak*.9,'physical_sanity_pass':True})
            return {},md
    monkeypatch.setattr('stage337.replay.installed_runtime',lambda:Runtime())
    c['incremental_gki_factors']=[0.,1.]
    out=sequential(c,root);assert out['final_signature_reference']=='CONTROL_to_BARIUM'
    assert any(q=='BARIUM' and gki==0 for q,gki,_,_ in calls)
    assert validate(root,'sequential')['status']=='PASS'
    total=read(root/'sequential_TOTAL_CONTROL_to_BARIUM.csv');assert total.signature_contrast.eq('CONTROL_to_BARIUM').all()
    inc=read(root/'sequential_INCREMENTAL_MFA_to_BARIUM.csv');assert inc.signature_contrast.eq('MFA_to_BARIUM').all()
    from stage337.review import build_sequential_review
    qc=build_sequential_review(c,root)
    assert qc['new_ODE_simulations']==0
    assert validate(root/'sequential_qc','review')['n_source_profiles']>=len(src)
    evidence=read(root/'sequential_qc'/'finalist_source_evidence.csv')
    assert evidence.q.eq('BARIUM').all()
    assert evidence.visual_decision.eq('PENDING').all()


def test_positive_fixed_ray_LOSO_end_to_end(tmp_path):
    c,cp,root,*_=dataset(tmp_path,n_sources=3)
    preflight(c,cp,root);experiment(c,root);scan(c,cp,root);run_candidates(c,root)
    out=ray_loso(c,root);assert out['status']=='PASS'
    detail=read(root/'ray_source_LOSO_detail.csv')
    assert detail.source.nunique()==6
    assert detail.groupby(['lane','hypothesis']).source.nunique().eq(6).all()
    assert validate(root,'ray-loso')['status']=='PASS'


def test_classifier_secondary_support_never_changes_acceptance(case,tmp_path):
    from stage337.review import attach_classifier
    c=case[0]
    path=tmp_path/'cl.csv'
    pd.DataFrame([{'source_configuration_id':'DH0','operator_point_id':'a','target_condition':'MFA',
                   'classifier':x,'profile_weighting':'equal_current','bootstrap_expected_region_probability':.99,
                   'bootstrap_profile_margin_q05':1.,'bootstrap_profile_abstain':False} for x in ['LDA','QDA']]).to_csv(path,index=False)
    c['classifier_profile_files']=[str(path)]
    a=pd.DataFrame([{'sid':'DH0','point':'a','q':'MFA','source_6of6':True,'cohort_peak_signature_compatible':True},
                    {'sid':'DH1','point':'a','q':'MFA','source_6of6':True,'cohort_peak_signature_compatible':True}])
    out,audit=attach_classifier(c,a)
    assert out.regional_super_match.tolist()==[True,False]
    assert out.LDA_status.iloc[1]=='NOT_AVAILABLE'
    assert out.source_6of6.all()


def test_upstream_geometry_recalculation_disagreement_stops(case):
    c,cp,root,*_=case
    p=Path(c['datasets']['mfa_ray']['files'][0]);d=read(p);d['expected_region_normalized_distance']=999.;csv(d,p)
    preflight(c,cp,root)
    with pytest.raises(ContractError,match='strict distance differs'):scan(c,cp,root)


def test_sealed_targets_cannot_be_modified(computed):
    c,cp,root,*_=computed
    p=root/'experimental_signature_targets.csv';p.write_text(p.read_text()+'\n')
    with pytest.raises(ContractError):run_candidates(c,root)
