import json
from pathlib import Path
from types import SimpleNamespace
import numpy as np
import pandas as pd
import pytest
from stage338.core import *
from stage338 import engine, finish

def conf():
    return dict(version=VERSION,bounds=BOUNDS,lanes=["strict","predictive"],
      seed=338,scrambles=4,points_per_dimension={"2":256,"3":512},ray_directions_per_family=2,
      ray_steps=21,local_points_per_direction=64,basin_points=64,basin_radius=.04,
      basin_max_coverage_loss=.1,pair_pool_size=8,shortlist_per_hypothesis=3)

@pytest.fixture
def sources():
    return pd.DataFrame([{"sid":f"{r}{i}","r":r,"source_configuration_id":f"{r}{i}",
            "expected_phenotype":r} for r,n in [("DH",12),("VH",8)] for i in range(n)])

@pytest.fixture
def base(sources):
    return pd.DataFrame([{"sid":s.sid,"r":s.r,"current":cur,
            **{f:float((j+1) if f==PEAK else 0.) for f in FEATURES},
            "Kbath_middle_mM":8.,"epsilon_effective_stim":.001}
            for s in sources.itertuples() for j,cur in enumerate(CURRENTS)])

@pytest.fixture
def reg():
    return {(q,c,r):{"center":np.zeros(7),"cov":np.eye(7)*10000,
      "feature_names":list(FEATURES),"acceptance_threshold_primary":3.75,
      "acceptance_threshold_cv":5.} for q in ["MFA","BARIUM"] for c in CURRENTS for r in ["DH","VH"]}

@pytest.fixture
def targets():
    rows=[]
    for q in ["MFA","BARIUM"]:
        for comp,lo,hi,mean,sign in [("delta_DH",.5,1.5,1.,1),
                    ("delta_VH",-.3,.3,0.,0),("delta_DH_minus_VH",.5,1.5,1.,1)]:
            rows.append(dict(feature=PEAK,contrast="CONTROL_to_"+q,component=comp,status="AVAILABLE",
                       bootstrap_ci_low=lo,bootstrap_ci_high=hi,estimate=mean,bootstrap_sd=.3,supported_sign=sign))
    return pd.DataFrame(rows)

def raw(sources,base,deltaDH=1.,deltaVH=0.,pointid="test"):
    d=[]
    for s in sources.itertuples():
        for j,cur in enumerate(CURRENTS):
            r={"source_configuration_id":s.sid,"expected_phenotype":s.r,"target_current_na":cur,
               "target_condition":"MFA","operator_family":"alphaS_x_Pkgap","operator_point_id":pointid,
               "simulation_ok":True,"physical_sanity_pass":True,**DEFAULTS}
            r.update({f:float((j+1)*(1+(deltaDH if s.r=="DH" else deltaVH))) if f==PEAK else 0. for f in FEATURES})
            d.append(r)
    return pd.DataFrame(d)

def test_declared_costs():
    p=design(conf())
    assert len(p)==10246
    assert len(p[p.stage=="screen"])*120==1228800
    assert len(select_screen(p,64))==1542

def test_prefix_is_nested_not_a_restart():
    p=design(conf());a=select_screen(p,64);b=select_screen(p,128)
    assert set(a.point_id)<set(b.point_id)

def test_sobol_scrambles_independent_bounds():
    p=design(conf())
    assert p.point_id.is_unique
    for k in PARAMS:assert p[k].between(*BOUNDS[k]).all() if k!="gki_factor" else p[k].eq(1).all()

def test_identity_and_ray_endpoints():
    op=from_unit("alphaS_x_Pkgap_x_T50",[0,0,1])
    assert ray(op,0)==DEFAULTS
    np.testing.assert_allclose(list(ray(op,1).values()),list(op.values()))

def test_overlap_never_penalized(sources,base,reg):
    p,d=score_raw(raw(sources,base),sources,base,reg)
    assert d.overlap_strict.all()
    assert p.strict_n.eq(6).all() and p.predictive_n.eq(6).all()

def test_saved_metrics_and_registry_not_modified(sources,base,reg):
    df=raw(sources,base);before=df.copy(deep=True);cov=reg["MFA",50,"DH"]["cov"].copy()
    score_raw(df,sources,base,reg)
    pd.testing.assert_frame_equal(df,before)
    np.testing.assert_array_equal(cov,reg["MFA",50,"DH"]["cov"])

def test_failure_stays_in_denominator(sources,base,reg):
    r=raw(sources,base);r.loc[0,"simulation_ok"]=False;r.loc[0,"physical_sanity_pass"]=False
    p,d=score_raw(r,sources,base,reg)
    assert len(p)==20 and p.loc[p.sid.eq("DH0"),"strict_n"].iloc[0]==5
    assert np.isnan(p.loc[p.sid.eq("DH0"),"delta_peak"].iloc[0])

def test_missing_current_fails(sources,base,reg):
    with pytest.raises(ContractError):score_raw(raw(sources,base).iloc[:-1],sources,base,reg)

def test_source_deletion_fails(sources,base,reg):
    r=raw(sources,base)
    with pytest.raises(ContractError):score_raw(r.loc[r.source_configuration_id!="DH0"],sources,base,reg)

def test_current_specific_retuning_fails(sources,base,reg):
    r=raw(sources,base);r.loc[0,"Pkgap_factor"]=.2
    with pytest.raises(ContractError):score_raw(r,sources,base,reg)

def test_region_level_points_are_allowed(sources,base,reg):
    r=raw(sources,base);r.loc[r.expected_phenotype=="DH","Pkgap_factor"]=.2
    p,_=score_raw(r,sources,base,reg)
    assert len(p)==20

def test_peak_signature_correct(targets):
    ok,m=signature([1.],[0.],target_dict(targets))
    assert ok[0] and m[0]==0

def test_cancellation_not_success(targets):
    ok,m=signature([4.],[3.],target_dict(targets))
    assert not ok[0] and m[0]>0

def test_failed_sources_not_dropped_from_peak(sources,base,reg):
    r=raw(sources,base);r.loc[0,"simulation_ok"]=False
    p,_=score_raw(r,sources,base,reg)
    points=pd.DataFrame([{**point("alphaS_x_Pkgap",DEFAULTS,"screen"),"point_id":"test"}])
    rs=region_scores(p,points)
    assert rs.loc[rs.r=="DH","delta_peak"].isna().all()

def test_candidate_success_quantified_not_visual(sources,base,reg,targets):
    p,_=score_raw(raw(sources,base),sources,base,reg)
    ps=pd.DataFrame([{**point("alphaS_x_Pkgap",DEFAULTS,"screen"),"point_id":"test"}])
    rs=region_scores(p,ps)
    cs=candidate_search(rs,targets,conf())
    assert cs.all_sources_joint.all()
    assert not any("classifier" in x for x in cs.columns)
    assert set(cs.hypothesis)=={"H0","H2","H3_EXPLORATORY"}

def test_feasible_intersection_not_hidden():
    d=pd.DataFrame([dict(feasibility_level=0,balanced_ge6=1,balanced_ge5=1,balanced_ge4=1,balanced_mean_n=6,peak_mismatch=10),
                    dict(feasibility_level=2,balanced_ge6=.75,balanced_ge5=1,balanced_ge4=1,balanced_mean_n=5.5,peak_mismatch=.5)])
    assert rank(d).index[0]==1

def test_pool_keeps_signature_candidates():
    d=pd.DataFrame({"delta_peak":[0]*20+[1]*4,"predictive_ge6":[1]*20+[.5]*4,
                    "predictive_ge5":[1]*24,"predictive_mean_n":[6]*24})
    po=pool(d,"predictive",{"estimate":1.,"bootstrap_sd":.2,"bootstrap_ci_low":.8,"bootstrap_ci_high":1.2},8)
    assert po.delta_peak.eq(1).any() and len(po)==8

def test_unconfirmed_age_never_used(tmp_path):
    with pytest.raises(ContractError,match="confirmed"):
        finish.optional_age({},None,tmp_path,["4_DH_1","4_DH_2"],False)

def test_exact_H1_pairing(sources,base,reg,targets):
    profiles=[];points=[]
    for lam in [0.,.5,1.]:
        pid=f"L{lam}"
        p,_=score_raw(raw(sources,base,deltaDH=lam,deltaVH=0.,pointid=pid),sources,base,reg)
        profiles.append(p);points.append({**point("alphaS_x_Pkgap",ray(from_unit("alphaS_x_Pkgap",[0,0]),lam),"rays"),
                                        "point_id":pid,"ray_id":"ONE","lam":lam})
    rs=region_scores(pd.concat(profiles),pd.DataFrame(points))
    cs=candidate_search(rs,targets,conf());h=cs.loc[cs.hypothesis=="H1_ORDERED_EXACT_RAY"]
    assert len(h)>0 and (h.VH_lam<=h.DH_lam).all()

def test_gamma_zero_identity_composition(sources,base,reg):
    calls=[]
    def setstim(s,k,eps):return dict(s)
    def apply(s,op):
        t=dict(s);t["gki"]=t.get("gki",2)*op.get("gki_factor",1);calls.append(dict(op));return t
    def sim(s,q,cur,dt):
        return {},{**{f:1. for f in FEATURES},"physical_sanity_pass":True}
    rt=SimpleNamespace(set_stimulation=setstim,apply_effective_operator=apply,simulate_metrics=sim)
    ctx=({"dt_ms":20,"solver_timeout_s":1},None,sources,base,rt,"hash")
    pt=dict(family="alphaS_x_Pkgap",condition="BARIUM",point_id="x",gamma=0.,
            maps={"DH":{**DEFAULTS,"Pkgap_factor":.4},"VH":DEFAULTS})
    rr=engine.simulate_record(ctx,pt,sources.iloc[0],base.iloc[0])
    assert rr["simulation_ok"] and calls[-1]=={"gki_factor":0.}
    assert rr["gki_factor"]==0

def test_runpoint_resume_no_more_simulations(tmp_path,sources,base):
    count=[0]
    def sim(s,q,cur,dt):
        count[0]+=1
        return {},{**{f:1. for f in FEATURES},"physical_sanity_pass":True}
    rt=SimpleNamespace(set_stimulation=lambda s,k,e:s,apply_effective_operator=lambda s,o:s,simulate_metrics=sim)
    engine._CTX=({"dt_ms":20,"solver_timeout_s":1},tmp_path,sources,base,rt,"contract")
    pt=point("alphaS_x_Pkgap",DEFAULTS,"unit")
    a=engine._run_point(pt);b=engine._run_point(pt)
    assert a==b and count[0]==120
    p=Path(a["path"]);p.write_bytes(p.read_bytes()+b"tamper")
    with pytest.raises(ContractError):engine._run_point(pt)

def test_invalid_budget():
    with pytest.raises(ContractError):select_screen(design(conf()),63)

def test_signature_overlap_can_pass_without_strict(sources,base,reg):
    reg={k:dict(v,acceptance_threshold_primary=.001) for k,v in reg.items()}
    p,d=score_raw(raw(sources,base),sources,base,reg)
    assert p.predictive_n.eq(6).all() and p.strict_n.eq(0).all()

def test_no_lineage_gate(sources,base,reg):
    sources["parent_configuration_id"]="shared_synthetic_parent"
    p,_=score_raw(raw(sources,base),sources,base,reg)
    assert p.sid.nunique()==20

def test_failed_feature_keeps_legacy_missingness_visible(sources,base,reg):
    r=raw(sources,base);r.loc[0,"rise_tau_s"]=np.nan
    p,d=score_raw(r,sources,base,reg)
    assert p.loc[p.sid.eq("DH0"),"all_seven_features"].iloc[0]==False
    assert len(p)==20

def test_missing_secondary_features_not_required(sources,base,reg):
    rr=raw(sources,base)
    assert not any(k in rr for k in ["plateau_level_mV","stim_end_depolarization_mV"])
    p,d=score_raw(rr,sources,base,reg);assert len(p)==20


def test_pipeline_small_design_end_to_end(tmp_path,monkeypatch,targets):
    from stage338 import core, engine, finish
    # Isolated fake simulation runtime; the real scoring and all file/contract operations run.
    p=tmp_path/"pipeline";p.mkdir()
    for name in ["stage337","stage33","astrodeg","stage3","stage31","stage32","stage338"]:
        (p/name).mkdir()
        (p/name/"__init__.py").write_text("# integration fixture")
    (p/"run_stage338_final_search.py").write_text("# integration fixture")
    prior=tmp_path/"results"/"old";prior.mkdir(parents=True)
    bpath=tmp_path/"results"/"baseline.csv";spath=tmp_path/"results"/"sources.csv"
    src=[]
    for r,n in [("DH",12),("VH",8)]:
        for i in range(n):
            src.append(dict(sid=f"{r}{i}",r=r,source_configuration_id=f"{r}{i}",
                expected_phenotype=r,intrinsic_parameter_hash=f"H{r}{i}",coverage_tier="CORE_6_OF_6",
                physical_pass_all_currents=True,profile_gate_policy_pass=True,
                profile_mechanism_consistent=True,profile_structural_all_six=True))
    src=pd.DataFrame(src);src.to_csv(spath,index=False)
    bb=pd.DataFrame([dict(source_configuration_id=s.sid,target_current_na=cur,Kbath_middle_mM=8.,
             epsilon_effective_stim=.001,**{f:float(j+1) if f==PEAK else 0. for f in FEATURES})
             for s in src.itertuples() for j,cur in enumerate(CURRENTS)])
    bb.to_csv(bpath,index=False)
    import pickle
    rg={}
    for q in ["CONTROL","MFA","BARIUM"]:
        for r in (["POOLED"] if q=="CONTROL" else ["DH","VH"]):
            for cur in CURRENTS:
                rg[q,cur,r]=dict(feature_names=list(FEATURES),center=np.zeros(7),cov=np.eye(7)*10000,
                    acceptance_threshold_primary=3.75,acceptance_threshold_cv=5.)
    rpath=tmp_path/"reg.pkl";rpath.write_bytes(pickle.dumps(rg))
    expath=tmp_path/"exp.csv";expath.write_text("fixture\n")
    bp=tmp_path/"base.json";bp.write_text("{}")
    targ=pd.concat([targets,targets.loc[targets.contrast=="CONTROL_to_MFA"].assign(contrast="MFA_to_BARIUM")])
    targ.to_csv(prior/"experimental_signature_targets.csv",index=False)
    (prior/"experiment_output_integrity.json").write_text(json.dumps({"outputs":[
      {"path":"experimental_signature_targets.csv","sha256":sha(prior/"experimental_signature_targets.csv")}]}))
    pc=tmp_path/"profile.json";pc.write_text(json.dumps(dict(input_results=str(prior.parent),
       output_dir=str(prior),pipeline_root=str(p),base_config=str(bp),dt_ms=20,
       source_manifest=str(spath),baseline_profiles=str(bpath),uncertainty_registry=str(rpath),
       experimental_features=str(expath))))
    cfg=tmp_path/"heavy.json";c=configure(pc,cfg)
    # Tiny powers-of-two budgets for the synthetic integration only.
    c.update(points_per_dimension={"2":2,"3":2},scrambles=1,ray_steps=3,
             local_points_per_direction=2,basin_points=2,pair_pool_size=8,
             ray_directions_per_family=1)
    cfg.write_text(json.dumps(c));out=Path(c["output_dir"]);preflight(c,cfg,out)
    class Runtime:
        __file__=str(p/"stage33"/"__init__.py")
        def set_stimulation(self,s,k,e):return dict(s)
        def apply_effective_operator(self,s,op):
            z=dict(s);z["op"]=dict(z.get("op",DEFAULTS))
            for k in PARAMS:
                if k in op:z["op"][k]=(z["op"][k]+op[k] if k=="gate_midpoint_shift_mM" else z["op"][k]*op[k])
            return z
        def simulate_metrics(self,s,q,cur,dt):
            i=CURRENTS.index(cur)+1
            delta=(1-s["op"]["Pkgap_factor"]) if s["r"]=="DH" else 0.
            vals={f:float(i*(1+delta)) if f==PEAK else 0. for f in FEATURES}
            return {"details":{"t_s":np.array([0.,1.]),"V":np.array([-80.,-79.])}},dict(
                      **vals,physical_sanity_pass=True,V_baseline_mV=-80.,onset_s=0.)
    import stage337.replay
    monkeypatch.setattr(stage337.replay,"installed_runtime",lambda:Runtime())
    # Record a complete previously passing trace audit in this synthetic fixture.
    dd=[]
    for s in src.itertuples():
        for q in ["CONTROL","MFA"]:
            for cur in CURRENTS:
                i=CURRENTS.index(cur)+1
                for f in FEATURES:
                    val=float(i) if f==PEAK else 0.0
                    dd.append(dict(sid=s.sid,q=q,current=cur,feature=f,available_in_both=True,
                                   numerically_reproduced=True,saved=val,replay=val,absolute_difference=0.0))
    pp=prior/"trace_overlay_v3372"/"candidate"/"replay_feature_check.csv";pp.parent.mkdir(parents=True)
    pd.DataFrame(dd).to_csv(pp,index=False)
    probe=engine.probe(c,cfg,out);assert probe["status"]=="PASS"
    assert engine.smoke(c,cfg,out)["status"]=="PASS"
    gate=engine.reachability(c,cfg,out,1,True)
    assert gate["status"]=="PROCEED_CONDITIONALLY"
    assert engine.screen(c,cfg,out,"full",1,True)["status"]=="PASS"
    assert engine.analyze(c,cfg,out)["n_points"]==18
    engine.plan_followups(c,cfg,out)
    engine.followup(c,cfg,out,"refine",1,True)
    engine.followup(c,cfg,out,"rays",1,True)
    engine.analyze(c,cfg,out)
    cs=read(out/"candidates.csv.gz");ch=cs.loc[cs.all_sources_joint].iloc[0]
    assert finish.basin(c,cfg,out,ch.candidate_id,1,True)["basin_supported"]
    assert finish.lock(c,cfg,out,ch.candidate_id)["status"]=="LOCKED"
    seq=finish.sequential(c,cfg,out,1,True)
    assert seq["rows"]==7800
    assert finish.handoff(c,cfg,out)["sources"]==20
    assert finish.report(c,cfg,out)["status"]=="REVIEW_REQUIRED"
    # Frozen code/config checks never silently accept a changed experiment.
    expath.write_text("changed\n")
    with pytest.raises(ContractError):verify(c,cfg,out)

def test_no_heavy_run_without_reachability_green(tmp_path,monkeypatch):
    c=conf()
    monkeypatch.setattr(engine,"require_probe",lambda out:None)
    (tmp_path/"smoke.json").write_text('{"status":"PASS"}')
    (tmp_path/"reachability_gate.json").write_text('{"status":"STOP_REVIEW_REQUIRED"}')
    with pytest.raises(ContractError,match="reachability"):
        engine.screen(c,Path("none"),tmp_path,"full",1,True)


def test_point_csv_roundtrip_preserves_job_fingerprint(tmp_path):
    df=design(conf()).head(80);p=tmp_path/"design.csv";csv(df,p);again=read(p)
    assert np.array_equal(df[list(PARAMS)].to_numpy(),again[list(PARAMS)].to_numpy())

def test_different_contract_cannot_resume_checkpoint(tmp_path,sources,base):
    rt=SimpleNamespace(set_stimulation=lambda s,k,e:s,apply_effective_operator=lambda s,o:s,
         simulate_metrics=lambda *args:({},dict(**{f:1. for f in FEATURES},physical_sanity_pass=True)))
    pt=point("alphaS_x_Pkgap",DEFAULTS,"unit")
    engine._CTX=({"dt_ms":20,"solver_timeout_s":1},tmp_path,sources,base,rt,"contract_A")
    engine._run_point(pt)
    engine._CTX=({"dt_ms":20,"solver_timeout_s":1},tmp_path,sources,base,rt,"contract_B")
    with pytest.raises(ContractError):engine._run_point(pt)
