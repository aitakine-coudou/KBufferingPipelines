from pathlib import Path
from types import SimpleNamespace
import json
import numpy as np
import pandas as pd
import pytest
from stage339.common import *
from stage339 import freeze, engine, results, finish

@pytest.fixture
def src():
    return pd.DataFrame([{"sid":f"{r}{i}","r":r,"source_configuration_id":f"{r}{i}","expected_phenotype":r,
       "gki":2.,"pk":1.,"gs":1.,"gt":1.} for r in ["DH","VH"] for i in range(2)])

@pytest.fixture
def reg():
    return {(q,c,r):{"center":np.zeros(7),"cov":np.eye(7)*100,
        "acceptance_threshold_primary":1.,"acceptance_threshold_cv":2.,"feature_names":list(FEATURES)}
        for q in ["MFA","BARIUM"] for c in CURRENTS for r in ["DH","VH"]}

@pytest.fixture
def ctrl(src):
    return pd.DataFrame([{"sid":s.sid,"r":s.r,"current":c,"Kbath_middle_mM":5.,"epsilon_effective_stim":.001,
             **{f:float(i+1) if f==PEAK else 0. for f in FEATURES}}
           for s in src.itertuples() for i,c in enumerate(CURRENTS)])


def raw_mfa(src,pid="A",factor=.5):
    return pd.DataFrame([{"source_configuration_id":s.sid,"expected_phenotype":s.r,
       "target_current_na":c,"target_condition":"MFA","operator_family":"alphaS_x_Pkgap",
       "operator_point_id":pid,"simulation_ok":True,"physical_sanity_pass":True,
       **{f:float(i+1) if f==PEAK else 0. for f in FEATURES},**DEFAULTS,"Pkgap_factor":factor}
       for s in src.itertuples() for i,c in enumerate(CURRENTS)])


def alias(name):return {"alias_id":name,"dataset":"test","original_candidate_id":name,"hypothesis":"H0","original_family":"alphaS_x_Pkgap"}

@pytest.fixture
def catalog(src,reg):return freeze.build_catalogue([(alias("A"),raw_mfa(src))],src,reg)


def scored_ba(cat,gammas=(0.,1.)):
    r=cat["mfa_reference"]
    parts=[]
    for g in gammas:
        d=r.copy();d["q"]="BARIUM";d["gamma"]=g;d["simulated_gki"]=2*g
        d["other_strict"]=True;d["other_predictive"]=True
        d["overlap_strict"]=True;d["overlap_predictive"]=True
        parts.append(d)
    return pd.concat(parts,ignore_index=True)


def targets():
    return pd.DataFrame([{"feature":PEAK,"contrast":"CONTROL_to_"+q,"component":co,
       "estimate":10.,"bootstrap_ci_low":9.,"bootstrap_ci_high":11.,"supported_sign":1,"status":"AVAILABLE"}
       for q in ["MFA","BARIUM"] for co in ["delta_DH","delta_VH","delta_DH_minus_VH"]])


def test_overlap_counts_as_MFA_success(catalog):
    assert catalog["membership"].strict_n.eq(6).all()
    assert catalog["membership"].strict_overlap_n.eq(6).all()


def test_duplicate_family_aliases_preserved_without_duplicate_simulation(src,reg):
    a=raw_mfa(src);b=a.copy();b.operator_family="rhoAlpha_x_Pkgap";b.operator_point_id="B"
    c=freeze.build_catalogue([(alias("A"),a),(alias("B"),b)],src,reg)
    assert len(c["scenarios"])==1 and len(c["aliases"])==2
    assert len(c["mfa_reference"])==24


def test_distinct_operator_not_deduplicated(src,reg):
    c=freeze.build_catalogue([(alias("A"),raw_mfa(src,factor=.5)),(alias("B"),raw_mfa(src,factor=.2))],src,reg)
    assert len(c["scenarios"])==2 and len(c["operators"])==2


def test_distinct_original_cohort_remains_distinct(src,reg):
    a=raw_mfa(src);b=a.loc[a.source_configuration_id.isin(["DH0","VH0"])]
    c=freeze.build_catalogue([(alias("full"),a),(alias("subset"),b)],src,reg)
    assert len(c["scenarios"])==2 and len(c["mfa_reference"])==24


def test_no_MFA_Kir_change_permitted(src,reg):
    d=raw_mfa(src);d.gki_factor=.1
    with pytest.raises(ContractError,match="already modifies"):freeze.build_catalogue([(alias("A"),d)],src,reg)


def test_no_source_specific_MFA_retuning(src,reg):
    d=raw_mfa(src);d.loc[d.source_configuration_id.eq("DH0"),"Pkgap_factor"]=.1
    with pytest.raises(ContractError,match="retuned"):freeze.build_catalogue([(alias("A"),d)],src,reg)


def test_no_current_specific_MFA_retuning(src,reg):
    d=raw_mfa(src);d.loc[0,"Pkgap_factor"]=.1
    with pytest.raises(ContractError,match="retuned"):freeze.build_catalogue([(alias("A"),d)],src,reg)


def test_missing_current_rejected(src,reg):
    with pytest.raises(ContractError):freeze.build_catalogue([(alias("A"),raw_mfa(src).iloc[:-1])],src,reg)


def test_duplicate_current_rejected(src,reg):
    d=raw_mfa(src);d=pd.concat([d,d.iloc[[0]]],ignore_index=True)
    with pytest.raises(ContractError):freeze.build_catalogue([(alias("A"),d)],src,reg)


def test_conflicting_duplicate_metrics_rejected(src,reg):
    a=raw_mfa(src);b=a.copy();b.loc[0,PEAK]+=1.
    with pytest.raises(ContractError,match="Conflicting saved"):freeze.build_catalogue([(alias("A"),a),(alias("B"),b)],src,reg)


def test_nonnested_threshold_lanes_kept_independent(src,reg):
    for e in reg.values():e["acceptance_threshold_primary"]=2;e["acceptance_threshold_cv"]=.01
    c=freeze.build_catalogue([(alias("A"),raw_mfa(src))],src,reg)
    assert c["membership"].strict_n.eq(6).all() and c["membership"].predictive_n.eq(0).all()
    assert c["membership"].admitted_to_barium.all()


def test_partial_profiles_not_labelled_full(src,reg):
    d=raw_mfa(src);d.loc[d.target_current_na.eq(50),"physical_sanity_pass"]=False
    c=freeze.build_catalogue([(alias("A"),d)],src,reg)
    m=c["membership"];assert m.strict_n.eq(5).all() and m.first_layer_label.eq("PARTIAL_PROFILE_ONLY").all()


def test_no_lineage_cap(src,reg):
    src["parent_configuration_id"]="same_synthetic_parent"
    c=freeze.build_catalogue([(alias("A"),raw_mfa(src))],src,reg)
    assert len(c["membership"])==4


def test_identity_is_retained_but_labelled(src,reg):
    c=freeze.build_catalogue([(alias("I"),raw_mfa(src,factor=1.))],src,reg)
    assert c["scenarios"].DH_identity_reference.all()


def test_normalized_Stage337_schema_adapter(src,reg):
    from stage337.inputs import normalize_predictions
    d=normalize_predictions(raw_mfa(src),src,"old337")
    c=freeze.build_catalogue([(alias("337"),d)],src,reg)
    assert len(c["membership"])==4


def test_changed_region_rejected(src,reg):
    d=raw_mfa(src);d.loc[0,"expected_phenotype"]="VH"
    with pytest.raises(ContractError):freeze.build_catalogue([(alias("A"),d)],src,reg)


def test_nonfinite_operator_rejected(src,reg):
    d=raw_mfa(src);d.loc[0,"Pkgap_factor"]=np.nan
    with pytest.raises(ContractError):freeze.build_catalogue([(alias("A"),d)],src,reg)


def test_joint_partial_coverage_uses_same_currents(catalog,ctrl):
    m=catalog["mfa_reference"].copy();b=scored_ba(catalog)
    m.loc[m.current.eq(50),["expected_strict","expected_predictive"]]=False
    b.loc[b.current.eq(75),["expected_strict","expected_predictive"]]=False
    p=results.summarize_source_rows(b,m,ctrl)
    assert p.MFA_predictive_n.eq(5).all() and p.BARIUM_predictive_n.eq(5).all()
    assert p.joint_predictive_n.eq(4).all()


def test_total_incremental_contrast_identity(catalog,ctrl):
    m=catalog["mfa_reference"].copy();b=scored_ba(catalog)
    x=b.current.map(dict(zip(CURRENTS,np.arange(6))))
    b[PEAK]+=x*.7
    p=results.summarize_source_rows(b,m,ctrl)
    np.testing.assert_allclose(p.CONTROL_to_BARIUM_peak_slope_change,.7)
    assert p.contrast_identity_error.max()<1e-12


def test_failed_Barium_is_retained_in_denominator(catalog,ctrl):
    b=scored_ba(catalog);b.loc[(b.sid=="DH0")&(b.current==50),["simulation_ok","physical","expected_strict","expected_predictive"]]=False
    p=results.summarize_source_rows(b,catalog["mfa_reference"],ctrl)
    s,_,detail=results.scenario_tables(p,catalog["membership"],[0.,1.],targets())
    assert s.DH_frozen_MFA_accepted_n.eq(2).all()
    assert s.loc[s.minimum_coverage.eq(6),"DH_joint_success_n"].eq(1).all()
    assert len(detail)>0


def test_second_layer_failure_does_not_block_first_layer(catalog,ctrl):
    p=results.summarize_source_rows(scored_ba(catalog),catalog["mfa_reference"],ctrl)
    s,sig,_=results.scenario_tables(p,catalog["membership"],[0.,1.],targets())
    assert s.all_frozen_eligible_sources_joint.all()
    assert not sig.second_layer_compatible.any()
    assert len(results.endpoint_leaders(s))==len(s)


def test_changing_peak_targets_does_not_change_leaders(catalog,ctrl):
    p=results.summarize_source_rows(scored_ba(catalog),catalog["mfa_reference"],ctrl)
    a,_,_=results.scenario_tables(p,catalog["membership"],[0.,1.],targets())
    t=targets();t.bootstrap_ci_low=-100;t.bootstrap_ci_high=100;t.supported_sign=0
    b,_,_=results.scenario_tables(p,catalog["membership"],[0.,1.],t)
    pd.testing.assert_frame_equal(results.endpoint_leaders(a),results.endpoint_leaders(b))


def test_no_VH_entry_is_NA_not_vacuous_success(catalog,ctrl):
    mem=catalog["membership"].copy()
    for n in COVERAGES:mem.loc[mem.r.eq("VH"),f"eligible_strict_{n}"]=False
    p=results.summarize_source_rows(scored_ba(catalog),catalog["mfa_reference"],ctrl)
    s,_,_=results.scenario_tables(p,mem,[0.,1.],targets())
    a=s.loc[s.lane.eq("strict")]
    assert a.balanced_conditional_joint_fraction.isna().all() and not a.all_frozen_eligible_sources_joint.any()
    assert a.DH_conditional_joint_fraction.eq(1).all()


def test_all_tied_gammas_retained(catalog,ctrl):
    p=results.summarize_source_rows(scored_ba(catalog),catalog["mfa_reference"],ctrl)
    s,_,_=results.scenario_tables(p,catalog["membership"],[0.,1.],targets())
    assert set(results.endpoint_leaders(s).gamma)=={0.,1.}


def test_no_seven_feature_claim_when_MFA_missing(catalog,ctrl):
    mem=catalog["membership"].copy();mem.loc[mem.sid.eq("DH0"),"all_seven_features"]=False
    p=results.summarize_source_rows(scored_ba(catalog),catalog["mfa_reference"],ctrl)
    s,_,_=results.scenario_tables(p,mem,[0.,1.],targets())
    assert not s.DH_all_seven_features.any()


def fake_runtime(calls):
    def set_stimulation(s,k,e):
        p=dict(s);p["Kbath_middle"]=k;p["eps_middle"]=e;return p
    def apply(p,op):
        calls.append(("apply",dict(op)));p=dict(p)
        p["pk"]=p.get("pk",1.)*op.get("Pkgap_factor",1.)
        p["gki"]=p.get("gki",2.)*op.get("gki_factor",1.)
        return p
    def sim(p,q,current,dt):
        calls.append(("simulate",q,dt,dict(p)))
        # Deliberately protocol-sensitive: MFA identity != CONTROL, BARIUM(1) != MFA.
        v={"CONTROL":0.,"MFA":.1,"BARIUM":.2}[q]+current/25+p.get("pk",1.)*.01+(2-p.get("gki",2.))*.03
        m={f:float(v) if f==PEAK else .1 for f in FEATURES};m["physical_sanity_pass"]=True
        m.update(onset_s={"CONTROL":11.173,"MFA":21.140,"BARIUM":31.}[q],baseline_mV=-80.)
        tt=np.linspace(0,60,121);return {"details":{"t_s":tt,"V":np.full(len(tt),-80+v)}},m
    return SimpleNamespace(set_stimulation=set_stimulation,apply_effective_operator=apply,simulate_metrics=sim)


def ctx_fixture(tmp_path,src,ctrl):
    calls=[];op={**DEFAULTS,"Pkgap_factor":.5};oid=op_id(op)
    ctx={"c":{"dt_ms":25.,"timeout_s":5},"out":tmp_path,"rt":fake_runtime(calls),"sources":src.set_index("sid",drop=False),
       "stim":ctrl.set_index(["sid","current"],drop=False),"operators":pd.DataFrame([{"operator_id":oid,**op}]).set_index("operator_id"),"contract_hash":"test"}
    return ctx,oid,calls


def test_Barium_applies_MFA_once_then_only_Kir(tmp_path,src,ctrl):
    ctx,oid,calls=ctx_fixture(tmp_path,src,ctrl)
    r,_=engine.simulate(ctx,{"condition":"BARIUM","operator_id":oid,"sid":"DH0","gamma":.1},50)
    assert r["simulation_ok"]
    a=[c[1] for c in calls if c[0]=="apply"]
    assert len(a)==2 and a[0]["Pkgap_factor"]==.5 and a[1]=={"gki_factor":.1}
    assert calls[-1][3]["pk"]==.5 and calls[-1][3]["gki"]==.2


def test_gamma_zero_reaches_exact_zero(tmp_path,src,ctrl):
    ctx,oid,calls=ctx_fixture(tmp_path,src,ctrl)
    r,_=engine.simulate(ctx,{"condition":"BARIUM","operator_id":oid,"sid":"DH0","gamma":0.},50)
    assert r["simulated_gki"]==0 and r["post_MFA_gki"]==2


def test_gamma1_is_Barium_protocol_not_MFA_replay(tmp_path,src,ctrl):
    ctx,oid,calls=ctx_fixture(tmp_path,src,ctrl)
    m,_=engine.simulate(ctx,{"condition":"MFA","operator_id":oid,"sid":"DH0"},50)
    b,_=engine.simulate(ctx,{"condition":"BARIUM","operator_id":oid,"sid":"DH0","gamma":1.},50)
    assert b[PEAK]!=m[PEAK]
    assert [k[1] for k in calls if k[0]=="simulate"]==["MFA","BARIUM"]


def test_CONTROL_protocol_explicit(tmp_path,src,ctrl):
    ctx,oid,calls=ctx_fixture(tmp_path,src,ctrl)
    r,_=engine.simulate(ctx,{"condition":"CONTROL","operator_id":"IDENTITY","sid":"DH0"},50)
    assert calls[-1][1]=="CONTROL" and calls[-1][2]==25. and not [k for k in calls if k[0]=="apply"]


def test_checkpoint_resume_has_no_ODE_calls(tmp_path,src,ctrl):
    ctx,oid,calls=ctx_fixture(tmp_path,src,ctrl);job={"condition":"MFA","operator_id":oid,"sid":"DH0"}
    a=engine.run_one(ctx,job);n=len(calls);b=engine.run_one(ctx,job)
    assert a==b and len(calls)==n


def test_checkpoint_tamper_refused(tmp_path,src,ctrl):
    ctx,oid,calls=ctx_fixture(tmp_path,src,ctrl);job={"condition":"MFA","operator_id":oid,"sid":"DH0"}
    rec=engine.run_one(ctx,job);p=Path(rec["path"]);p.write_bytes(p.read_bytes()+b"bad")
    with pytest.raises(ContractError,match="altered"):engine.run_one(ctx,job)


def test_runtime_error_recorded_not_hidden(tmp_path,src,ctrl):
    ctx,oid,calls=ctx_fixture(tmp_path,src,ctrl)
    def bad(*a):raise ValueError("deliberate")
    ctx["rt"].simulate_metrics=bad
    r,_=engine.simulate(ctx,{"condition":"MFA","operator_id":oid,"sid":"DH0"},50)
    assert not r["simulation_ok"] and not r["physical"] and "deliberate" in r["error"]


def test_replay_detects_feature_and_key_mismatch(ctrl):
    c={"replay_rtol":1e-5,"replay_atol":1e-6};n=ctrl.copy();n.loc[0,PEAK]+=.1
    assert not engine.compare_replay(n,ctrl,c,["sid","current"]).reproduced.all()
    with pytest.raises(ContractError):engine.compare_replay(n.iloc[:-1],ctrl,c,["sid","current"])


def test_lock_refuses_parallel_writer(tmp_path):
    with run_lock(tmp_path,"first"):
        with pytest.raises(ContractError):
            with run_lock(tmp_path,"second"):pass
    assert not (tmp_path/"RUNNING.lock").exists()


def test_scenario_resolves_original_ID(tmp_path,catalog):
    csv(catalog["scenarios"],tmp_path/"frozen_scenarios.csv");csv(catalog["aliases"],tmp_path/"frozen_aliases.csv")
    assert finish.resolve_scenario(tmp_path,"A")==catalog["scenarios"].scenario_id.iloc[0]


def test_invalid_gamma_rejected(tmp_path,src,ctrl):
    ctx,oid,_=ctx_fixture(tmp_path,src,ctrl)
    with pytest.raises(ContractError):engine.simulate(ctx,{"condition":"BARIUM","operator_id":oid,"sid":"DH0","gamma":-1.},50)


def test_complete_cli_contract_workflow(tmp_path):
    """Real file/contract/scoring/CLI path; deliberately non-biological runtime fixture."""
    import shutil,subprocess,sys,pickle
    import stage337,stage338,stage339
    from stage338.core import env as old_env, BOUNDS
    pipeline=tmp_path/"pipeline";pipeline.mkdir()
    for module,name in [(stage337,"stage337"),(stage338,"stage338"),(stage339,"stage339")]:
        shutil.copytree(Path(module.__file__).parent,pipeline/name,ignore=shutil.ignore_patterns("__pycache__"))
    installed=Path(__file__).resolve().parents[1]
    for f in ["configure_stage339_diagnostic_barium.py","run_stage339_diagnostic_barium.py","validate_stage339_diagnostic_barium.py"]:
        shutil.copy2(installed/f,pipeline/f)
    rt=pipeline/"stage33";rt.mkdir();(rt/"__init__.py").write_text("")
    (rt/"runtime.py").write_text('''
import numpy as np
from stage337.common import FEATURES
TEST_RUNTIME_NOT_BIOLOGICAL_ODE=True
def set_stimulation(s,k,e):
    p=dict(s);p['bath']=k;p['eps']=e;return p
def apply_effective_operator(p,o):
    p=dict(p);p['pk']=p.get('pk',1)*o.get('Pkgap_factor',1);p['gki']=p.get('gki',2)*o.get('gki_factor',1);return p
def simulate_metrics(p,q,c,dt):
    v={'CONTROL':0,'MFA':.1,'BARIUM':.2}[q]+c/25+p.get('pk',1)*.01+(2-p.get('gki',2))*.03
    m={f:float(v) if f=='peak_depolarization_mV' else .1 for f in FEATURES}
    m.update(physical_sanity_pass=True,onset_s={'CONTROL':11.173,'MFA':21.14,'BARIUM':31}[q],baseline_mV=-80)
    t=np.linspace(0,60,121)
    return {'details':{'t_s':t,'V':np.full(len(t),-80+v)}},m
''')
    confdir=pipeline/"configs";confdir.mkdir()
    parent=tmp_path/"results";parent.mkdir();ho=parent/"stage338_v3382";ho.mkdir()
    prev=parent/"stage337";prev.mkdir()
    sources=pd.DataFrame([{"sid":f"{r}{i}","r":r,"source_configuration_id":f"{r}{i}","expected_phenotype":r,
       "intrinsic_parameter_hash":f"h{r}{i}","coverage_tier":"CORE_6_OF_6",
       "physical_pass_all_currents":True,"profile_gate_policy_pass":True,"profile_mechanism_consistent":True,"profile_structural_all_six":True,
       "gki":2.,"pk":1.,"gs":1.,"gt":1.} for r,n in [("DH",12),("VH",8)] for i in range(n)])
    csv(sources,ho/"sources.csv")
    calls=[];runtime=fake_runtime(calls);baserows=[];mf=[];op={**DEFAULTS,"Pkgap_factor":.5}
    for s in sources.to_dict("records"):
        for cur in CURRENTS:
            _,m=runtime.simulate_metrics(s,"CONTROL",cur,25)
            baserows.append({"sid":s["sid"],"r":s["r"],"source_configuration_id":s["sid"],"target_current_na":cur,"current":cur,
                "Kbath_middle_mM":5.,"epsilon_effective_stim":.001,**{f:m[f] for f in FEATURES}})
            pars=runtime.apply_effective_operator(s,op);_,v=runtime.simulate_metrics(pars,"MFA",cur,25)
            mf.append({"source_configuration_id":s["sid"],"expected_phenotype":s["r"],"target_current_na":cur,
                "target_condition":"MFA","operator_family":"alphaS_x_Pkgap","operator_point_id":"Ptest",**op,**v,"simulation_ok":True})
    b=pd.DataFrame(baserows);csv(b,ho/"baseline.csv.gz");csv(b,ho/"operator_resolution_CONTROL_baseline.csv.gz")
    reg={(q,cur,r):{"feature_names":list(FEATURES),"center":np.zeros(7),"cov":np.eye(7)*100,
          "acceptance_threshold_primary":1.,"acceptance_threshold_cv":2.} for q in ["CONTROL","MFA","BARIUM"] for cur in CURRENTS for r in (["POOLED"] if q=="CONTROL" else ["DH","VH"])}
    rp=parent/"registry.pkl";rp.write_bytes(pickle.dumps(reg))
    basecfg=confdir/"base.json";atomic_json({"simulation_dt_ms":25.,"stimulation_dt_ms":50.},basecfg)
    pc=confdir/"profile.json";atomic_json({"source_manifest":str(ho/"sources.csv"),"baseline_profiles":str(ho/"baseline.csv.gz"),
       "uncertainty_registry":str(rp),"base_config":str(basecfg),"dt_ms":25.},pc)
    target=targets();csv(target,ho/"peak_targets.csv")
    atomic_json({"status":"PASS","condition_checked":"CONTROL"},ho/"smoke.json");atomic_json({"status":"PASS"},ho/"probe.json")
    hc=confdir/"stage338.json";atomic_json({"version":"3.3.8.2-provenance-aligned-control","bounds":BOUNDS,"lanes":LANES,
      "pipeline_root":str(pipeline),"output_dir":str(ho),"profile_config":str(pc),"previous_results":str(prev),"dt_ms":25.},hc)
    atomic_json({"config_sha256":sha(hc),"environment":old_env(),"files":{}},ho/"contract.json")
    csv(pd.DataFrame([{"point_id":"Ptest","family":"alphaS_x_Pkgap",**op}]),ho/"reachability_design.csv")
    rawp=ho/"checkpoints/reachability/Ptest.csv.gz";csv(pd.DataFrame(mf),rawp)
    atomic_json({"sha256":sha(rawp),"n_errors":0},rawp.with_name("Ptest.receipt.json"))
    bc=confdir/"stage339.json"
    def invoke(script,args):
        proc=subprocess.run([sys.executable,str(pipeline/script),*args],cwd=pipeline,capture_output=True,text=True,timeout=120)
        assert proc.returncode==0,proc.stdout+'\n'+proc.stderr
        return proc.stdout
    invoke("configure_stage339_diagnostic_barium.py",["--stage338-config",str(hc),"--output-config",str(bc),"--reachability-only"])
    c=readj(bc);c["gamma_values"]=[0.,1.];atomic_json(c,bc) # reduced budget BEFORE preflight, in this fixture only
    out=Path(c["output_dir"])
    for stage in ["preflight","freeze","scenarios","verify-mfa","smoke","run","analyze","report","plots","handoff"]:
        invoke("run_stage339_diagnostic_barium.py",["--config",str(bc),"--stage",stage,"--approve-ode"])
    invoke("validate_stage339_diagnostic_barium.py",["--config",str(bc),"--stage","all"])
    invoke("run_stage339_diagnostic_barium.py",["--config",str(bc),"--stage","trace","--scenario","Ptest","--gamma","0","--approve-ode"])
    s=read(out/"conditional_BARIUM_summary.csv");sig=read(out/"BARIUM_peak_second_layer_only.csv")
    assert s.all_frozen_eligible_sources_joint.all() and not sig.second_layer_compatible.any()
    assert (out/"REPORT.md").exists()
    assert len(read(out/"BARIUM_raw_predictions.csv.gz"))==240
    # Original input remains byte-identical, not updated after Barium.
    assert readj(rawp.with_name("Ptest.receipt.json"))["sha256"]==sha(rawp)
