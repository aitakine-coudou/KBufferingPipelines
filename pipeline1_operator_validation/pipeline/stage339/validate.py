from __future__ import annotations
from .common import *

def validate(c,cp,out,stage):
    verify(c,cp,out)
    stages=["preflight","freeze","verify-mfa","smoke","run","analyze"] if stage=="all" else [stage]
    result={"status":"PASS_INTEGRITY_NOT_BIOLOGICAL_CONFIRMATION","stages":stages}
    for st in stages:check_seal(out,st)
    if "freeze" in stages:
        m=read(out/"frozen_membership.csv");s=read(out/"frozen_scenarios.csv");t=read(out/"simulation_sources.csv")
        require(not m.duplicated(["scenario_id","sid"]).any(),"Duplicate frozen member")
        require(not t.duplicated(["operator_id","sid"]).any(),"Duplicate simulated pair")
        require(set(m.scenario_id)==set(s.scenario_id),"Scenario manifest mismatch")
        for lane in LANES:
            require(m[lane+"_n"].between(0,6).all(),"Invalid MFA coverage count")
            for n in COVERAGES:require((bools(m[f"eligible_{lane}_{n}"])==m[lane+"_n"].ge(n)).all(),"Changed frozen membership")
        expected=m.loc[bools(m.admitted_to_barium),["operator_id","sid"]].drop_duplicates()
        require(set(map(tuple,expected.to_numpy()))==set(map(tuple,t[["operator_id","sid"]].to_numpy())),"Simulation denominator changed")
        result["scenarios"]=len(s);result["unique_operator_source_pairs"]=len(t)
    if "verify-mfa" in stages:
        d=read(out/"CONTROL_replay_audit.csv");require(bools(d.reproduced).all(),"CONTROL replay mismatch")
        a=read(out/"MFA_acceptance_stability_audit.csv")
        require(bools(a.stable_first_layer).all(),"Fresh MFA replay changed a frozen first-layer decision")
        m=read(out/"MFA_replayed_current_rows.csv.gz")
        require(m.expected_nfeatures.eq(7).all(),"Canonical MFA replay is missing a seven-feature acceptance scope")
        result["historical_MFA_feature_replay_exact"]=bool(bools(read(out/"MFA_replay_audit.csv").reproduced).all())
        result["fresh_MFA_first_layer_decisions_stable"]=True
    if "run" in stages:
        r=read(out/"BARIUM_raw_predictions.csv.gz");t=read(out/"simulation_sources.csv")
        require(len(r)==len(t)*6*len(c["gamma_values"]),"Barium job count mismatch")
        require(bools(r.simulation_ok).all() and r.q.eq("BARIUM").all(),"Failed/wrong-protocol Barium jobs")
        require(not r.duplicated(["operator_id","sid","current","gamma"]).any(),"Duplicate Barium job row")
        require(r.loc[r.gamma.eq(0),"simulated_gki"].eq(0).all(),"Zero Kir not represented")
    if "analyze" in stages:
        p=read(out/"BARIUM_source_profiles.csv.gz");s=read(out/"conditional_BARIUM_summary.csv")
        for lane in LANES:
            require((p["joint_"+lane+"_n"]<=p["MFA_"+lane+"_n"]).all(),"Joint exceeds MFA membership")
            require((p["joint_"+lane+"_n"]<=p["BARIUM_"+lane+"_n"]).all(),"Joint exceeds Barium coverage")
        for r in ["DH","VH"]:
            require((s[r+"_joint_success_n"]<=s[r+"_frozen_MFA_accepted_n"]).all(),"Conditional successes exceed fixed denominator")
        require(p.contrast_identity_error.dropna().le(1e-8).all(),"Contrast identity failed")
        require(not bools(s.selection_used_peak_signature).any(),"Peak signature entered primary selection")
        result["summary_rows"]=len(s)
    return result
