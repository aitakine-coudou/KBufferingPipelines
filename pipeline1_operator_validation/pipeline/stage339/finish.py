from __future__ import annotations
from pathlib import Path
import numpy as np
import pandas as pd
from .common import *


def show_scenarios(c,cp,out):
    verify(c,cp,out);check_seal(out,"freeze")
    d=read(out/"frozen_scenarios.csv");a=read(out/"frozen_aliases.csv");cov=read(out/"frozen_MFA_coverage.csv")
    a=a.groupby("scenario_id").original_candidate_id.agg(lambda s:";".join(s.astype(str)))
    d=d.merge(a,on="scenario_id")
    for r in ["DH","VH"]:
        g=cov.loc[(cov.r==r)&(cov.lane=="predictive")&(cov.minimum_coverage==6)]
        d=d.merge(g[["scenario_id","frozen_MFA_accepted_n"]].rename(columns={"frozen_MFA_accepted_n":r+"_MFA_predictive_6of6_n"}),on="scenario_id")
    csv(d,out/"SCENARIO_INDEX.csv")
    print(d[["scenario_id","original_DH_n","original_VH_n","DH_MFA_predictive_6of6_n","VH_MFA_predictive_6of6_n","original_candidate_id"]].to_string(index=False))
    return {"status":"SCENARIO_INDEX_WRITTEN","path":str(out/"SCENARIO_INDEX.csv")}


def resolve_scenario(out,value):
    s=read(out/"frozen_scenarios.csv")
    if value in set(s.scenario_id):return value
    a=read(out/"frozen_aliases.csv")
    found=a.loc[a.original_candidate_id.eq(value)|a.alias_id.eq(value),"scenario_id"].unique()
    require(len(found)==1,"Unknown/ambiguous scenario; run --stage scenarios and use SCENARIO_INDEX.csv")
    return str(found[0])


def report(c,cp,out):
    verify(c,cp,out);check_seal(out,"freeze")
    text=["# Diagnostic Barium/Kir following frozen first-layer MFA success", "",
      "MFA success in this branch means expected-region endpoint compatibility, not a passed peak-transformation signature.",
      "Acceptance in the DH/VH overlap is a success. Strict and empirical-predictive lanes remain independent.",
      "6/6 is the primary full-profile stratum; ≥5/6 and ≥4/6 are partial-profile sensitivity strata, not renamed full successes.",
      "Every eligible subset was fixed before Barium. Failures after Barium remain in its denominator.",
      "All numerical maps in the imported catalogue are retained; exact duplicates are simulated once and all provenance aliases remain visible.",
      "Catalogue scope: the 40 reachability points and, when enabled, saved Stage337 MFA finalists. This is NOT every historical Sobol point.",
      "A scenario imported from an eight-source diagnostic panel retains that scope and is not represented as a 20-source result.",
      "One incremental gKir factor is applied to the entire scenario, DH and VH alike. No new MFA optimization or per-source/current Kir tuning occurs.",
      "The simulated sequence is cumulative parameter composition with the historical condition-specific protocols, not a continuous state-transfer perfusion experiment.",
      "gamma=1 is a no-extra-Kir-change BARIUM-protocol control, not an MFA replay. gamma=0 is exact effective Kir removal.",
      "The failed/passed peak signature remains a separate second layer. No secondary GEE, secondary-feature weighting or endpoint classifier enters selection.",
      "This is an adaptive conditional model diagnostic using reused experimental observations, not independent biological confirmation.","",
      "## Frozen workload", "```json", json.dumps(readj(out/"freeze_summary.json"),indent=2),"```"]
    if (out/"analysis_summary.json").exists():
        check_seal(out,"analyze");s=read(out/"conditional_BARIUM_summary.csv")
        p=s.loc[(s.lane=="predictive")&(s.minimum_coverage==6)&s.both_regions_have_MFA_entries]
        best=p.sort_values(["balanced_conditional_joint_fraction","DH_joint_success_n","VH_joint_success_n"],ascending=False).groupby("scenario_id",sort=False).head(1)
        cols=["scenario_id","gamma","DH_frozen_MFA_accepted_n","VH_frozen_MFA_accepted_n",
              "DH_joint_success_n","VH_joint_success_n","balanced_conditional_joint_fraction","all_original_sources_joint"]
        text += ["", "## One best-scoring gamma shown per scenario (all ties retained in CSV)",
                 "```text",best[cols].to_string(index=False),"```",
                 "This table is descriptive selection within each scenario; one successful source out of one is not the same support as a full original cohort.",
                 "", "## Review before making an efficacy claim",
                 "Compare endpoint_leaders_all_ties.csv with gamma1_protocol_control_comparison.csv. If the no-extra-block gamma=1 also passes, acceptance alone does not identify a requirement for Kir suppression.",
                 "Read BARIUM_peak_second_layer_only.csv independently: an endpoint success does not erase an unsuccessful total CONTROL→MFA+Ba peak signature.",
                 "Preserve both layers in the final report. Do not discard failed sources, substitute a new MFA point after Barium, or call partial profiles full matches."]
    p=out/"REPORT.md";p.write_text("\n\n".join(text)+"\n")
    return {"status":"REPORT_WRITTEN","path":str(p),"next_heavy_search_automatically_approved":False}


def plots(c,cp,out):
    verify(c,cp,out);check_seal(out,"analyze")
    import matplotlib;matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    d=read(out/"conditional_BARIUM_summary.csv");dest=out/"figures";dest.mkdir(exist_ok=True)
    manifest=[]
    for (scenario,lane),g in d.loc[d.minimum_coverage.eq(6)].groupby(["scenario_id","lane"]):
        g=g.sort_values("gamma");fig,ax=plt.subplots(figsize=(9,5))
        for r in ["DH","VH"]:
            den=int(g[r+"_frozen_MFA_accepted_n"].iloc[0])
            if not den:continue
            ax.plot(g.gamma,g[r+"_conditional_joint_fraction"],marker="o",label=f"{r}, frozen MFA n={den}")
        ax.set_xscale("symlog",linthresh=1e-6)
        ax.set(ylim=(-.03,1.03),xlabel="Incremental gKir factor (0 = exact removal; 1 = no additional block)",
               ylabel="Fraction of frozen MFA 6/6 sources also Barium 6/6",title=f"{scenario} — {lane} — conditional first-layer success")
        handles,_=ax.get_legend_handles_labels()
        if handles:ax.legend()
        fig.tight_layout();p=dest/(scenario+"_"+lane+"_full_profile.png");fig.savefig(p,dpi=160);plt.close(fig)
        manifest.append({"scenario_id":scenario,"lane":lane,"path":str(p)})
    csv(pd.DataFrame(manifest),out/"figure_manifest.csv")
    return {"status":"PLOTS_WRITTEN","n_figures":len(manifest),"score_modified":False}


def trace(c,cp,out,scenario,gamma,lane="predictive",coverage=6):
    verify(c,cp,out);check_seal(out,"analyze")
    require(float(gamma) in c["gamma_values"],"Trace gamma must have been evaluated; do not silently optimize another value")
    scenario=resolve_scenario(out,scenario)
    mem=read(out/"frozen_membership.csv");mem=mem.loc[mem.scenario_id.eq(scenario)&bools(mem[f"eligible_{lane}_{coverage}"])]
    require(len(mem)>0,"This scenario has no frozen MFA entries for the specified stratum")
    from .engine import context, simulate
    ctx=context(c,out)
    mfa=read(out/"MFA_replayed_current_rows.csv.gz").set_index(["operator_id","sid","current"])
    control=read(out/"operator_CONTROL_reference.csv.gz").set_index(["sid","current"])
    ba=read(out/"BARIUM_raw_predictions.csv.gz").set_index(["operator_id","sid","current","gamma"])
    dest=out/"traces"/scenario/("g_"+str(gamma))/f"{lane}_ge{coverage}";dest.mkdir(parents=True,exist_ok=True)
    import matplotlib;matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    checks=[];manifest=[]
    for row in mem.itertuples():
        for q in ["CONTROL","MFA","BARIUM"]:
            frameparts=[]
            for cur in CURRENTS:
                job={"sid":row.sid,"operator_id":"IDENTITY" if q=="CONTROL" else row.operator_id,"condition":q}
                if q=="BARIUM":job["gamma"]=float(gamma)
                new,t=simulate(ctx,job,cur,with_trace=True)
                require(new["simulation_ok"] and t is not None, f"Trace runtime error: {new.get('error')}")
                ref=(control.loc[(row.sid,cur)] if q=="CONTROL" else mfa.loc[(row.operator_id,row.sid,cur)] if q=="MFA" else ba.loc[(row.operator_id,row.sid,cur,float(gamma))])
                for f in FEATURES:
                    v=float(new[f]);w=float(ref[f]);ok=(np.isnan(v) and np.isnan(w)) or np.isclose(v,w,rtol=c["replay_rtol"],atol=c["replay_atol"])
                    checks.append({"sid":row.sid,"q":q,"current":cur,"feature":f,"absolute_difference":abs(v-w),"reproduced":bool(ok)})
                frameparts.append(t)
            frame=pd.concat(frameparts,ignore_index=True)
            basename=digest([row.sid,q])[:20];tp=dest/(basename+"_traces.csv.gz");csv(frame,tp)
            fig,ax=plt.subplots(figsize=(10,5))
            for current,g in frame.groupby("current"):ax.plot(g.relative_t_s,g.V_mV,label=f"{current} nA")
            ax.set(xlabel="Time from stimulation onset (s)",ylabel="Membrane potential (mV)",title=f"{row.r} {row.sid} — {q} — gamma={gamma}")
            ax.legend(ncol=3);fig.tight_layout();fp=dest/(basename+"_six_current_overlay.png");fig.savefig(fp,dpi=160);plt.close(fig)
            manifest.append({"scenario_id":scenario,"sid":row.sid,"r":row.r,"q":q,"gamma":gamma,"path":str(fp),"traces":str(tp)})
    ch=pd.DataFrame(checks);csv(ch,dest/"replay_check.csv");csv(pd.DataFrame(manifest),dest/"figure_manifest.csv")
    require(ch.reproduced.all(),"Trace features do not reproduce scored endpoints; inspect replay_check.csv")
    return {"status":"PASS_TRACE_REPLAY","sources":len(mem),"figures":len(manifest),"path":str(dest),"primary_score_modified":False}


def handoff(c,cp,out):
    verify(c,cp,out);check_seal(out,"analyze")
    src=read(out/"sources.csv");src["source_status"]="FROZEN_POOLED_CONTROL_COMPATIBLE_CORE"
    src["age_matched_biological_identity_claim"]=False
    csv(src,out/"PIPELINE2_source_registry.csv")
    evidence=read(out/"sequence_source_evidence.csv.gz")
    evidence["interpretation"]="conditional first-layer sequence evidence; peak signature separate; not population prevalence"
    csv(evidence,out/"PIPELINE2_conditional_BARIUM_evidence.csv.gz")
    csv(read(out/"frozen_scenarios.csv"),out/"PIPELINE2_frozen_MFA_scenarios.csv")
    csv(read(out/"frozen_operators.csv"),out/"PIPELINE2_frozen_operator_coordinates.csv")
    return {"status":"ANNOTATED_HANDOFF","sources":len(src),"evidence_rows":len(evidence),"all_sources_operators_automatically_validated":False}
