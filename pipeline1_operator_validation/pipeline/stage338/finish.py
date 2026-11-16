from __future__ import annotations
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import qmc
from .core import *
from .engine import run_points, simulate_record, initialize, _run_point

def choose(out,cid):
    ap=out/"analysis_receipt.json";require(ap.exists(),"Analyze first")
    require(json.loads(ap.read_text())["candidate_sha"]==sha(out/"candidates.csv.gz"),"Candidate registry changed")
    d=read(out/"candidates.csv.gz");g=d.loc[d.candidate_id.eq(cid)]
    require(len(g)==1,"Candidate ID missing or nonunique")
    return g.iloc[0]

def mapped_point(row,stage,tag,**extra):
    maps=candidate_maps(row)
    return {"family":row.DH_family+"__AND__"+row.VH_family,
            "condition":"MFA","stage":stage,"maps":maps,
            "point_id":"M"+digest([row.candidate_id,stage,tag,extra])[:22],**extra}

def summarize_mapping(raw,src,b,reg,targets,lane):
    p,d=score_raw(raw,src,b,reg)
    vals={}
    for r,g in p.groupby("r"):
        vals[r]={"delta":float(g.delta_peak.mean()) if np.isfinite(g.delta_peak).all() else np.nan,
                 "ge6":float(g[lane+"_n"].eq(6).mean()),"mean_n":float(g[lane+"_n"].mean())}
    q=str(d.q.iloc[0]);td=target_dict(targets,q)
    sig,mis=signature([vals["DH"]["delta"]],[vals["VH"]["delta"]],td)
    return {"DH_delta":vals["DH"]["delta"],"VH_delta":vals["VH"]["delta"],
            "DD":vals["DH"]["delta"]-vals["VH"]["delta"],
            "DH_ge6":vals["DH"]["ge6"],"VH_ge6":vals["VH"]["ge6"],
            "balanced_ge6":min(vals["DH"]["ge6"],vals["VH"]["ge6"]),
            "balanced_mean_n":min(vals["DH"]["mean_n"],vals["VH"]["mean_n"]),
            "peak_compatible":bool(sig[0]),"peak_mismatch":float(mis[0]),
            "all_seven_features":bool(p.all_seven_features.all()),
            "n_simulation_errors":int((~d.simulation_ok).sum())},p,d

def inputs(c,out):
    old=json.loads(Path(c["profile_config"]).read_text());src=source_panel(Path(old["source_manifest"]))
    b=operator_control_baseline(out,src);reg=registry(Path(old["uncertainty_registry"]))
    return src,b,reg

def basin(c,cp,out,cid,workers,approve):
    require(approve,"--approve-ode required")
    verify(c,cp,out);row=choose(out,cid);maps=candidate_maps(row)
    n=c["basin_points"];job=mapped_point(row,"basin", "center")
    jobs=[job]; famD=row.DH_family;famV=row.VH_family
    if row.hypothesis.startswith("H1"):
        # Same direction and independently perturbed regional magnitudes.
        rd=read(out/"ray_design.csv")
        orig=rd.loc[rd.point_id.eq(row.DH_point_id)].iloc[0].ray_id
        sd=read(out/"selected_directions.csv")
        parent=sd.loc[sd.point_id.eq(orig)].iloc[0];u=to_unit(famD,parent)
        ld=float(row.DH_lam);lv=float(row.VH_lam)
        us=qmc.Sobol(len(u)+2,scramble=True,seed=c["seed"]+991).random_base2(int(np.log2(n)))
        for i,v in enumerate(us):
            uv=np.clip(u+(2*v[:len(u)]-1)*c["basin_radius"],0,1)
            a=float(np.clip(ld+(2*v[-2]-1)*c["basin_radius"],0,1))
            b=float(np.clip(lv+(2*v[-1]-1)*c["basin_radius"],0,1))
            if "ORDERED" in row.hypothesis:b=min(a,b)
            op=from_unit(famD,uv)
            m={"DH":ray(op,a),"VH":ray(op,b)}
            jobs.append({**job,"maps":m,"point_id":"J"+digest([cid,i,m])[:22]})
    else:
        ud=to_unit(famD,maps["DH"]);uv=to_unit(famV,maps["VH"])
        dim=len(ud) if row.hypothesis=="H0" else len(ud)+len(uv)
        us=qmc.Sobol(dim,scramble=True,seed=c["seed"]+991).random_base2(int(np.log2(n)))
        for i,v in enumerate(us):
            a=np.clip(ud+(2*v[:len(ud)]-1)*c["basin_radius"],0,1)
            b=a if row.hypothesis=="H0" else np.clip(uv+(2*v[len(ud):]-1)*c["basin_radius"],0,1)
            m={"DH":from_unit(famD,a),"VH":from_unit(famV,b)}
            jobs.append({**job,"maps":m,"point_id":"J"+digest([cid,i,m])[:22]})
    dest=out/"audits"/cid;dest.mkdir(parents=True,exist_ok=True)
    atomic_json(jobs,dest/"basin_design.json")
    recs=run_points(c,cp,out,pd.DataFrame(jobs),workers)
    src,b,reg=inputs(c,out);target=read(out/"peak_targets.csv");rows=[]
    for i,rec in enumerate(recs):
        ss,p,d=summarize_mapping(read(Path(rec["path"])),src,b,reg,target,row.lane)
        ss.update(point_id=rec["point_id"],center=i==0);rows.append(ss)
        if i==0:
            csv(p,dest/"center_source_profiles.csv")
            csv(d,dest/"center_current_rows.csv.gz")
    df=pd.DataFrame(rows);center=df.loc[df.center].iloc[0]
    jit=df.loc[~df.center]
    retained=jit.peak_compatible & (jit.balanced_ge6>=max(0,float(center.balanced_ge6)-c["basin_max_coverage_loss"]))
    s={"candidate_id":cid,"lane":row.lane,"n_jitter":len(jit),
       "joint_robust_fraction":float(retained.mean()),
       "center_all20_six_of_six_and_peak":bool(center.balanced_ge6==1 and center.peak_compatible),
       "center_peak_compatible":bool(center.peak_compatible),"center_balanced_ge6":float(center.balanced_ge6),
       "support_rule":"at least .5 jitter retain peak and no more than .10 balanced full-profile fraction loss",
       "basin_supported":bool(center.peak_compatible and center.balanced_ge6>0 and retained.mean()>=.5),
       "scope":"local, clipped to declared bounds; H1 stays on a perturbed common direction"}
    csv(df,dest/"basin_scores.csv");atomic_json(s,dest/"basin_summary.json")
    # Source deletion is descriptive stability of THIS selected mapping, not nested CV.
    p=read(dest/"center_source_profiles.csv")
    deletion=[]
    for sid in p.sid:
        zz=p.loc[p.sid.ne(sid)];rr=zz.groupby("r").delta_peak.mean()
        ok,mis=signature([rr["DH"]],[rr["VH"]],target_dict(target))
        deletion.append({"deleted_source":sid,"peak_compatible_after_deletion":bool(ok[0]),
                         "peak_mismatch":float(mis[0])})
    csv(pd.DataFrame(deletion),dest/"fixed_mapping_source_deletion_sensitivity.csv")
    return s

def lock(c,cp,out,cid,diagnostic=False):
    verify(c,cp,out);row=choose(out,cid);p=out/"audits"/cid/"basin_summary.json"
    require(p.exists(),"Run the candidate's basin audit before locking")
    s=json.loads(p.read_text())
    require(s["basin_supported"] or diagnostic,"No joint-supported basin. Use no heavy rerun; "
            "--diagnostic-lock permits ONLY an explicitly negative exploratory Ba audit.")
    payload={"candidate_id":cid,"mapping":candidate_maps(row),"families":{"DH":row.DH_family,"VH":row.VH_family},
             "lane":row.lane,"candidate_registry_sha":sha(out/"candidates.csv.gz"),
             "basin_sha":sha(p),"diagnostic_only":not s["basin_supported"],
             "source_sha":sha(out/"sources.csv"),"baseline_sha":sha(out/"baseline.csv.gz"),
             "accepted_all20_claim":s["center_all20_six_of_six_and_peak"]}
    dest=out/"locked_MFA.json"
    if dest.exists():require(json.loads(dest.read_text())==payload,"MFA already locked differently")
    else:atomic_json(payload,dest)
    return {"status":"LOCKED_DIAGNOSTIC" if payload["diagnostic_only"] else "LOCKED","candidate_id":cid}

def sequential(c,cp,out,workers,approve):
    require(approve,"--approve-ode required")
    verify(c,cp,out);p=out/"locked_MFA.json";require(p.exists(),"Lock MFA first")
    lock=json.loads(p.read_text())
    require(lock["candidate_registry_sha"]==sha(out/"candidates.csv.gz"),"Candidates changed after MFA lock")
    require(lock["source_sha"]==sha(out/"sources.csv") and lock["baseline_sha"]==sha(out/"baseline.csv.gz"),
            "Sources/stimulation changed")
    gammas=np.r_[0.,np.logspace(-6,0,64)]
    jobs=[]
    for g in gammas:
        jobs.append({"family":lock["families"]["DH"]+"__AND__"+lock["families"]["VH"],"maps":lock["mapping"],
                     "condition":"BARIUM","stage":"sequential","gamma":float(g),
                     "point_id":"B"+digest([lock["candidate_id"],float(g)])[:22]})
    atomic_json(jobs,out/"sequential_design.json")
    recs=run_points(c,cp,out,pd.DataFrame(jobs),workers)
    src,b,reg=inputs(c,out);targets=read(out/"peak_targets.csv");rows=[];prof=[];current=[]
    m=read(out/"audits"/lock["candidate_id"]/"center_current_rows.csv.gz")
    for job,rec in zip(jobs,recs):
        raw=read(Path(rec["path"]));pp=None;dd=None
        for lane in c["lanes"]:
            ss,pp,dd=summarize_mapping(raw,src,b,reg,targets,lane)
            ddjoin=dd.merge(m[["sid","current","expected_"+lane]],on=["sid","current"],
                            suffixes=("","__M"),validate="one_to_one")
            joint=(ddjoin["expected_"+lane]&ddjoin["expected_"+lane+"__M"])
            ddjoin["_joint"]=joint
            counts=ddjoin.groupby(["r","sid"])._joint.sum().reset_index()
            jmin=min(counts.loc[counts.r.eq(r),"_joint"].eq(6).mean() for r in ["DH","VH"])
            ss.update(lane=lane,gamma=job["gamma"],sequential_both_endpoints_ge6=float(jmin),
                      signature_reference="CONTROL_to_BARIUM",MFA_locked=True)
            rows.append(ss)
        pp["gamma"]=job["gamma"];prof.append(pp);dd["gamma"]=job["gamma"];current.append(dd)
    csv(pd.DataFrame(rows),out/"sequential_total_control_to_BARIUM.csv")
    csv(pd.concat(prof,ignore_index=True),out/"sequential_source_profiles.csv.gz")
    csv(pd.concat(current,ignore_index=True),out/"sequential_current_rows.csv.gz")
    return {"status":"PASS_EXECUTION_NOT_BIOLOGICAL_CONCLUSION","points":len(jobs),
            "rows":len(jobs)*len(src)*6,"diagnostic_MFA_lock":lock["diagnostic_only"],
            "primary_reference":"CONTROL_to_BARIUM","new_secondary_feature_tests":False}

def trace(c,cp,out,cid,approve):
    require(approve,"--approve-ode required")
    verify(c,cp,out);row=choose(out,cid);src,b,reg=inputs(c,out)
    from stage337.replay import installed_runtime, simulate_one
    rt=installed_runtime();maps=candidate_maps(row)
    dest=out/"audits"/cid/"traces";dest.mkdir(parents=True,exist_ok=True)
    lines=[];checks=[]
    reference=read(out/"audits"/cid/"center_current_rows.csv.gz")
    for _,s in src.iterrows():
        for _,st in b.loc[b.sid.eq(s.sid)].iterrows():
            for q,op in [("CONTROL",DEFAULTS),("MFA",maps[s.r])]:
                sim,met=simulate_one(rt,s.to_dict(),st,op,q,{"dt_ms":c["dt_ms"]})
                dd=sim["details"];v=np.asarray(dd["V"]);tt=np.asarray(dd["t_s"])
                baselineV=met.get("V_baseline_mV",met.get("baseline_mV"))
                onset=met.get("onset_s")
                require(baselineV is not None and onset is not None,"Missing trace alignment metadata")
                lines.append(pd.DataFrame({"sid":s.sid,"r":s.r,"q":q,"current":st.current,
                      "t_s":tt-onset,"depolarization_mV":v-baselineV}))
                saved=st if q=="CONTROL" else reference.loc[reference.sid.eq(s.sid)&reference.current.eq(st.current)].iloc[0]
                for f in FEATURES:
                    new=float(feature(pd.DataFrame([met]),f,required=True).iloc[0]);old=float(saved[f])
                    ok=(np.isnan(new) and np.isnan(old)) or np.isclose(new,old,rtol=1e-5,atol=1e-6)
                    checks.append({"sid":s.sid,"current":st.current,"q":q,"feature":f,"matches":bool(ok)})
    ts=pd.concat(lines,ignore_index=True);csv(ts,dest/"trajectories.csv.gz");ch=pd.DataFrame(checks);csv(ch,dest/"replay_checks.csv")
    import matplotlib;matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    manifest=[]
    for (sid,q),g in ts.groupby(["sid","q"]):
        fig,ax=plt.subplots(figsize=(9,5))
        for cur,gg in g.groupby("current"):ax.plot(gg.t_s,gg.depolarization_mV,label=f"{cur} nA")
        ax.set(xlabel="Time from stimulation onset (s)",ylabel="Baseline-relative Vm (mV)",
               title=f"{q} — {g.r.iloc[0]} — {sid}")
        ax.legend(ncol=3);fig.tight_layout()
        p=dest/(digest([sid,q])[:16]+".png");fig.savefig(p,dpi=160);plt.close(fig)
        manifest.append({"sid":sid,"condition":q,"path":str(p)})
    csv(pd.DataFrame(manifest),dest/"figure_manifest.csv")
    require(ch.matches.all(),"Trace replay differs from heavy simulation; inspect before interpreting")
    return {"status":"PASS_REPLAY","n_plots":len(manifest),"primary_score_changed":False}

def optional_age(c,cp,out,older_ids,confirmed):
    require(confirmed,"Age labels must be confirmed from records, not inferred from slower traces")
    require(len(older_ids)==2,"This sensitivity is the two-file DH CONTROL restriction")
    meta=out/"age_metadata_receipt.json"
    if meta.exists():
        require(set(json.loads(meta.read_text())["older_ids"])==set(older_ids),
                "Age subset already recorded differently; do not overwrite it.")
    verify(c,cp,out)
    exp=read(Path(c["previous_results"])/"experimental_cells.csv.gz")
    dhc=exp.loc[exp.q.eq("CONTROL")&exp.r.eq("DH")]
    require(set(older_ids).issubset(set(dhc.cell)),"Age IDs not in DH CONTROL")
    keep=exp.loc[~(exp.q.eq("CONTROL")&exp.r.eq("DH")) | exp.cell.isin(older_ids)]
    x=np.arange(6)-2.5;rng=np.random.default_rng(338);slopes={}
    for (q,r),g in keep.groupby(["q","r"]):
        y=g.pivot(index="cell",columns="current",values=PEAK).reindex(columns=CURRENTS).to_numpy()
        require(np.isfinite(y).all(),"Peak missing in age subset")
        vals=y@x/17.5
        slopes[q,r]=vals[rng.integers(0,len(vals),size=(10000,len(vals)))].mean(axis=1)
    rows=[]
    for q in ["MFA","BARIUM"]:
        dh=slopes[q,"DH"]-slopes["CONTROL","DH"];vh=slopes[q,"VH"]-slopes["CONTROL","VH"]
        for name,v in [("delta_DH",dh),("delta_VH",vh),("delta_DH_minus_VH",dh-vh)]:
            rows.append({"contrast":"CONTROL_to_"+q,"component":name,"bootstrap_mean":v.mean(),
                         "low":np.quantile(v,.025),"high":np.quantile(v,.975),"sd":v.std(ddof=1),
                         "not_primary_gate":True,"older_ids":";".join(older_ids)})
    csv(pd.DataFrame(rows),out/"age_peak_sensitivity_targets.csv")
    atomic_json({"older_ids":older_ids,"confirmed":True,"n_DH_control":2,
                 "interpretation":"exploratory sensitivity; not independent confirmation"},out/"age_metadata_receipt.json")
    return {"status":"SENSITIVITY_ONLY","primary_targets_changed":False}

def report(c,cp,out):
    verify(c,cp,out)
    lines=["# Stage 3.3.8 finite-budget search",
      "Frozen pooled-CONTROL-compatible source panel: 12 DH-like and 8 VH-like configurations.",
      "This is an adaptive model test on reused biological observations, not new biological confirmation.",
      "Acceptance by both regional envelopes is a success for expected-region compatibility.",
      "Primary signature: peak only, all three cohort contrasts. Other feature signatures are excluded.",
      "Source qualification retains the frozen stimulation-resolution CONTROL profiles, while within-source perturbation effects use a separate CONTROL replay at the same operator simulation_dt_ms and feature extractor as the drug simulations.",
      "A partial cohort is never described as all-source success. Marginalized legacy distances retain explicit feature-count warnings.",
      "Fixed-point source deletion and basin tests assess numerical/model robustness, not independent validation.",
      "CONTROL contains an age imbalance. Age-specific filenames require confirmation; optional two-file sensitivity does not reclassify the primary sources."]
    for filename in ["previous_search_reachability.csv","reachability_point_regions.csv","leaders.csv",
                     "signature_compatible.csv","sequential_total_control_to_BARIUM.csv"]:
        p=out/filename
        if not p.exists():continue
        d=read(p)
        keep=[k for k in ["dataset","region","r","min_model_change","max_model_change","target_low","target_high",
             "sampled_range_overlaps_target","lane","hypothesis","candidate_id","balanced_ge6","balanced_ge5",
             "peak_compatible","peak_mismatch","all_sources_joint","DH_delta_peak","VH_delta_peak","gamma",
             "sequential_both_endpoints_ge6"] if k in d]
        if keep:lines += ["\n## "+filename,"```\n"+d[keep].head(80).to_string(index=False)+"\n```"]
    p=out/"REPORT.md";p.write_text("\n\n".join(lines)+"\n")
    return {"status":"REVIEW_REQUIRED","path":str(p)}

def handoff(c,cp,out):
    """Source handoff is not contingent on pharmacology success; annotations make that explicit."""
    verify(c,cp,out);src=read(out/"sources.csv");b=read(out/"baseline.csv.gz")
    src["operator_supported_this_panel"]=False;src["source_status"]="pooled_CONTROL_compatible_strict_Core"
    if (out/"locked_MFA.json").exists():
        lk=json.loads((out/"locked_MFA.json").read_text());s=json.loads((out/"audits"/lk["candidate_id"]/"basin_summary.json").read_text())
        src["operator_mapping_id"]=lk["candidate_id"]
        src["cohort_peak_compatible"]=s["center_peak_compatible"]
        src["MFA_basin_supported"]=s["basin_supported"]
        pp=read(out/"audits"/lk["candidate_id"]/"center_source_profiles.csv")
        cols=["sid","strict_n","predictive_n","all_seven_features"]
        src=src.merge(pp[cols],on="sid",validate="one_to_one")
        src["operator_supported_this_panel"]=((src[lk["lane"]+"_n"]==6)&s["center_peak_compatible"]&s["basin_supported"])
        src["independent_biological_validation"]=False
        src["endpoint_classifier"]="NOT_RECOMPUTED_FOR_NEW_POINTS"
    csv(src,out/"PIPELINE2_source_registry.csv");csv(b,out/"PIPELINE2_frozen_CONTROL_profiles.csv.gz")
    return {"status":"HANDOFF_WITH_EXPLICIT_LABELS","sources":len(src),
            "operator_supported_full_profiles":int(src.operator_supported_this_panel.sum()),
            "clinical_or_molecular_identity_claim":False}
