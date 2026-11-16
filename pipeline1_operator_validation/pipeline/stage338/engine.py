from __future__ import annotations
import json, time, traceback, contextlib, os, signal
from concurrent.futures import ProcessPoolExecutor, wait, FIRST_COMPLETED
from pathlib import Path
import numpy as np
import pandas as pd
from .core import *

_CTX=None

@contextlib.contextmanager
def deadline(seconds):
    old=signal.getsignal(signal.SIGALRM)
    def timed(*_):raise TimeoutError(f"ODE exceeded {seconds} seconds")
    signal.signal(signal.SIGALRM,timed);signal.alarm(int(seconds))
    try:yield
    finally:signal.alarm(0);signal.signal(signal.SIGALRM,old)

def initialize(c,cp,out,scope=None):
    global _CTX
    from stage337.replay import installed_runtime
    old=json.loads(Path(c["profile_config"]).read_text())
    src=source_panel(Path(old["source_manifest"]));b=baseline(Path(old["baseline_profiles"]),src)
    if scope:
        src=src.loc[src.sid.isin(scope)].copy();b=b.loc[b.sid.isin(scope)].copy()
    _CTX=(c,Path(out),src,b,installed_runtime(),digest(json.loads((Path(out)/"contract.json").read_text())))

def simulate_record(ctx, pt, s, st, q_override=None):
    c,out,src,b,rt,signature=ctx
    q=q_override or pt["condition"]
    op={k:float(pt.get(k,DEFAULTS[k])) for k in PARAMS}
    if pt.get("maps"):op=pt["maps"][s.r]
    after=pt.get("gamma")
    effective=dict(op)
    if after is not None:effective["gki_factor"]=op["gki_factor"]*float(after)
    r={"source_configuration_id":s.sid,"expected_phenotype":s.r,
       "target_current_na":int(st.current),"target_condition":q,
       "operator_family":pt["family"],"operator_point_id":pt["point_id"],**effective}
    t=time.monotonic()
    try:
        pars=rt.set_stimulation(s.to_dict(),float(st.Kbath_middle_mM),float(st.epsilon_effective_stim))
        pars=rt.apply_effective_operator(pars,op)
        if after is not None:pars=rt.apply_effective_operator(pars,{"gki_factor":float(after)})
        with deadline(c["solver_timeout_s"]):
            sim,m=rt.simulate_metrics(pars,q,int(st.current),float(c["dt_ms"]))
        require(isinstance(m,dict),"Metrics must be a dictionary")
        require("physical_sanity_pass" in m,"Runtime has no physical_sanity_pass")
        # Canonical features only. Never combine conflicting V_* and bare aliases.
        for f in FEATURES:r[f]=float(feature(pd.DataFrame([m]),f,required=True).iloc[0])
        r["physical_sanity_pass"]=bools([m["physical_sanity_pass"]]).iloc[0]
        r["simulation_ok"]=True;r["error"]=""
    except (KeyboardInterrupt,SystemExit):raise
    except Exception as e:
        r.update({f:np.nan for f in FEATURES})
        r.update(simulation_ok=False,physical_sanity_pass=False,error=f"{type(e).__name__}: {e}")
    r["seconds"]=time.monotonic()-t
    return r

def _run_point(pt):
    c,out,src,b,rt,contract_hash=_CTX
    phase=pt["stage"]
    dest=out/"checkpoints"/phase;dest.mkdir(parents=True,exist_ok=True)
    target=dest/(pt["point_id"]+".csv.gz");receipt=dest/(pt["point_id"]+".receipt.json")
    expected=digest({"contract":contract_hash,"point":pt,"sources":sorted(src.sid.tolist())})
    if target.exists() and receipt.exists():
        rec=json.loads(receipt.read_text())
        require(rec["job"]==expected and rec["sha256"]==sha(target),f"Changed checkpoint {target}")
        return rec
    partial=dest/(pt["point_id"]+".partial.json")
    if partial.exists():
        par=json.loads(partial.read_text());require(par["job"]==expected,"Wrong partial checkpoint design")
        rows=par["rows"]
    else:rows=[]
    done={(r["source_configuration_id"],int(r["target_current_na"])) for r in rows}
    for _,s in src.iterrows():
        for _,st in b.loc[b.sid.eq(s.sid)].sort_values("current").iterrows():
            if (s.sid,int(st.current)) in done:continue
            rows.append(simulate_record(_CTX,pt,s,st))
        atomic_json({"job":expected,"rows":rows},partial)
    raw=pd.DataFrame(rows)
    require(len(raw)==len(src)*6 and not raw.duplicated(["source_configuration_id","target_current_na"]).any(),
            "Incomplete/duplicate job")
    csv(raw,target)
    rec={"job":expected,"path":str(target),"sha256":sha(target),"rows":len(raw),
         "n_errors":int((~bools(raw.simulation_ok)).sum()),"point_id":pt["point_id"],
         "stage":phase,"seconds":float(raw.seconds.sum())}
    atomic_json(rec,receipt)
    if partial.exists():partial.unlink()
    return rec

def run_points(c,cp,out,points,workers=1,scope=None):
    require(1<=workers<=8,"Choose 1 to 8 workers; 1 is the conservative default")
    verify(c,cp,out);require(not points.point_id.duplicated().any(),"Duplicate planned points")
    # Convert NaN optional dataframe fields to absence, not non-JSON floating sentinels.
    jobs=[]
    for r in points.to_dict("records"):
        jobs.append({k:v for k,v in r.items() if not (v is None or isinstance(v,float) and np.isnan(v))})
    recs=[]
    def collect(iterator):
        for i,r in enumerate(iterator):
            recs.append(r)
            print(f'  {i+1}/{len(jobs)} {r["point_id"]}: rows={r["rows"]}, errors={r["n_errors"]}',flush=True)
            # Stop at the first job with solver/runtime errors. Such rows remain archived.
            require(r["n_errors"]==0,f'Simulation error(s); inspect {r["path"]}. Do not skip failed sources.')
    if workers==1:
        initialize(c,cp,out,scope);collect(map(_run_point,jobs))
    else:
        # Bounded submission: a failure must not leave thousands of queued ODE jobs
        # running while the executor waits to shut down.
        ex=ProcessPoolExecutor(max_workers=workers,initializer=initialize,initargs=(c,cp,out,scope))
        pending={};it=iter(jobs)
        try:
            for _ in range(min(len(jobs),2*workers)):
                j=next(it);pending[ex.submit(_run_point,j)]=j["point_id"]
            while pending:
                done,_=wait(pending,return_when=FIRST_COMPLETED)
                for ftr in done:
                    pending.pop(ftr)
                    r=ftr.result();recs.append(r)
                    print(f'  {len(recs)}/{len(jobs)} {r["point_id"]}: rows={r["rows"]}, errors={r["n_errors"]}',flush=True)
                    require(r["n_errors"]==0,f'Simulation error(s); inspect {r["path"]}. Do not skip failed sources.')
                    j=next(it,None)
                    if j is not None:pending[ex.submit(_run_point,j)]=j["point_id"]
        except BaseException:
            for ftr in pending:ftr.cancel()
            ex.shutdown(wait=True,cancel_futures=True)
            raise
        else:ex.shutdown(wait=True)
    verify(c,cp,out)
    order={j["point_id"]:i for i,j in enumerate(jobs)}
    return sorted(recs,key=lambda r:order[r["point_id"]])

def probe(c,cp,out):
    """Verify the full-panel replay and construct the canonical CONTROL baseline.

    Upstream Stage 3.3 intentionally used two temporal resolutions:
      * stimulation/source qualification: stimulation_dt_ms;
      * operator simulations: simulation_dt_ms.

    The frozen source-current table therefore remains authoritative for source
    qualification and stimulation coordinates, but its derived features are not
    the correct numerical baseline for within-source operator-effect contrasts.
    This stage preserves that upstream table unchanged and builds a separate
    operator-resolution CONTROL feature table from the fresh v337.2 replay.

    All saved MFA features must reproduce under the current operator runtime.
    CONTROL replay must contain all seven features for all 20 x 6 source-current
    rows.  The difference versus the qualification-resolution frozen table is
    audited, not silently treated as feature-extraction drift.
    """
    verify(c,cp,out)
    old=json.loads(Path(c["profile_config"]).read_text());src=source_panel(Path(old["source_manifest"]))
    base_cfg=json.loads(Path(old["base_config"]).read_text())
    operator_dt=float(old["dt_ms"])
    upstream_operator_dt=float(base_cfg.get("simulation_dt_ms",operator_dt))
    qualification_dt=float(base_cfg.get("stimulation_dt_ms",np.nan))
    require(abs(operator_dt-upstream_operator_dt)<=1e-12,
            "Stage337 replay dt_ms differs from the upstream Stage33 simulation_dt_ms; create a reviewed adapter, do not proceed")
    candidates=[];audit_frames=[]
    root=Path(c["previous_results"])/"trace_overlay_v3372"
    frozen=baseline(Path(old["baseline_profiles"]),src)
    for f in root.glob("*/replay_feature_check.csv"):
        d=read(f)
        need={"sid","q","current","feature","available_in_both","numerically_reproduced","saved","replay","absolute_difference"}
        if not need.issubset(d):continue
        peak=d.loc[d.feature.eq(PEAK)].copy()
        complete=(set(d.sid.astype(str))==set(src.sid.astype(str)) and len(peak)==len(src)*12 and
                  peak.groupby(["sid","q"]).current.nunique().eq(6).all())
        if not complete:continue
        drug=d.loc[d.q.ne("CONTROL") & bools(d.available_in_both)].copy()
        drug_ok=bool(len(drug)==len(src)*6*len(FEATURES) and
                     set(drug.feature)==set(FEATURES) and bools(drug.numerically_reproduced).all())
        ctrl=d.loc[d.q.eq("CONTROL")].copy()
        ctrl_ok=bool(len(ctrl)==len(src)*6*len(FEATURES) and set(ctrl.feature)==set(FEATURES) and
                     bools(ctrl.available_in_both).all() and
                     np.isfinite(pd.to_numeric(ctrl.replay,errors="coerce")).all())
        if ctrl_ok:
            x=ctrl.copy();x["candidate_id"]=f.parent.name
            x["qualification_dt_ms"]=qualification_dt;x["operator_dt_ms"]=operator_dt
            audit_frames.append(x[["candidate_id","sid","current","feature","saved","replay","absolute_difference",
                                   "numerically_reproduced","qualification_dt_ms","operator_dt_ms"]])
        if drug_ok and ctrl_ok:
            candidates.append({"file":str(f.resolve()),"sha256":sha(f),"candidate_id":f.parent.name,
                               "n_drug_checks":len(drug),"n_control_checks":len(ctrl),
                               "drug_all7_strictly_reproduced":True,"control_all7_available":True})
    if audit_frames:
        csv(pd.concat(audit_frames,ignore_index=True),out/"CONTROL_resolution_alignment_audit.csv")
    require(candidates,
            "No complete 20-source operator-runtime replay found. Need 840 CONTROL and 840 MFA feature checks with all MFA checks numerically reproduced. Inspect replay_feature_check.csv.")
    evidence=sorted(candidates,key=lambda x:x["file"])
    ref=read(Path(evidence[0]["file"]))
    ctrl=ref.loc[ref.q.eq("CONTROL") & bools(ref.available_in_both),["sid","current","feature","replay"]].copy()
    require(len(ctrl)==len(src)*6*len(FEATURES),"CONTROL replay reference is not 20 x 6 x 7")
    wide=ctrl.pivot(index=["sid","current"],columns="feature",values="replay").reset_index()
    require(set(FEATURES).issubset(wide.columns),"CONTROL replay missing one or more canonical seven features")
    stim=frozen[["sid","r","current","Kbath_middle_mM","epsilon_effective_stim"]].copy()
    canon=stim.merge(wide,on=["sid","current"],how="left",validate="one_to_one")
    require(len(canon)==len(src)*6 and np.isfinite(canon[list(FEATURES)].to_numpy(dtype=float)).all(),
            "Canonical operator-resolution CONTROL baseline contains missing features")
    canon["operator_simulation_dt_ms"]=operator_dt
    canon["qualification_stimulation_dt_ms"]=qualification_dt
    canon["feature_provenance"]="stage33.runtime.simulate_metrics CONTROL at operator simulation_dt_ms"
    csv(canon,out/"operator_resolution_CONTROL_baseline.csv.gz")
    from stage337.replay import installed_runtime
    rt=installed_runtime()
    outp={"status":"PASS","evidence":evidence,"runtime_file":str(Path(rt.__file__).resolve()),
          "runtime_sha256":sha(Path(rt.__file__)),"contract":digest(json.loads((out/"contract.json").read_text())),
          "operator_simulation_dt_ms":operator_dt,"qualification_stimulation_dt_ms":qualification_dt,
          "canonical_CONTROL_sha256":sha(out/"operator_resolution_CONTROL_baseline.csv.gz"),
          "meaning":"MFA saved predictions reproduce with current operator runtime. CONTROL effect baseline is reconstructed with the same CONTROL protocol, simulation_dt_ms and feature extractor used by operator simulations; the original frozen source table remains unchanged for source qualification/stimulation coordinates."}
    atomic_json(outp,out/"probe.json");return outp

def require_probe(out):
    p=out/"probe.json";require(p.exists(),"Run probe before heavy ODE")
    d=json.loads(p.read_text())
    require(d["status"]=="PASS" and d["contract"]==digest(json.loads((out/"contract.json").read_text())),
            "Probe contract mismatch")
    for e in d["evidence"]:require(sha(Path(e["file"]))==e["sha256"],"Replay evidence changed")
    require((out/"operator_resolution_CONTROL_baseline.csv.gz").exists() and
            sha(out/"operator_resolution_CONTROL_baseline.csv.gz")==d["canonical_CONTROL_sha256"],
            "Canonical operator-resolution CONTROL baseline changed")

def smoke(c,cp,out):
    """Verify current-runtime determinism using the CONTROL protocol itself.

    The original v338/v338.1 smoke accidentally reused MFA reference jobs whose
    ``condition`` field remained MFA, then compared those trajectories with a
    CONTROL reference.  CONTROL and MFA have different protocol timing, so that
    comparison was invalid.  Here the identity jobs are explicitly executed as
    CONTROL and compared with the canonical operator-resolution CONTROL replay.
    """
    require_probe(out)
    src=read(out/"sources.csv")
    scope=src.sort_values("sid").groupby("r").head(2).sid.tolist()
    p=design(c);jobs=p.loc[p.stage.eq("reference")].copy()
    jobs["stage"]="smoke";jobs["condition"]="CONTROL";jobs=jobs.head(2)
    recs=run_points(c,cp,out,jobs,scope=scope)
    rr=operator_control_baseline(out,src)
    rr=rr.loc[rr.sid.isin(scope),["sid","current",*FEATURES]].copy()
    rr=rr.rename(columns={f:"ref__"+f for f in FEATURES})
    check=[];diff_rows=[]
    for rec in recs:
        d=read(Path(rec["path"]))
        require(d.target_condition.eq("CONTROL").all(),"Smoke job did not execute the CONTROL protocol")
        z=d.merge(rr,left_on=["source_configuration_id","target_current_na"],right_on=["sid","current"],validate="many_to_one")
        for f in FEATURES:
            x=pd.to_numeric(z[f],errors="coerce");y=pd.to_numeric(z["ref__"+f],errors="coerce")
            require(np.array_equal(np.isfinite(x),np.isfinite(y)),f"Missingness changed for {f}")
            mask=np.isfinite(x)&np.isfinite(y)
            if mask.any():
                ok=np.isclose(x[mask],y[mask],rtol=1e-5,atol=1e-6)
                check.extend(ok.tolist())
                for a,bv,good in zip(x[mask],y[mask],ok):
                    diff_rows.append({"feature":f,"new":float(a),"reference":float(bv),
                                      "absolute_difference":abs(float(a)-float(bv)),"reproduced":bool(good)})
    csv(pd.DataFrame(diff_rows),out/"smoke_reproducibility_audit.csv")
    require(check and all(check),"Current CONTROL runtime is not deterministic against the fresh CONTROL replay reference. Inspect smoke_reproducibility_audit.csv before proceeding.")
    secs=sum(r["seconds"] for r in recs)/sum(r["rows"] for r in recs)
    d={"status":"PASS","condition_checked":"CONTROL","simulation_rows":sum(r["rows"] for r in recs),
       "seconds_per_simulation":secs,"one_worker_screen_hours_estimate":secs*1229520/3600,
       "prediction":"rough estimate; difficult parameter regions can be slower",
       "reference":"canonical operator-resolution CONTROL baseline; same stage33 runtime/protocol/dt/feature extractor as heavy operator simulations"}
    atomic_json(d,out/"smoke.json");return d

def screen(c,cp,out,budget,workers,approve):
    require(approve,"--approve-heavy required")
    require_probe(out);require((out/"smoke.json").exists(),"Run smoke before the heavy screen")
    gp=out/"reachability_gate.json"
    require(gp.exists(),"Run reachability before the heavy screen")
    gate=json.loads(gp.read_text())
    require(gate["status"]=="PROCEED_CONDITIONALLY",
            "STOP_REVIEW_REQUIRED: the all-source boundary/reachability audit did not reach the "
            "necessary cohort peak ranges. More density is not yet justified. Read reachability_gate.json.")
    verify(c,cp,out);p=out/"screen_design.csv"
    df=design(c)
    if p.exists():
        old=read(p);require(old.point_id.tolist()==df.point_id.tolist(),"Screen design changed")
        df=old
    else:csv(df,p)
    df=read(p)
    selected=select_screen(df,budget)
    rec=run_points(c,cp,out,selected,workers)
    atomic_json({"budget":str(budget),"points":len(selected),"rows":sum(r["rows"] for r in rec)},
                out/f"screen_{budget}_complete.json")
    return {"status":"PASS","budget":str(budget),"points":len(selected),"rows":len(selected)*120}

def load_available(c,cp,out,kind="all"):
    verify(c,cp,out)
    old=json.loads(Path(c["profile_config"]).read_text())
    src=source_panel(Path(old["source_manifest"]));b=operator_control_baseline(out,src)
    reg=registry(Path(old["uncertainty_registry"]))
    plans=[out/"screen_design.csv"]
    if kind=="all":plans += [out/"refine_design.csv",out/"ray_design.csv"]
    points=[];profiles=[]
    for plan in plans:
        if not plan.exists():continue
        df=read(plan)
        for _,p in df.iterrows():
            dest=out/"checkpoints"/str(p.stage)/(p.point_id+".csv.gz")
            rp=dest.with_name(p.point_id+".receipt.json")
            if not dest.exists() or not rp.exists():continue
            rec=json.loads(rp.read_text());require(sha(dest)==rec["sha256"],f"Corrupted job {dest}")
            cache=out/"score_cache"/(p.point_id+".csv.gz");ap=cache.with_suffix(".hash.json")
            if cache.exists() and ap.exists() and json.loads(ap.read_text())["raw_sha"]==rec["sha256"]:
                pp=read(cache)
            else:
                raw=read(dest);pp,_=score_raw(raw,src,b,reg)
                csv(pp,cache);atomic_json({"raw_sha":rec["sha256"]},ap)
            require(pp.sid.nunique()==len(src),"Mixed cohort in heavy result")
            profiles.append(pp);points.append(p.to_dict())
    require(profiles,"No completed main-panel points available")
    po=pd.DataFrame(points);pr=pd.concat(profiles,ignore_index=True)
    return pr,po

def analyze(c,cp,out,kind="all"):
    profiles,points=load_available(c,cp,out,kind)
    rs=region_scores(profiles,points);t=read(out/"peak_targets.csv")
    cand=candidate_search(rs,t,c)
    csv(profiles,out/"source_profiles.csv.gz");csv(rs,out/"point_regions.csv.gz")
    csv(cand,out/"candidates.csv.gz")
    best=rank(cand).groupby(["lane","hypothesis"]).head(1)
    csv(best,out/"leaders.csv")
    csv(rank(cand.loc[cand.peak_compatible]).groupby(["lane","hypothesis"]).head(1),out/"signature_compatible.csv")
    # Region-wise change range: helps expose structural inability vs poor global balance.
    rr=rs.groupby("r").agg(min_delta=("delta_peak","min"),max_delta=("delta_peak","max"),
                          max_predictive_ge6=("predictive_ge6","max"),max_strict_ge6=("strict_ge6","max"))
    csv(rr.reset_index(),out/"reachable_region_ranges.csv")
    atomic_json({"points":points.point_id.nunique(),"n_sources":profiles.sid.nunique(),
                 "kind":kind,"candidate_sha":sha(out/"candidates.csv.gz"),"points_sha":sha(out/"point_regions.csv.gz")},
                out/"analysis_receipt.json")
    return {"status":"PASS","n_points":points.point_id.nunique(),"best":best[
        ["lane","hypothesis","balanced_ge6","peak_compatible","all_sources_joint"]].to_dict("records")}

def select_directions(rs,c,t):
    selected=[]
    for fam,g in rs.groupby("family"):
        scores=[]
        for r in ["DH","VH"]:
            gr=g.loc[g.r.eq(r)]
            z=pool(gr,"predictive",target_dict(t)["delta_"+r],12)
            scores += z.to_dict("records")
        choices=pd.DataFrame(scores).drop_duplicates("point_id")
        # Seed pool contains acceptance and signature leaders. Farthest-of-pool chooses
        # 2 local directions; diversity shapes compute allocation, NOT source eligibility.
        chosen=[]
        for _,row in choices.iterrows():
            u=to_unit(fam,row)
            if not chosen or min(np.linalg.norm(u-to_unit(fam,x)) for x in chosen)>.08:
                chosen.append(row.to_dict())
            if len(chosen)>=c["ray_directions_per_family"]:break
        for x in chosen:selected.append(x)
    return pd.DataFrame(selected)

def plan_followups(c,cp,out):
    require((out/"screen_full_complete.json").exists(),"Complete the declared global budget first")
    analyze(c,cp,out,kind="screen")
    rs=read(out/"point_regions.csv.gz");t=read(out/"peak_targets.csv")
    seeds=select_directions(rs,c,t);csv(seeds,out/"selected_directions.csv")
    refinements=[];rays=[]
    for i,s in seeds.iterrows():
        fam=s.family;op={k:float(s[k]) for k in PARAMS};u=to_unit(fam,op)
        us=qmc.Sobol(len(u),scramble=True,seed=c["seed"]+88000+i).random_base2(int(np.log2(c["local_points_per_direction"])))
        lo=np.maximum(0,u-.10);hi=np.minimum(1,u+.10)
        for j,v in enumerate(lo+us*(hi-lo)):
            refinements.append(point(fam,from_unit(fam,v),"refine",origin=s.point_id,index=j))
        for lam in np.linspace(0,1,c["ray_steps"]):
            rays.append(point(fam,ray(op,float(lam)),"rays",ray_id=s.point_id,lam=float(lam)))
    for name,data in [("refine_design.csv",refinements),("ray_design.csv",rays)]:
        d=pd.DataFrame(data);p=out/name
        if p.exists():require(read(p).point_id.tolist()==d.point_id.tolist(),"Follow-up plan already frozen differently")
        else:csv(d,p)
    return {"status":"PLANS_FROZEN","directions":len(seeds),"refinement_rows":len(refinements)*120,
            "ray_rows":len(rays)*120}

def followup(c,cp,out,which,workers,approve):
    require(approve,"--approve-heavy required")
    path=out/("refine_design.csv" if which=="refine" else "ray_design.csv")
    require(path.exists(),"Run plan-followups first")
    recs=run_points(c,cp,out,read(path),workers)
    return {"status":"PASS","phase":which,"points":len(recs),"rows":sum(r["rows"] for r in recs)}

def previous_reachability(c,cp,out):
    verify(c,cp,out)
    prior=Path(c["previous_results"]);target=target_dict(read(out/"peak_targets.csv"))
    rows=[]
    for ds in ["convergence","pilot","mfa_ray","old_mfa"]:
        p=prior/(ds+"_point_regions.csv.gz")
        if not p.exists():continue
        d=read(p);d=d.loc[d.q.eq("MFA")]
        for r,g in d.groupby("r"):
            v=pd.to_numeric(g["delta_"+PEAK],errors="coerce").dropna()
            t=target["delta_"+r]
            rows.append({"dataset":ds,"region":r,"n_points":len(g),"n_sources_per_point":int(g.n_sources.iloc[0]),
                         "min_model_change":float(v.min()),"max_model_change":float(v.max()),
                         "target_low":t["bootstrap_ci_low"],"target_high":t["bootstrap_ci_high"],
                         "sampled_range_overlaps_target":bool(v.min()<=t["bootstrap_ci_high"] and v.max()>=t["bootstrap_ci_low"])})
    csv(pd.DataFrame(rows),out/"previous_search_reachability.csv")
    return {"status":"DESCRIPTIVE_AUDIT","rows":rows,
            "interpretation":"Sample extrema are not mathematical bounds or independent evidence."}

def reachability(c,cp,out,workers,approve):
    require(approve,"--approve-ode required for the small all-source boundary audit")
    require_probe(out);require((out/"smoke.json").exists(),"Run smoke first")
    import itertools
    points=[]
    for fam,active in FAMILIES.items():
        for i,u in enumerate(itertools.product([0.,1.],repeat=len(active))):
            points.append(point(fam,from_unit(fam,u),"reachability",index=i))
    df=pd.DataFrame(points);csv(df,out/"reachability_design.csv")
    recs=run_points(c,cp,out,df,workers)
    old=json.loads(Path(c["profile_config"]).read_text())
    src=source_panel(Path(old["source_manifest"]));b=operator_control_baseline(out,src)
    reg=registry(Path(old["uncertainty_registry"]));frames=[]
    for rec in recs:
        pp,_=score_raw(read(Path(rec["path"])),src,b,reg);frames.append(pp)
    p=pd.concat(frames,ignore_index=True);rs=region_scores(p,df)
    csv(rs,out/"reachability_point_regions.csv")
    t=read(out/"peak_targets.csv");td=target_dict(t);ranges={}
    ok=True
    for r,g in rs.groupby("r"):
        v=g.delta_peak.dropna();lo=td["delta_"+r]["bootstrap_ci_low"];hi=td["delta_"+r]["bootstrap_ci_high"]
        ov=bool(len(v) and v.min()<=hi and v.max()>=lo)
        ok &= ov
        ranges[r]={"minimum":float(v.min()),"maximum":float(v.max()),"target_low":lo,"target_high":hi,"overlap":ov}
    candidates=candidate_search(rs,t,c);csv(candidates,out/"reachability_candidates.csv")
    gate={"status":"PROCEED_CONDITIONALLY" if ok else "STOP_REVIEW_REQUIRED",
          "cohort":"all20_fixed_sources","source_count":len(src),"point_count":len(df),
          "regions":ranges,"any_tested_joint_peak_compatible":bool(candidates.peak_compatible.any()),
          "reason":"A necessary empirical reachability check, not proof of feasibility or impossibility.",
          "no_new_bound_or_acceptance_relaxation":True}
    atomic_json(gate,out/"reachability_gate.json")
    return gate
