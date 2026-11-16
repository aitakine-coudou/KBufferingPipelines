"""Condition-aware, checkpointed numerical adapter to the installed stage33 runtime."""
from __future__ import annotations
import contextlib
from concurrent.futures import ProcessPoolExecutor, wait, FIRST_COMPLETED
import signal
import time
from pathlib import Path
import numpy as np
import pandas as pd
from .common import *

_CTX=None

@contextlib.contextmanager
def timeout(seconds):
    old=signal.getsignal(signal.SIGALRM)
    def stop(*args):raise TimeoutError(f"ODE exceeded {seconds} seconds")
    signal.signal(signal.SIGALRM,stop);signal.alarm(int(seconds))
    try:yield
    finally:signal.alarm(0);signal.signal(signal.SIGALRM,old)


def context(c,out):
    from stage337.replay import installed_runtime
    return {"c":c,"out":Path(out),"rt":installed_runtime(),
            "sources":read(Path(out)/"sources.csv").set_index("sid",drop=False),
            "stim":read(Path(out)/"stimulation_profiles.csv.gz").set_index(["sid","current"],drop=False),
            "operators":read(Path(out)/"frozen_operators.csv").set_index("operator_id"),
            "contract_hash":digest(readj(Path(out)/"contract.json"))}


def simulate(ctx,job,current,with_trace=False):
    c=ctx["c"];rt=ctx["rt"];s=ctx["sources"].loc[job["sid"]];st=ctx["stim"].loc[(job["sid"],int(current))]
    q=job["condition"]
    require(q in ["CONTROL","MFA","BARIUM"],"Undeclared protocol")
    op=DEFAULTS.copy() if q=="CONTROL" else normalized_operator(ctx["operators"].loc[job["operator_id"]].to_dict())
    gamma=job.get("gamma")
    require((q=="BARIUM")== (gamma is not None),"Incremental gamma belongs only to BARIUM protocol")
    if gamma is not None:require(0<=gamma<=1,"Invalid Kir factor")
    start=time.monotonic()
    row={"sid":str(job["sid"]),"r":str(s.r),"current":int(current),"q":q,
         "operator_id":job["operator_id"],"gamma":gamma,**op}
    try:
        pars=rt.set_stimulation(s.to_dict(),float(st.Kbath_middle_mM),float(st.epsilon_effective_stim))
        if q!="CONTROL":pars=rt.apply_effective_operator(pars,op)
        gki_before=float(pars["gki"]) if "gki" in pars else np.nan
        if q=="BARIUM":
            # Only the incremental gKir operator follows the once-applied MFA map.
            pars=rt.apply_effective_operator(pars,{"gki_factor":float(gamma)})
            row["gki_factor"]=float(gamma)
            if np.isfinite(gki_before):require(np.isclose(float(pars["gki"]),gki_before*gamma,rtol=1e-12,atol=0),"Kir composition differs from gamma * post-MFA gKir")
        row["post_MFA_gki"]=gki_before;row["simulated_gki"]=float(pars.get("gki",np.nan))
        with timeout(c["timeout_s"]): sim,met=rt.simulate_metrics(pars,q,int(current),float(c["dt_ms"]))
        require(isinstance(met,dict) and "physical_sanity_pass" in met,"Missing runtime physical sanity flag")
        frame=pd.DataFrame([met])
        for f in FEATURES:row[f]=float(feature(frame,f,required=True).iloc[0])
        row.update(simulation_ok=True,physical=bool(bools([met["physical_sanity_pass"]]).iloc[0]),error="")
        trace=None
        if with_trace:
            dd=sim["details"];times=np.asarray(dd["t_s"],float);volts=np.asarray(dd["V"],float)
            onset=float(met.get("onset_s",np.nan));bv=float(met.get("V_baseline_mV",met.get("baseline_mV",np.nan)))
            require(np.isfinite(onset) and np.isfinite(bv),"Trace onset/baseline metadata missing; cannot invent alignment")
            trace=pd.DataFrame({"t_s":times,"relative_t_s":times-onset,"V_mV":volts,
                                "depolarization_mV":volts-bv,"sid":s.sid,"r":s.r,"q":q,"current":int(current)})
        row["seconds"]=time.monotonic()-start
        return row,trace
    except (KeyboardInterrupt,SystemExit):raise
    except Exception as exc:
        row.update({f:np.nan for f in FEATURES});row.update(simulation_ok=False,physical=False,
                     seconds=time.monotonic()-start,error=f"{type(exc).__name__}: {exc}")
        return row,None


def jobid(job):return "J"+digest(job)[:28]

def run_one(ctx,job,retry_failed=False):
    dest=ctx["out"]/"checkpoints"/job["condition"];dest.mkdir(parents=True,exist_ok=True)
    jid=jobid(job);p=dest/(jid+".csv.gz");rp=dest/(jid+".json");partial=dest/(jid+".partial.json")
    signature=digest({"contract":ctx["contract_hash"],"job":job})
    if p.exists() and rp.exists():
        rec=readj(rp);require(rec["job_hash"]==signature and rec["sha256"]==sha(p),f"Checkpoint altered: {p}")
        if rec["n_errors"] and retry_failed:
            archive=dest/"failed_archives"/(jid+"_"+str(time.time_ns()));archive.mkdir(parents=True)
            p.rename(archive/p.name);rp.rename(archive/rp.name)
        else:return rec
    if partial.exists():
        saved=readj(partial);require(saved["job_hash"]==signature,"Partial checkpoint belongs to different inputs")
        rows=saved["rows"]
    else:rows=[]
    done={r["current"] for r in rows}
    for cur in CURRENTS:
        if cur in done:continue
        row,_=simulate(ctx,job,cur);rows.append(row)
        atomic_json({"job_hash":signature,"rows":rows},partial)
    raw=pd.DataFrame(rows)
    require(len(raw)==6 and set(raw.current)==set(CURRENTS),"Corrupt six-current job")
    csv(raw,p)
    rec={"job":job,"job_hash":signature,"sha256":sha(p),"path":str(p),"rows":6,
         "n_errors":int((~bools(raw.simulation_ok)).sum()),"seconds":float(raw.seconds.sum())}
    atomic_json(rec,rp);partial.unlink(missing_ok=True);return rec


def init_worker(c,out,retry):
    global _CTX
    _CTX=(context(c,out),retry)

def worker(job):return run_one(_CTX[0],job,_CTX[1])


def run_jobs(c,cp,out,jobs,workers=1,retry_failed=False):
    verify(c,cp,out);check_seal(out,"freeze")
    require(1<=workers<=8,"Choose 1..8 processes; one is the tested conservative default")
    require(len({jobid(j) for j in jobs})==len(jobs),"Duplicate numerical jobs")
    results=[]
    def accept(rec):
        results.append(rec)
        print(f"{len(results)}/{len(jobs)} {rec['job']['condition']} {rec['job']['sid']} gamma={rec['job'].get('gamma')} errors={rec['n_errors']}",flush=True)
        require(rec["n_errors"]==0,f"ODE/extraction error archived in {rec['path']}. Do not drop this source. Retry only after investigation with --retry-failed.")
    if workers==1:
        ctx=context(c,out)
        for job in jobs:accept(run_one(ctx,job,retry_failed))
    else:
        import multiprocessing as mp
        pool=ProcessPoolExecutor(max_workers=workers,mp_context=mp.get_context("spawn"),
                                 initializer=init_worker,initargs=(c,str(out),retry_failed))
        pending={};it=iter(jobs)
        try:
            for _ in range(min(2*workers,len(jobs))):
                j=next(it);pending[pool.submit(worker,j)]=j
            while pending:
                done,_=wait(pending,return_when=FIRST_COMPLETED)
                for f in done:
                    pending.pop(f);accept(f.result());j=next(it,None)
                    if j is not None:pending[pool.submit(worker,j)]=j
        except BaseException:
            for f in pending:f.cancel()
            pool.shutdown(wait=True,cancel_futures=True);raise
        else:pool.shutdown(wait=True)
    verify(c,cp,out)
    return results


def mfa_jobs(out):
    d=read(out/"simulation_sources.csv")
    return [{"condition":"MFA","operator_id":r.operator_id,"sid":r.sid} for r in d.itertuples()]

def ba_jobs(c,out):
    return [{**j,"condition":"BARIUM","gamma":float(g)} for j in mfa_jobs(out) for g in c["gamma_values"]]


def compare_replay(new,ref,c,keys):
    require(not new.duplicated(keys).any() and not ref.duplicated(keys).any(),"Duplicate replay keys")
    z=new.merge(ref,on=keys,suffixes=("_new","_ref"),how="outer",validate="one_to_one",indicator=True)
    require(z._merge.eq("both").all(),"Replay and reference source/current sets differ")
    rows=[]
    for _,r in z.iterrows():
        for f in FEATURES:
            a=float(r[f+"_new"]);b=float(r[f+"_ref"])
            ok=(np.isnan(a) and np.isnan(b)) or np.isclose(a,b,rtol=c["replay_rtol"],atol=c["replay_atol"])
            rows.append({**{k:r[k] for k in keys},"feature":f,"fresh":a,"reference":b,
                         "absolute_difference":abs(a-b),"reproduced":bool(ok)})
    return pd.DataFrame(rows)


def replay_acceptance_stability(scored, refs):
    """Compare first-layer decisions, separately from exact historical feature replay.

    Historical Stage337/338 feature rows remain immutable provenance.  Fresh MFA rows
    generated with the current installed runtime become the canonical numerical starting
    state for the Barium branch *only if* every admitted source/current retains the same
    simulation/physical status and expected-region strict/predictive acceptance decision.
    """
    keys=["operator_id","sid","current"]
    keep=keys+["simulation_ok","physical","expected_strict","expected_predictive","expected_nfeatures"]
    z=scored[keep].merge(refs[keep],on=keys,suffixes=("_new","_ref"),how="outer",validate="one_to_one",indicator=True)
    require(z._merge.eq("both").all(),"Fresh and historical MFA replay key sets differ")
    for col in ["simulation_ok","physical","expected_strict","expected_predictive"]:
        z[col+"_same"]=bools(z[col+"_new"])==bools(z[col+"_ref"])
    z["seven_features_new"]=pd.to_numeric(z["expected_nfeatures_new"],errors="coerce").eq(7)
    z["seven_features_ref"]=pd.to_numeric(z["expected_nfeatures_ref"],errors="coerce").eq(7)
    z["stable_first_layer"]=(z["simulation_ok_same"]&z["physical_same"]&
        z["expected_strict_same"]&z["expected_predictive_same"]&
        z["seven_features_new"]&z["seven_features_ref"])
    return z.drop(columns=["_merge"])


def verify_mfa(c,cp,out,workers=1,retry_failed=False):
    verify(c,cp,out);check_seal(out,"freeze")
    src=read(out/"sources.csv")
    # CONTROL uses CONTROL timing, never a nominal identity point under MFA timing.
    jobs=[{"condition":"CONTROL","operator_id":"IDENTITY","sid":sid} for sid in src.sid]
    cc=run_jobs(c,cp,out,jobs,workers,retry_failed)
    fresh=pd.concat([read(r["path"]) for r in cc],ignore_index=True)
    ca=compare_replay(fresh,read(out/"operator_CONTROL_reference.csv.gz"),c,["sid","current"])
    csv(ca,out/"CONTROL_replay_audit.csv")
    require(ca.reproduced.all(),"CONTROL protocol replay failed; inspect CONTROL_replay_audit.csv, do not relax tolerance")

    # Replay every admitted MFA operator/source pair using the SAME current runtime that
    # will be used for the Barium branch.  Numerical differences from immutable historical
    # feature rows are audited, not silently overwritten.
    recs=run_jobs(c,cp,out,mfa_jobs(out),workers,retry_failed)
    fresh=pd.concat([read(r["path"]) for r in recs],ignore_index=True)
    refs=read(out/"frozen_mfa_reference.csv.gz").merge(
        read(out/"simulation_sources.csv")[["operator_id","sid"]],
        on=["operator_id","sid"],how="inner",validate="many_to_one")
    audit=compare_replay(fresh,refs,c,["operator_id","sid","current"])
    csv(audit,out/"MFA_replay_audit.csv")

    from .results import accepted_rows
    scored=accepted_rows(c,out,fresh)
    stability=replay_acceptance_stability(scored,refs)
    csv(stability,out/"MFA_acceptance_stability_audit.csv")
    require(stability.stable_first_layer.all(),
        "Fresh MFA replay changes a frozen first-layer decision; inspect MFA_acceptance_stability_audit.csv. "
        "Do not proceed to Barium until the changed scenario is reviewed/refrozen.")

    # Canonical numerical MFA endpoint for all NEW Barium computations.  Historical rows
    # remain frozen and are never rewritten; this file is a versioned current-runtime replay.
    csv(scored,out/"MFA_replayed_current_rows.csv.gz")

    mismatch=audit.loc[~bools(audit.reproduced)].copy()
    feature_summary=[]
    for f,g in audit.groupby("feature"):
        feature_summary.append({"feature":f,"checks":len(g),"mismatches":int((~bools(g.reproduced)).sum()),
            "max_absolute_difference":float(pd.to_numeric(g.absolute_difference,errors="coerce").max())})
    summary={"status":"PASS_ACCEPTANCE_STABLE_CURRENT_RUNTIME_CANONICAL",
        "CONTROL_rows":len(fresh) if False else len(src)*6,
        "MFA_operator_source_pairs":int(read(out/"simulation_sources.csv")[["operator_id","sid"]].drop_duplicates().shape[0]),
        "MFA_current_rows":len(scored),"feature_checks":len(audit),"historical_feature_mismatches":len(mismatch),
        "all_first_layer_decisions_stable":True,"historical_metrics_overwritten":False,
        "canonical_MFA_for_new_Barium":"MFA_replayed_current_rows.csv.gz",
        "feature_difference_summary":feature_summary}
    atomic_json(summary,out/"verify_MFA_summary.json")
    seal(out,"verify-mfa",[out/"CONTROL_replay_audit.csv",out/"MFA_replay_audit.csv",
        out/"MFA_acceptance_stability_audit.csv",out/"MFA_replayed_current_rows.csv.gz",out/"verify_MFA_summary.json"])
    verify(c,cp,out);return summary

def smoke(c,cp,out,retry_failed=False):
    check_seal(out,"verify-mfa")
    d=read(out/"simulation_sources.csv"); chosen=d.sort_values(["r","operator_id","sid"]).groupby("r").head(1)
    jobs=[{"condition":"BARIUM","operator_id":r.operator_id,"sid":r.sid,"gamma":float(g)}
          for r in chosen.itertuples() for g in [0,1]]
    recs=run_jobs(c,cp,out,jobs,1,retry_failed)
    raw=pd.concat([read(r["path"]) for r in recs],ignore_index=True)
    require(raw.q.eq("BARIUM").all(),"Wrong Barium smoke protocol")
    require(raw.loc[raw.gamma.eq(0),"simulated_gki"].eq(0).all(),"Exact zero Kir was not delivered to runtime")
    from .results import accepted_rows
    scored=accepted_rows(c,out,raw);csv(scored,out/"BARIUM_smoke_current_rows.csv.gz")
    mean=float(raw.seconds.mean());n=readj(out/"freeze_summary.json")["BARIUM_calls"]
    result={"status":"PASS_EXECUTION_NOT_BIOLOGICAL_ACCEPTANCE","n_BARIUM_simulations":len(raw),
            "gamma_zero_and_one_checked":True,"seconds_per_simulation":mean,
            "rough_one_worker_hours_for_total_plan":n*mean/3600,
            "gamma_one_is_BARIUM_protocol_control_NOT_MFA_reproducibility_test":True}
    atomic_json(result,out/"smoke_summary.json");seal(out,"smoke",[out/"BARIUM_smoke_current_rows.csv.gz",out/"smoke_summary.json"])
    return result


def run(c,cp,out,workers=1,retry_failed=False):
    check_seal(out,"smoke");check_seal(out,"verify-mfa")
    jobs=ba_jobs(c,out);recs=run_jobs(c,cp,out,jobs,workers,retry_failed)
    # Only genuinely requested pre-Barium members enter; all failures are retained.
    raw=pd.concat([read(r["path"]) for r in recs],ignore_index=True)
    csv(raw,out/"BARIUM_raw_predictions.csv.gz")
    result={"status":"COMPLETE_EXECUTION","unique_jobs":len(jobs),"simulations":len(raw),
            "MFA_mapping_retuned":False,"stimulation_retuned":False,
            "semantics":c["sequence_semantics"]}
    atomic_json(result,out/"simulation_summary.json")
    seal(out,"run",[out/"BARIUM_raw_predictions.csv.gz",out/"simulation_summary.json"])
    return result
