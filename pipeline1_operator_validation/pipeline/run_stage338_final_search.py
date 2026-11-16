#!/usr/bin/env python3
from __future__ import annotations
import argparse, json, os, socket, traceback
from pathlib import Path
from stage338.core import *
from stage338 import engine as e
from stage338 import finish as f

STAGES=["preflight","probe","smoke","previous-audit","reachability","screen","analyze",
        "plan-followups","refine","rays","basin","lock-mfa","sequential","trace",
        "age-sensitivity","report","handoff"]

def main():
    ap=argparse.ArgumentParser(description="Stage338 finite-budget peak/acceptance search; additive, read-only upstream.")
    ap.add_argument("--config",required=True)
    ap.add_argument("--stage",choices=STAGES,required=True)
    ap.add_argument("--budget",default="64",choices=["64","128","256","full"])
    ap.add_argument("--workers",type=int,default=1)
    ap.add_argument("--candidate")
    ap.add_argument("--approve-heavy",action="store_true")
    ap.add_argument("--approve-ode",action="store_true")
    ap.add_argument("--diagnostic-lock",action="store_true")
    ap.add_argument("--older-dh-control",nargs=2)
    ap.add_argument("--age-labels-confirmed",action="store_true")
    a=ap.parse_args();c,cp,out=load(a.config);out.mkdir(parents=True,exist_ok=True)
    lock=out/"RUNNING.lock"
    try:
        fd=os.open(lock,os.O_CREAT|os.O_EXCL|os.O_WRONLY)
    except FileExistsError:
        raise SystemExit(f"Another run or stale lock: {lock}. Inspect it; never run two stages concurrently.")
    with os.fdopen(fd,"w") as h:json.dump({"pid":os.getpid(),"host":socket.gethostname(),"stage":a.stage},h)
    try:
        if a.stage not in ["preflight"]:verify(c,cp,out)
        if a.stage=="preflight":r=preflight(c,cp,out)
        elif a.stage=="probe":r=e.probe(c,cp,out)
        elif a.stage=="smoke":r=e.smoke(c,cp,out)
        elif a.stage=="previous-audit":r=e.previous_reachability(c,cp,out)
        elif a.stage=="reachability":r=e.reachability(c,cp,out,a.workers,a.approve_ode)
        elif a.stage=="screen":r=e.screen(c,cp,out,a.budget,a.workers,a.approve_heavy)
        elif a.stage=="analyze":r=e.analyze(c,cp,out)
        elif a.stage=="plan-followups":r=e.plan_followups(c,cp,out)
        elif a.stage in ["refine","rays"]:r=e.followup(c,cp,out,a.stage,a.workers,a.approve_heavy)
        elif a.stage=="basin":
            require(a.candidate,"--candidate required");r=f.basin(c,cp,out,a.candidate,a.workers,a.approve_ode)
        elif a.stage=="lock-mfa":
            require(a.candidate,"--candidate required");r=f.lock(c,cp,out,a.candidate,a.diagnostic_lock)
        elif a.stage=="sequential":r=f.sequential(c,cp,out,a.workers,a.approve_ode)
        elif a.stage=="trace":
            require(a.candidate,"--candidate required");r=f.trace(c,cp,out,a.candidate,a.approve_ode)
        elif a.stage=="age-sensitivity":
            require(a.older_dh_control,"--older-dh-control requires two confirmed IDs")
            r=f.optional_age(c,cp,out,a.older_dh_control,a.age_labels_confirmed)
        elif a.stage=="report":r=f.report(c,cp,out)
        elif a.stage=="handoff":r=f.handoff(c,cp,out)
        print(json.dumps(r,indent=2,default=str),flush=True)
        atomic_json(r,out/"receipts"/(a.stage+"_last.json"))
        return 3 if str(r.get("status","")).startswith("STOP") else 0
    except Exception as exc:
        atomic_json({"stage":a.stage,"error":str(exc),"traceback":traceback.format_exc()},
                    out/"receipts"/(a.stage+"_ERROR.json"))
        raise
    finally:lock.unlink(missing_ok=True)

if __name__=="__main__":raise SystemExit(main())
