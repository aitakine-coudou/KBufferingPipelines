#!/usr/bin/env python3
"""Run the complete Stage-3.3 pilot workflow with fail-fast logging.

This script is pilot-only. It never substitutes pilot results for the publication
analysis and never enables incomplete-source allowances outside the quickcheck.
"""
from __future__ import annotations
import argparse, hashlib, json, os, subprocess, sys, time
from pathlib import Path

STAGES = [
    ("prepare", "prepare_stage33.py", None),
    ("dh-enrichment", "run_stage33_dh_enrichment.py", None),
    ("vh-low-current-audit", "run_stage33_vh_low_current_audit.py", None),
    ("vh-enrichment", "run_stage33_vh_enrichment.py", None),
    ("structural", "run_stage33_structural.py", None),
    ("origin-seeds", "select_stage33_origin_seeds.py", None),
    ("stimulation-profiles", "run_stage33_stimulation_profiles.py", None),
    ("profile-structural", "run_stage33_profile_structural.py", None),
    ("freeze-sources", "freeze_stage33_sources.py", None),
    ("classifier", "calibrate_stage33_classifier.py", None),
    ("manifold", "build_stage33_source_manifold.py", None),
    ("prior", "build_stage33_prior.py", None),
    ("sobol-convergence", "run_stage33_sobol_convergence.py", None),
    ("operator-screen", "run_stage33_operators.py", "screen"),
    ("operator-refine", "run_stage33_operators.py", "refine"),
    ("operator-basins", "run_stage33_operator_basins.py", None),
    ("confirmation", "run_stage33_confirmation.py", None),
    ("sequential-barium", "run_stage33_sequential_barium.py", None),
    ("figures", "plot_stage33.py", "final"),
]
UPSTREAM = ("astrodeg", "stage3", "stage31", "stage32")

def digest(path: Path) -> str:
    h=hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda:f.read(1024*1024),b""):
            h.update(block)
    return h.hexdigest()

def upstream(root: Path) -> dict[str,str]:
    out={}
    for name in UPSTREAM:
        base=root/name
        if not base.is_dir():
            raise RuntimeError(f"Missing upstream directory: {base}")
        for p in sorted(base.rglob("*")):
            if p.is_file():
                out[f"{name}/{p.relative_to(base).as_posix()}"]=digest(p)
    return out

def invoke(root: Path, config: Path, script: str, phase: str|None, log_dir: Path) -> dict:
    target=root/script
    env=dict(os.environ)
    env.update({"PYTHONPATH":str(root),"OMP_NUM_THREADS":"1","OPENBLAS_NUM_THREADS":"1",
                "MKL_NUM_THREADS":"1","NUMEXPR_NUM_THREADS":"1"})
    hp=subprocess.run([sys.executable,str(target),"--help"],cwd=root,text=True,capture_output=True,env=env,timeout=120)
    help_text=hp.stdout+hp.stderr
    if hp.returncode not in (0,):
        # Some wrappers touch paths before argparse. Continue only if the module itself
        # imported during preflight; the actual pilot invocation remains fail-fast.
        help_text=""
    args=[sys.executable,"-u",str(target)]
    if "--config" in help_text or not help_text:
        args+=["--config",str(config)]
    if "--profile" in help_text:
        args+=["--profile","pilot"]
    if phase is not None and "--phase" in help_text:
        args+=["--phase",phase]
    # These allowances are legitimate only for a pilot that deliberately samples
    # fewer sources than the publication source-freeze gate.
    for flag in ("--allow-incomplete-source-library","--allow-incomplete-library",
                 "--allow-incomplete","--diagnostic"):
        if flag in help_text:
            args.append(flag)
            break
    t=time.time()
    p=subprocess.run(args,cwd=root,text=True,capture_output=True,env=env,timeout=7200)
    log=(p.stdout or "")+"\n"+(p.stderr or "")
    lp=log_dir/f"{script.removesuffix('.py')}{('_'+phase) if phase else ''}.log"
    lp.write_text(log)
    return {"script":script,"phase":phase,"args":args,"returncode":p.returncode,
            "seconds":time.time()-t,"log":str(lp)}

def main() -> int:
    ap=argparse.ArgumentParser()
    ap.add_argument("--pipeline-root",type=Path,default=Path("."))
    ap.add_argument("--config",type=Path,required=True)
    ap.add_argument("--through",choices=[x[0] for x in STAGES],default="figures")
    ap.add_argument("--start-at",choices=[x[0] for x in STAGES],default="prepare")
    ap.add_argument("--report",type=Path,default=Path("STAGE33_FINAL_QUICKCHECK_REPORT.json"))
    ap.add_argument("--log-dir",type=Path,default=Path("stage33_final_quickcheck_logs"))
    args=ap.parse_args()

    root=args.pipeline_root.resolve()
    config=args.config.resolve()
    if not config.is_file():
        raise SystemExit(f"Configuration does not exist: {config}")
    log_dir=args.log_dir if args.log_dir.is_absolute() else root/args.log_dir
    log_dir.mkdir(parents=True,exist_ok=True)
    before=upstream(root)
    names=[x[0] for x in STAGES]
    i0=names.index(args.start_at); i1=names.index(args.through)
    if i0>i1:
        raise SystemExit("--start-at must not follow --through")
    results=[]
    for stage,script,phase in STAGES[i0:i1+1]:
        result=invoke(root,config,script,phase,log_dir)
        result["stage"]=stage
        results.append(result)
        print(f"{stage}: {'PASS' if result['returncode']==0 else 'FAIL'}")
        if result["returncode"]!=0:
            report={"version":"3.3-final-verified-2026-08-30","status":"FAIL",
                    "failed_stage":stage,"results":results,"upstream_unchanged":before==upstream(root)}
            path=args.report if args.report.is_absolute() else root/args.report
            path.write_text(json.dumps(report,indent=2)+"\n")
            print(f"Failure log: {result['log']}",file=sys.stderr)
            return result["returncode"] or 1
    after=upstream(root)
    if before!=after:
        raise RuntimeError("Upstream Stage 2–3.2 hashes changed during quickcheck")
    report={"version":"3.3-final-verified-2026-08-30","status":"PASS",
            "results":results,"upstream_unchanged":True}
    path=args.report if args.report.is_absolute() else root/args.report
    path.write_text(json.dumps(report,indent=2)+"\n")
    print("STAGE 3.3 FINAL QUICKCHECK: PASS")
    print(path)
    return 0

if __name__=="__main__":
    raise SystemExit(main())
