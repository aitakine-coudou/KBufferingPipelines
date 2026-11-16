#!/usr/bin/env python3
from __future__ import annotations

import argparse,json,traceback,time
from pathlib import Path
from stage337.common import VERSION,ContractError,atomic_json,load_config,verify_contract
from stage337.inputs import preflight
from stage337.experimental import experiment
from stage337.scoring import scan
from stage337.hypotheses import run_candidates,ray_loso
from stage337.review import build_review,finalize_visual_review,build_sequential_review
from stage337.sensitivity import finalists_sensitivity
from stage337.replay import lock_mfa,sequential,trace_audit
from stage337.report import report
from stage337.validate import validate

STAGES=['preflight','experiment','rescore','hypotheses','review','sensitivity','ray-loso','trace-audit',
        'finalize-review','lock-mfa','sequential','sequential-review','report']


def main():
    p=argparse.ArgumentParser(description='Stage 3.3.7 additive read-only signature/acceptance analysis. One stage per invocation.')
    p.add_argument('--config',required=True,type=Path)
    p.add_argument('--stage',required=True,choices=STAGES)
    p.add_argument('--resume',action='store_true',help='Resume verified per-file or per-simulation checkpoints, not old scientific classifications.')
    p.add_argument('--candidate',help='Exact ID from the NEW hypothesis summary; never an old margin-selected winner.')
    p.add_argument('--dataset',default='mfa_ray',help='Dataset for the optional fixed-ray LOSO')
    p.add_argument('--decisions',type=Path,help='Completed visual_review_decisions.csv')
    p.add_argument('--review-scope',choices=['primary','sequential'],default='primary')
    p.add_argument('--approve-ode',action='store_true',help='Permit ONLY the explicitly requested trace or sequential audit.')
    a=p.parse_args();c,path,root=load_config(a.config);root.mkdir(parents=True,exist_ok=True)
    start=time.monotonic()
    try:
        if a.stage!='preflight':verify_contract(c,path,root)
        if a.stage=='preflight':out=preflight(c,path,root)
        elif a.stage=='experiment':out=experiment(c,root)
        elif a.stage=='rescore':out=scan(c,path,root,a.resume)
        elif a.stage=='hypotheses':out=run_candidates(c,root)
        elif a.stage=='review':
            # Recheck raw finalists before reading them; numerical stages never consume
            # mutated checkpoints under an old contract.
            verify_contract(c,path,root,raw_paths=[p for s in c['datasets'].values() for p in s['files']])
            out=build_review(c,root)
        elif a.stage=='sensitivity':out=finalists_sensitivity(root)
        elif a.stage=='ray-loso':out=ray_loso(c,root,a.dataset)
        elif a.stage=='trace-audit':
            if not a.approve_ode or not a.candidate:raise ContractError('Trace audit requires --candidate ID --approve-ode. No simulations started.')
            out=trace_audit(c,root,a.candidate,a.resume)
        elif a.stage=='finalize-review':
            if not a.decisions:raise ContractError('--decisions is required; the program cannot mark visual QC on your behalf.')
            out=finalize_visual_review(root if a.review_scope=='primary' else root/'sequential_qc',a.decisions)
        elif a.stage=='lock-mfa':
            if not a.candidate:raise ContractError('--candidate ID is required')
            out=lock_mfa(c,root,a.candidate)
        elif a.stage=='sequential':
            if not a.approve_ode:raise ContractError('Sequential audit requires --approve-ode. No simulations started.')
            out=sequential(c,root,a.resume)
        elif a.stage=='sequential-review':out=build_sequential_review(c,root)
        elif a.stage=='report':out=report(c,root)
        else:raise ContractError(a.stage)
        if a.stage in ['preflight','experiment','rescore','hypotheses','review','sensitivity','ray-loso','sequential','report']:
            out['validation']=validate(root,a.stage)
        if a.stage=='sequential-review':out['validation']=validate(root/'sequential_qc','review')
        out['elapsed_seconds']=time.monotonic()-start
        atomic_json(out,root/'receipts'/f'{a.stage}.json');print(json.dumps(out,indent=2,default=str));return 0
    except Exception as exc:
        error={'stage':a.stage,'status':'FAILED','type':type(exc).__name__,'error':str(exc),
               'traceback':traceback.format_exc(),'elapsed_seconds':time.monotonic()-start}
        atomic_json(error,root/'receipts'/f'{a.stage}_ERROR.json')
        traceback.print_exc();print(f'Failure receipt: {root/"receipts"/(a.stage+"_ERROR.json")}');return 1
if __name__=='__main__':raise SystemExit(main())
