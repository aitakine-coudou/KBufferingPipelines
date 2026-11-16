from __future__ import annotations

import argparse
import json
import platform
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy

from . import __version__
from .pipeline import extract_dataset, scan_dataset, probe_pxp_candidates
from .plotting import generate_domain_plots, cross_domain_analysis
from .interfaces import CONTRACT, BRANCH_NAMES, discover_branches
from .run_lifecycle import digest, utc_now


def cmd_doctor(args):
    root=Path(args.data_root).expanduser().resolve()
    checks={
        'Python':sys.version.split()[0], 'Platform':platform.platform(), 'PipelineVersion':__version__,
        'DataRoot':str(root), 'DataRootExists':root.exists(),
        'ControlDirExists':(root/'Control Experiment').exists(),
        'EpilepticDirExists':(root/'Epileptic Experiment').exists(),
        'FreeDiskGB':round(shutil.disk_usage(root if root.exists() else Path.cwd()).free/1e9,2),
        'numpy':np.__version__, 'pandas':pd.__version__, 'scipy':scipy.__version__,
    }
    print(json.dumps(checks,indent=2))
    return 0 if checks['DataRootExists'] and checks['ControlDirExists'] and checks['EpilepticDirExists'] else 2


def cmd_scan(args):
    inv,manifest,issues=scan_dataset(Path(args.data_root),Path(args.output))
    print(json.dumps({'animals':len(inv),'issues':len(issues),'manifest':str(Path(args.output)/'cohort_manifest.csv')},indent=2))
    return 0



def cmd_probe(args):
    d=probe_pxp_candidates(Path(args.folder),Path(args.output))
    print(d.to_string(index=False)); return 0

def cmd_extract(args):
    trace,protocol,status=extract_dataset(Path(args.data_root),Path(args.manifest),Path(args.output),
                                         Path(args.timing) if args.timing else None,
                                         Path(args.qc) if args.qc else None,
                                         force=args.force,continue_on_error=not args.fail_fast)
    failed=int((status.Status=='FAILED').sum())
    print(json.dumps({'trace_rows':len(trace),'protocol_rows':len(protocol),'failed_animals':failed},indent=2))
    return 2 if failed else 0


def _run_statistics(trace:Path,protocol:Path,out:Path,bootstrap:int,seed:int):
    out.mkdir(parents=True,exist_ok=True)
    cmd=[sys.executable,'-m','kbuffer_full.statistics','--trace-csv',str(trace),'--protocol-csv',str(protocol),
         '--output',str(out),'--bootstrap',str(bootstrap),'--seed',str(seed)]
    subprocess.run(cmd,check=True)


def cmd_analyze(args):
    inp=Path(args.input); out=Path(args.output)
    out.mkdir(parents=True,exist_ok=False)
    requested=getattr(args,'domain',None)
    state={'Status':'RUNNING','StartedUTC':utc_now(),'InputContract':CONTRACT,
           'RequestedDomains':requested or list(BRANCH_NAMES),'PythonExecutable':sys.executable,
           'Python':sys.version,'numpy':np.__version__,'pandas':pd.__version__,'scipy':scipy.__version__,
           'Bootstrap':args.bootstrap,'Seed':args.seed}
    log=out/'ANALYSIS_EXECUTION.json'; log.write_text(json.dumps(state,indent=2))
    try:
        # Validate every requested file before the first statistical invocation.
        branches=discover_branches(inp,requested)
        state['InputFiles']={str(p.resolve()):digest(p) for b in branches for p in (b.trace,b.protocol)}
        state['FilenameCrosswalk']={b.domain:{'trace':b.trace.name,'protocol':b.protocol.name,'layout':b.layout} for b in branches}
        log.write_text(json.dumps(state,indent=2))
        domains=[]; plot_files=[]
        for branch in branches:
            _run_statistics(branch.trace,branch.protocol,out/branch.domain,args.bootstrap,args.seed)
            domains.append(branch.domain)
            plot_files += generate_domain_plots(branch.protocol,out/branch.domain,branch.domain)
        cross=(cross_domain_analysis(inp,out) if len(branches)==2
               else {'Status':'NOT_REQUESTED_EXPLICIT_SINGLE_DOMAIN'})
        summary={'DomainsAnalyzed':domains,'InputContract':CONTRACT,
                 'AnalysisScope':'TWO_DOMAIN' if len(branches)==2 else 'EXPLICIT_SINGLE_DOMAIN',
                 'InputFiles':state['InputFiles'],'FilenameCrosswalk':state['FilenameCrosswalk'],
                 'Bootstrap':args.bootstrap,'Seed':args.seed,'PlotFiles':plot_files,'CrossDomain':cross}
        (out/'ANALYSIS_SUMMARY.json').write_text(json.dumps(summary,indent=2))
        state.update(Status='COMPLETED',FinishedUTC=utc_now())
        log.write_text(json.dumps(state,indent=2))
        print(json.dumps({'domains':domains,'output':str(out),'cross_domain':cross},indent=2)); return 0
    except Exception as exc:
        state.update(Status='FAILED',FinishedUTC=utc_now(),Error=f'{type(exc).__name__}: {exc}')
        log.write_text(json.dumps(state,indent=2))
        raise


def cmd_run(args):
    run=Path(args.output); pre=run/'00_preflight'; ext=run/'01_extracted'; ana=run/'02_analysis'
    run.mkdir(parents=True,exist_ok=False)
    if args.manifest:
        manifest=Path(args.manifest)
        if not manifest.exists():
            print(f'ERROR: manifest not found: {manifest}',file=sys.stderr); return 2
    else:
        scan_dataset(Path(args.data_root),pre); manifest=pre/'cohort_manifest.csv'
    if not args.accept_ambiguous:
        m=pd.read_csv(manifest,dtype={'DateCode':str})
        bad=m[(m.Include.astype(str).str.lower().isin(['true','1','yes'])) & (m.PXPSelectionStatus=='AMBIGUOUS_MULTIPLE_PXP') & (m.PXPOverride.fillna('').astype(str).str.strip()=='')]
        if len(bad):
            print(f'ERROR: {len(bad)} ambiguous animal folders. Edit {manifest} PXPOverride and rerun.',file=sys.stderr); return 3
    _,_,status=extract_dataset(Path(args.data_root),manifest,ext,Path(args.timing) if args.timing else None,
                               Path(args.qc) if args.qc else None,force=args.force,continue_on_error=True)
    failed=int((status.Status=='FAILED').sum())
    if failed:
        print(f'ERROR: {failed} animal extractions failed; inspect {ext / "extraction_status.csv"}.',file=sys.stderr); return 4
    return cmd_analyze(argparse.Namespace(input=str(ext),output=str(ana),bootstrap=args.bootstrap,seed=args.seed))


def build_parser():
    p=argparse.ArgumentParser(prog='kbuffer',description='Full Kabeer extracellular-K PXP analysis')
    sp=p.add_subparsers(dest='cmd',required=True)
    q=sp.add_parser('doctor');q.add_argument('--data-root',required=True);q.set_defaults(func=cmd_doctor)
    q=sp.add_parser('scan');q.add_argument('--data-root',required=True);q.add_argument('--output',required=True);q.set_defaults(func=cmd_scan)
    q=sp.add_parser('probe-pxp');q.add_argument('--folder',required=True);q.add_argument('--output',required=True);q.set_defaults(func=cmd_probe)
    q=sp.add_parser('extract');q.add_argument('--data-root',required=True);q.add_argument('--manifest',required=True);q.add_argument('--output',required=True);q.add_argument('--timing');q.add_argument('--qc');q.add_argument('--force',action='store_true');q.add_argument('--fail-fast',action='store_true');q.set_defaults(func=cmd_extract)
    q=sp.add_parser('analyze');q.add_argument('--input',required=True);q.add_argument('--output',required=True);q.add_argument('--bootstrap',type=int,default=20000);q.add_argument('--seed',type=int,default=20260821);q.add_argument('--domain',action='append',choices=list(BRANCH_NAMES),help='Explicit subset; default requires both domains');q.set_defaults(func=cmd_analyze)
    q=sp.add_parser('run');q.add_argument('--data-root',required=True);q.add_argument('--output',required=True);q.add_argument('--manifest');q.add_argument('--timing');q.add_argument('--qc');q.add_argument('--bootstrap',type=int,default=20000);q.add_argument('--seed',type=int,default=20260821);q.add_argument('--force',action='store_true');q.add_argument('--accept-ambiguous',action='store_true');q.set_defaults(func=cmd_run)
    return p


def main(argv=None):
    a=build_parser().parse_args(argv);return a.func(a)
if __name__=='__main__':raise SystemExit(main())
