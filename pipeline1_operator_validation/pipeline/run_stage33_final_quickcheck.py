#!/usr/bin/env python3
"""Fail-fast Stage-3.3 integration quickcheck.

The quickcheck is intentionally limited to implementation boundaries that are
meaningful with a tiny diagnostic cohort. It does not freeze the publication
source panel or expose operator discovery/confirmation.
"""
from __future__ import annotations
import argparse, hashlib, json, os, shutil, subprocess, sys, time
from datetime import datetime
from pathlib import Path

UPSTREAM=("astrodeg","stage3","stage31","stage32")
STAGES=[
    "prepare","dh-enrichment","vh-low-current-audit","vh-enrichment","structural",
    "origin-seeds","stimulation-profiles","profile-structural","classifier",
]

def digest(path:Path)->str:
    h=hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda:f.read(1024*1024),b''): h.update(block)
    return h.hexdigest()

def upstream(root:Path)->dict[str,str]:
    out={}
    for name in UPSTREAM:
        base=root/name
        if not base.is_dir(): raise RuntimeError(f'Missing upstream directory: {base}')
        for p in sorted(base.rglob('*')):
            if p.is_file(): out[f'{name}/{p.relative_to(base).as_posix()}']=digest(p)
    return out

def _exec(root:Path,cmd:list[str],log:Path)->dict:
    env=dict(os.environ); env.update({'PYTHONPATH':str(root),'OMP_NUM_THREADS':'1','OPENBLAS_NUM_THREADS':'1','MKL_NUM_THREADS':'1','NUMEXPR_NUM_THREADS':'1'})
    t=time.time(); p=subprocess.run(cmd,cwd=root,text=True,capture_output=True,env=env,timeout=7200)
    log.write_text((p.stdout or '')+'\n'+(p.stderr or ''))
    return {'args':cmd,'returncode':p.returncode,'seconds':time.time()-t,'log':str(log)}

def stage_command(root:Path,config:Path,stage:str)->list[str] | None:
    if stage=='vh-enrichment':
        summary=Path(json.loads(config.read_text())['output_dir'])/'stage33_VH_low_current_gate_audit_summary.json'
        if summary.is_file() and not json.loads(summary.read_text()).get('enrichment_recommended',False):
            return None
    return {
        'prepare':[sys.executable,'-u','prepare_stage33.py','--config',str(config)],
        'dh-enrichment':[sys.executable,'-u','run_stage33_dh_enrichment.py','--config',str(config),'--profile','pilot','--limit-parents','1'],
        'vh-low-current-audit':[sys.executable,'-u','run_stage33_vh_low_current_audit.py','--config',str(config)],
        'vh-enrichment':[sys.executable,'-u','run_stage33_vh_enrichment.py','--config',str(config),'--profile','pilot'],
        'structural':[sys.executable,'-u','run_stage33_structural.py','--config',str(config),'--profile','pilot','--phenotype','both','--limit','2'],
        'origin-seeds':[sys.executable,'-u','select_stage33_origin_seeds.py','--config',str(config),'--profile','pilot','--allow-shortage'],
        'stimulation-profiles':[sys.executable,'-u','run_stage33_stimulation_profiles.py','--config',str(config),'--profile','pilot','--phase','all','--limit-sources','1'],
        'profile-structural':[sys.executable,'-u','run_stage33_profile_structural.py','--config',str(config),'--profile','pilot','--limit-sources','1'],
        'classifier':[sys.executable,'-u','calibrate_stage33_classifier.py','--config',str(config)],
    }[stage]

def validators(config:Path,stage:str)->list[list[str]]:
    py=sys.executable
    base=[py,'validate_stage33.py','--config',str(config)]
    mapping={
        'prepare':[base+['--stage','prepare']],
        'dh-enrichment':[base+['--stage','enrichment','--profile','pilot']],
        'vh-low-current-audit':[base+['--stage','vh-audit']],
        'structural':[base+['--stage','structural','--profile','pilot']],
        'origin-seeds':[base+['--stage','origin-seeds','--profile','pilot','--allow-shortage']],
        'stimulation-profiles':[
            base+['--stage','stimulation','--profile','pilot'],
            base+['--stage','profiles','--profile','pilot'],
        ],
        'profile-structural':[base+['--stage','profile-structural','--profile','pilot']],
        'classifier':[base+['--stage','classifier']],
    }
    return mapping.get(stage,[])

def main()->int:
    ap=argparse.ArgumentParser()
    ap.add_argument('--pipeline-root',type=Path,default=Path('.'))
    ap.add_argument('--config',type=Path,required=True)
    ap.add_argument('--start-at',choices=STAGES,default='prepare')
    ap.add_argument('--through',choices=STAGES,default='classifier')
    ap.add_argument('--archive-existing-output',action='store_true')
    ap.add_argument('--report',type=Path,default=Path('STAGE33_FINAL_QUICKCHECK_REPORT.json'))
    ap.add_argument('--log-dir',type=Path,default=Path('stage33_final_quickcheck_logs'))
    a=ap.parse_args(); root=a.pipeline_root.resolve(); config=a.config.resolve()
    if not config.is_file(): raise SystemExit(f'Configuration does not exist: {config}')
    cfg=json.loads(config.read_text()); out=Path(cfg['output_dir']).expanduser().resolve()
    if 'quickcheck' not in out.name.lower(): raise SystemExit(f'Refusing to use non-quickcheck output for diagnostic runner: {out}')
    i0=STAGES.index(a.start_at); i1=STAGES.index(a.through)
    if i0>i1: raise SystemExit('--start-at must not follow --through')
    if a.start_at=='prepare' and out.exists() and any(out.iterdir()):
        if not a.archive_existing_output:
            raise SystemExit(f'Quickcheck output is not empty: {out}\nUse --archive-existing-output to start a clean diagnostic run.')
        stamp=datetime.now().strftime('%Y%m%d_%H%M%S'); dst=out.with_name(out.name+f'_before_v333_{stamp}'); shutil.move(str(out),str(dst)); print(f'Archived old quickcheck output: {dst}')
    log_dir=a.log_dir if a.log_dir.is_absolute() else root/a.log_dir; log_dir.mkdir(parents=True,exist_ok=True)
    before=upstream(root); results=[]
    for stage in STAGES[i0:i1+1]:
        cmd=stage_command(root,config,stage)
        if cmd is None:
            r={'stage':stage,'returncode':0,'seconds':0.0,'skipped':True,'reason':'VH low-current audit does not recommend enrichment','log':''}; results.append(r); print(f'{stage}: SKIP'); continue
        r={'stage':stage,**_exec(root,cmd,log_dir/f'{stage}.log')}; results.append(r)
        if r['returncode']!=0:
            report={'version':'3.3.3-publication-orchestrated','status':'FAIL','failed_stage':stage,'results':results,'upstream_unchanged':before==upstream(root)}
            path=a.report if a.report.is_absolute() else root/a.report; path.write_text(json.dumps(report,indent=2)+'\n'); print(f'{stage}: FAIL\nFailure log: {r["log"]}',file=sys.stderr); return r['returncode'] or 1
        for idx,vcmd in enumerate(validators(config,stage)):
            vr={'stage':stage+f'-validator-{idx+1}',**_exec(root,vcmd,log_dir/f'{stage}_validator_{idx+1}.log')}; results.append(vr)
            if vr['returncode']!=0:
                report={'version':'3.3.3-publication-orchestrated','status':'FAIL_VALIDATION','failed_stage':stage,'results':results,'upstream_unchanged':before==upstream(root)}
                path=a.report if a.report.is_absolute() else root/a.report; path.write_text(json.dumps(report,indent=2)+'\n'); print(f'{stage}: VALIDATION FAIL\nFailure log: {vr["log"]}',file=sys.stderr); return vr['returncode'] or 1
        print(f'{stage}: PASS')
    if before!=upstream(root): raise RuntimeError('Upstream Stage 2–3.2 hashes changed during quickcheck')
    report={'version':'3.3.3-publication-orchestrated','status':'PASS','results':results,'upstream_unchanged':True}
    path=a.report if a.report.is_absolute() else root/a.report; path.write_text(json.dumps(report,indent=2)+'\n')
    print('STAGE 3.3 FINAL QUICKCHECK: PASS'); print(path); return 0

if __name__=='__main__': raise SystemExit(main())
