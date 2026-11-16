#!/usr/bin/env python3
"""End-to-end complete-data extension of the degeneracy validation pipeline."""
from __future__ import annotations
import argparse, json, subprocess, sys
from pathlib import Path


def run(cmd):
    print('+', ' '.join(map(str,cmd)), flush=True)
    subprocess.run(list(map(str,cmd)),check=True)


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--config',required=True);ap.add_argument('--resume',action='store_true');ap.add_argument('--skip-core',action='store_true')
    a=ap.parse_args();cfg=json.loads(Path(a.config).read_text())
    here=Path(__file__).resolve().parent
    out=Path(cfg['output_dir']);out.mkdir(parents=True,exist_ok=True)
    profile=cfg.get('profile','validation')
    if not a.skip_core:
        cmd=[sys.executable,here/'run_complete_operator_validation.py',
             '--atf-root',cfg['atf_root'],'--base-results',cfg['base_results'],'--out',out,
             '--profile',profile,'--dt-ms',cfg.get('dt_ms',20.0),
             '--bootstrap-reps',cfg.get('bootstrap_reps',3000),
             '--operator-sources-per-current',cfg.get('operator_sources_per_current',2),
             '--stimulation-sources-per-db',cfg.get('stimulation_sources_per_db',1)]
        if a.resume:cmd.append('--resume')
        run(cmd)
    # Replace the preliminary epsilon prior by a prior derived from every completed,
    # non-penalty old Optuna trial, as requested.
    n=3 if profile=='validation' else 5
    run([sys.executable,here/'rerun_stimulation_full_db_prior.py',
         '--results',out,'--db-dir',cfg['db_dir'],
         '--epsilon-n',cfg.get('stimulation_epsilon_n',n),
         '--kbath-n',cfg.get('stimulation_kbath_n',n),
         '--dt-ms',cfg.get('stimulation_dt_ms',50.0),
         '--sources-per-current',cfg.get('stimulation_sources_per_current',1)])
    run([sys.executable,here/'postprocess_complete_operator_results.py','--results',out,'--db-dir',cfg['db_dir']])

if __name__=='__main__':main()
