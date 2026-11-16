#!/usr/bin/env python3
"""Conservative Stage-3.3 orchestrator. Explicit individual commands remain preferred."""
from __future__ import annotations
import argparse,subprocess,sys

def run(cmd):
 print('+',' '.join(map(str,cmd)),flush=True);subprocess.run(list(map(str,cmd)),check=True)

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--config',required=True);ap.add_argument('--stage',action='append',required=True);ap.add_argument('--profile',choices=['pilot','full'],default='pilot');a=ap.parse_args();py=sys.executable
 mapping={
  'prepare':[py,'prepare_stage33.py','--config',a.config],
  'dh-enrichment':[py,'run_stage33_dh_enrichment.py','--config',a.config,'--profile',a.profile],
  'vh-audit':[py,'run_stage33_vh_low_current_audit.py','--config',a.config],
  'structural':[py,'run_stage33_structural.py','--config',a.config,'--profile',a.profile],
  'stimulation':[py,'run_stage33_stimulation_profiles.py','--config',a.config,'--profile',a.profile,'--phase','all'],
  'profile-structural':[py,'run_stage33_profile_structural.py','--config',a.config,'--profile',a.profile],
  'classifier':[py,'calibrate_stage33_classifier.py','--config',a.config],
  'manifold':[py,'build_stage33_source_manifold.py','--config',a.config],
  'prior':[py,'build_stage33_prior.py','--config',a.config],
 }
 for stage in a.stage:
  if stage not in mapping:raise SystemExit(f'Unknown/safety-excluded stage: {stage}')
  run(mapping[stage])
if __name__=='__main__':main()
