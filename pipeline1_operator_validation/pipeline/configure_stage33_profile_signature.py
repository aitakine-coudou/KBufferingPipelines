#!/usr/bin/env python3
from __future__ import annotations
import argparse,json
from pathlib import Path
from stage337.inputs import make_config


def main():
    p=argparse.ArgumentParser(description='Create a NEW, separate acceptance/profile-signature sidecar. Does not edit existing configs.')
    p.add_argument('--base-config',required=True,type=Path)
    p.add_argument('--output-config',default=Path('configs/stage33_profile_signature.json'),type=Path)
    p.add_argument('--run-name',default='stage337_acceptance_signature')
    p.add_argument('--bootstrap-reps',type=int,default=2000)
    a=p.parse_args();c=make_config(a.base_config,a.output_config,a.run_name,a.bootstrap_reps)
    print(json.dumps({'version':c['version'],'sidecar':str(a.output_config.resolve()),'output_dir':c['output_dir'],
                      'datasets':{k:len(v['files']) for k,v in c['datasets'].items()},
                      'old_config_changed':False,'new_ODE_simulations':0},indent=2))
if __name__=='__main__':main()
