#!/usr/bin/env python3
from __future__ import annotations
import argparse,json
from stage337.common import load_config,verify_contract
from stage337.validate import validate
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--config',required=True);p.add_argument('--stage',required=True,
      choices=['preflight','experiment','rescore','hypotheses','review','sensitivity','ray-loso','sequential','sequential-review','report'])
    a=p.parse_args();c,path,root=load_config(a.config);verify_contract(c,path,root)
    print(json.dumps(validate(root/'sequential_qc','review') if a.stage=='sequential-review' else validate(root,a.stage),indent=2,default=str))
