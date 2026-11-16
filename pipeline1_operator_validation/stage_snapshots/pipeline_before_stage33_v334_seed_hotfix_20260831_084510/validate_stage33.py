#!/usr/bin/env python3
from __future__ import annotations
import argparse, json
from stage33.config import Stage33Config
from stage33.validate import validate

STAGES = [
    'prepare','enrichment','vh-audit','structural','origin-seeds','stimulation','profiles',
    'profile-structural','sources','classifier','manifold','prior','design','operators-screen',
    'operators-screen-postprocess','operators-refine','operators-final','convergence','basins','confirmation','fim-null','sequential','figures'
]

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--config',required=True)
    ap.add_argument('--stage',required=True,choices=STAGES)
    ap.add_argument('--profile',choices=['pilot','full'],default='full')
    ap.add_argument('--require-zero-simulation-failures',action='store_true')
    ap.add_argument('--allow-shortage',action='store_true')
    a=ap.parse_args()
    cfg=Stage33Config.load(a.config)
    result=validate(cfg,a.stage,a.profile,a.require_zero_simulation_failures,a.allow_shortage)
    print(json.dumps(result,indent=2,default=str))

if __name__=='__main__':
    main()
