#!/usr/bin/env python3
from __future__ import annotations
import argparse,json
from stage33.config import Stage33Config
from stage33.discovery import run_sobol_convergence

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--config',required=True);ap.add_argument('--max-budget',type=int);ap.add_argument('--resume',action='store_true');a=ap.parse_args();cfg=Stage33Config.load(a.config);print(json.dumps(run_sobol_convergence(cfg,a.resume,a.max_budget),indent=2,default=str))
if __name__=='__main__':main()
