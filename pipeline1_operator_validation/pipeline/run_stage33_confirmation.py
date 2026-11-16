#!/usr/bin/env python3
from __future__ import annotations
import argparse,json
from stage33.config import Stage33Config
from stage33.confirmation import run_locked_confirmation,run_fim_null_robustness

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--config',required=True);ap.add_argument('--phase',choices=['locked','fim-null','all'],default='all');ap.add_argument('--limit-sources',type=int);a=ap.parse_args();cfg=Stage33Config.load(a.config);out={};
 if a.phase in ('locked','all'):out['locked']=run_locked_confirmation(cfg)
 if a.phase in ('fim-null','all'):out['fim_null']=run_fim_null_robustness(cfg,a.limit_sources)
 print(json.dumps(out,indent=2,default=str))
if __name__=='__main__':main()
