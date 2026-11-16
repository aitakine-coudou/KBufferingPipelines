#!/usr/bin/env python3
from __future__ import annotations
import argparse,json
from stage33.config import Stage33Config
from stage33.stimulation import run_stimulation_scan,postprocess_stimulation_profiles

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--config',required=True);ap.add_argument('--profile',choices=['pilot','full'],default='pilot');ap.add_argument('--phase',choices=['scan','postprocess','all'],default='all');ap.add_argument('--limit-sources',type=int);ap.add_argument('--resume',action='store_true');a=ap.parse_args();cfg=Stage33Config.load(a.config);out={};
 if a.phase in ('scan','all'):out['scan']=run_stimulation_scan(cfg,a.profile,a.limit_sources,a.resume)
 if a.phase in ('postprocess','all'):out['postprocess']=postprocess_stimulation_profiles(cfg,a.profile)
 print(json.dumps(out,indent=2,default=str))
if __name__=='__main__':main()
