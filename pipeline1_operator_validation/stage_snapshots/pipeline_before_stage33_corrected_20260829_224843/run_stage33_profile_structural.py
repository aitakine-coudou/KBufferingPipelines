#!/usr/bin/env python3
from __future__ import annotations
import argparse,json
from stage33.config import Stage33Config
from stage33.sources import run_profile_structural

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--config',required=True);ap.add_argument('--profile',choices=['pilot','full'],default='pilot');ap.add_argument('--limit-sources',type=int);a=ap.parse_args();cfg=Stage33Config.load(a.config);print(json.dumps(run_profile_structural(cfg,a.profile,a.limit_sources),indent=2,default=str))
if __name__=='__main__':main()
