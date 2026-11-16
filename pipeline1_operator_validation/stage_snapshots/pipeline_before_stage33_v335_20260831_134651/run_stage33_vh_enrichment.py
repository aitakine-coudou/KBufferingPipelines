#!/usr/bin/env python3
from __future__ import annotations
import argparse,json
from stage33.config import Stage33Config
from stage33.enrichment import run_vh_low_current_enrichment

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--config',required=True);ap.add_argument('--profile',choices=['pilot','full'],default='pilot');ap.add_argument('--force',action='store_true');ap.add_argument('--resume',action='store_true');a=ap.parse_args();cfg=Stage33Config.load(a.config);print(json.dumps(run_vh_low_current_enrichment(cfg,a.profile,a.force,a.resume),indent=2,default=str))
if __name__=='__main__':main()
