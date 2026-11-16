#!/usr/bin/env python3
from __future__ import annotations
import argparse,json
from stage33.config import Stage33Config
from stage33.enrichment import run_dh_enrichment

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--config',required=True);ap.add_argument('--profile',choices=['pilot','full'],default='pilot');ap.add_argument('--limit-parents',type=int);ap.add_argument('--resume',action='store_true');a=ap.parse_args();cfg=Stage33Config.load(a.config);print(json.dumps(run_dh_enrichment(cfg,a.profile,a.limit_parents,a.resume),indent=2,default=str))
if __name__=='__main__':main()
