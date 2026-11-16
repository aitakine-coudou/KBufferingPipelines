#!/usr/bin/env python3
from __future__ import annotations
import argparse,json
from stage33.config import Stage33Config
from stage33.structural import run_enrichment_structural,run_vh_enrichment_structural

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--config',required=True);ap.add_argument('--profile',choices=['pilot','full'],default='pilot');ap.add_argument('--phenotype',choices=['DH','VH','both'],default='both');ap.add_argument('--limit',type=int);a=ap.parse_args();cfg=Stage33Config.load(a.config);out={};
 if a.phenotype in ('DH','both'):out['DH']=run_enrichment_structural(cfg,a.profile,a.limit)
 if a.phenotype in ('VH','both'):out['VH']=run_vh_enrichment_structural(cfg,a.profile,a.limit)
 print(json.dumps(out,indent=2,default=str))
if __name__=='__main__':main()
