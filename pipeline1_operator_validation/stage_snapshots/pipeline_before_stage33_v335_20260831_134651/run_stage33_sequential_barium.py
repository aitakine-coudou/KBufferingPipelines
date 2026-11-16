#!/usr/bin/env python3
from __future__ import annotations
import argparse,json
from stage33.config import Stage33Config
from stage33.sequential import run_sequential_barium

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--config',required=True);ap.add_argument('--panel',choices=['discovery','confirmation'],default='confirmation');a=ap.parse_args();cfg=Stage33Config.load(a.config);print(json.dumps(run_sequential_barium(cfg,a.panel),indent=2,default=str))
if __name__=='__main__':main()
