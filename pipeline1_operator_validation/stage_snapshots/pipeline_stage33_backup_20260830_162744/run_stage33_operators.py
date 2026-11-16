#!/usr/bin/env python3
from __future__ import annotations
import argparse,json
from stage33.config import Stage33Config
from stage33.operators import run_operator_screen,postprocess_screen
from stage33.discovery import run_refinement,postprocess_final_discovery

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--config',required=True);ap.add_argument('--profile',choices=['pilot','full'],default='pilot');ap.add_argument('--phase',choices=['screen','screen-postprocess','refine','final'],required=True);ap.add_argument('--resume',action='store_true');a=ap.parse_args();cfg=Stage33Config.load(a.config)
 if a.phase=='screen':out=run_operator_screen(cfg,a.profile,'discovery',a.resume)
 elif a.phase=='screen-postprocess':out=postprocess_screen(cfg,a.profile,'discovery')
 elif a.phase=='refine':out=run_refinement(cfg,a.profile,'discovery',a.resume)
 else:out=postprocess_final_discovery(cfg,a.profile,'discovery')
 print(json.dumps(out,indent=2,default=str))
if __name__=='__main__':main()
