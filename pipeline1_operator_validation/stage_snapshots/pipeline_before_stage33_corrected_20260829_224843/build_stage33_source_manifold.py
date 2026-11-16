#!/usr/bin/env python3
from __future__ import annotations
import argparse,json
from stage33.config import Stage33Config
from stage33.manifold import run_edge_interpolation_audit

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--config',required=True);ap.add_argument('--limit-edges',type=int);a=ap.parse_args();cfg=Stage33Config.load(a.config);print(json.dumps(run_edge_interpolation_audit(cfg,a.limit_edges),indent=2,default=str))
if __name__=='__main__':main()
