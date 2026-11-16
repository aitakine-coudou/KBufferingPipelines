#!/usr/bin/env python3
from __future__ import annotations
import argparse,json
from stage33.config import Stage33Config
from stage33.plots import plot_all

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--config',required=True);a=ap.parse_args();cfg=Stage33Config.load(a.config);print(json.dumps(plot_all(cfg),indent=2,default=str))
if __name__=='__main__':main()
