#!/usr/bin/env python3
from __future__ import annotations
import argparse,json
from stage33.config import Stage33Config
from stage33.enrichment import audit_vh_low_current

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--config',required=True);a=ap.parse_args();cfg=Stage33Config.load(a.config);_,s=audit_vh_low_current(cfg);print(json.dumps(s,indent=2,default=str))
if __name__=='__main__':main()
