#!/usr/bin/env python3
from __future__ import annotations
import argparse,json
from stage33.config import Stage33Config
from stage33.operators import build_previous_screen_prior

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--config',required=True);a=ap.parse_args();cfg=Stage33Config.load(a.config);scores,bounds=build_previous_screen_prior(cfg);print(json.dumps({'stage':'prior','n_old_scores':len(scores),'n_focused_bounds':len(bounds)},indent=2))
if __name__=='__main__':main()
