#!/usr/bin/env python3
import argparse, json
from stage338.core import configure,design
if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--profile-config",required=True)
    ap.add_argument("--output-config",required=True)
    ap.add_argument("--run-name",default="stage338_final_search")
    a=ap.parse_args();c=configure(a.profile_config,a.output_config,a.run_name)
    p=design(c)
    print(json.dumps({"status":"CONFIG_WRITTEN","config":a.output_config,"output":c["output_dir"],
           "full_screen_points":len(p),"full_screen_ODE_rows":len(p)*120,
           "requires_reachability_review":True},indent=2))
