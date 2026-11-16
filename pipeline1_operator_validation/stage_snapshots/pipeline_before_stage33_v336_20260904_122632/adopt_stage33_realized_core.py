import argparse, json
from stage33.config import Stage33Config
from stage33.realized_core import adopt_realized_core, build_source_atlas_data

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--config',required=True)
    ap.add_argument('--profile',choices=['pilot','full'],default='full')
    ap.add_argument('--build-atlas-data',action='store_true')
    a=ap.parse_args(); cfg=Stage33Config.load(a.config)
    out={'adopt': adopt_realized_core(cfg,a.profile)}
    if a.build_atlas_data: out['atlas']=build_source_atlas_data(cfg)
    print(json.dumps(out,indent=2,default=str))
if __name__=='__main__': main()
