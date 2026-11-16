#!/usr/bin/env python3
"""Add protocol-family inference using frozen features only; no raw recording I/O."""
from pathlib import Path
import argparse,hashlib,json
import numpy as np
import pandas as pd
from kbuffer_full.protocol_family_r9a import train_extension,mixed_minus_equal,infer_family

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--r9',type=Path,required=True);p.add_argument('--addendum',type=Path,required=True)
    p.add_argument('--train-only',action='store_true');a=p.parse_args()
    plan=json.loads((a.addendum/'DECLARED_ANALYSIS_PLAN.json').read_text());assert plan['Inference']['Seed']==20261018
    m=json.loads((a.r9/'DELIVERY_SHA256.json').read_text());db=a.r9/'05_corrected_database'
    for name in ['animal_protocol_metrics.csv','challenge_metric_long.csv']:
        assert sha(db/name)==m['05_corrected_database/'+name]
    animals=pd.read_csv(db/'animal_protocol_metrics.csv',dtype={'DateCode':str},low_memory=False)
    assert len(animals)==16192 and animals.Eligible.sum()==15183
    out=a.addendum/'train_extension';out.mkdir(exist_ok=False)
    t=train_extension(animals);assert len(t)==176*23
    t.to_csv(out/'animal_train_extension.csv',index=False)
    if a.train_only:return
    equal=pd.read_csv(a.addendum/'equal100/challenge_metric_long.csv',dtype={'DateCode':str})
    mixed=pd.read_csv(db/'challenge_metric_long.csv',dtype={'DateCode':str})
    delta=mixed_minus_equal(mixed,equal)
    delta.to_csv(a.addendum/'mixed_minus_equal100_animal_metrics.csv',index=False)
    specs=[('equal100',equal,'EQUAL100_8_CHALLENGE_TRAITS',336,False),
           ('train_extension',t,'TRAIN_EXTENSION_23_METRICS',1242,True),
           ('mixed_minus_equal100',delta,'MIXED_MINUS_EQUAL100_8_TRAITS',432,True)]
    results=[]
    for folder,frame,family,n,within in specs:
        target=a.addendum/folder/'population_inference';target.mkdir(parents=True,exist_ok=False)
        tables=infer_family(frame,family,n,within=within)
        for name,d in tables.items():d.to_csv(target/(name+'.csv'),index=False)
        c=tables['contrasts'];results.append(dict(Component=folder,AnimalMetricRows=len(frame),Eligible=int(frame.Eligible.sum()),
           Contrasts=len(c),AdjustedPLe005=int(c.AdjustedP.le(.05).sum()),MinAdjustedP=float(c.AdjustedP.min())))
        print(json.dumps(results[-1]),flush=True)
    (a.addendum/'POPULATION_INFERENCE_STATUS.json').write_text(json.dumps(results,indent=2))
if __name__=='__main__':main()
