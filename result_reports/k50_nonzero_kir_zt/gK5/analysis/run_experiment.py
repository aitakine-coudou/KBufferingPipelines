from pathlib import Path
import json,time,traceback,sys,argparse,hashlib
from concurrent.futures import ProcessPoolExecutor,as_completed
import numpy as np,pandas as pd
from simulation import ROOT,design_jobs,simulate,features
T=ROOT/'trajectories';O=ROOT/'outputs'
def execute(j):
    path=T/(j['record_id']+'.npz');meta=T/(j['record_id']+'.json')
    try:
        if path.exists() and meta.exists():return json.loads(meta.read_text()),None
        d,m=simulate(j);r={**m,**features(d,m)};np.savez_compressed(path,**{c:d[c].to_numpy() for c in d})
        r['trajectory_file']='trajectories/'+path.name;meta.write_text(json.dumps(r,indent=2,allow_nan=True));return r,None
    except Exception as exc:return None,{**j,'error':repr(exc),'traceback':traceback.format_exc()}
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--workers',type=int,default=4);ap.add_argument('--limit',type=int);ap.add_argument('--series');a=ap.parse_args()
    for _,entry in pd.read_csv(ROOT/'INPUT_MANIFEST.csv').iterrows():
        path=ROOT/entry['path']
        if hashlib.sha256(path.read_bytes()).hexdigest()!=entry['sha256']:
            raise RuntimeError('Input file changed; create a new explicit snapshot/design before reusing cached results: '+entry['path'])
    jobs=design_jobs()
    if a.series:jobs=[j for j in jobs if j['series'] in a.series.split(',')]
    if a.limit:jobs=jobs[:a.limit]
    pd.DataFrame(design_jobs()).to_csv(O/'job_manifest.csv',index=False)
    start=time.monotonic();rows=[];errors=[]
    print('Jobs',len(jobs),flush=True)
    with ProcessPoolExecutor(max_workers=a.workers) as pool:
        for i,f in enumerate(as_completed([pool.submit(execute,j) for j in jobs]),1):
            r,e=f.result()
            if e:errors.append(e);print('ERROR',e['mid'],e['condition'],e['error'],flush=True)
            else:rows.append(r)
            if i%50==0 or i==len(jobs):print(i,'/',len(jobs),'elapsed_s',round(time.monotonic()-start,1),'errors',len(errors),flush=True)
    # Always consolidate all completed records against manifest, allowing chunked execution.
    records=[]
    for j in design_jobs():
        p=T/(j['record_id']+'.json')
        if p.exists():records.append(json.loads(p.read_text()))
    pd.DataFrame(records).to_csv(O/'raw_features.csv',index=False)
    (O/'run_errors.json').write_text(json.dumps(errors,indent=2));(O/'run_status.json').write_text(json.dumps({'jobs_requested':len(jobs),'all_design_jobs':len(design_jobs()),'records_available':len(records),'errors_this_call':len(errors),'elapsed_s':time.monotonic()-start},indent=2))
    if errors:raise SystemExit(1)
if __name__=='__main__':main()
