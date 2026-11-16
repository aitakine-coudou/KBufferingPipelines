"""Complete matched-input coverage for the 20 fixed model astrocytes.
Original four-model trajectories are reused byte-for-byte. Only missing records
are integrated using the previous protocol wrapper and archived equations.
This does not alter the manuscript, upstream acceptance, or intrinsic parameters.
"""
from __future__ import annotations
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, as_completed
import sys, json, time, hashlib, argparse, traceback
import numpy as np
import pandas as pd
R=Path(__file__).resolve().parents[1]
P=R/'inputs/K_dynamics_protocol_comparison'
sys.path.insert(0,str(P/'analysis'))
import model_adapter as M
from metrics import dynamical_summary
COORD=pd.read_csv(R/'outputs/parameter_coordinates.csv')
M.SID=dict(zip(COORD.display_id,COORD.sid))
M.INVENTORY=COORD.rename(columns={'phenotype':'r'}).copy()
OUT=R/'outputs';TR=OUT/'new_trajectories';TR.mkdir(exist_ok=True)
KEEP=['t_ms','t_s','V','X','Ko','Ka','T','S','G','Y','IKir','IK','Igap','Ileak','gate','Jt','Js','source','beta','dKo','dX','dT','dY','Kbath','q_excess_mM_per_s']


def record_name(mid:str,B:float,ep:float,tau:float,kind:str)->str:
    return f'{mid}_{kind}_B{B:g}_eps{ep:g}_tau{tau:g}'


def read_trace(record:dict|pd.Series)->pd.DataFrame:
    path=R/record['trajectory_path']
    if path.suffix=='.npz':
        with np.load(path,allow_pickle=False) as z:return pd.DataFrame({k:z[k] for k in KEEP})
    return pd.read_csv(path)


def compute_job(job):
    mid,B,ep,tau,kind=job;name=record_name(*job)
    cached=R/'cache'/(name+'.csv.gz');newfile=TR/(name+'.npz');metafile=TR/(name+'.json')
    try:
        if cached.exists():
            cmeta=R/'cache'/(name+'.json')
            if not cmeta.exists():raise FileNotFoundError(f'Cached metadata absent for {name}')
            rec=json.loads(cmeta.read_text());path=cached;origin='reused_previous_trajectory'
        elif newfile.exists() and metafile.exists():
            rec=json.loads(metafile.read_text());path=newfile;origin='new_matched_input_run'
        else:
            d,meta=M.run_protocol(mid,B,ep,tau,kind,dt_ms=100.)
            rec=dynamical_summary(d,meta);rec['record_id']=name
            np.savez_compressed(newfile,**{k:d[k].to_numpy() for k in KEEP})
            metafile.write_text(json.dumps(rec,indent=2,allow_nan=True))
            path=newfile;origin='new_matched_input_run'
        rec.update(trajectory_origin=origin,trajectory_path=str(path.relative_to(R)),
                   trajectory_sha256=hashlib.sha256(path.read_bytes()).hexdigest())
        return rec,None
    except Exception as exc:
        return None,{'record_id':name,'error':repr(exc),'traceback':traceback.format_exc()}


def design():
    jobs=[]
    for mid in COORD.display_id:
      for tau in [np.inf,7200.]:
        for ep in [.003,.03,.1,1.]:
          jobs.append((mid,4.8,ep,tau,'no_load'))
          for B in [5.,10.,15.,20.,25.]:
            jobs.append((mid,B,ep,tau,'pulse'))
            if ep in [.003,1.]:jobs.append((mid,B,ep,tau,'sustained'))
    return jobs


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--workers',type=int,default=4);ap.add_argument('--limit',type=int)
    args=ap.parse_args();jobs=design();jobs=jobs[:args.limit] if args.limit else jobs
    protocol={'purpose':'Projected parameter/load-response atlas, not parameter perturbation or tissue fitting',
      'n_sources':20,'selected_subset':['D1','D2','D3','V1'],
      'parameters':'all intrinsic primitive fields unchanged; CONTROL parameters, not drug-transformed',
      'axes':['gate_midpoint_mM','log10_gKir','log10_alpha1_over_alpha2'],
      'ratio_definition':'(gt*SIGMA/(wa*F))/(gs*SIGMA/(wa*F))=gt/gs; compute from active runtime primitives, not cached derived fields',
      'bath_grid_mM':[5,10,15,20,25],'exchange_grid_per_s':[.003,.03,.1,1.],
      'memory_times_s':['infinite (original cumulative)',7200],
      'prep_s':20,'stimulation_s':30,'post_stimulus_s':150,'horizon_after_onset_s':180,
      'sustained_grid':'same baths, eps .003 and 1 per s, source remains elevated for all 180 s',
      'default_plot':'pulse, epsilon=.1/s, cumulative; generic7200 and other sources shown separately',
      'input_product':'eps_per_s*bath_target_mM, in mM/s; not the net state-dependent source eps*(B-Ko)',
      'record_dt_ms':100,'solver':'same supplied LSODA wrapper and safety events',
      'comparison_status':'twenty CONTROL-qualified models, of which four have joint pharmacological support; no new acceptance claims',
      'new_handoff':'five experimental protocols differ in duration/frequency/pulse count; these source sweeps are not five tissue-protocol replicas',
      'metric_status':'same previous extractor plus explicit post-stimulus, censoring and log-fit QC columns; original experimental extractor not supplied'}
    (R/'DESIGN.json').write_text(json.dumps(protocol,indent=2))
    start=time.monotonic();rows=[];errors=[]
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        for j,f in enumerate(as_completed([ex.submit(compute_job,job) for job in jobs]),1):
            row,err=f.result()
            if err:errors.append(err);print('ERROR',err['record_id'],err['error'],flush=True)
            else:rows.append(row)
            if j%50==0 or j==len(jobs):
                print(f'{j}/{len(jobs)}, new={sum(r["trajectory_origin"]=="new_matched_input_run" for r in rows)}, elapsed={time.monotonic()-start:.1f}s',flush=True)
                pd.DataFrame(rows).to_csv(OUT/'landscape_raw_metrics.csv',index=False)
    (OUT/'run_errors.json').write_text(json.dumps(errors,indent=2))
    final=pd.DataFrame(rows).sort_values(['display_id','kind','eps_per_s','tau_s','bath_target_mM'])
    final.to_csv(OUT/'landscape_raw_metrics.csv',index=False)
    (OUT/'run_summary.json').write_text(json.dumps({'records':len(rows),'errors':len(errors),
       'new_records':sum(r['trajectory_origin']=='new_matched_input_run' for r in rows),
       'reused_records':sum(r['trajectory_origin']=='reused_previous_trajectory' for r in rows),
       'seconds':time.monotonic()-start},indent=2))
    if errors:raise SystemExit('Run had errors; inspect outputs/run_errors.json')

if __name__=='__main__':main()
