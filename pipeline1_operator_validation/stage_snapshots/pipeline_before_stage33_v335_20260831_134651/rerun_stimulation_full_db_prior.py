#!/usr/bin/env python3
"""Rebuild the 2-D stimulation-vector scan using all completed DB trials.

The stimulation prior is defined independently of the simulated source configuration:
- Kbath_middle: calibrated center +/- 1 mM;
- epsilon_effective_stim = eps * eps_middle: q10--q90 of every completed,
  non-penalty trial in the matching old Optuna database.
"""
from __future__ import annotations
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from astrodeg.db import read_all
from astrodeg.robust_grid import run_stimulation_scan_chunked
from astrodeg.operators import summarize_stimulation_scan


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--results',required=True)
    ap.add_argument('--db-dir',required=True)
    ap.add_argument('--sources-csv',default=None)
    ap.add_argument('--epsilon-n',type=int,default=3)
    ap.add_argument('--kbath-n',type=int,default=3)
    ap.add_argument('--dt-ms',type=float,default=50.0)
    ap.add_argument('--sources-per-current',type=int,default=1,
                    help='If sources contain multiple CONTROL configurations per current, retain the best N.')
    args=ap.parse_args()
    out=Path(args.results); tables=out/'tables'
    db=read_all(args.db_dir,top_n=None)
    db['epsilon_effective_stim']=pd.to_numeric(db.eps,errors='coerce')*pd.to_numeric(db.eps_middle,errors='coerce')
    rows=[];grids={}
    for (cond,cur),g in db.groupby(['experiment','current_na']):
        x=pd.to_numeric(g.epsilon_effective_stim,errors='coerce').replace([np.inf,-np.inf],np.nan).dropna();x=x[x>0]
        lo=float(x.quantile(.10));med=float(x.median());hi=float(x.quantile(.90))
        if int(args.epsilon_n) == 3:
            vals=np.array([lo,med,hi],dtype=float)
        else:
            vals=np.unique(np.r_[np.geomspace(lo,hi,max(2,int(args.epsilon_n)-1)),med])
        grids[(str(cond).upper(),int(cur))]=vals
        for v in vals:
            rows.append({'condition':str(cond).upper(),'current_na':int(cur),'epsilon_effective_stim':float(v),'q10':lo,'median':med,'q90':hi,'prior_source':'all_completed_nonpenalty_db_trials','grid_n':int(args.epsilon_n)})
    pd.DataFrame(rows).to_csv(tables/'stimulation_epsilon_grids_from_databases.csv',index=False)
    src=Path(args.sources_csv) if args.sources_csv else tables/'selected_stimulation_operator_sources.csv'
    sources=pd.read_csv(src)
    if set(sources.experiment.astype(str).str.upper())=={'CONTROL'} and args.sources_per_current>0:
        sortcols=[c for c in ['current_na','pooled_normalized_distance','objective'] if c in sources]
        sources=sources.sort_values(sortcols).groupby('current_na',group_keys=False).head(int(args.sources_per_current)).reset_index(drop=True)
    stim=run_stimulation_scan_chunked(
        sources,tables/'complete_uncertainty_registry.pkl',grids,
        dt_ms=float(args.dt_ms),kbath_n=int(args.kbath_n),initial_chunk_size=10,
        chunk_timeout_s=3,work_dir=out/'logs'/'stimulation_full_db_prior_chunks')
    stim.to_csv(tables/'stimulation_vector_grid_full.csv',index=False)
    best,cov=summarize_stimulation_scan(stim)
    best.to_csv(tables/'stimulation_vector_best_per_current.csv',index=False)
    cov.to_csv(tables/'stimulation_cross_current_coverage.csv',index=False)
    print(f'Wrote {len(stim)} stimulation simulations from full-DB epsilon priors.')
    print(cov.to_string(index=False))

if __name__=='__main__': main()
