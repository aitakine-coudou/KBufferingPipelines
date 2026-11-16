#!/usr/bin/env python3
from __future__ import annotations
import argparse, json, pickle
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

from astrodeg.operator_postprocess import (
    load_registry, rescore_grid, rescore_evaluation,
    shared_operator_point_table, operator_anchor_summary,
    leave_one_configuration_out_operator,
    shared_stimulation_points, leave_one_configuration_out_stimulation,
    stimulation_anchor_summary, parameter_prior_tables,
)
from astrodeg.operators import summarize_operator_scan, summarize_stimulation_scan
from astrodeg.db import read_all


def plot_cv_operator(summary: pd.DataFrame, out: Path):
    if summary.empty: return
    fig, ax = plt.subplots(figsize=(9,4.8))
    labels=[];vals=[]
    for _,r in summary.sort_values(['target_condition','operator_family','region']).iterrows():
        labels.append(f"{r.target_condition}\n{r.operator_family.replace('_x_','×')}\n{r.region}")
        vals.append(r.heldout_pass_fraction)
    ax.bar(range(len(vals)),vals)
    ax.set_xticks(range(len(vals)));ax.set_xticklabels(labels,rotation=55,ha='right',fontsize=8)
    ax.set_ylim(0,1);ax.set_ylabel('Leave-one-configuration-out pass fraction')
    ax.set_title('Cross-validated shared perturbation operators')
    ax.grid(axis='y',alpha=.25);fig.tight_layout();fig.savefig(out/'figures'/'operator_leave_one_out_pass_fraction.png',dpi=180);plt.close(fig)


def plot_stim_cv(cov: pd.DataFrame, out: Path, name: str):
    if cov.empty:return
    mat=cov.pivot_table(index='heldout_configuration_id' if 'heldout_configuration_id' in cov else 'configuration_id',columns='region',values='fraction_currents_accepted',aggfunc='first')
    fig,ax=plt.subplots(figsize=(6,max(4,.36*len(mat))))
    im=ax.imshow(mat.fillna(0).values,aspect='auto',vmin=0,vmax=1)
    ax.set_xticks(range(len(mat.columns)));ax.set_xticklabels(mat.columns)
    ax.set_yticks(range(len(mat.index)));ax.set_yticklabels(mat.index,fontsize=7)
    fig.colorbar(im,ax=ax,label='fraction of six currents accepted')
    ax.set_title(name);fig.tight_layout();fig.savefig(out/'figures'/f'{name.lower().replace(" ","_").replace("/","_")}.png',dpi=180);plt.close(fig)


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--results',required=True)
    ap.add_argument('--db-dir',required=True)
    args=ap.parse_args()
    out=Path(args.results);tables=out/'tables';(out/'figures').mkdir(exist_ok=True)
    reg=load_registry(tables/'complete_uncertainty_registry.pkl')

    # Re-score from saved features using one current, explicit threshold definition.
    ev=rescore_evaluation(pd.read_csv(tables/'evaluation_ensemble_complete_data_rescore.csv'),reg)
    ev.to_csv(tables/'evaluation_ensemble_complete_data_rescore.csv',index=False)
    mfa=rescore_grid(pd.read_csv(tables/'MFA_operator_grid_full.csv'),reg,condition_col='target_condition',current_col='target_current_na')
    bar=rescore_grid(pd.read_csv(tables/'MFA_Ba_operator_grid_full.csv'),reg,condition_col='target_condition',current_col='target_current_na')
    stim=rescore_grid(pd.read_csv(tables/'stimulation_vector_grid_full.csv'),reg,condition_col='condition',current_col='target_current_na')
    mfa.to_csv(tables/'MFA_operator_grid_full.csv',index=False)
    bar.to_csv(tables/'MFA_Ba_operator_grid_full.csv',index=False)
    stim.to_csv(tables/'stimulation_vector_grid_full.csv',index=False)

    ops=pd.concat([mfa,bar],ignore_index=True)
    opsum,opbest=summarize_operator_scan(ops)
    opsum.to_csv(tables/'operator_grid_summary.csv',index=False)
    opbest.to_csv(tables/'operator_best_per_configuration_region.csv',index=False)

    shared_all,shared_best=shared_operator_point_table(ops)
    anchor=operator_anchor_summary(ops)
    cv,cvsum=leave_one_configuration_out_operator(ops)
    shared_all.to_csv(tables/'operator_shared_point_all_scores.csv',index=False)
    shared_best.to_csv(tables/'operator_global_shared_best.csv',index=False)
    anchor.to_csv(tables/'operator_biological_anchor_summary.csv',index=False)
    cv.to_csv(tables/'operator_leave_one_configuration_out.csv',index=False)
    cvsum.to_csv(tables/'operator_leave_one_out_summary.csv',index=False)

    stimbest,stimcov=summarize_stimulation_scan(stim)
    stimbest.to_csv(tables/'stimulation_vector_best_per_current.csv',index=False)
    stimcov.to_csv(tables/'stimulation_cross_current_coverage.csv',index=False)
    stim_shared_all,stim_shared_best=shared_stimulation_points(stim)
    stim_cv,stim_cv_cov=leave_one_configuration_out_stimulation(stim)
    epstab=pd.read_csv(tables/'stimulation_epsilon_grids_from_databases.csv')
    stim_anchor,stim_anchor_cov=stimulation_anchor_summary(stim,epstab)
    stim_shared_all.to_csv(tables/'stimulation_shared_point_all_scores.csv',index=False)
    stim_shared_best.to_csv(tables/'stimulation_global_shared_best_by_current.csv',index=False)
    stim_cv.to_csv(tables/'stimulation_leave_one_configuration_out.csv',index=False)
    stim_cv_cov.to_csv(tables/'stimulation_leave_one_out_coverage.csv',index=False)
    stim_anchor.to_csv(tables/'stimulation_nominal_anchor_detail.csv',index=False)
    stim_anchor_cov.to_csv(tables/'stimulation_nominal_anchor_coverage.csv',index=False)

    # Database-derived priors: all completed non-penalty trials, no simulation required.
    cache=tables/'all_completed_nonpenalty_db_trials.pkl'
    if cache.exists():
        db=pd.read_pickle(cache)
    else:
        db=read_all(args.db_dir,top_n=None)
    prior,fold=parameter_prior_tables(db)
    prior.to_csv(tables/'db_condition_parameter_prior_summary.csv',index=False)
    fold.to_csv(tables/'db_median_fold_vs_control.csv',index=False)
    if cache.exists(): cache.unlink()  # avoid shipping a large redundant cache

    plot_cv_operator(cvsum,out)
    if not stim_cv_cov.empty:
        # Rename for generic plotting helper.
        q=stim_cv_cov.rename(columns={'heldout_configuration_id':'configuration_id'})
        plot_stim_cv(q,out,'Stimulation leave-one-out coverage')
    plot_stim_cv(stim_anchor_cov,out,'Stimulation nominal-anchor coverage')

    summary={
        'threshold_method':'LedoitWolf covariance + sqrt(chi-square_0.95, df=7)',
        'evaluation_acceptance_counts':{
            f'{a}/{b}':int(v) for (a,b),v in ev.groupby(['experiment','complete_data_acceptance_class']).size().items()
        },
        'operator_in_sample_best':{
            f'{a}/{b}/{c}':{'accepted_fraction':float(g.accepted.mean()),'n':int(len(g))}
            for (a,b,c),g in opbest.groupby(['target_condition','operator_family','region'])
        },
        'operator_leave_one_out':{
            f'{r.target_condition}/{r.operator_family}/{r.region}':float(r.heldout_pass_fraction)
            for r in cvsum.itertuples(index=False)
        },
        'stimulation_per_configuration_upper_bound_all_six':int(stimcov.all_six_currents_accepted.sum()) if len(stimcov) else 0,
        'stimulation_leave_one_out_all_six':int(stim_cv_cov.all_six_currents_accepted.sum()) if len(stim_cv_cov) else 0,
        'stimulation_nominal_anchor_all_six':int(stim_anchor_cov.all_six_currents_accepted.sum()) if len(stim_anchor_cov) else 0,
    }
    (out/'postprocess_summary.json').write_text(json.dumps(summary,indent=2))
    print(json.dumps(summary,indent=2))

if __name__=='__main__':main()
