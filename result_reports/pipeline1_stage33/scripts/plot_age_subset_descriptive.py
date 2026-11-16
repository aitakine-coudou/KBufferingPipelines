#!/usr/bin/env python3
"""Exploratory age-composition sensitivity; never changes primary model scores.
IDs must be explicit. Unless --age-labels-confirmed is supplied, plots call the
subset a named two-file subset, NOT verified older animals. BH correction is over
all 11 features x 3 DD contrasts (33 tests) within each cohort. With two retained
DH controls, Wald q-values are exploratory and may be anti-conservative.
"""
import argparse,json,warnings,sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import statsmodels.api as sm
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
from patsy import dmatrix,build_design_matrices
from plot_stage33_complete import sha,nice,require

FEATURES=['peak_depolarization_mV','stim_end_depolarization_mV','rise_slope_mV_per_s','rise_tau_s','decay_slope_mV_per_s','decay_tau_s','post_min_above_baseline_mV','plateau_level_mV','plateau_slope_mV_per_s','undershoot_magnitude_mV','return_slope_mV_per_s']
PAIRS=[('CONTROL','MFA'),('MFA','BARIUM'),('CONTROL','BARIUM')]

def fit(d,feat):
    z=d.copy();z['sweep_c']=z.sweep_index-d.sweep_index.mean();z=z.loc[np.isfinite(pd.to_numeric(z[feat],errors='coerce'))].copy()
    z['reg']=pd.Categorical(z.r,['DH','VH']);z['cond']=pd.Categorical(z.q,['CONTROL','MFA','BARIUM'])
    rhs='C(reg)*C(cond)*sweep_c';template=dmatrix(rhs,z,return_type='dataframe');info=template.design_info
    result=None;errors=[]
    for cov in [sm.cov_struct.Exchangeable(),sm.cov_struct.Independence()]:
        try:
            with warnings.catch_warnings(record=True) as ws:
                warnings.simplefilter('always');r=smf.gee(f'Q("{feat}") ~ '+rhs,groups='cluster',data=z,family=sm.families.Gaussian(),cov_struct=cov).fit()
            require(r.converged and np.isfinite(r.params).all(),'GEE failed')
            require(list(r.model.exog_names)==list(template.columns),'Formula coding mismatch')
            require(np.linalg.matrix_rank(r.model.exog)==r.model.exog.shape[1],'GEE rank deficient')
            result=r;break
        except Exception as exc:errors.append(str(exc))
    require(result is not None,f'{feat}: {errors}')
    vectors={}
    for q in ['CONTROL','MFA','BARIUM']:
        for region in ['DH','VH']:
            nd=pd.DataFrame({'reg':[region]*2,'cond':[q]*2,'sweep_c':[0.,1.]})
            x=np.asarray(build_design_matrices([info],nd)[0]);vectors[q,region]=x[1]-x[0]
    rows=[]
    for a,b in PAIRS:
        v=vectors[b,'DH']-vectors[a,'DH']-vectors[b,'VH']+vectors[a,'VH'];t=result.t_test(v);ci=t.conf_int()[0]
        rows.append(dict(feature=feat,contrast=a+'_to_'+b,estimate=float(np.asarray(t.effect).item()),se=float(np.asarray(t.sd).item()),p_wald=float(np.asarray(t.pvalue).item()),wald_low=float(ci[0]),wald_high=float(ci[1]),n_files=z.cluster.nunique(),n_sweeps=len(z),working_correlation=type(cov).__name__))
    return rows

def run(args):
    root=Path(args.output);root.mkdir(parents=True,exist_ok=True)
    source=Path(args.experimental).resolve(strict=True);d=pd.read_csv(source,low_memory=False)
    require({'q','r','cell','cluster','sweep_index'}.issubset(d),'Use canonical Stage337 experimental_cells.csv.gz')
    require(len(set(args.dh_control_ids))==2,'Exactly two DH CONTROL IDs are required')
    dc=d.loc[d.q.eq('CONTROL')&d.r.eq('DH')]
    require(set(args.dh_control_ids).issubset(set(dc.cell)),'DH CONTROL subset IDs absent')
    sub=d.loc[~(d.q.eq('CONTROL')&d.r.eq('DH')&~d.cell.isin(args.dh_control_ids))].copy()
    allrows=[]
    for cohort,z in [('all7_DH_control',d),('two_file_subset',sub)]:
        rows=[]
        for feat in FEATURES:rows+=fit(z,feat)
        f=pd.DataFrame(rows);f['q_BH_33']=multipletests(f.p_wald,method='fdr_bh')[1];f['cohort']=cohort;allrows.append(f)
    result=pd.concat(allrows,ignore_index=True);(root/'tables').mkdir(exist_ok=True)
    result.to_csv(root/'tables'/'age_subset_all_feature_DD.csv',index=False)
    out=root/'figures/14_age_descriptive';out.mkdir(parents=True,exist_ok=True);records=[]
    for cohort,g in result.groupby('cohort'):
        p=g.pivot(index='feature',columns='contrast',values='estimate').reindex(index=FEATURES,columns=[a+'_to_'+b for a,b in PAIRS]);q=g.pivot(index='feature',columns='contrast',values='q_BH_33').reindex_like(p)
        # Mixed-unit effects: normalize colors row-wise; annotate estimates in their native units.
        scale=np.maximum(p.abs().max(axis=1).to_numpy(),1e-12);color=p.to_numpy()/scale[:,None]
        fig,ax=plt.subplots(figsize=(10.7,8.3));im=ax.imshow(color,aspect='auto',vmin=-1,vmax=1)
        ax.set_xticks(range(3),[nice(x) for x in p.columns],rotation=20,ha='right');ax.set_yticks(range(len(p)),p.index)
        for i in range(len(p)):
            for j in range(3):ax.text(j,i,f'{p.iloc[i,j]:+.3g}\nq={q.iloc[i,j]:.3g}',ha='center',va='center',fontsize=8.7)
        ax.set_title(('All seven DH CONTROL files' if cohort.startswith('all7') else ('Two confirmed older DH CONTROL files' if args.age_labels_confirmed else 'Named two-file DH CONTROL subset; ages unconfirmed'))+'\nExploratory DD slope contrasts; mixed feature units')
        fig.colorbar(im,ax=ax,label='Row-normalized effect (not cross-feature magnitude)');fig.tight_layout()
        name=cohort+'_heatmap'
        for ext in ['png','pdf','svg']:fig.savefig(out/(name+'.'+ext),dpi=180,bbox_inches='tight')
        plt.close(fig)
        records.append(dict(figure_id='14_age_descriptive/'+name,section='14_age_descriptive',title='Exploratory all-feature DD heatmap: '+cohort,source_tables='experimental_cells.csv.gz; age_subset_all_feature_DD.csv',interpretation='BH across 33 DD tests within each cohort. Two-cell subset yields fragile standard errors. Named subset IDs require laboratory age confirmation. Never used to change primary operator scores.',status='NEW_EXPLORATORY_REANALYSIS',png='figures/14_age_descriptive/'+name+'.png',pdf='figures/14_age_descriptive/'+name+'.pdf',svg='figures/14_age_descriptive/'+name+'.svg',sha256=sha(out/(name+'.png'))))
    pivot=result.pivot(index=['feature','contrast'],columns='cohort',values='estimate').reset_index();pivot['subset_minus_full']=pivot.two_file_subset-pivot.all7_DH_control
    pivot.to_csv(root/'tables/age_subset_effect_comparison.csv',index=False)
    full=result.loc[result.feature.eq('peak_depolarization_mV')]
    fig,ax=plt.subplots(figsize=(9,5));labs=[a+'_to_'+b for a,b in PAIRS]
    for j,cohort in enumerate(['all7_DH_control','two_file_subset']):
        v=full.loc[full.cohort.eq(cohort)].set_index('contrast').reindex(labs);ax.bar(np.arange(3)+(j-.5)*.32,v.estimate,width=.32,label=cohort.replace('_',' '))
    ax.set_xticks(range(3),[nice(x) for x in labs]);ax.set_ylabel('Peak DD loading-slope change (mV/sweep)');ax.set_title('Primary peak effect: full cohort versus named subset');ax.legend();fig.tight_layout()
    for ext in ['png','pdf','svg']:fig.savefig(out/('peak_subset_comparison.'+ext),dpi=180,bbox_inches='tight')
    plt.close(fig)
    records.append(dict(figure_id='14_age_descriptive/peak_subset_comparison',section='14_age_descriptive',title='Peak effect: full cohort and named subset',source_tables='experimental_cells.csv.gz; age_subset_all_feature_DD.csv',interpretation='Near-unchanged point estimates are sensitivity evidence, not proof against age confounding or independent biological confirmation.',status='NEW_EXPLORATORY_REANALYSIS',png='figures/14_age_descriptive/peak_subset_comparison.png',pdf='figures/14_age_descriptive/peak_subset_comparison.pdf',svg='figures/14_age_descriptive/peak_subset_comparison.svg',sha256=sha(out/'peak_subset_comparison.png')))
    fm=root/'figure_manifest.csv';old=pd.read_csv(fm) if fm.exists() else pd.DataFrame();old=old.loc[~old.section.eq('14_age_descriptive')] if len(old) else old
    pd.concat([old,pd.DataFrame(records)],ignore_index=True).to_csv(fm,index=False)
    audit={'experimental_sha256':sha(source),'retained_DH_CONTROL_ids':args.dh_control_ids,'age_ids_laboratory_confirmed':args.age_labels_confirmed,'BH_family':33,'inference':'Exploratory descriptive sensitivity only; secondary signature search is retired.','original_primary_targets_modified':False}
    (root/'tables/age_subset_audit.json').write_text(json.dumps(audit,indent=2));print(json.dumps(audit,indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--experimental',required=True);p.add_argument('--output',required=True);p.add_argument('--dh-control-ids',nargs=2,required=True);p.add_argument('--age-labels-confirmed',action='store_true');run(p.parse_args())
