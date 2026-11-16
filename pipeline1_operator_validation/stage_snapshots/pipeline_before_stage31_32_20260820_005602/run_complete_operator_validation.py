#!/usr/bin/env python3
from __future__ import annotations
import argparse, json, pickle, shutil, time, traceback
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from statsmodels.stats.multitest import multipletests
import statsmodels.formula.api as smf
from sklearn.covariance import LedoitWolf

from astrodeg.experimental_complete import (
    extract_complete_kpump_dataset, build_uncertainty_registry,
    CORE_COVARIANCE_FEATURES, AUXILIARY_FEATURES, score_feature_vector,
    extract_features_from_arrays,
)
from astrodeg.model import ModelOptions, simulate
from astrodeg.config import CURRENTS_NA, PROTOCOL_MS, NOMINAL_KBATH
from astrodeg.operators import (
    OperatorGridConfig, run_operator_scan, summarize_operator_scan,
    derive_effective_epsilon_grids, run_stimulation_scan,
    summarize_stimulation_scan,
)
from astrodeg.robust_grid import run_operator_scan_chunked, run_stimulation_scan_chunked


def ensure_dirs(out):
    out=Path(out)
    for p in [out,out/'tables',out/'figures',out/'report',out/'logs']:
        p.mkdir(parents=True,exist_ok=True)
    return out


def process_or_load_atf(atf_root,out,recompute=False):
    fp=out/'tables'/'complete_kpump_features_by_cell_sweep.csv'
    qp=out/'tables'/'complete_kpump_preprocess_qc.csv'
    tp=out/'tables'/'complete_kpump_downsampled_traces.csv.gz'
    lp=out/'tables'/'complete_kpump_file_ledger.csv'
    if fp.exists() and not recompute:
        return pd.read_csv(fp),pd.read_csv(qp),pd.read_csv(tp),pd.read_csv(lp)
    f,q,t,l=extract_complete_kpump_dataset(atf_root,ignore_regex=r'(?i)old')
    f.to_csv(fp,index=False);q.to_csv(qp,index=False);t.to_csv(tp,index=False,compression='gzip');l.to_csv(lp,index=False)
    return f,q,t,l


def regional_statistics(features,out,seed=20260730,permutations=9999):
    d=features.copy();d['sweep_c']=d['sweep']-d['sweep'].mean()
    feats=list(CORE_COVARIANCE_FEATURES)
    mixed=[]
    for cond in ('CONTROL','MFA','BARIUM'):
        for feat in feats:
            g=d[d.condition==cond].copy()
            try:
                res=smf.mixedlm(f'Q("{feat}") ~ C(region) * sweep_c',g,groups=g['cell_id'],re_formula='1').fit(reml=False,method='lbfgs',maxiter=1000,disp=False)
                conv=bool(res.converged);method='mixedlm_random_intercept'
            except Exception:
                res=smf.ols(f'Q("{feat}") ~ C(region) * sweep_c',g).fit(cov_type='cluster',cov_kwds={'groups':g.cell_id})
                conv=False;method='cluster_robust_OLS_fallback'
            for term in ('C(region)[T.VH]','C(region)[T.VH]:sweep_c'):
                mixed.append({'condition':cond,'feature':feat,'term':term,'coef':res.params.get(term,np.nan),'pvalue':res.pvalues.get(term,np.nan),'model_method':method,'converged':conv,'n_cells':g.cell_id.nunique(),'n_rows':len(g)})
    mixed=pd.DataFrame(mixed)
    if len(mixed):
        mixed['qvalue_bh']=multipletests(mixed.pvalue.fillna(1),method='fdr_bh')[1]
        mixed['reject_bh_0p05']=mixed.qvalue_bh<.05
    mixed.to_csv(out/'tables'/'regional_mixed_model_terms.csv',index=False)

    rng=np.random.default_rng(seed);per=[]
    for (cond,cur),g in d.groupby(['condition','current_na']):
        a=g[g.region=='DH'][feats].to_numpy(float);b=g[g.region=='VH'][feats].to_numpy(float)
        if len(a)<3 or len(b)<3:continue
        X=np.vstack([a,b]);med=np.nanmedian(X,axis=0);X=np.where(np.isfinite(X),X,med);a=X[:len(a)];b=X[len(a):]
        C=LedoitWolf().fit(X).covariance_;inv=np.linalg.pinv(C,rcond=1e-10)
        def stat(x,y):
            z=x.mean(axis=0)-y.mean(axis=0);return float(np.sqrt(max(0,z@inv@z)))
        obs=stat(a,b);labels=np.r_[np.zeros(len(a),int),np.ones(len(b),int)];vals=[]
        for _ in range(int(permutations)):
            z=rng.permutation(labels);vals.append(stat(X[z==0],X[z==1]))
        p=(1+sum(v>=obs for v in vals))/(len(vals)+1)
        per.append({'condition':cond,'current_na':cur,'n_DH':len(a),'n_VH':len(b),'mahalanobis_region_mean_difference':obs,'permutation_pvalue':p})
    per=pd.DataFrame(per)
    if len(per):
        per['qvalue_bh']=multipletests(per.permutation_pvalue,method='fdr_bh')[1]
        per['reject_bh_0p05']=per.qvalue_bh<.05
    per.to_csv(out/'tables'/'regional_multivariate_permutation_by_current.csv',index=False)

    desc=d.groupby(['condition','region','current_na'])[feats].agg(['count','mean','std','median']).reset_index()
    desc.columns=['__'.join([str(x) for x in c if str(x)]) if isinstance(c,tuple) else c for c in desc.columns]
    desc.to_csv(out/'tables'/'experimental_feature_summary_condition_region_current.csv',index=False)
    return mixed,per,desc


def save_registry(registry,rows,covrows,out):
    rows.to_csv(out/'tables'/'complete_uncertainty_registry.csv',index=False)
    covrows.to_csv(out/'tables'/'complete_uncertainty_covariances_long.csv',index=False)
    with open(out/'tables'/'complete_uncertainty_registry.pkl','wb') as f:pickle.dump(registry,f)


def simulation_features(row,experiment,current,dt_ms=20.0,options=None):
    sim=simulate(row,options or ModelOptions(),experiment=experiment,current_na=int(current),dt_ms=dt_ms)
    _,on,off,_=PROTOCOL_MS[str(experiment).upper()]
    feat=extract_features_from_arrays(sim['details']['t_s'],sim['details']['V'],on/1000.,off/1000.)
    return sim,feat


def rescore_evaluation(evaluation,registry,out,dt_ms=20.0):
    rows=[]
    for i,(_,r) in enumerate(evaluation.iterrows(),1):
        rec={'configuration_id':r.get('configuration_id',f"{r.db_file}_trial{int(r.trial_number)}"),'db_file':r.db_file,'experiment':str(r.experiment).upper(),'current_na':int(r.current_na),'trial_number':int(r.trial_number),'objective':r.objective,'evidence_tier_previous':r.get('evidence_tier','')}
        try:
            sim,feat=simulation_features(r.to_dict(),rec['experiment'],rec['current_na'],dt_ms)
            rec.update({f'feature__{k}':v for k,v in feat.items()});rec['simulation_ok']=bool(sim['physical']);rec['min_Ko_mM']=float(np.nanmin(sim['details']['Ko']));rec['max_Ko_mM']=float(np.nanmax(sim['details']['Ko']))
            scopes=('pooled',) if rec['experiment']=='CONTROL' else ('DH','VH')
            for scope in scopes:
                m=registry[(rec['experiment'],rec['current_na'],scope)];s=score_feature_vector(feat,m)
                for k,v in s.items():rec[f'{scope}_{k}']=v
            if rec['experiment']=='CONTROL':rec['complete_data_acceptance_class']='pooled_control_accepted' if rec.get('pooled_accepted') else 'neither'
            else:
                a=rec.get('DH_accepted',False);b=rec.get('VH_accepted',False);rec['complete_data_acceptance_class']='both' if a and b else ('DH_only' if a else ('VH_only' if b else 'neither'))
        except Exception as exc:
            rec.update({'simulation_ok':False,'error':str(exc),'complete_data_acceptance_class':'simulation_failed'})
        rows.append(rec)
        if i%20==0:print('rescore',i,'/',len(evaluation),flush=True)
    df=pd.DataFrame(rows);df.to_csv(out/'tables'/'evaluation_ensemble_complete_data_rescore.csv',index=False)
    return df


def select_control_sources(evaluation,rescore,n_per_current=2):
    g=evaluation.merge(rescore[['configuration_id','pooled_normalized_distance','pooled_accepted']],on='configuration_id',how='inner')
    g=g[(g.experiment=='CONTROL') & g.simulation_ok.fillna(True) if 'simulation_ok' in g else g.experiment=='CONTROL']
    selected=[]
    for cur,h in g.groupby('current_na'):
        q=h.sort_values(['pooled_accepted','pooled_normalized_distance','objective'],ascending=[False,True,True]).head(int(n_per_current));selected.append(q)
    return pd.concat(selected,ignore_index=True) if selected else pd.DataFrame()


def select_stimulation_sources(evaluation,rescore,n_per_db=1):
    cols=['configuration_id','complete_data_acceptance_class','pooled_normalized_distance','DH_normalized_distance','VH_normalized_distance']
    x=evaluation.merge(rescore[[c for c in cols if c in rescore.columns]],on='configuration_id',how='inner')
    dh=pd.to_numeric(x.get('DH_normalized_distance',np.nan),errors='coerce');vh=pd.to_numeric(x.get('VH_normalized_distance',np.nan),errors='coerce');regional=np.fmin(dh,vh);x['complete_best_distance']=np.where(x.experiment=='CONTROL',pd.to_numeric(x.get('pooled_normalized_distance',np.nan),errors='coerce'),regional)
    return x.sort_values(['db_file','complete_best_distance','objective']).groupby('db_file',group_keys=False).head(int(n_per_db)).reset_index(drop=True)


def plot_experimental(features,out):
    feats=list(CORE_COVARIANCE_FEATURES)
    for feat in feats:
        fig,axes=plt.subplots(1,3,figsize=(14,4),sharex=True)
        for ax,cond in zip(axes,('CONTROL','MFA','BARIUM')):
            g=features[features.condition==cond]
            for region in ('DH','VH'):
                s=g[g.region==region].groupby('current_na')[feat].agg(['mean','std','count']).reset_index();ax.errorbar(s.current_na,s['mean'],yerr=s['std'],marker='o',capsize=3,label=region)
            ax.set_title(cond);ax.set_xlabel('K-pump current (nA)');ax.grid(alpha=.2)
        axes[0].set_ylabel(feat);axes[-1].legend();fig.tight_layout();fig.savefig(out/'figures'/f'experimental_{feat}.png',dpi=180);plt.close(fig)


def plot_regional_stats(mixed,per,out):
    if not mixed.empty:
        p=mixed[mixed.term=='C(region)[T.VH]'].copy();mat=p.pivot(index='condition',columns='feature',values='qvalue_bh');vals=-np.log10(mat.clip(lower=1e-12));fig,ax=plt.subplots(figsize=(12,3.8));im=ax.imshow(vals,aspect='auto');ax.set_xticks(range(len(mat.columns)));ax.set_xticklabels(mat.columns,rotation=45,ha='right');ax.set_yticks(range(len(mat.index)));ax.set_yticklabels(mat.index);fig.colorbar(im,ax=ax,label='-log10(BH q)');ax.set_title('Regional main-effect evidence');fig.tight_layout();fig.savefig(out/'figures'/'regional_mixed_model_heatmap.png',dpi=180);plt.close(fig)
    if not per.empty:
        fig,ax=plt.subplots(figsize=(8,4.5))
        for cond,g in per.groupby('condition'):ax.plot(g.current_na,g.mahalanobis_region_mean_difference,marker='o',label=cond)
        ax.set_xlabel('K-pump current (nA)');ax.set_ylabel('Regional mean separation (Mahalanobis)');ax.grid(alpha=.2);ax.legend();fig.tight_layout();fig.savefig(out/'figures'/'regional_multivariate_separation.png',dpi=180);plt.close(fig)


def plot_operator_summary(summary,out,target):
    if summary.empty:return
    for fam,g in summary[summary.target_condition==target].groupby('operator_family'):
        # MFA 2D directly; BARIUM show best over gkir plus one anchor slice.
        if target=='MFA':s=g
        else:s=g.groupby(['target_condition','target_current_na','operator_family','gs_factor','gs_over_gt_factor','Pkgap_factor'],as_index=False).agg(DH_pass_fraction=('DH_pass_fraction','max'),VH_pass_fraction=('VH_pass_fraction','max'),DH_median_normalized_distance=('DH_median_normalized_distance','min'),VH_median_normalized_distance=('VH_median_normalized_distance','min'))
        xcol='gs_over_gt_factor' if fam.startswith('gsOverGt') else 'gs_factor'
        for region in ('DH','VH'):
            q=s.groupby([xcol,'Pkgap_factor'])[f'{region}_pass_fraction'].mean().unstack('Pkgap_factor').sort_index()
            fig,ax=plt.subplots(figsize=(7,5));im=ax.imshow(q.values,origin='lower',aspect='auto',vmin=0,vmax=1);ax.set_xticks(range(len(q.columns)));ax.set_xticklabels([f'{x:.2g}' for x in q.columns]);ax.set_yticks(range(len(q.index)));ax.set_yticklabels([f'{x:.2g}' for x in q.index]);ax.set_xlabel('Pkgap remaining factor');ax.set_ylabel('gs factor' if xcol=='gs_factor' else 'gs/gt ratio factor');ax.set_title(f'{target} {fam}: {region} pass fraction\n'+('maximized over gKir factor' if target=='BARIUM' else ''));fig.colorbar(im,ax=ax,label='pass fraction');fig.tight_layout();fig.savefig(out/'figures'/f'operator_{target}_{fam}_{region}.png',dpi=180);plt.close(fig)
            # Regional contrast map is generated once from DH-VH.
        qd=s.groupby([xcol,'Pkgap_factor'])['DH_pass_fraction'].mean().unstack('Pkgap_factor').sort_index();qv=s.groupby([xcol,'Pkgap_factor'])['VH_pass_fraction'].mean().unstack('Pkgap_factor').sort_index();diff=qd-qv;lim=max(abs(diff.values).max(),.05);fig,ax=plt.subplots(figsize=(7,5));im=ax.imshow(diff.values,origin='lower',aspect='auto',vmin=-lim,vmax=lim,cmap='coolwarm');ax.set_xticks(range(len(diff.columns)));ax.set_xticklabels([f'{x:.2g}' for x in diff.columns]);ax.set_yticks(range(len(diff.index)));ax.set_yticklabels([f'{x:.2g}' for x in diff.index]);ax.set_xlabel('Pkgap remaining factor');ax.set_ylabel('gs factor' if xcol=='gs_factor' else 'gs/gt ratio factor');ax.set_title(f'{target} {fam}: DH minus VH pass fraction');fig.colorbar(im,ax=ax,label='DH - VH');fig.tight_layout();fig.savefig(out/'figures'/f'operator_{target}_{fam}_regional_contrast.png',dpi=180);plt.close(fig)


def plot_stimulation(best,coverage,out):
    if best.empty:return
    for cond,g in coverage.groupby('condition'):
        mat=g.pivot_table(index='configuration_id',columns='region',values='fraction_currents_accepted',aggfunc='first')
        fig,ax=plt.subplots(figsize=(6,max(4,.35*len(mat))));im=ax.imshow(mat.fillna(0).values,aspect='auto',vmin=0,vmax=1);ax.set_xticks(range(len(mat.columns)));ax.set_xticklabels(mat.columns);ax.set_yticks(range(len(mat.index)));ax.set_yticklabels(mat.index,fontsize=7);fig.colorbar(im,ax=ax,label='fraction of six currents accepted');ax.set_title(f'Stimulation-vector generalization: {cond}');fig.tight_layout();fig.savefig(out/'figures'/f'stimulation_cross_current_{cond}.png',dpi=180);plt.close(fig)


def write_report(out,summary,features,registry_rows,mixed,per,rescore,op_best,stim_cov,grid_cfg):
    counts=features.groupby(['condition','region']).cell_id.nunique().to_dict()
    acc=rescore.groupby(['experiment','complete_data_acceptance_class']).size().to_dict()
    lines=['# Complete-data covariance and operator-validation extension','',
    '## Scope','',
    'This extension preserves the complete previous validation pipeline and replaces the incomplete experimental uncertainty layer with the supplied full DH/VH ZT3 K-pump dataset. Every ATF file is treated as an independent cell, and files whose names contain `old` are excluded. The primary CONTROL acceptance model is pooled across regions. MFA and MFA+Ba predictions are evaluated separately against DH- and VH-specific covariance models.','',
    'The primary covariance vector contains: '+', '.join(CORE_COVARIANCE_FEATURES)+'. `return_slope_mV_per_s` is retained as an auxiliary univariate feature because it is undefined in a substantial fraction of traces.','',
    '## Dataset ledger','']
    for k,v in counts.items():lines.append(f'- {k[0]} {k[1]}: {v} independent cells')
    lines += ['', '## Regional analysis','']
    if not mixed.empty:
        for cond in ('CONTROL','MFA','BARIUM'):
            sig=mixed[(mixed.condition==cond)&(mixed.qvalue_bh<.05)]
            lines.append(f'- {cond}: {len(sig)} region or region-by-current terms passed BH q<0.05.')
    lines += ['', 'The pipeline keeps pooled CONTROL as the prespecified primary threshold and exports region-specific CONTROL sensitivity models. It does not suppress regional effects if the complete-data reanalysis detects them.','',
    '## Perturbation operators','',
    f'- MFA grid A: gs remaining fraction x Pkgap remaining fraction: {grid_cfg.gs_factors} x {grid_cfg.pkgap_factors}.',
    f'- MFA grid B: gs/gt ratio factor x Pkgap remaining fraction: {grid_cfg.gs_over_gt_factors} x {grid_cfg.pkgap_factors}. The ratio change preserves the geometric mean of gs and gt.',
    f'- MFA+Ba grids add the simultaneous gKir remaining-fraction axis: {grid_cfg.gkir_factors}. Every Cartesian-product point is simulated, including unchanged values on one or more axes.',
    '- The 0.30 remaining-fraction anchor encodes the user-specified approximate 70% coupling reduction as a biological prior; it is not inferred from the separately optimized MFA database.',
    '- Pkgap is perturbed as the identifiable product d*Pk, rather than treating d and Pk as independent pharmacological mechanisms.',
    '', '## Stimulation operator','',
    '- For each target current, Kbath during stimulation is scanned over five values spanning the calibrated value +/- 1 mM.',
    '- The stimulation-period effective epsilon is scanned on a log grid derived from the 10th-90th percentiles of eps*eps_middle in the old database ensemble for the matching condition and current.',
    '- Cross-current success therefore asks whether intrinsic parameters can be retained while only the two-dimensional stimulus vector changes.','',
    '## Complete-data reclassification','']
    for k,v in sorted(acc.items()):lines.append(f'- {k[0]} / {k[1]}: {v}')
    lines += ['', '## Operator outcomes','']
    if not op_best.empty:
        for (target,region),g in op_best.groupby(['target_condition','region']):lines.append(f'- {target} {region}: {g.accepted.mean():.3f} of configuration-by-family best grid points reached the regional covariance envelope.')
    lines += ['', '## Stimulation-vector outcomes','']
    if not stim_cov.empty:
        for (cond,region),g in stim_cov.groupby(['condition','region']):lines.append(f'- {cond} {region}: median accepted-current fraction {g.fraction_currents_accepted.median():.3f}; all-six-current configurations {int(g.all_six_currents_accepted.sum())}.')
    lines += ['', '## Interpretation boundary','',
    'A configuration that passes a region-specific MFA or MFA+Ba envelope after a grid-screened operator is a falsifiable operator-compatible prediction. Because the best grid point is selected post hoc, this is not yet a strict preregistered no-refit prediction. The package separately reports the biologically anchored operator point and the full grid multiplicity. A future joint optimization can preregister or estimate one shared operator across currents and cells.','',
    'The new region-aware voltage covariance models improve the perturbation test, but they do not create a cell-level extracellular-potassium target. Hidden Ko classifications therefore retain the model-internal evidence tier defined by the base pipeline.']
    (out/'report'/'COMPLETE_DATA_OPERATOR_REPORT.md').write_text('\n'.join(lines))

def load_stage1_raw_screen(base_results):
    """Load all reusable Stage 1 simulations without stale acceptance fields."""

    base_results = Path(base_results)

    raw_path = (
        base_results
        / "tables"
        / "screen_worker_raw_results.csv"
    )

    if not raw_path.exists():
        raise FileNotFoundError(
            "Stage 1 raw-screen table was not found:\n"
            f"{raw_path}"
        )

    screen = pd.read_csv(raw_path)

    # These fields were calculated using the incorrect CONTROL-oriented
    # experimental layer and must be recomputed from the complete dataset.
    screen = screen.drop(
        columns=[
            "mahalanobis_distance",
            "distance_threshold",
            "accepted",
            "acceptance_uncertainty_source",
            "evidence_tier",
        ],
        errors="ignore",
    )

    required = {
        "db_file",
        "trial_number",
        "configuration_id",
        "experiment",
        "current_na",
        "simulation_ok",
        "physical_sanity_pass",
    }

    missing = required - set(screen.columns)

    if missing:
        raise RuntimeError(
            "Stage 1 raw screen is missing required columns: "
            f"{sorted(missing)}"
        )

    if len(screen) != 5400:
        raise RuntimeError(
            f"Expected 5400 Stage 1 rows; found {len(screen)}."
        )

    if screen["db_file"].nunique() != 18:
        raise RuntimeError(
            "Expected 18 databases; found "
            f"{screen['db_file'].nunique()}."
        )

    counts = screen.groupby("db_file").size()

    if not (counts == 300).all():
        raise RuntimeError(
            "Expected 300 candidates from every database:\n"
            + counts.to_string()
        )

    if screen.duplicated(
        ["db_file", "trial_number"]
    ).any():
        raise RuntimeError(
            "Duplicate db_file/trial_number records were found."
        )

    simulation_ok = (
        screen["simulation_ok"]
        .astype(str)
        .str.strip()
        .str.lower()
        .isin(["true", "1", "1.0"])
    )

    if not simulation_ok.all():
        cols = [
            c for c in
            ["db_file", "trial_number", "error"]
            if c in screen.columns
        ]

        failed = screen.loc[~simulation_ok, cols]

        raise RuntimeError(
            "Stage 1 contains failed simulations:\n"
            + failed.head(20).to_string(index=False)
        )

    print(
        "\nLoaded Stage 1 raw screen successfully:"
        f"\n  rows: {len(screen)}"
        f"\n  databases: {screen['db_file'].nunique()}"
        f"\n  successful simulations: {simulation_ok.sum()}"
        "\n",
        flush=True,
    )

    return screen

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--atf-root',required=True);ap.add_argument('--base-results',required=True);ap.add_argument('--out',required=True)
    ap.add_argument(
        "--profile",
        choices=["validation", "full"],
        default="validation",
    )
    ap.add_argument(
        "--dt-ms",
        type=float,
        default=20.0,
    )
    ap.add_argument(
        "--bootstrap-reps",
        type=int,
        default=3000,
    )
    ap.add_argument(
        "--operator-sources-per-current",
        type=int,
        default=2,
    )
    ap.add_argument(
        "--stimulation-sources-per-db",
        type=int,
        default=1,
    )
    ap.add_argument(
        "--recompute-atf",
        action="store_true",
    )
    ap.add_argument(
        "--resume",
        action="store_true",
    )
    ap.add_argument(
        "--reclassify-only",
        action="store_true",
        help=(
            "Process the complete experimental dataset and rescore all "
            "Stage 1 candidates, then stop before operator grids."
        ),
    )
    ap.add_argument(
        "--operators-only",
        action="store_true",
        help=(
            "Run the MFA and MFA+Ba operator grids and stop "
            "before stimulation-vector analysis."
        ),
    )
    args=ap.parse_args();t0=time.time();out=ensure_dirs(args.out);base=Path(args.base_results);tables=base/'tables'
    features,qc,traces,ledger=process_or_load_atf(args.atf_root,out,args.recompute_atf)
    regp=out/'tables'/'complete_uncertainty_registry.pkl'
    if args.resume and regp.exists():
        with open(regp,'rb') as f: registry=pickle.load(f)
        rrows=pd.read_csv(out/'tables'/'complete_uncertainty_registry.csv');covrows=pd.read_csv(out/'tables'/'complete_uncertainty_covariances_long.csv')
    else:
        registry,rrows,covrows=build_uncertainty_registry(features,alpha=.95,bootstrap_reps=args.bootstrap_reps,control_policy='pooled');save_registry(registry,rrows,covrows,out)
    if args.resume and (out/'tables'/'regional_mixed_model_terms.csv').exists():
        mixed=pd.read_csv(out/'tables'/'regional_mixed_model_terms.csv');per=pd.read_csv(out/'tables'/'regional_multivariate_permutation_by_current.csv');desc=pd.read_csv(out/'tables'/'experimental_feature_summary_condition_region_current.csv')
    else: mixed,per,desc=regional_statistics(features,out)
    evaluation= load_stage1_raw_screen(args.base_results)
    if 'configuration_id' not in evaluation:evaluation['configuration_id']=evaluation.db_file.astype(str)+'_trial'+evaluation.trial_number.astype(int).astype(str)
    resp=out/'tables'/'evaluation_ensemble_complete_data_rescore.csv'
    rescore_path = (
        out
        / "tables"
        / "evaluation_ensemble_complete_data_rescore.csv"
    )

    if args.resume and rescore_path.exists():
        rescore = pd.read_csv(rescore_path)
    else:
        rescore = rescore_evaluation(
            evaluation,
            registry,
            out,
            args.dt_ms,
        )

    if rescore.empty:
        raise RuntimeError(
            "Complete-data rescoring returned no records."
        )

    if "configuration_id" not in rescore.columns:
        raise RuntimeError(
            "Rescoring output has no configuration_id column. "
            f"Columns returned: {rescore.columns.tolist()}"
        )

    n_unique_rescored = rescore["configuration_id"].nunique()

    if n_unique_rescored != 5400:
        raise RuntimeError(
            "Expected all 5400 configurations to be represented "
            f"in the complete-data rescore; found {n_unique_rescored}."
        )

    print(
        "\nComplete-data rescoring finished:"
        f"\n  rescore rows: {len(rescore)}"
        f"\n  unique configurations: {n_unique_rescored}"
        "\n",
        flush=True,
    )

    if args.reclassify_only:
        summary = {
            "pipeline_version":
                "2.1.0-complete-data-reclassification",
            "mode": "reclassify_only",
            "runtime_seconds": time.time() - t0,
            "n_stage1_configurations": int(len(evaluation)),
            "n_unique_configurations_rescored":
                int(n_unique_rescored),
            "n_rescore_rows": int(len(rescore)),
            "n_atf_files_processed":
                int(ledger["status"].eq("processed").sum()),
            "n_independent_cells":
                int(features["cell_id"].nunique()),
            "cell_counts": {
                f"{condition}_{region}": int(n)
                for (condition, region), n in (
                    features
                    .groupby(["condition", "region"])
                    ["cell_id"]
                    .nunique()
                    .items()
                )
            },
        }

        (
            out / "run_summary_reclassification_only.json"
        ).write_text(
            json.dumps(
                summary,
                indent=2,
                default=str,
            )
        )

        print(
            json.dumps(
                summary,
                indent=2,
                default=str,
            ),
            flush=True,
        )

        print(
            "\nReclassification-only mode complete. "
            "Operator and stimulation grids were not run.",
            flush=True,
        )

        return
        # Load the preregistered mechanism-diverse, structurally robust
    # CONTROL source panel created during Step 8.
    source_manifest_path = (
        out
        / "tables"
        / "operator_source_manifest.csv"
    )

    if not source_manifest_path.exists():
        raise FileNotFoundError(
            "Mechanism-diverse operator source manifest was not found:\n"
            f"{source_manifest_path}\n"
            "Run select_operator_sources.py before the operator grids."
        )

    control_sources = pd.read_csv(
        source_manifest_path
    )

    required_source_columns = {
        "configuration_id",
        "db_file",
        "trial_number",
        "experiment",
        "current_na",
        "selection_reason",
        "structural_analysis_resolved",
        "structural_robust_resolved",
        "physical_sanity_for_downstream",
    }

    missing_source_columns = (
        required_source_columns
        - set(control_sources.columns)
    )

    if missing_source_columns:
        raise RuntimeError(
            "Operator source manifest is missing required columns: "
            f"{sorted(missing_source_columns)}"
        )

    def source_bool(series):
        return (
            series.astype(str)
            .str.strip()
            .str.lower()
            .isin(["true", "1", "1.0", "yes"])
        )

    control_sources["experiment"] = (
        control_sources["experiment"]
        .astype(str)
        .str.strip()
        .str.upper()
    )

    control_sources["current_na"] = pd.to_numeric(
        control_sources["current_na"],
        errors="raise",
    ).astype(int)

    if len(control_sources) != 30:
        raise RuntimeError(
            "Expected 30 mechanism-diverse CONTROL sources; "
            f"found {len(control_sources)}."
        )

    if control_sources["configuration_id"].nunique() != 30:
        raise RuntimeError(
            "Operator source manifest contains duplicate "
            "configuration IDs."
        )

    if not control_sources["experiment"].eq("CONTROL").all():
        bad = control_sources.loc[
            ~control_sources["experiment"].eq("CONTROL"),
            [
                "configuration_id",
                "experiment",
                "current_na",
            ],
        ]

        raise RuntimeError(
            "Every operator source must be a CONTROL configuration:\n"
            + bad.to_string(index=False)
        )

    if not source_bool(
        control_sources["structural_analysis_resolved"]
    ).all():
        raise RuntimeError(
            "Operator source manifest contains a structurally "
            "unresolved configuration."
        )

    if not source_bool(
        control_sources["structural_robust_resolved"]
    ).all():
        raise RuntimeError(
            "Operator source manifest contains a configuration "
            "that is not structurally robust."
        )

    if not source_bool(
        control_sources["physical_sanity_for_downstream"]
    ).all():
        raise RuntimeError(
            "Operator source manifest contains a configuration "
            "that failed physical-sanity filtering."
        )

    expected_currents = {
        50,
        75,
        100,
        125,
        150,
        175,
    }

    observed_currents = set(
        control_sources["current_na"].unique()
    )

    if observed_currents != expected_currents:
        raise RuntimeError(
            "Unexpected currents in the operator source manifest.\n"
            f"Expected: {sorted(expected_currents)}\n"
            f"Observed: {sorted(observed_currents)}"
        )

    source_counts = (
        control_sources
        .groupby("current_na")
        .size()
        .sort_index()
    )

    if not (source_counts == 5).all():
        raise RuntimeError(
            "Expected five operator sources per current:\n"
            + source_counts.to_string()
        )

    expected_reasons = {
        "best_objective",
        "most_local_robust_mechanism",
        "most_spatial_robust_mechanism",
        "most_balanced_robust_mechanism",
        "maximin_mechanism_diversity",
    }

    for current_na, group in control_sources.groupby(
        "current_na"
    ):
        observed_reasons = set(
            group["selection_reason"].astype(str)
        )

        if observed_reasons != expected_reasons:
            raise RuntimeError(
                f"Unexpected selection roles at {current_na} nA.\n"
                f"Expected: {sorted(expected_reasons)}\n"
                f"Observed: {sorted(observed_reasons)}"
            )

    # Write the compatibility filename used by the existing report and
    # downstream scripts. This is a copy of the Step 8 manifest, not a
    # newly selected source set.
    control_sources.to_csv(
        out
        / "tables"
        / "selected_control_operator_sources.csv",
        index=False,
    )

    print(
        "\nLoaded Step 8 mechanism-diverse operator sources:"
        f"\n  manifest: {source_manifest_path}"
        f"\n  total sources: {len(control_sources)}"
        f"\n  sources per current:\n{source_counts.to_string()}"
        "\n",
        flush=True,
    )
    if args.profile=='full':
        mfa_cfg=OperatorGridConfig()
        bar_cfg=OperatorGridConfig()
        eps_n=5;kb_n=5;stim_sources=select_stimulation_sources(evaluation,rescore,args.stimulation_sources_per_db)
    else:
        # The validation profile retains a finer 2-D MFA surface while using a
        # smaller 3-D MFA+Ba grid to keep the Cartesian scan tractable.
        mfa_cfg=OperatorGridConfig(
            gs_factors=(.30,.50,.70,.85,1.0),
            gs_over_gt_factors=(.30,.50,.70,.85,1.0),
            pkgap_factors=(.10,.30,.50,.70,.85,1.0),
            gkir_factors=(0.0,.10,.25,.50,.75,1.0),
        )
        bar_cfg=OperatorGridConfig(
            gs_factors=(.30,.50,.75,1.0),
            gs_over_gt_factors=(.30,.50,.75,1.0),
            pkgap_factors=(.10,.30,.50,.75,1.0),
            gkir_factors=(0.0,.10,.30,.60,1.0),
        )
        eps_n=3;kb_n=3;stim_sources=control_sources.copy()
    regpath=out/'tables'/'complete_uncertainty_registry.pkl'
    mfa=run_operator_scan_chunked(control_sources,regpath,'MFA',mfa_cfg,dt_ms=max(args.dt_ms,25),initial_chunk_size=25,chunk_timeout_s=8,work_dir=out/'logs'/'MFA_chunks');mfa.to_csv(out/'tables'/'MFA_operator_grid_full.csv',index=False)
    bar=run_operator_scan_chunked(control_sources,regpath,'BARIUM',bar_cfg,dt_ms=max(args.dt_ms,50),initial_chunk_size=10,chunk_timeout_s=3,work_dir=out/'logs'/'BARIUM_chunks');bar.to_csv(out/'tables'/'MFA_Ba_operator_grid_full.csv',index=False)
    ops=pd.concat([mfa,bar],ignore_index=True);opsum,opbest=summarize_operator_scan(ops);opsum.to_csv(out/'tables'/'operator_grid_summary.csv',index=False);opbest.to_csv(out/'tables'/'operator_best_per_configuration_region.csv',index=False)
    if args.operators_only:
        operator_summary = {
            "pipeline_version":
                "2.2.0-complete-data-operators-only",
            "mode": "operators_only",
            "runtime_seconds": time.time() - t0,
            "profile": args.profile,
            "n_control_operator_sources":
                int(len(control_sources)),
            "n_unique_operator_sources":
                int(
                    control_sources[
                        "configuration_id"
                    ].nunique()
                ),
            "sources_per_current": {
                str(int(current_na)): int(n)
                for current_na, n in (
                    control_sources
                    .groupby("current_na")
                    .size()
                    .items()
                )
            },
            "n_MFA_grid_simulations": int(len(mfa)),
            "n_MFA_Ba_grid_simulations": int(len(bar)),
            "n_total_operator_grid_simulations":
                int(len(ops)),
            "MFA_operator_grid_config":
                mfa_cfg.__dict__,
            "MFA_Ba_operator_grid_config":
                bar_cfg.__dict__,
            "source_manifest": str(
                source_manifest_path
            ),
            "stimulation_grids_run": False,
        }

        (
            out
            / "run_summary_operators_only.json"
        ).write_text(
            json.dumps(
                operator_summary,
                indent=2,
                default=str,
            )
        )

        print(
            json.dumps(
                operator_summary,
                indent=2,
                default=str,
            ),
            flush=True,
        )

        print(
            "\nOperator-only mode complete. "
            "Stimulation grids were not run.",
            flush=True,
        )

        return
    screened=pd.read_csv(tables/'screened_trial_parameters_decoded.csv');epsgrids,epstab=derive_effective_epsilon_grids(screened,n_values=eps_n);epstab.to_csv(out/'tables'/'stimulation_epsilon_grids_from_databases.csv',index=False)
    stim_sources.to_csv(out/'tables'/'selected_stimulation_operator_sources.csv',index=False)
    stim=run_stimulation_scan_chunked(stim_sources,regpath,epsgrids,dt_ms=max(args.dt_ms,50),kbath_n=kb_n,initial_chunk_size=10,chunk_timeout_s=3,work_dir=out/'logs'/'stimulation_chunks');stim.to_csv(out/'tables'/'stimulation_vector_grid_full.csv',index=False);stimbest,stimcov=summarize_stimulation_scan(stim);stimbest.to_csv(out/'tables'/'stimulation_vector_best_per_current.csv',index=False);stimcov.to_csv(out/'tables'/'stimulation_cross_current_coverage.csv',index=False)
    plot_experimental(features,out);plot_regional_stats(mixed,per,out);plot_operator_summary(opsum,out,'MFA');plot_operator_summary(opsum,out,'BARIUM');plot_stimulation(stimbest,stimcov,out)
    summary={'pipeline_version':'2.0.0-complete-data-operators','runtime_seconds':time.time()-t0,'n_atf_files_processed':int(ledger.status.eq('processed').sum()),'n_independent_cells':int(features.cell_id.nunique()),'cell_counts':{f'{a}_{b}':int(v) for (a,b),v in features.groupby(['condition','region']).cell_id.nunique().items()},'n_evaluation_configs_rescored':int(len(rescore)),'n_control_operator_sources':int(len(control_sources)),'n_MFA_grid_simulations':int(len(mfa)),'n_MFA_Ba_grid_simulations':int(len(bar)),'n_stimulation_grid_simulations':int(len(stim)),'MFA_operator_grid_config':mfa_cfg.__dict__,'MFA_Ba_operator_grid_config':bar_cfg.__dict__,'control_threshold_policy':'pooled','perturbation_threshold_policy':'region_specific_DH_VH','Ko_evidence_boundary':'model_internal_only_no_cell_level_Ko_target'}
    (out/'run_summary.json').write_text(json.dumps(summary,indent=2,default=str));write_report(out,summary,features,rrows,mixed,per,rescore,opbest,stimcov,mfa_cfg)
    print(json.dumps(summary,indent=2,default=str))

if __name__=='__main__':main()
