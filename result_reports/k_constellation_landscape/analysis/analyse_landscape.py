"""Read-only kinetic/coordinate joins and explicitly descriptive clustering.
No ODE calls. No acceptance or experimental targets are changed.
"""
from __future__ import annotations
from pathlib import Path
import sys,json
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import linkage,leaves_list,fcluster
from scipy.spatial.distance import pdist,squareform
from sklearn.metrics import silhouette_score,adjusted_rand_score
from scipy.stats import spearmanr
R=Path(__file__).resolve().parents[1];sys.path.insert(0,str(R/'analysis'))
from run_landscape import read_trace
from metrics import waveform_metrics,crossing
O=R/'outputs';raw=pd.read_csv(O/'landscape_raw_metrics.csv');coords=pd.read_csv(O/'parameter_coordinates.csv')


def zscore(a):
    a=np.asarray(a,float);sd=np.std(a,axis=0,ddof=0)
    if np.any(sd<=1e-12):raise ValueError('Constant clustering coordinate')
    return (a-np.mean(a,axis=0))/sd


def cluster(a,ids,space):
    z=zscore(a);tree=linkage(z,method='ward',optimal_ordering=True);scan=[];all_labs={}
    for k in range(2,6):
        labs=fcluster(tree,k,criterion='maxclust');cnt=pd.Series(labs).value_counts()
        all_labs[k]=labs
        scan.append({'space':space,'k':k,'silhouette':float(silhouette_score(z,labs)),
             'minimum_cluster_size':int(cnt.min()),'admissible_min2':bool(cnt.min()>=2)})
    eligible=[r for r in scan if r['admissible_min2']]
    if not eligible:raise ValueError('No admissible descriptive cut')
    best=max(eligible,key=lambda r:(r['silhouette'],-r['k']));labs=all_labs[best['k']]
    # Stable labels are sorted by the first position in the Ward display order.
    order=leaves_list(tree);mapping={c:j+1 for j,c in enumerate(dict.fromkeys(labs[order]))}
    labels=np.array([mapping[x] for x in labs])
    pd.DataFrame(tree,columns=['child_a','child_b','distance','n_leaves']).to_csv(O/f'{space}_linkage.csv',index=False)
    return labels,order,scan,z,best


# Current postprocessing definitions keep all raw values; only display usability is added.
rows=[];checks=[]
no_load={(r.display_id,r.eps_per_s,r.tau_s):r for _,r in raw[raw.kind.eq('no_load')].iterrows()}
for _,r in raw.iterrows():
    d=read_trace(r);t=d.t_s.to_numpy();k=d.Ko.to_numpy();after=t>=0
    row=r.to_dict();row['input_product_mM_per_s']=r.eps_per_s*r.bath_target_mM
    row['prescribed_excess_source_mM_per_s']=r.eps_per_s*(r.bath_target_mM-4.8)
    row['formulation']='cumulative' if np.isinf(r.tau_s) else 'generic_7200s'
    row['window_complete']=bool(r.event=='none' and abs(r.end_ms-r.requested_end_ms)<1e-6)
    row['Ko_end_mM']=r.end_absolute_mM if row['window_complete'] else np.nan
    row['Ko_last10s_mean_mM']=float(np.mean(k[t>=170])) if row['window_complete'] else np.nan
    row['Ko_end_minus_prestim_mM']=row['Ko_end_mM']-r.baseline_mM
    row['Ko_peak_mM']=r.peak_absolute_mM if row['window_complete'] else np.nan
    row['evoked_amplitude_mM']=r.K_peak_mM
    row['fit_tau_raw_s']=r.tau_logfit_75_25_s
    if not row['window_complete']:status='TRUNCATED_AT_SCREENING_BOUNDARY'
    elif r.kind=='sustained':status='NO_STIMULUS_OFFSET_NOT_POSTSTIM_DECAY'
    elif r.kind=='no_load':status='SHAM_NO_STIMULUS'
    elif r.K_peak_mM<=1e-4:status='NO_POSITIVE_AMPLITUDE'
    elif not np.isfinite(r.tau_logfit_75_25_s):status='NO_COMPLETE_75_TO_25_FIT_INTERVAL'
    elif r.decay75_s<r.on_ms/1000.-1e-8:status='DESCENT_BEGINS_DURING_STIMULUS'
    else:status='POSTSTIMULUS_FIT_AVAILABLE'
    row['tau_status']=status
    row['Tau_decay_s']=r.tau_logfit_75_25_s if status=='POSTSTIMULUS_FIT_AVAILABLE' else np.nan
    row['tau_fit_R2']=r.tau_logfit_R2
    row['fit_below_R2_0p9_flag']=bool(np.isfinite(row['Tau_decay_s']) and r.tau_logfit_R2<.9)
    row['fit_quality_note']='R2 flag is an added reporting aid; values are retained and no acceptance is changed'
    de=crossing(t,k,r.baseline_mM+r.K_peak_mM/np.e,'down',start=r.t_peak_s)
    row['t1e_status']=('POSTSTIMULUS_CROSSING' if r.kind=='pulse' and np.isfinite(de) and de>=r.on_ms/1000. else
                       'PREOFFSET_CROSSING' if r.kind=='pulse' and np.isfinite(de) else 'NOT_OBSERVED_OR_NO_OFFSET')
    row['t1e_s']=de-r.t_peak_s if row['t1e_status']=='POSTSTIMULUS_CROSSING' else np.nan
    d90=crossing(t,k,r.baseline_mM+.9*r.K_peak_mM,'down',start=r.t_peak_s)
    d10=crossing(t,k,r.baseline_mM+.1*r.K_peak_mM,'down',start=r.t_peak_s)
    row['Clearance90_10_mM_per_s']=(.8*r.K_peak_mM/(d10-d90) if r.kind=='pulse' and np.isfinite(d90) and np.isfinite(d10) and d10>d90 and d90>=r.on_ms/1000. else np.nan)
    if r.kind!='no_load':
        sham=read_trace(no_load[(r.display_id,r.eps_per_s,r.tau_s)])
        q=d.copy();q['sham_subtracted_Ko']=k-np.interp(t,sham.t_s,sham.Ko)
        sm=waveform_metrics(q,series='sham_subtracted_Ko',baseline=0.,on_s=r.on_ms/1000.)
        row.update(sham_subtracted_peak_mM=sm['peak_absolute_mM'],sham_subtracted_end_mM=sm['end_absolute_mM'],
                   sham_end_mM=float(sham.Ko.iloc[-1]),sham_drift0_180_mM=float(sham.Ko.iloc[-1]-np.interp(0,sham.t_s,sham.Ko)))
    row['EF_population_poststim']=r.EF if r.kind=='pulse' and row['window_complete'] and not r.decay_starts_during_drive else np.nan
    row['log_EF']=float(np.log(row['EF_population_poststim'])) if row['EF_population_poststim']>0 else np.nan
    checks.append(dict(record_id=r.record_id,
       ecs_balance_error=float(np.max(np.abs(d.dKo-d.source+d.beta*d.Jt))),
       cell_balance_error=float(np.max(np.abs(d.dX-d.Jt+d.Js))),
       coordinate_Ko_error=float(np.max(np.abs(d.Ko-(4.8-d.beta*d.X+d.Y))))))
    rows.append(row)
features=pd.DataFrame(rows).merge(coords,on=['display_id','sid','phenotype'],validate='many_to_one')
features.to_csv(O/'landscape_features.csv',index=False)
pd.DataFrame(checks).to_csv(O/'saved_balance_checks.csv',index=False)

# A single parameter-based ordering is frozen for all feature/load maps.
ids=coords.display_id.tolist();a=coords[['gate_midpoint_mM','log10_gKir','log10_alpha1_over_alpha2']].to_numpy()
labs,order,scan,z,best=cluster(a,ids,'parameter')
coords['parameter_cluster']=labs;coords['parameter_row_order']=np.argsort(order)
# Predeclared scaling sensitivity: median/IQR instead of mean/SD, same k.
iqr=np.subtract(*np.percentile(a,[75,25],axis=0));zr=(a-np.median(a,axis=0))/iqr
tr=linkage(zr,method='ward',optimal_ordering=True);lr=fcluster(tr,best['k'],criterion='maxclust')
param_scale_ari=float(adjusted_rand_score(labs,lr))

primary=features[features.kind.eq('pulse')&features.eps_per_s.eq(.1)&features.formulation.eq('cumulative')].copy()
# Functional clustering uses the same four B levels and 3 completed outputs for each model.
# Tau is NOT imputed; direct t1/e is used in this separate complete response-vector comparison.
featcols=['Ko_peak_mM','Ko_end_mM','t1e_s'];array=[]
for mid in ids:
    g=primary[primary.display_id.eq(mid)].set_index('bath_target_mM').loc[[10.,15.,20.,25.]]
    array.append(np.concatenate([g[c].to_numpy() for c in featcols]))
resp=np.array(array)
if not np.isfinite(resp).all():raise ValueError('Functional cluster lacks required output. Do not impute.')
rlabs,rorder,rscan,rz,rbest=cluster(resp,ids,'response')
coords['response_cluster']=rlabs;coords['response_row_order']=np.argsort(rorder)
coords.to_csv(O/'parameter_coordinates.csv',index=False)
primary=primary.merge(coords[['display_id','parameter_cluster','response_cluster','parameter_row_order']],on='display_id',validate='many_to_one')
primary.to_csv(O/'primary_finite_comparison.csv',index=False)
for four,label in [(True,'four'),(False,'twenty')]:
    d=primary[primary.selected_four] if four else primary
    d.sort_values(['parameter_row_order','bath_target_mM']).to_csv(O/f'{label}_model_primary_features.csv',index=False)

pd.DataFrame(scan+rscan).to_csv(O/'cluster_cut_sensitivity.csv',index=False)
summary={'parameter_clustering':best,'parameter_robust_scaling_ARI_same_k':param_scale_ari,
 'response_clustering':rbest,'parameter_vs_response_cluster_ARI':float(adjusted_rand_score(labs,rlabs)),
 'cluster_interpretation':'descriptive partitions of fixed model points; not biological cell-type discovery; initial phenotype construction already affects positions',
 'response_cluster_inputs':'peak, end and direct t1/e at B=10,15,20,25; each of 12 coordinates z-scored; no missing values imputed',
 'parameter_cluster_inputs':'signed T50; log10(gKir); log10(alpha1/alpha2); z-score then Ward; k2..5; minimum size2; maximal silhouette',
 'n_records':len(features),'n_stimulated':int(features.kind.ne('no_load').sum()),
 'n_primary_poststim_tau':int(primary.Tau_decay_s.notna().sum()),'n_primary_tau_R2_below0p9':int(primary.fit_below_R2_0p9_flag.sum()),
 'n_primary_direct_t1e':int(primary.t1e_s.notna().sum()),
 'all_screening_pass':bool(features.window_complete.all()),
 'range_by_region_B25':{},'selected_four_B25':[]}
for region,g in primary[primary.bath_target_mM.eq(25)].groupby('phenotype'):
 summary['range_by_region_B25'][region]={c:[float(g[c].min()),float(g[c].max())] for c in ['Ko_peak_mM','Ko_end_mM','Tau_decay_s','t1e_s']}
for _,r in primary[primary.bath_target_mM.eq(25)&primary.selected_four].iterrows():
 summary['selected_four_B25'].append({k:r[k] for k in ['display_id','Ko_peak_mM','Ko_end_mM','Tau_decay_s','t1e_s','tau_fit_R2','gate_max0_30']})
# Median same-source loading trends, not a fitted response surface.
trends=[]
for mid,g in primary.groupby('display_id'):
 g=g.sort_values('bath_target_mM')
 for f in ['Ko_peak_mM','Ko_end_mM','Tau_decay_s','t1e_s']:
  x=g[f].to_numpy();valid=np.isfinite(x);dx=np.diff(x[valid]);tol=1e-6
  trend='no_comparison' if valid.sum()<2 else 'increasing' if np.all(dx>=-tol) and np.any(dx>tol) else 'decreasing' if np.all(dx<=tol) and np.any(dx<-tol) else 'flat' if np.all(abs(dx)<=tol) else 'nonmonotonic'
  trends.append({'display_id':mid,'feature':f,'n_valid':int(valid.sum()),'trend_over_available_loads':trend})
pd.DataFrame(trends).to_csv(O/'primary_load_trends.csv',index=False)
# Pair distances share points, so only descriptive correlations; no naive p-value.
pm=pdist(z);rm=pdist(rz);rho=float(spearmanr(pm,rm).statistic)
summary['parameter_distance_vs_response_distance_spearman_descriptive']=rho
summary['pairwise_correlation_no_p']='pairwise distances are dependent; no independent-pair significance test was performed'
prs=[];ii=0
for i in range(len(ids)):
 for j in range(i+1,len(ids)):
  prs.append({'source_a':ids[i],'source_b':ids[j],'parameter_projection_distance':pm[ii],
              'response_vector_distance':rm[ii]});ii+=1
pd.DataFrame(prs).to_csv(O/'pairwise_parameter_response_distances.csv',index=False)
(O/'analysis_summary.json').write_text(json.dumps(summary,indent=2))
# Export only values plotted in primary paper-quality panels; no empirical refit/healthy reference.
print(json.dumps(summary,indent=2))
