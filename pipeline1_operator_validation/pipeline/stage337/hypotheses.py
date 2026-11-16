from __future__ import annotations

from pathlib import Path
import hashlib
import json
import numpy as np
import pandas as pd

from .common import *
from .scoring import load_profiles_for_keys, point_regions


def target_map(root):
    t=read(root/'experimental_signature_targets.csv')
    return {(r['contrast'],r['feature'],r['component']):r for _,r in t.iterrows()}


def evaluate_pairs(pairs, targets, lane, contrast_name, joint):
    """Acceptance first. No endpoint classifier or other-region penalty appears here."""
    p=pairs.copy()
    for n in (6,5,4):p[f'balanced_ge{n}']=np.minimum(p[f'DH_{lane}_ge{n}'],p[f'VH_{lane}_ge{n}'])
    p['balanced_mean_n']=np.minimum(p[f'DH_{lane}_mean_n'],p[f'VH_{lane}_mean_n'])
    p['balanced_q25_n']=np.minimum(p[f'DH_{lane}_q25_n'],p[f'VH_{lane}_q25_n'])
    p['all_sources_six_of_six']=p.balanced_ge6.eq(1)
    for f in SIGNATURES:
        short={'peak_depolarization_mV':'peak','plateau_level_mV':'plateau','stim_end_depolarization_mV':'stim_end','rise_tau_s':'rise_tau'}[f]
        dh=p[f'DH_delta_{f}'];vh=p[f'VH_delta_{f}'];dd=dh-vh
        available=np.isfinite(dh)&np.isfinite(vh)
        passed=available.copy();resid=np.zeros(len(p))
        for label,values in [('delta_DH',dh),('delta_VH',vh),('delta_DH_minus_VH',dd)]:
            k=(contrast_name,f,label);t=targets.get(k,{})
            p[f'{short}_{label}']=values
            if t.get('status')!='AVAILABLE':
                available &=False;passed &=False
                p[f'{short}_{label}_compatible']=False;continue
            lo=float(t['bootstrap_ci_low']);hi=float(t['bootstrap_ci_high']);mu=float(t['estimate'])
            inside=values.between(lo,hi)
            sign=int(t['supported_sign'])
            sign_ok=values*sign>0 if sign else pd.Series(True,index=p.index)
            inside &=sign_ok
            p[f'{short}_{label}_compatible']=inside
            passed &=inside
            scale=max(float(t['bootstrap_sd']),1e-12)
            resid=np.maximum(resid,np.abs(values.to_numpy()-mu)/scale)
        p[f'{short}_status']=np.where(available,'AVAILABLE','NOT_EVALUABLE')
        p[f'{short}_compatible']=passed
        p[f'{short}_max_standardized_mismatch']=np.where(available,resid,np.inf)
    p['signature_contrast']=contrast_name;p['lane']=lane
    p['match_status']=np.select([
        p.all_sources_six_of_six&p.peak_compatible,
        p.balanced_ge6.gt(0)&p.peak_compatible,
        p.peak_compatible],['ALL_SOURCES_6OF6_AND_PEAK_SIGNATURE',
                           'SOME_SOURCES_6OF6_AND_COHORT_PEAK_SIGNATURE',
                           'COHORT_PEAK_SIGNATURE_PARTIAL_COVERAGE'],default='PRIMARY_CRITERIA_NOT_MET')
    p['mv_signature_status']='NOT_EVALUABLE';p['mv_signature_distance']=np.nan;p['mv_signature_compatible']=False
    j=joint.get(contrast_name,{})
    if j.get('status')=='AVAILABLE':
        a=p[['peak_delta_DH_minus_VH','plateau_delta_DH_minus_VH','stim_end_delta_DH_minus_VH']].to_numpy(float)
        mask=np.isfinite(a).all(axis=1)
        z=a[mask]-np.asarray(j['mean']);inv=np.linalg.pinv(j['covariance'],rcond=1e-10)
        dist=np.sqrt(np.maximum(0,np.einsum('ij,jk,ik->i',z,inv,z)))
        p.loc[mask,'mv_signature_distance']=dist
        p.loc[mask,'mv_signature_compatible']=dist<=j['bootstrap_distance_quantile']
        p.loc[mask,'mv_signature_status']='SENSITIVITY_ONLY'
    return rank(p)


def rank(p):
    if p.empty:return p
    cols=['balanced_ge6','balanced_ge5','balanced_ge4','balanced_q25_n','balanced_mean_n',
          'peak_compatible','peak_max_standardized_mismatch']
    return p.sort_values(cols,ascending=[False,False,False,False,False,False,True],kind='stable')


def retain(p, k=5):
    """Keep the acceptance leaders AND compatible-signature alternatives.

    This does not change ranking: it prevents a high-coverage but wrong-signature
    leader from hiding a lower-coverage mapping that meets the complete target.
    """
    a=rank(p)
    if a.empty:return a
    b=a.loc[a.peak_compatible].head(k)
    return pd.concat([a.head(k),b],ignore_index=True).drop_duplicates(['DH_key','VH_key'])


def _region_pool(d, lane, n):
    return d.sort_values([f'{lane}_ge6',f'{lane}_ge5',f'{lane}_ge4',f'{lane}_q25_n',f'{lane}_mean_n'],
                         ascending=False,kind='stable').head(n)


def effects(d, prefix, bounds):
    out=[]
    for c in PARAMS:
        v=d[prefix+c].to_numpy(float);lo,hi=bounds[c]
        if c=='gate_midpoint_shift_mM':a=v/(hi-lo)
        else:
            a=np.full(len(v),np.nan);mask=v>0
            a[mask]=-np.log(v[mask])/(-np.log(lo))
        out.append(a)
    return np.column_stack(out)


def geometry(p,cfg):
    p=p.copy();a=effects(p,'DH_',cfg['operator_geometry']);b=effects(p,'VH_',cfg['operator_geometry'])
    valid=np.isfinite(a).all(axis=1)&np.isfinite(b).all(axis=1)
    na=np.linalg.norm(np.nan_to_num(a),axis=1);nb=np.linalg.norm(np.nan_to_num(b),axis=1)
    cos=np.full(len(p),np.nan)
    both=valid&(na>1e-12)&(nb>1e-12)
    cos[both]=(a[both]*b[both]).sum(axis=1)/(na[both]*nb[both])
    # Only exact identity is on every ray. "Near identity" is not silently equated.
    cos[valid&((na<=1e-12)|(nb<=1e-12))]=1.
    p['ray_cosine']=np.clip(cos,-1,1);p['DH_effect_magnitude']=na;p['VH_effect_magnitude']=nb
    p['magnitude_order_VH_le_DH']=valid&(nb<=na+1e-12)
    p['exact_identity_DH']=valid&(na<=1e-12);p['exact_identity_VH']=valid&(nb<=1e-12)
    p['ray_geometry_available']=valid
    return p


def pairs_for_points(a,b,how='cross'):
    if how=='shared':
        p=a.add_prefix('DH_').merge(b.add_prefix('VH_'),left_on='DH_key',right_on='VH_key',how='inner')
    else:p=a.add_prefix('DH_').merge(b.add_prefix('VH_'),how='cross')
    return p.reset_index(drop=True)


def candidate_search(points, cfg, targets, joint, dataset):
    """Enumerate all H0 points, and declared candidate-pool H1/H2/H3 pairs.

    H2/H3 are explicitly pool-restricted searches, not proofs of global optimality.
    All available points remain in the archived phenotype score table.
    """
    rows=[];audit=[];n=int(cfg['pair_pool_per_region'])
    for q,ds in points.groupby('q'):
        contrast_name='CONTROL_to_'+q
        for lane in cfg['lanes']:
            all_h2=[];all_h1=[];all_order=[];region_pools={'DH':[],'VH':[]}
            for family,g in ds.groupby('family'):
                a=g.loc[g.r.eq('DH')];b=g.loc[g.r.eq('VH')]
                require(len(a)>0 and len(b)>0,f'{dataset}/{family}: missing phenotype point scores')
                h0=evaluate_pairs(pairs_for_points(a,b,'shared'),targets,lane,contrast_name,joint)
                if len(h0):
                    h0=retain(h0).copy();h0['hypothesis']='H0';rows.append(h0)
                ap=_region_pool(a,lane,n);bp=_region_pool(b,lane,n)
                region_pools['DH'].append(ap);region_pools['VH'].append(bp)
                pairs=geometry(pairs_for_points(ap,bp),cfg)
                scored=evaluate_pairs(pairs,targets,lane,contrast_name,joint)
                h2=retain(scored).copy();h2['hypothesis']='H2';all_h2.append(h2);rows.append(h2)
                h1=retain(scored.loc[scored.ray_cosine.ge(cfg['direction_cosine_min'])]).copy()
                if len(h1): h1['hypothesis']='H1_SAMPLED_APPROXIMATE';rows.append(h1);all_h1.append(h1)
                ordered=retain(scored.loc[scored.ray_cosine.ge(cfg['direction_cosine_min'])&scored.magnitude_order_VH_le_DH]).copy() if q=='MFA' else scored.iloc[:0].copy()
                if len(ordered):ordered['hypothesis']='H1_ORDERED_SAMPLED_APPROXIMATE';rows.append(ordered);all_order.append(ordered)
                audit.append({'dataset':dataset,'condition':q,'lane':lane,'family':family,
                              'n_DH_points':len(a),'n_VH_points':len(b),'DH_pair_pool':len(ap),'VH_pair_pool':len(bp),
                              'n_pairs_tested':len(pairs),'n_peak_compatible_tested_pairs':int(scored.peak_compatible.sum()),'pair_pool_truncated':len(ap)<len(a) or len(bp)<len(b),
                              'H1_status':'AVAILABLE' if len(h1) else 'NO_PAIR_MET_GEOMETRY',
                              'H1_ordered_status':'AVAILABLE' if len(ordered) else 'NO_PAIR_MET_GEOMETRY'})
            # H3: global region-specific prescreen. Include H2 finalists to ensure
            # allowing more flexibility never accidentally excludes the H2 result.
            ap=_region_pool(pd.concat(region_pools['DH']),lane,n)
            bp=_region_pool(pd.concat(region_pools['VH']),lane,n)
            p=evaluate_pairs(geometry(pairs_for_points(ap,bp),cfg),targets,lane,contrast_name,joint)
            if all_h2:p=pd.concat([p]+all_h2,ignore_index=True).drop_duplicates(['DH_key','VH_key'])
            p=retain(p).copy();p['hypothesis']='H3';rows.append(p)
    if not rows:raise ContractError('No testable candidates')
    out=pd.concat(rows,ignore_index=True)
    out['dataset']=dataset
    out['candidate_id']=[hashlib.sha256(f'{dataset}|{r.lane}|{r.hypothesis}|{r.DH_key}|{r.VH_key}'.encode()).hexdigest()[:24]
                         for r in out.itertuples()]
    out['inference_status']='RETROSPECTIVE_DIAGNOSTIC_NO_INDEPENDENT_VALIDATION'
    out['classifier_used_in_ranking']=False
    return out.drop_duplicates('candidate_id'),pd.DataFrame(audit)


def run_candidates(cfg,root):
    check_seal(root,'experiment');check_seal(root,'rescore')
    targets=target_map(root);joint=json.loads((root/'experimental_multivariate_sensitivity.json').read_text())
    allrows=[];audits=[]
    for ds in cfg['datasets']:
        print('  Comparing H0/H1/H2/H3:',ds,flush=True)
        pts=read(root/f'{ds}_point_regions.csv.gz')
        rows,audit=candidate_search(pts,cfg,targets,joint,ds)
        csv(rows,root/f'{ds}_candidates.csv.gz');allrows.append(rows);audits.append(audit)
    c=pd.concat(allrows,ignore_index=True)
    best=rank(c).groupby(['dataset','DH_q','lane','hypothesis'],sort=False).head(1)
    alt=rank(c.loc[c.peak_compatible]).groupby(['dataset','DH_q','lane','hypothesis'],sort=False).head(1)
    csv(alt,root/'signature_compatible_alternatives.csv')
    csv(best,root/'hypothesis_summary.csv');csv(pd.concat(audits,ignore_index=True),root/'search_pool_audit.csv')
    csv(c,root/'candidate_registry.csv.gz')
    cols=['candidate_id','dataset','DH_q','lane','hypothesis','DH_family','VH_family','DH_point','VH_point',
          'balanced_ge6','balanced_ge5','balanced_ge4','balanced_mean_n','peak_compatible','peak_max_standardized_mismatch',
          'peak_delta_DH','peak_delta_VH','peak_delta_DH_minus_VH','match_status','mv_signature_status','mv_signature_compatible']
    csv(best[[x for x in cols if x in best]],root/'review_summary.csv')
    seal(root,'hypotheses',[root/'hypothesis_summary.csv',root/'candidate_registry.csv.gz',root/'review_summary.csv',root/'signature_compatible_alternatives.csv'])
    return {'stage':'hypotheses','status':'PASS','n_candidates_kept':len(c),'n_summary_rows':len(best),
            'classifier_ranking':False,'overlap_penalized':False,'H1_search':'sampled approximate ray; geometry cutoff required, never silently relaxed'}


def ray_loso(cfg,root,dataset='mfa_ray'):
    """Reselect on other model sources. Report held-source acceptance only.

    Population signature is evaluated on the training cohort; one held model
    source is NOT compared to a population-mean experimental CI as a cell gate.
    This is source robustness, not validation on new biological recordings.
    """
    require(dataset in cfg['datasets'],'Requested fixed-ray dataset is absent.')
    require(cfg['datasets'][dataset]['role']=='fixed_ray_full_panel','LOSO here is restricted to the prespecified fixed ray, not globally adaptive refinement points.')
    p=load_profiles_for_keys(root,dataset)
    require(len(p)>0,'No rescored ray source profiles')
    targets=target_map(root);joint=json.loads((root/'experimental_multivariate_sensitivity.json').read_text())
    rows=[]
    for sid in sorted(p.sid.unique()):
        print('  Leave-one-source-out',sid,flush=True)
        tr=p.loc[p.sid.ne(sid)].copy();te=p.loc[p.sid.eq(sid)]
        require(tr.groupby('r').sid.nunique().min()>=2,'Too few sources for LOSO')
        points=point_regions(tr)
        choices,_=candidate_search(points,cfg,targets,joint,dataset)
        best=rank(choices).groupby(['DH_q','lane','hypothesis'],sort=False).head(1)
        r=te.r.iloc[0]
        for _,ch in best.iterrows():
            key=ch[f'{r}_key'];held=te.loc[te.key.eq(key)]
            require(len(held)==1,'Missing held-source prediction at selected fixed-ray point')
            h=held.iloc[0]
            rows.append({'source':sid,'phenotype':r,'condition':h.q,'lane':ch.lane,'hypothesis':ch.hypothesis,
                         'DH_training_point':ch.DH_point,'VH_training_point':ch.VH_point,
                         'held_expected_accepted_count':int(h[f'{ch.lane}_n']),
                         'held_6of6':bool(h[f'{ch.lane}_n']==6),
                         'held_delta_peak':h['delta_'+SIGNATURES[0]],
                         'training_peak_signature_compatible':bool(ch.peak_compatible)})
    detail=pd.DataFrame(rows);csv(detail,root/'ray_source_LOSO_detail.csv')
    summary=detail.groupby(['condition','lane','hypothesis','phenotype']).agg(
        n_sources=('source','nunique'),held_6of6_fraction=('held_6of6','mean'),
        mean_accepted_current_count=('held_expected_accepted_count','mean'),
        procedure_mean_delta_peak=('held_delta_peak','mean')).reset_index()
    summary['interpretation']='Fold-reselected procedure; not one frozen operator; not new biological evidence.'
    csv(summary,root/'ray_source_LOSO_summary.csv')
    return {'stage':'ray-loso','status':'PASS','n_held_source_evaluations':len(detail)}
