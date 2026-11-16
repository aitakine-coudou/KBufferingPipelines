from __future__ import annotations

from pathlib import Path
import hashlib
import json
import numpy as np
import pandas as pd

from .common import *
from .inputs import baseline, normalize_predictions, registry, source_panel


def mahal_legacy(x, center, cov):
    """Exact frozen astrodeg.metrics.mahal geometry, vectorized by finite mask.

    The historical code marginalized to finite coordinates, retained its fixed
    threshold, and used pinv(rcond=1e-10). We retain and explicitly report this;
    no new feature weights, imputation, or seven-dimensional confidence claim for
    incomplete rows is introduced here.
    """
    x=np.asarray(x,float);center=np.asarray(center,float);cov=np.asarray(cov,float)
    masks=np.isfinite(x)&np.isfinite(center)&np.isfinite(np.diag(cov))
    d=np.full(len(x),np.nan);n=masks.sum(axis=1)
    for mask in np.unique(masks,axis=0):
        rows=(masks==mask).all(axis=1)
        if not mask.any(): continue
        z=x[rows][:,mask]-center[mask]
        inv=np.linalg.pinv(cov[np.ix_(mask,mask)],rcond=1e-10)
        sq=np.einsum('ij,jk,ik->i',z,inv,z)
        d[rows]=np.sqrt(np.maximum(0,sq))
    return d,n


def acceptance(d, reg):
    d=d.copy()
    for scope in ('expected','other'):
        d[f'{scope}_distance']=np.nan
        d[f'{scope}_strict_normalized']=np.nan;d[f'{scope}_predictive_normalized']=np.nan
        d[f'{scope}_nfeatures']=0
    for (q,r,cur),idx in d.groupby(['q','r','current']).groups.items():
        x=d.loc[idx,list(FEATURES)].to_numpy(float)
        for scope,rr in [('expected',r),('other','VH' if r=='DH' else 'DH')]:
            e=reg[q,int(cur),rr];distance,n=mahal_legacy(x,e['center'],e['cov'])
            d.loc[idx,f'{scope}_distance']=distance;d.loc[idx,f'{scope}_nfeatures']=n
            for lane,t in [('strict','acceptance_threshold_primary'),('predictive','acceptance_threshold_cv')]:
                d.loc[idx,f'{scope}_{lane}_normalized']=distance/float(e[t])
    for lane in ('strict','predictive'):
        for sc in ('expected','other'):
            d[f'{sc}_{lane}']=d.physical & d[f'{sc}_{lane}_normalized'].le(1) & d[f'{sc}_nfeatures'].gt(0)
        e=d[f'expected_{lane}'];o=d[f'other_{lane}']
        d[f'overlap_{lane}']=e&o
        d[f'wrong_only_{lane}']=~e&o
    d['predictive_only']=d.expected_predictive & ~d.expected_strict
    d['evidence_tier']=np.select([d.expected_strict,d.predictive_only],['STRICT','PREDICTIVE_ONLY'],default='FAIL')
    # Non-nested radii are allowed. STRICT does not imply predictive membership.
    d['missing_feature_qc_required']=d.expected_nfeatures.ne(7)
    return d


def profiles(d, base):
    require(not d.duplicated(['key','sid','current']).any(),'Duplicate operator/source/current rows; cannot stitch or double count.')
    groups=d.groupby(['key','sid'],sort=False)
    sizes=groups.current.nunique()
    require(sizes.eq(6).all(),'Incomplete six-current prediction group. Include failed simulations explicitly; do not drop them.')
    # Verify fixed operator parameters across currents and sources for each point.
    for c in PARAMS:
        require(d.groupby('key')[c].nunique(dropna=False).le(1).all(),f'{c} changes by source/current within one operator point.')
    d=d.merge(base[['sid','current']+list(set(FEATURES+SIGNATURES))],on=['sid','current'],how='left',suffixes=('','__C'),validate='many_to_one')
    x=d.current.map(dict(zip(CURRENTS,np.arange(1.,7.)-3.5))).to_numpy(float)
    d['_x']=x;d['_x2']=x*x
    keys=['key','sid']
    ag={'dataset':'first','q':'first','r':'first','family':'first','point':'first','physical':'sum','simulation_ok':'sum',
        'predictive_only':'sum','expected_nfeatures':'min','missing_feature_qc_required':'sum'}
    ag.update({c:'first' for c in PARAMS})
    if 'lambda' in d:ag['lambda']='first'
    for lane in ('strict','predictive'):
        for c in [f'expected_{lane}',f'other_{lane}',f'overlap_{lane}',f'wrong_only_{lane}']:ag[c]='sum'
        ag[f'expected_{lane}_normalized']='max'
    p=d.groupby(keys,sort=False).agg(ag).reset_index()
    p=p.rename(columns={'physical':'n_physical','simulation_ok':'n_simulation_ok','predictive_only':'n_predictive_only',
                        'expected_nfeatures':'min_nfeatures','missing_feature_qc_required':'n_missingfeature_currents'})
    # Fixed-design per-source slopes; valid only at all six currents. Secondary
    # incomplete features remain unavailable rather than borrowing correlated peaks.
    for f in SIGNATURES:
        delta=pd.to_numeric(d[f],errors='coerce')-pd.to_numeric(d[f+'__C'],errors='coerce')
        ok=np.isfinite(delta) & d.simulation_ok & d.physical
        temp=d[keys].copy();temp['_v']=delta.where(ok)*x;temp['_n']=ok.astype(int)
        val=temp.groupby(keys).agg(_v=('_v','sum'),_n=('_n','sum'))
        val[f'delta_{f}']=val._v/(17.5)
        val.loc[val._n.ne(6),f'delta_{f}']=np.nan
        p=p.merge(val[[f'delta_{f}']].reset_index(),on=keys,validate='one_to_one')
    # Raw baseline/treatment peak slopes permit a baseline-confounding audit.
    for name,col in [('baseline_peak_slope',SIGNATURES[0]+'__C'),('target_peak_slope',SIGNATURES[0])]:
        temp=d[keys].copy();temp['_v']=pd.to_numeric(d[col],errors='coerce')*x
        temp['_n']=np.isfinite(d[col]).astype(int)
        a=temp.groupby(keys).agg(_v=('_v','sum'),_n=('_n','sum'))
        a[name]=(a._v/17.5).where(a._n.eq(6))
        p=p.merge(a[[name]].reset_index(),on=keys,validate='one_to_one')
    for lane in ('strict','predictive'):
        p[f'{lane}_n']=p[f'expected_{lane}'].astype(int)
        p[f'{lane}_coverage_tier']=np.select([p[f'{lane}_n'].eq(6),p[f'{lane}_n'].eq(5),p[f'{lane}_n'].eq(4)],
                                            ['6_OF_6','5_OF_6','4_OF_6'],default='BELOW_4_OF_6')
    return p,d


def point_regions(p):
    ag={'dataset':'first','q':'first','family':'first','point':'first','sid':'nunique',
        'n_physical':'min','n_simulation_ok':'min','min_nfeatures':'min','n_missingfeature_currents':'sum'}
    ag.update({c:'first' for c in PARAMS})
    if 'lambda' in p:ag['lambda']='first'
    out=p.groupby(['key','r'],sort=False).agg(ag).rename(columns={'sid':'n_sources'}).reset_index()
    for lane in ('strict','predictive'):
        w=p[['key','r',f'{lane}_n']].copy()
        for n in (6,5,4):w[f'{lane}_ge{n}']=w[f'{lane}_n'].ge(n).astype(float)
        a=w.groupby(['key','r']).agg(**{f'{lane}_ge{n}':(f'{lane}_ge{n}','mean') for n in (6,5,4)},
               **{f'{lane}_mean_n':(f'{lane}_n','mean'),f'{lane}_q25_n':(f'{lane}_n',lambda x:x.quantile(.25)),
                  f'{lane}_min_n':(f'{lane}_n','min')}).reset_index()
        out=out.merge(a,on=['key','r'],validate='one_to_one')
    for f in SIGNATURES:
        col=f'delta_{f}'
        a=p.groupby(['key','r'])[col].agg(['mean','count']).reset_index().rename(columns={'mean':col,'count':f'n_delta_{f}'})
        out=out.merge(a,on=['key','r'],validate='one_to_one')
        # No complete-primary group estimate from dropping failed sources.
        out.loc[out[f'n_delta_{f}'].ne(out.n_sources),col]=np.nan
    for col in ['baseline_peak_slope','target_peak_slope']:
        a=p.groupby(['key','r'])[col].mean().reset_index()
        out=out.merge(a,on=['key','r'],validate='one_to_one')
    return out


def scan(config,path,root,resume=False):
    sources=source_panel(Path(config['source_manifest']));base=baseline(Path(config['baseline_profiles']),sources)
    reg=registry(Path(config['uncertainty_registry']))
    audits=[]
    for ds,spec in config['datasets'].items():
        print(f'  Dataset {ds}: {len(spec["files"])} input files',flush=True)
        allpoints=[];seen=set();source_set=None
        for i,rawpath in enumerate(spec['files']):
            verify_contract(config,path,root,raw_paths=[rawpath])
            token=hashlib.sha256((ds+'|'+str(Path(rawpath).resolve())+'|'+sha(Path(rawpath))).encode()).hexdigest()[:24]
            cache=root/'cache'/ds;cache.mkdir(parents=True,exist_ok=True)
            fp=cache/(token+'_profiles.csv.gz');pp=cache/(token+'_points.csv.gz');au=cache/(token+'_audit.json')
            if resume and fp.exists() and pp.exists() and au.exists():
                aud=json.loads(au.read_text())
                require(aud.get('profile_sha256')==sha(fp) and aud.get('point_sha256')==sha(pp),'Rescore checkpoint changed or incomplete. Do not reuse it; start a new diagnostic run.')
                pts=read(pp);keys=set(pts.key)
            else:
                raw=read(Path(rawpath));d=normalize_predictions(raw,sources,ds)
                d=acceptance(d,reg)
                mismatch=0
                if 'legacy_expected_region_normalized_distance' in d:
                    old=pd.to_numeric(d.legacy_expected_region_normalized_distance,errors='coerce')
                    m=np.isfinite(old)&np.isfinite(d.expected_strict_normalized)
                    mismatch=int((~np.isclose(old[m],d.expected_strict_normalized[m],rtol=1e-6,atol=1e-8)).sum())
                    require(mismatch==0, f'{rawpath}: strict distance differs from saved upstream score ({mismatch} rows). Stop and audit schema/registry; never silently replace geometry.')
                p,enriched=profiles(d,base)
                pts=point_regions(p);keys=set(pts.key)
                sets=p.groupby('key').sid.agg(lambda x:tuple(sorted(x)))
                require(sets.nunique()==1,f'{ds}: operator points evaluated on different source sets. Keep them in separate datasets.')
                aud={'dataset':ds,'input_path':rawpath,'input_rows':len(raw),'source_ids':list(sets.iloc[0]),
                     'n_points':len(keys),'n_profiles':len(p),'strict_distance_discrepancies':mismatch,
                     'n_failed_simulations':int((~d.simulation_ok).sum()),'cache_profiles':str(fp),'cache_points':str(pp)}
                csv(p,fp);csv(pts,pp);aud['profile_sha256']=sha(fp);aud['point_sha256']=sha(pp);atomic_json(aud,au)
            require(not seen.intersection(keys),f'{ds}: same point appears in multiple input files; remove duplicate inputs.')
            seen.update(keys)
            ss=set(aud['source_ids'])
            actual=sources.loc[sources.sid.isin(ss),'r'].value_counts().to_dict()
            require(actual==spec.get('expected_sources_per_region',actual),f'{ds}: source counts {actual} differ from the frozen intended panel {spec.get("expected_sources_per_region")}.')
            if source_set is None:source_set=ss
            require(source_set==ss,f'{ds}: dataset crosses different source panels; split datasets first.')
            allpoints.append(pts);audits.append(aud)
            print(f'    {i+1}/{len(spec["files"])}: {aud["n_points"]} points',flush=True)
        csv(pd.concat(allpoints,ignore_index=True),root/f'{ds}_point_regions.csv.gz')
    atomic_json(audits,root/'scan_audit.json')
    seal(root,'rescore',[root/'scan_audit.json']+[root/f'{ds}_point_regions.csv.gz' for ds in config['datasets']])
    return {'stage':'rescore','status':'PASS','new_ODE_simulations':0,'datasets':len(config['datasets']),
            'prediction_rows':sum(x['input_rows'] for x in audits),'point_profiles':sum(x['n_profiles'] for x in audits)}


def load_profiles_for_keys(root:Path,dataset:str,keys=None):
    frames=[]
    for p in sorted((root/'cache'/dataset).glob('*_profiles.csv.gz')):
        d=read(p)
        if keys is not None:d=d.loc[d.key.isin(keys)]
        if len(d):frames.append(d)
    return pd.concat(frames,ignore_index=True) if frames else pd.DataFrame()
