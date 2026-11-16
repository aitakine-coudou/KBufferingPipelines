"""Frozen-baseline metrics and paired model comparisons; no experimental refitting."""
from pathlib import Path
import json,itertools,warnings
import numpy as np,pandas as pd
from scipy.spatial.distance import cdist,pdist,squareform
from scipy.integrate import trapezoid
from scipy.stats import linregress,spearmanr
from simulation import ROOT,COORD,features
O=ROOT/'outputs';RNG=np.random.default_rng(73419)
IDS=COORD.display_id.tolist();REG=dict(zip(COORD.display_id,COORD.phenotype))
BLOCKS={'burden':['log_absolute_peak','asinh_AUC','residual'],
        'recovery':['log_amplitude','log_rise','log_t1e','log_AUC','residual']}

def transform(df):
    d=df.copy()
    for name,source in [('log_absolute_peak','absolute_peak'),('log_amplitude','amplitude'),('log_rise','rise'),('log_t1e','t1e'),('log_AUC','AUC')]:
        v=d[source].to_numpy();d[name]=np.log(np.where(v>0,v,np.nan))
    d['asinh_AUC']=np.arcsinh(d.AUC)
    for c in ['DF','DI']:
        d[c]=pd.to_numeric(d[c],errors='coerce')
    return d

def fit_ruler(base,cols,shrink=.2):
    v=base[np.isfinite(base[cols]).all(axis=1)].copy()
    groups=list(v.groupby(['region','load'],sort=True));nloads={r:v[v.region==r].load.nunique() for r in ['DH','VH']}
    residuals=[];weights=[];centers=[];centervalues=[]
    for (r,l),g in groups:
        x=g[cols].to_numpy();center=x.mean(axis=0);residuals.extend(x-center);weights.extend([.5/nloads[r]/len(g)]*len(g));centervalues.append(center)
        centers.append({'region':r,'load':l,'n':len(g),'center':center.tolist()})
    w=np.asarray(weights);w=w/w.sum();res=np.asarray(residuals);cov=(res*w[:,None]).T@res
    scale=np.sqrt(np.diag(cov));fallback=np.std(v[cols].to_numpy(),axis=0);constant=scale<1e-10;scale[constant]=np.maximum(fallback[constant],1.)
    corr=cov/np.outer(scale,scale);corr[np.diag_indices_from(corr)]=1.
    cr=(1-shrink)*corr+shrink*np.eye(len(cols))
    value,vec=np.linalg.eigh(cr);white=np.diag(1/scale)@((vec/np.sqrt(value))@vec.T)
    return {'features':cols,'scale':scale.tolist(),'correlation':corr.tolist(),'regularized_cov_scaled':cr.tolist(),'white':white.tolist(),
       'shrinkage':shrink,'centers':centers,'n_training_rows':len(v),'fallback_scale_features':[cols[i] for i in np.flatnonzero(constant)],
       'note':'Frozen CONTROL within-region/within-load dispersion; equal region/load weighting; no biological acceptance threshold.'}

def vectors(data,cols,white,loads):
    out={}
    for mid,g in data.groupby('mid'):
        g=g.drop_duplicates('load').set_index('load').reindex(loads)
        x=g[cols].to_numpy(float)
        if np.isfinite(x).all():out[mid]=(x@white).ravel()/np.sqrt(len(loads)*len(cols))
    return out

def energy(x,y):
    if not len(x) or not len(y):return np.nan
    x=np.asarray(x);y=np.asarray(y)
    val=2*cdist(x,y).mean()-cdist(x,x).mean()-cdist(y,y).mean()
    if val < -1e-9:raise RuntimeError('Energy distance must be nonnegative in the frozen Euclidean embedding')
    return max(0.,float(val))

def slope(x,y):
    x=np.asarray(x,float);y=np.asarray(y,float);ok=np.isfinite(x)&np.isfinite(y)
    if ok.sum()<3 or np.ptp(x[ok])<1e-10:return np.nan,np.nan,int(ok.sum())
    fit=linregress(x[ok],y[ok]);return float(fit.slope),float(fit.rvalue**2),int(ok.sum())

def trace(record):
    with np.load(ROOT/record.trajectory_file,allow_pickle=False) as z:return pd.DataFrame({k:z[k] for k in z.files})

def main():
    raw=pd.read_csv(O/'raw_features.csv');d=transform(raw)
    assert len(d)==len(pd.read_csv(O/'job_manifest.csv')),'Not all simulation jobs complete.'
    # Availability remains a result; no dropping of incomplete drug cells before reporting.
    av=[]
    for (arm,form,cond,load),g in d[d.series=='main'].groupby(['arm','formulation','condition','load']):
        for r,h in g.groupby('region'):
            av.append({'arm':arm,'formulation':form,'condition':cond,'load':load,'region':r,'n_original':len(h),
                'n_window_complete':int(h.window_complete.sum()),'n_EF':int(h.phi.notna().sum()),'n_t1e':int(h.t1e.notna().sum()),
                'n_recovery_vector':int(np.isfinite(h[BLOCKS['recovery']]).all(axis=1).sum()),'n_no_positive':int(h.amplitude.le(1e-4).sum()),
                'n_t1e_preoffset':int(h.t1e_status.eq('PREOFFSET').sum()),'n_t1e_missingreturn':int(h.t1e_status.eq('MISSING_RETURN').sum())})
    pd.DataFrame(av).to_csv(O/'metric_availability.csv',index=False)
    rulers={};pairrows=[];disp=[];groups=[];loadchange=[];regionload=[];all_vec={};pres=[]
    for arm in ['common','calibrated']:
        a=d[(d.arm==arm)&(d.series=='main')];base=a[(a.formulation=='cumulative')&(a.condition=='CONTROL')]
        loads=sorted(base.load.unique());domains={'six':loads}
        if arm=='common':domains['high5']=[x for x in loads if x>=10.]
        for block,cols in BLOCKS.items():
            rule=fit_ruler(base,cols);rulers[arm+'_'+block]=rule
            white=np.array(rule['white'])
            # Nonprobabilistic distance scale sensitivity retained in output; no rule optimized on effects.
            for form in sorted(a.formulation.unique()):
                aa=a[a.formulation==form];bb=aa[aa.condition=='CONTROL']
                for domain,ll in domains.items():
                    vec={q:vectors(aa[aa.condition==q],cols,white,ll) for q in ['CONTROL','MFA','MFA_BA']}
                    all_vec[(arm,form,block,domain)]=vec
                    for q,vals in vec.items():
                        ids=[mid for mid in IDS if mid in vals];v=np.array([vals[mid] for mid in ids]);dist=squareform(pdist(v)) if len(ids)>1 else np.zeros((len(ids),len(ids)))
                        pd.DataFrame(dist,index=ids,columns=ids).to_csv(O/f'distance_matrix_{arm}_{form}_{block}_{domain}_{q}.csv')
                        for i,j in itertools.combinations(range(len(ids)),2):
                            pairrows.append({'arm':arm,'formulation':form,'block':block,'domain':domain,'condition':q,'mid_a':ids[i],'mid_b':ids[j],
                              'pair_type':REG[ids[i]] if REG[ids[i]]==REG[ids[j]] else 'DH_VH','distance':dist[i,j]})
                        xx=np.array([vals[mid] for mid in ids if REG[mid]=='DH']);yy=np.array([vals[mid] for mid in ids if REG[mid]=='VH'])
                        groups.append({'arm':arm,'formulation':form,'block':block,'domain':domain,'contrast':'DH_vs_VH','condition':q,
                            'n_DH':len(xx),'n_VH':len(yy),'energy':energy(xx,yy),
                            'centroid_distance':float(np.linalg.norm(xx.mean(axis=0)-yy.mean(axis=0))) if len(xx) and len(yy) else np.nan,
                            'DH_mean_pair_distance':float(pdist(xx).mean()) if len(xx)>1 else np.nan,'VH_mean_pair_distance':float(pdist(yy).mean()) if len(yy)>1 else np.nan})
                    for q in ['MFA','MFA_BA']:
                        common=[mid for mid in IDS if mid in vec['CONTROL'] and mid in vec[q]]
                        for mid in IDS:
                            g0=bb[bb.mid==mid].set_index('load').reindex(ll);gq=aa[(aa.condition==q)&(aa.mid==mid)].set_index('load').reindex(ll)
                            z=(gq[cols].to_numpy()-g0[cols].to_numpy())@white/np.sqrt(len(cols));valid=np.isfinite(z).all(axis=1)
                            di=np.linalg.norm(z[valid],axis=1)
                            row={'arm':arm,'formulation':form,'block':block,'domain':domain,'condition':q,'mid':mid,'region':REG[mid],
                                'n_required_loads':len(ll),'n_valid_loads':int(valid.sum()),'complete_profile':bool(valid.all()),
                                'distance':float(np.sqrt(np.mean(di**2))) if valid.all() else np.nan,'max_distance':float(di.max()) if valid.all() else np.nan,
                                'partial_distance_over_available_loads':float(np.sqrt(np.mean(di**2))) if len(di) else np.nan}
                            disp.append(row)
                        # Paired common-complete cohort for distribution shifts; denominator explicit.
                        for r in ['DH','VH']:
                            sub=[mid for mid in common if REG[mid]==r]
                            x=np.array([vec['CONTROL'][mid] for mid in sub]);y=np.array([vec[q][mid] for mid in sub])
                            groups.append({'arm':arm,'formulation':form,'block':block,'domain':domain,'contrast':'CONTROL_to_'+q,'condition':q,'region':r,
                                'n_paired':len(sub),'energy':energy(x,y),'centroid_distance':float(np.linalg.norm(x.mean(axis=0)-y.mean(axis=0))) if len(sub) else np.nan})
                        changes={mid:vec[q][mid]-vec['CONTROL'][mid] for mid in common}
                        xx=[changes[mid] for mid in common if REG[mid]=='DH'];yy=[changes[mid] for mid in common if REG[mid]=='VH']
                        groups.append({'arm':arm,'formulation':form,'block':block,'domain':domain,'contrast':'DH_vs_VH_change','condition':q,
                              'n_DH':len(xx),'n_VH':len(yy),'energy':energy(xx,yy)})
                    # Per-model load path and endpoint: complete profiles only.
                    for q in ['CONTROL','MFA','MFA_BA']:
                        for mid in IDS:
                            g=aa[(aa.condition==q)&(aa.mid==mid)].set_index('load').reindex(ll);z=g[cols].to_numpy()@white/np.sqrt(len(cols));good=np.isfinite(z).all()
                            steps=np.linalg.norm(np.diff(z,axis=0),axis=1)
                            loadchange.append({'arm':arm,'formulation':form,'block':block,'domain':domain,'condition':q,'mid':mid,'region':REG[mid],
                                'complete_profile':bool(good),'endpoint_distance':float(np.linalg.norm(z[-1]-z[0])) if good else np.nan,
                                'path_length':float(steps.sum()) if good else np.nan,'max_step_distance':float(steps.max()) if good else np.nan,
                                'max_distance_from_first':float(np.linalg.norm(z-z[0],axis=1).max()) if good else np.nan})
                # At each individual loading level.
                for q in ['CONTROL','MFA','MFA_BA']:
                    for ll,g in aa[aa.condition==q].groupby('load'):
                        vals=vectors(g,cols,white,[ll]);ids=[mid for mid in IDS if mid in vals]
                        for r in ['DH','VH','DH_VH']:
                            dd=[np.linalg.norm(vals[i]-vals[j]) for i,j in itertools.combinations(ids,2) if (REG[i]==REG[j]==r or (r=='DH_VH' and REG[i]!=REG[j]))]
                            regionload.append({'arm':arm,'formulation':form,'block':block,'condition':q,'load':ll,'pair_type':r,'n_pairs':len(dd),
                                'median_distance':float(np.median(dd)) if dd else np.nan,'mean_distance':float(np.mean(dd)) if dd else np.nan})
    (O/'frozen_distance_rulers.json').write_text(json.dumps(rulers,indent=2))
    pd.DataFrame(pairrows).to_csv(O/'pairwise_profile_distances.csv',index=False)
    pd.DataFrame(groups).to_csv(O/'distribution_distances.csv',index=False)
    pd.DataFrame(regionload).to_csv(O/'per_load_pairwise_summary.csv',index=False)
    pd.DataFrame(loadchange).to_csv(O/'load_path_sensitivity.csv',index=False)
    disp=pd.DataFrame(disp);disp.to_csv(O/'paired_profile_displacement.csv',index=False)
    # Pointwise paired effects, EF curves and slopes preserve sign and actual load.
    main=d[d.series=='main'].copy();base=main[main.condition=='CONTROL']
    fc=['baseline','absolute_peak','amplitude','rise','decay','t1e','tau','AUC','residual','phi','gate_mean','DF','DI','recovery_local_fraction']
    join=main.merge(base[['arm','formulation','mid','load']+fc],on=['arm','formulation','mid','load'],suffixes=('','_control'),validate='many_to_one')
    for f in fc:join['delta_'+f]=join[f]-join[f+'_control']
    for f in ['amplitude','rise','t1e','AUC']:
        join['log_ratio_'+f]=np.log(np.where((join[f]>0)&(join[f+'_control']>0),join[f]/join[f+'_control'],np.nan))
    join.to_csv(O/'paired_load_effects.csv',index=False)
    ef=[];slopes=[]
    for (arm,form,cond,mid),g in main.groupby(['arm','formulation','condition','mid']):
        g=g.sort_values('load');logA=np.log(np.where(g.amplitude>0,g.amplitude,np.nan));logL=np.log(np.where(g.excess_source_mM_per_s>0,g.excess_source_mM_per_s,np.nan))
        ba,r2a,na=slope(logA,g.phi);bl,r2l,nl=slope(logL,g.phi);bc,r2c,nc=slope(logA,np.log(np.where(g.C90>0,g.C90,np.nan)));br,rr,nr=slope(np.log(np.where(g.R>0,g.R,np.nan)),np.log(np.where(g.C>0,g.C,np.nan)))
        valid=g.phi.notna();v=g.phi[valid].to_numpy()
        x0=base[(base.arm==arm)&(base.formulation==form)&(base.mid==mid)].set_index('load').reindex(g.load)
        diff=g.phi.to_numpy()-x0.phi.to_numpy();good=np.isfinite(diff)
        ef.append({'arm':arm,'formulation':form,'condition':cond,'mid':mid,'region':REG[mid],'n_valid_EF':int(valid.sum()),
            'geomean_EF_available':float(np.exp(np.mean(v))) if len(v) else np.nan,'logEF_range':float(np.ptp(v)) if len(v)>1 else np.nan,
            'logEF_path_length':float(np.abs(np.diff(v)).sum()) if valid.all() else np.nan,
            'paired_logEF_RMS_six':float(np.sqrt(np.mean(diff**2))) if good.all() else np.nan,'paired_logEF_RMS_available':float(np.sqrt(np.mean(diff[good]**2))) if good.any() else np.nan,
            'paired_mean_logEF_change_six':float(np.mean(diff)) if good.all() else np.nan})
        slopes.append({'arm':arm,'formulation':form,'condition':cond,'mid':mid,'region':REG[mid],'b_EF_peak':ba,'abs_b_EF_peak':abs(ba),'n_EF_peak':na,'R2_EF_peak':r2a,
             'b_EF_input':bl,'abs_b_EF_input':abs(bl),'n_EF_input':nl,'R2_EF_input':r2l,'beta_clearance90_peak':bc,'n_beta_clearance':nc,'beta_R_C':br,'n_beta_RC':nr})
    pd.DataFrame(ef).to_csv(O/'EF_model_profiles.csv',index=False);pd.DataFrame(slopes).to_csv(O/'load_robustness_slopes.csv',index=False)
    # Region/load statistics use cells, not pair or sweep pseudo-replicates.
    summ=[]
    for key,g in main.groupby(['arm','formulation','condition','region','load']):
        for f in fc+['EF']:
            v=g[f].dropna();summ.append(dict(zip(['arm','formulation','condition','region','load'],key),feature=f,n_original=len(g),n_valid=len(v),
              mean=float(v.mean()),median=float(v.median()),q25=float(v.quantile(.25)),q75=float(v.quantile(.75))))
    pd.DataFrame(summ).to_csv(O/'regional_feature_profiles.csv',index=False)
    # Whole-model composition bootstrap; frozen ruler, paired effects carried with model.
    boot=[]
    for key,g in disp.groupby(['arm','formulation','block','domain','condition']):
        x=g[g.region=='DH'].distance.dropna().to_numpy();y=g[g.region=='VH'].distance.dropna().to_numpy()
        if len(x)<2 or len(y)<2:continue
        dx=np.median(RNG.choice(x,size=(2000,len(x)),replace=True),axis=1);dy=np.median(RNG.choice(y,size=(2000,len(y)),replace=True),axis=1);diff=dx-dy
        boot.append(dict(zip(['arm','formulation','block','domain','condition'],key),n_DH=len(x),n_VH=len(y),median_DH=float(np.median(x)),median_VH=float(np.median(y)),
              median_DH_minus_VH=float(np.median(x)-np.median(y)),composition_interval_low=float(np.quantile(diff,.025)),composition_interval_high=float(np.quantile(diff,.975)),
              interval_interpretation='whole-model finite-ensemble composition resampling; not a biological confidence interval'))
    pd.DataFrame(boot).to_csv(O/'regional_paired_displacement_summary.csv',index=False)
    # Scalar threshold curves avoid promoting any one model-scale distance to physiological acceptance.
    curves=[]
    pg=disp[(disp.arm=='common')&(disp.formulation=='cumulative')&(disp.block=='burden')&(disp.domain=='six')]
    limits=np.r_[0,np.geomspace(.001,30,160)]
    for (q,r),g in pg.groupby(['condition','region']):
        for lim in limits:curves.append({'condition':q,'region':r,'distance_tolerance':lim,'n_preserved':int((g.distance<=lim).sum()),'n_original':len(g),'fraction':float((g.distance<=lim).mean())})
    pd.DataFrame(curves).to_csv(O/'preservation_tolerance_curves.csv',index=False)
    # Shrinkage sensitivity, using each fixed baseline ruler and full six loads only.
    ss=[];loo=[]
    for arm in ['common','calibrated']:
        a=main[(main.arm==arm)&(main.formulation=='cumulative')];base=a[a.condition=='CONTROL'];loads=sorted(base.load.unique())
        for sh in [.05,.2,.5,1.]:
            rr=fit_ruler(base,BLOCKS['burden'],sh);ww=np.array(rr['white']);vec={q:vectors(a[a.condition==q],BLOCKS['burden'],ww,loads) for q in ['CONTROL','MFA','MFA_BA']}
            for q in ['MFA','MFA_BA']:
                for r in ['DH','VH']:
                    vv=[np.linalg.norm(vec[q][mid]-vec['CONTROL'][mid]) for mid in IDS if REG[mid]==r and mid in vec[q] and mid in vec['CONTROL']]
                    ss.append({'arm':arm,'shrinkage':sh,'condition':q,'region':r,'median_distance':float(np.median(vv)),'n':len(vv)})
        for omit in IDS:
            aa=a[a.mid!=omit];bb=base[base.mid!=omit];rr=fit_ruler(bb,BLOCKS['burden'],.2);ww=np.array(rr['white']);vv={q:vectors(aa[aa.condition==q],BLOCKS['burden'],ww,loads) for q in ['CONTROL','MFA','MFA_BA']}
            for q in ['MFA','MFA_BA']:
                dd={r:[np.linalg.norm(vv[q][mid]-vv['CONTROL'][mid]) for mid in IDS if mid!=omit and REG[mid]==r and mid in vv[q] and mid in vv['CONTROL']] for r in ['DH','VH']}
                loo.append({'arm':arm,'omitted_model':omit,'condition':q,'median_DH':float(np.median(dd['DH'])),'median_VH':float(np.median(dd['VH'])),'difference':float(np.median(dd['DH'])-np.median(dd['VH']))})
    pd.DataFrame(ss).to_csv(O/'metric_shrinkage_sensitivity.csv',index=False);pd.DataFrame(loo).to_csv(O/'leave_one_model_out_ruler_and_summary.csv',index=False)
    d.to_csv(O/'analysis_features.csv',index=False)
    print('Distance, paired-effect, EF and robustness tables complete',len(d),flush=True)

if __name__=='__main__':
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',RuntimeWarning);main()
