#!/usr/bin/env python3
"""Small-N hierarchical inference for extracellular-K buffering phenotypes.

This is the fourth-stage statistical layer for the K-buffering pipeline. It is
intentionally built around the animal as the biological replicate. Technical
repeats remain trial-level observations for repeatability/measurement-error
analysis and are aggregated before biological inference.

Primary EF convention:
    EF_AoverC = accumulation rate / clearance rate = decay_time / rise_time
Statistical scale:
    log(EF), because EF is positive and ratio-valued.

The script supports one or several ZTs. It does not pair control and epileptic
animals. DH and VH are paired only within the same animal; the DH-VH contrasts
are then compared between independent condition cohorts.
"""
from __future__ import annotations
import argparse, itertools, json, math, warnings
from pathlib import Path
from typing import Callable
import numpy as np
import pandas as pd
from .ingress import admit_rows
from scipy import stats
try:
    import statsmodels.formula.api as smf
    from statsmodels.stats.multitest import multipletests
except Exception:
    smf=None; multipletests=None
try:
    from sklearn.covariance import LedoitWolf
except Exception:
    LedoitWolf=None

VERSION='2026-08-21-full-dataset-smallN-inference-v2'
EPS=np.finfo(float).eps


def ensure(p):
    p=Path(p); p.mkdir(parents=True,exist_ok=True); return p

def fnum(x):
    try:
        y=float(x); return y if np.isfinite(y) else np.nan
    except Exception: return np.nan

def logpos(x):
    x=fnum(x); return math.log(x) if np.isfinite(x) and x>0 else np.nan

def gmean(x):
    x=np.asarray(x,float); x=x[np.isfinite(x)&(x>0)]
    return float(np.exp(np.mean(np.log(x)))) if len(x) else np.nan

def percentile_ci(vals, alpha=.05):
    x=np.asarray(vals,float); x=x[np.isfinite(x)]
    return (float(np.quantile(x,alpha/2)),float(np.quantile(x,1-alpha/2))) if len(x) else (np.nan,np.nan)

def bootstrap_1sample(x, stat:Callable[[np.ndarray],float], B=20000, seed=1):
    x=np.asarray(x,float); x=x[np.isfinite(x)]; rng=np.random.default_rng(seed)
    if len(x)<2: return np.array([])
    return np.array([stat(x[rng.integers(0,len(x),len(x))]) for _ in range(B)],float)

def bootstrap_2sample(a,b,stat:Callable[[np.ndarray,np.ndarray],float],B=20000,seed=1):
    a=np.asarray(a,float); b=np.asarray(b,float); a=a[np.isfinite(a)]; b=b[np.isfinite(b)]
    rng=np.random.default_rng(seed)
    if len(a)<2 or len(b)<2: return np.array([])
    return np.array([stat(a[rng.integers(0,len(a),len(a))],b[rng.integers(0,len(b),len(b))]) for _ in range(B)],float)

def exact_signflip(d):
    d=np.asarray(d,float); d=d[np.isfinite(d)]
    if len(d)==0:return np.nan
    obs=abs(float(np.mean(d)))
    if len(d)<=20:
        vals=[]
        for s in itertools.product((-1.,1.),repeat=len(d)): vals.append(abs(float(np.mean(d*np.asarray(s)))))
        vals=np.asarray(vals); return float(np.mean(vals>=obs-1e-15))
    rng=np.random.default_rng(20260817); vals=[]
    for _ in range(100000): vals.append(abs(float(np.mean(d*rng.choice([-1.,1.],len(d))))))
    return float(np.mean(np.asarray(vals)>=obs-1e-15))

def exact_label_permutation(a,b,stat='mean'):
    a=np.asarray(a,float); b=np.asarray(b,float); a=a[np.isfinite(a)]; b=b[np.isfinite(b)]
    n1=len(a); pooled=np.r_[a,b]; n=len(pooled)
    if n1==0 or len(b)==0:return np.nan
    fn=(lambda x:np.mean(x)) if stat=='mean' else (lambda x:np.var(x,ddof=1))
    obs=abs(float(fn(a)-fn(b))) if stat=='mean' else abs(float(np.log((fn(a)+EPS)/(fn(b)+EPS))))
    combos=math.comb(n,n1)
    vals=[]
    if combos<=100000:
        inds=range(n)
        for idx in itertools.combinations(inds,n1):
            mask=np.zeros(n,bool); mask[list(idx)]=True
            x=pooled[mask]; y=pooled[~mask]
            v=abs(float(fn(x)-fn(y))) if stat=='mean' else abs(float(np.log((fn(x)+EPS)/(fn(y)+EPS))))
            vals.append(v)
    else:
        rng=np.random.default_rng(20260817)
        for _ in range(100000):
            idx=rng.choice(n,n1,replace=False); mask=np.zeros(n,bool); mask[idx]=True
            x=pooled[mask]; y=pooled[~mask]
            v=abs(float(fn(x)-fn(y))) if stat=='mean' else abs(float(np.log((fn(x)+EPS)/(fn(y)+EPS))))
            vals.append(v)
    return float(np.mean(np.asarray(vals)>=obs-1e-15))

def clopper(k,n,alpha=.05):
    if n<=0:return (np.nan,np.nan)
    lo=0 if k==0 else stats.beta.ppf(alpha/2,k,n-k+1)
    hi=1 if k==n else stats.beta.ppf(1-alpha/2,k+1,n-k)
    return float(lo),float(hi)

def group_reference_stats(x,B=20000,seed=1):
    x=np.asarray(x,float); x=x[np.isfinite(x)&(x>0)]; n=len(x)
    if n==0:return {}
    lx=np.log(x); m=float(np.mean(lx)); s=float(np.std(lx,ddof=1)) if n>1 else np.nan
    gm=float(np.exp(m)); med=float(np.median(x)); cv=float(np.std(x,ddof=1)/np.mean(x)) if n>1 and np.mean(x)!=0 else np.nan
    bg=bootstrap_1sample(x,gmean,B,seed); bm=bootstrap_1sample(x,lambda z:float(np.median(z)),B,seed+1)
    gmci=percentile_ci(bg); medci=percentile_ci(bm)
    if n>1 and s>0:
        df=n-1
        varlo=df*s*s/stats.chi2.ppf(.975,df); varhi=df*s*s/stats.chi2.ppf(.025,df)
        sdci=(math.sqrt(varlo),math.sqrt(varhi))
        t95=stats.t.ppf(.975,df); t80=stats.t.ppf(.90,df)
        pi95=np.exp([m-t95*s*math.sqrt(1+1/n),m+t95*s*math.sqrt(1+1/n)])
        pi80=np.exp([m-t80*s*math.sqrt(1+1/n),m+t80*s*math.sqrt(1+1/n)])
    else: sdci=(np.nan,np.nan); pi95=(np.nan,np.nan); pi80=(np.nan,np.nan)
    return dict(N=n,GeometricMean=gm,GeometricMeanCI_Low=gmci[0],GeometricMeanCI_High=gmci[1],
                Median=med,MedianCI_Low=medci[0],MedianCI_High=medci[1],SD_LogEF=s,GSD=math.exp(s) if np.isfinite(s) else np.nan,
                SD_LogEF_CI_Low=sdci[0],SD_LogEF_CI_High=sdci[1],CV_RawEF=cv,Min=float(np.min(x)),Max=float(np.max(x)),
                PI80_Low=float(pi80[0]),PI80_High=float(pi80[1]),PI95_Low=float(pi95[0]),PI95_High=float(pi95[1]))

def bayes_reference_posterior(x,draws=50000,seed=1):
    """Jeffreys-prior normal posterior on log(EF), useful as secondary reference-range analysis."""
    x=np.asarray(x,float); x=x[np.isfinite(x)&(x>0)]; n=len(x)
    if n<2:return {}
    y=np.log(x); m=y.mean(); s2=y.var(ddof=1); df=n-1; rng=np.random.default_rng(seed)
    chi=rng.chisquare(df,size=draws); sig2=df*s2/chi; sig=np.sqrt(sig2)
    mu=rng.normal(m,np.sqrt(sig2/n)); pred=rng.normal(mu,sig)
    q=lambda a,p:float(np.quantile(a,p))
    return dict(N=n,PosteriorGM_Median=math.exp(q(mu,.5)),PosteriorGM_CrI95_Low=math.exp(q(mu,.025)),PosteriorGM_CrI95_High=math.exp(q(mu,.975)),
                PosteriorGSD_Median=math.exp(q(sig,.5)),PosteriorGSD_CrI95_Low=math.exp(q(sig,.025)),PosteriorGSD_CrI95_High=math.exp(q(sig,.975)),
                PosteriorPredictive80_Low=math.exp(q(pred,.10)),PosteriorPredictive80_High=math.exp(q(pred,.90)),
                PosteriorPredictive95_Low=math.exp(q(pred,.025)),PosteriorPredictive95_High=math.exp(q(pred,.975)))

def technical_repeatability(trace):
    d=trace.copy(); d=d[d.StrictEvokedSelected.fillna(False)] if 'StrictEvokedSelected' in d else d[d.ExtensionUsable.fillna(False)]
    d=d[(d.ProtocolID=='10Hz_30s')&(d.ProtocolFamily=='Primary300Pulse')].copy(); d['LogEF']=pd.to_numeric(d.EF_AccumulationOverClearance,errors='coerce').map(logpos)
    rows=[]; pairs=[]
    keys=['ZT','Condition','AnimalID','DateCode','Region']
    for key,g in d.groupby(keys,dropna=False):
        y=g.LogEF.dropna().to_numpy()
        if len(y)>=2:
            # first two clean trials; exact technical duplicates are never treated as extra animals
            a,b=y[:2]; pairs.append(dict(zip(keys,key))|{'LogEF_Trial1':a,'LogEF_Trial2':b,'DifferenceLogEF':b-a,'MeanLogEF':(a+b)/2})
    p=pd.DataFrame(pairs)
    if p.empty:return p,pd.DataFrame()
    for cond,g in [('All',p),*[(str(k),v) for k,v in p.groupby('Condition')]]:
        diff=g.DifferenceLogEF.to_numpy(); within=float(np.std(diff,ddof=1)/math.sqrt(2)) if len(diff)>1 else np.nan
        loa=(float(np.mean(diff)-1.96*np.std(diff,ddof=1)),float(np.mean(diff)+1.96*np.std(diff,ddof=1))) if len(diff)>1 else (np.nan,np.nan)
        x=g[['LogEF_Trial1','LogEF_Trial2']].to_numpy(float)
        icc=np.nan
        if len(g)>=3:
            k=2; means=x.mean(1); grand=x.mean(); msb=k*np.sum((means-grand)**2)/(len(g)-1); msw=np.sum((x-means[:,None])**2)/(len(g)*(k-1)); icc=(msb-msw)/(msb+(k-1)*msw) if msb+(k-1)*msw>0 else np.nan
        rows.append({'Condition':cond,'NPairs':len(g),'MeanTrialDifferenceLogEF':float(np.mean(diff)),'WithinUnitSD_LogEF':within,
                     'BlandAltmanLoA_Low':loa[0],'BlandAltmanLoA_High':loa[1],'ICC_Approx':icc,'MedianAbsDifferenceLogEF':float(np.median(np.abs(diff)))})
    return p,pd.DataFrame(rows)

def primary_contrasts(primary,B=20000,seed=1):
    p=primary.copy(); p['EF']=pd.to_numeric(p.EF_AccumulationOverClearance,errors='coerce'); p['LogEF']=p.EF.map(logpos)
    rows=[]
    zts=sorted(p.ZT.dropna().unique())
    for zt in zts:
        q=p[p.ZT==zt]
        # independent disease contrast per region
        for region in ['DH','VH']:
            a=q[(q.Condition=='Control')&(q.Region==region)].LogEF.dropna().to_numpy(); b=q[(q.Condition=='Epileptic')&(q.Region==region)].LogEF.dropna().to_numpy()
            if len(a) and len(b):
                est=float(np.mean(b)-np.mean(a)); boots=bootstrap_2sample(b,a,lambda x,y:float(np.mean(x)-np.mean(y)),B,seed+int(zt)*17+(0 if region=='DH' else 1)); ci=percentile_ci(boots)
                rows.append({'ZT':zt,'Contrast':f'Epileptic-Control within {region}','Type':'Independent cohorts','N_Control':len(a),'N_Epileptic':len(b),'LogEffect':est,'EF_Ratio':math.exp(est),'CI95_Low_Ratio':math.exp(ci[0]),'CI95_High_Ratio':math.exp(ci[1]),'ExactP':exact_label_permutation(b,a,'mean')})
        # paired regional contrast within each condition
        ds={}
        for cond in ['Control','Epileptic']:
            wide=q[q.Condition==cond].pivot_table(index='AnimalID',columns='Region',values='LogEF',aggfunc='mean')
            if not {'DH','VH'}.issubset(wide.columns):
                ds[cond]=np.array([],dtype=float)
                continue
            wide=wide.dropna(subset=['DH','VH'])
            d=(wide.VH-wide.DH).to_numpy(); ds[cond]=d
            if len(d):
                boots=bootstrap_1sample(d,lambda x:float(np.mean(x)),B,seed+int(zt)*31+(0 if cond=='Control' else 1)); ci=percentile_ci(boots); k=int(np.sum(d>0)); pci=clopper(k,len(d))
                rows.append({'ZT':zt,'Contrast':f'VH-DH within {cond}','Type':'Paired within animal','N_Paired':len(d),'LogEffect':float(np.mean(d)),'EF_Ratio':math.exp(float(np.mean(d))),'CI95_Low_Ratio':math.exp(ci[0]),'CI95_High_Ratio':math.exp(ci[1]),'ExactP':exact_signflip(d),'N_VHgtDH':k,'Prop_VHgtDH':k/len(d),'PropCI95_Low':pci[0],'PropCI95_High':pci[1]})
        # condition comparison of paired regional contrasts; cohorts independent
        if len(ds.get('Control',[])) and len(ds.get('Epileptic',[])):
            a=ds['Control']; b=ds['Epileptic']; est=float(np.mean(b)-np.mean(a)); boots=bootstrap_2sample(b,a,lambda x,y:float(np.mean(x)-np.mean(y)),B,seed+int(zt)*47); ci=percentile_ci(boots)
            # direction-count Fisher exact
            table=[[int(np.sum(a>0)),int(np.sum(a<=0))],[int(np.sum(b>0)),int(np.sum(b<=0))]]; fisher=stats.fisher_exact(table,alternative='two-sided').pvalue
            rows.append({'ZT':zt,'Contrast':'Condition x Region difference-in-differences','Type':'Independent comparison of within-animal DH-VH contrasts','N_ControlPaired':len(a),'N_EpilepticPaired':len(b),'LogEffect':est,'EF_Ratio':math.exp(est),'CI95_Low_Ratio':math.exp(ci[0]),'CI95_High_Ratio':math.exp(ci[1]),'ExactP':exact_label_permutation(b,a,'mean'),'DirectionFisherP':float(fisher)})
    out=pd.DataFrame(rows)
    if not out.empty and multipletests is not None:
        mask=out.ExactP.notna(); out.loc[mask,'HolmP']=multipletests(out.loc[mask,'ExactP'],method='holm')[1]
    return out

def variability_comparisons(primary,B=20000,seed=1):
    p=primary.copy(); p['LogEF']=pd.to_numeric(p.EF_AccumulationOverClearance,errors='coerce').map(logpos); rows=[]
    for (zt,region),q in p.groupby(['ZT','Region']):
        c=q[q.Condition=='Control'].LogEF.dropna().to_numpy(); e=q[q.Condition=='Epileptic'].LogEF.dropna().to_numpy()
        if len(c)>=2 and len(e)>=2:
            sc=np.std(c,ddof=1); se=np.std(e,ddof=1); ratio=se/sc if sc>0 else np.nan
            boots=bootstrap_2sample(e,c,lambda a,b:float((np.std(a,ddof=1)+EPS)/(np.std(b,ddof=1)+EPS)),B,seed+int(zt)*71+(0 if region=='DH' else 1)); ci=percentile_ci(boots)
            vr=(se*se)/(sc*sc) if sc>0 else np.nan; dfe=len(e)-1; dfc=len(c)-1
            if np.isfinite(vr) and dfe>0 and dfc>0:
                vlow=vr/stats.f.ppf(.975,dfe,dfc); vhigh=vr/stats.f.ppf(.025,dfe,dfc); fci=(math.sqrt(vlow),math.sqrt(vhigh))
            else: fci=(np.nan,np.nan)
            # common language / Cliff-style probability (ties=0.5)
            comp=np.array([1 if x>y else .5 if x==y else 0 for x in e for y in c],float); pgt=float(comp.mean()); cliff=2*pgt-1
            rows.append({'ZT':zt,'Region':region,'N_Control':len(c),'N_Epileptic':len(e),'SDLog_Control':sc,'SDLog_Epileptic':se,'SDRatio_EpiOverControl':ratio,'SDRatio_BootCI95_Low':ci[0],'SDRatio_BootCI95_High':ci[1],'SDRatio_F_CI95_Low':fci[0],'SDRatio_F_CI95_High':fci[1],'ExactVarianceP':exact_label_permutation(e,c,'var'),'P_EpilepticEF_gt_ControlEF':pgt,'CliffsDelta':cliff})
    return pd.DataFrame(rows)

def animal_protocol_slopes(protocol):
    from .challenge_slopes import fit_challenge_slopes
    fits = fit_challenge_slopes(protocol)
    rows = []
    for _, result in fits[fits.Model.eq('Robustness')].iterrows():
        row = result.drop(labels=['Model']).to_dict()
        row.update({'N_LoadPoints': result.NProtocolPoints,
                    # Legacy names remain a schema crosswalk, not a requirement
                    # that the absent 2.5-Hz denominator be fabricated.
                    'EF_vs_RelativePeak_Slope': result.SignedSlope,
                    'EF_vs_RelativePeak_R2': result.R2,
                    'RobustnessScore_Descriptive': 1/(1+abs(result.SignedSlope))})
        g = protocol[(protocol.AnimalID == result.AnimalID) & (protocol.Region == result.Region)
                     & (protocol.Domain == result.Domain)].copy()
        g = g[g.ExtensionUsable.eq(True)]
        g['LogEF'] = pd.to_numeric(g.EF_AccumulationOverClearance, errors='coerce').map(logpos)
        g['LogFreq'] = pd.to_numeric(g.FrequencyHz, errors='coerce').map(logpos)
        eq = g[g.ProtocolFamily == 'EqualPulse100'].dropna(subset=['LogEF', 'LogFreq'])
        if len(eq) >= 3 and eq.LogFreq.nunique() >= 2:
            fit = stats.linregress(eq.LogFreq, eq.LogEF)
            row.update({'N_EqualPulsePoints': len(eq), 'TemporalPatternSlope_LogEF_vs_LogFrequency': fit.slope,
                        'TemporalPattern_R2': fit.rvalue**2})
        rows.append(row)
    return pd.DataFrame(rows)

def healthy_reference_resilience(protocol):
    """Cross-fitted healthy recovery reference with matched training size.

    Control rows are predicted by a model that excludes their animal. Epileptic
    rows are predicted by the *average* of all leave-one-control-animal-out
    models. Thus both cohorts are evaluated against reference fits trained on
    the same number of healthy animals, avoiding optimistic full-control-model
    predictions for disease rows.
    """
    d=protocol.copy(); d=d[d.ExtensionUsable.fillna(False)].copy(); d['LogT1e']=pd.to_numeric(d.T1e_Direct_s,errors='coerce').map(logpos); d['LogPeakRel']=pd.to_numeric(d.Peak_RelativeTo2p5Hz,errors='coerce').map(logpos)
    d['ResilienceResidual']=np.nan; modelrows=[]
    for zt in sorted(d.ZT.dropna().unique()):
        z=d[d.ZT==zt]; ctrl=z[(z.Condition=='Control') & z.LogT1e.notna() & z.LogPeakRel.notna()].copy()
        if smf is None or len(ctrl)<8: continue
        formula='LogT1e ~ LogPeakRel + C(Region) + C(ProtocolID)'
        loo_models={}
        for animal in ctrl.AnimalID.unique():
            train=ctrl[ctrl.AnimalID!=animal]
            if len(train)>=6:
                try: loo_models[animal]=smf.ols(formula,train).fit()
                except Exception: pass
        modelrows.append({'ZT':zt,'Model':'Healthy all-protocol recovery reference','Formula':formula,'NControlRows':len(ctrl),'NLOOModels':len(loo_models),'CrossFitPolicy':'control own-LOO; epileptic mean across healthy LOO models'})
        # control: own leave-one-animal-out reference
        for animal,fit in loo_models.items():
            idx=ctrl[ctrl.AnimalID==animal].index
            if len(idx): d.loc[idx,'ResilienceResidual']=-(d.loc[idx,'LogT1e']-fit.predict(d.loc[idx]))
        # epileptic: mean prediction from all LOO healthy reference fits
        pidx=z[(z.Condition=='Epileptic') & z.LogT1e.notna() & z.LogPeakRel.notna()].index
        if len(pidx) and loo_models:
            preds=np.vstack([fit.predict(d.loc[pidx]).to_numpy(float) for fit in loo_models.values()])
            pred=np.nanmean(preds,axis=0); d.loc[pidx,'ResilienceResidual']=-(d.loc[pidx,'LogT1e'].to_numpy(float)-pred)
    d['PrimaryResilienceResidual']=np.nan
    for zt in sorted(d.ZT.dropna().unique()):
        z=d[(d.ZT==zt)&(d.ProtocolID=='10Hz_30s')&(d.ProtocolFamily=='Primary300Pulse')]; ctrl=z[(z.Condition=='Control')&z.LogT1e.notna()&z.LogPeakRel.notna()].copy()
        if smf is None or len(ctrl)<6: continue
        formula='LogT1e ~ LogPeakRel + C(Region)'
        loo_models={}
        for animal in ctrl.AnimalID.unique():
            train=ctrl[ctrl.AnimalID!=animal]
            if len(train)>=5:
                try: loo_models[animal]=smf.ols(formula,train).fit()
                except Exception: pass
        modelrows.append({'ZT':zt,'Model':'Healthy primary same-protocol Wallraff reference','Formula':formula,'NControlRows':len(ctrl),'NLOOModels':len(loo_models),'CrossFitPolicy':'control own-LOO; epileptic mean across healthy LOO models'})
        for animal,fit in loo_models.items():
            idx=ctrl[ctrl.AnimalID==animal].index
            if len(idx): d.loc[idx,'PrimaryResilienceResidual']=-(d.loc[idx,'LogT1e']-fit.predict(d.loc[idx]))
        pidx=z[(z.Condition=='Epileptic')&z.LogT1e.notna()&z.LogPeakRel.notna()].index
        if len(pidx) and loo_models:
            preds=np.vstack([fit.predict(d.loc[pidx]).to_numpy(float) for fit in loo_models.values()]); pred=np.nanmean(preds,axis=0)
            d.loc[pidx,'PrimaryResilienceResidual']=-(d.loc[pidx,'LogT1e'].to_numpy(float)-pred)
    return d,pd.DataFrame(modelrows)

def vulnerability_from_resilience(resid_protocol):
    d=resid_protocol.copy(); d['LogPeakRel']=pd.to_numeric(d.Peak_RelativeTo2p5Hz,errors='coerce').map(logpos); rows=[]
    for (zt,cond,animal,region),g in d.groupby(['ZT','Condition','AnimalID','Region']):
        sub=g.dropna(subset=['ResilienceResidual','LogPeakRel']); row={'ZT':zt,'Condition':cond,'AnimalID':animal,'Region':region,'N_ResiliencePoints':len(sub)}
        if len(sub)>=3 and sub.LogPeakRel.nunique()>=2:
            fit=stats.linregress(sub.LogPeakRel,sub.ResilienceResidual); row.update({'Resilience_vs_Load_Slope':fit.slope,'VulnerabilitySlope':-fit.slope,'WorstResilienceResidual':float(sub.ResilienceResidual.min()),'MeanResilienceResidual':float(sub.ResilienceResidual.mean()),'ResilienceSlope_R2':fit.rvalue**2})
        rows.append(row)
    return pd.DataFrame(rows)

def healthy_manifold(primary_resid):
    """Exploratory distance to the healthy primary phenotype manifold.

    Every distance is evaluated against a healthy reference containing one
    fewer control animal: a control uses its own leave-one-out model; an
    epileptic observation is evaluated under every leave-one-control-out model
    and receives the median distance. This makes the effective healthy
    reference sample size comparable across conditions.
    """
    d=primary_resid.copy(); d=d[(d.ProtocolID=='10Hz_30s')&(d.ProtocolFamily=='Primary300Pulse')].copy()
    d['LogEF']=pd.to_numeric(d.EF_AccumulationOverClearance,errors='coerce').map(logpos)
    d['LogExposurePerPeak']=pd.to_numeric(d.get('K_AUC_Fixed_Positive_per_Peak_s'),errors='coerce').map(logpos)
    features=['LogEF','PrimaryResilienceResidual','LogExposurePerPeak']; d['HealthyManifoldDistance']=np.nan; rows=[]
    if LedoitWolf is None:return d,pd.DataFrame()
    for (zt,region),g in d.groupby(['ZT','Region']):
        ctrl=g[g.Condition=='Control'].dropna(subset=features).copy(); epi=g[g.Condition=='Epileptic'].dropna(subset=features).copy()
        if len(ctrl)<4: continue
        ref_models=[]
        for idx in ctrl.index:
            train=ctrl.drop(index=idx)
            med=train[features].median(); mad=(train[features]-med).abs().median()*1.4826; mad=mad.replace(0,np.nan).fillna(train[features].std(ddof=1)).replace(0,1.0)
            X=(train[features]-med)/mad
            try:
                model=LedoitWolf().fit(X.to_numpy()); inv=np.linalg.inv(model.covariance_)
            except Exception:
                continue
            z=((d.loc[idx,features]-med)/mad).to_numpy(float); delta=z-model.location_; dist=float(np.sqrt(delta@inv@delta)); d.loc[idx,'HealthyManifoldDistance']=dist
            ref_models.append((med,mad,model.location_,inv))
        for idx in epi.index:
            vals=[]
            for med,mad,loc,inv in ref_models:
                z=((d.loc[idx,features]-med)/mad).to_numpy(float); delta=z-loc; vals.append(float(np.sqrt(delta@inv@delta)))
            if vals: d.loc[idx,'HealthyManifoldDistance']=float(np.median(vals))
        rows.append({'ZT':zt,'Region':region,'NHealthy':len(ctrl),'NLOOReferenceModels':len(ref_models),'Features':'|'.join(features),'Method':'robust scaling + LedoitWolf; matched-size LOO healthy references; exploratory'})
    return d,pd.DataFrame(rows)

def summarize_metric_by_group(df,metric,B=20000,seed=1):
    rows=[]
    for key,g in df.groupby(['ZT','Condition','Region'],dropna=False):
        x=pd.to_numeric(g[metric],errors='coerce').dropna().to_numpy()
        if len(x):
            boots=bootstrap_1sample(x,lambda z:float(np.mean(z)),B,seed+len(rows)); ci=percentile_ci(boots)
            rows.append({'ZT':key[0],'Condition':key[1],'Region':key[2],'Metric':metric,'N':len(x),'Mean':float(np.mean(x)),'Median':float(np.median(x)),'SD':float(np.std(x,ddof=1)) if len(x)>1 else np.nan,'BootstrapCI95_Low':ci[0],'BootstrapCI95_High':ci[1]})
    return pd.DataFrame(rows)

def pairwise_metric_condition_tests(df,metrics,B=20000,seed=1):
    rows=[]
    for metric in metrics:
        if metric not in df: continue
        for (zt,region),g in df.groupby(['ZT','Region']):
            c=pd.to_numeric(g[g.Condition=='Control'][metric],errors='coerce').dropna().to_numpy(); e=pd.to_numeric(g[g.Condition=='Epileptic'][metric],errors='coerce').dropna().to_numpy()
            if len(c)>=2 and len(e)>=2:
                est=float(np.mean(e)-np.mean(c)); boots=bootstrap_2sample(e,c,lambda a,b:float(np.mean(a)-np.mean(b)),B,seed+len(rows)); ci=percentile_ci(boots)
                rows.append({'Metric':metric,'ZT':zt,'Region':region,'N_Control':len(c),'N_Epileptic':len(e),'Difference_EpiMinusControl':est,'BootstrapCI95_Low':ci[0],'BootstrapCI95_High':ci[1],'ExactPermutationP':exact_label_permutation(e,c,'mean')})
    out=pd.DataFrame(rows)
    if len(out) and multipletests is not None:
        for metric,idx in out.groupby('Metric').groups.items(): out.loc[list(idx),'FDR_BH_P']=multipletests(out.loc[list(idx),'ExactPermutationP'],method='fdr_bh')[1]
    return out

def component_region_condition_interactions(phen,metrics,B=20000,seed=1):
    """Compare within-animal VH-DH component contrasts between independent cohorts."""
    rows=[]
    for metric in metrics:
        if metric not in phen.columns: continue
        for zt,q in phen.groupby('ZT'):
            ds={}
            for cond in ['Control','Epileptic']:
                w=q[q.Condition==cond].pivot_table(index='AnimalID',columns='Region',values=metric,aggfunc='mean')
                if not {'DH','VH'}.issubset(set(w.columns)):
                    ds[cond]=np.array([],dtype=float)
                else:
                    w=w.dropna(subset=['DH','VH']); ds[cond]=(w.VH-w.DH).to_numpy(float)
            if len(ds.get('Control',[])) and len(ds.get('Epileptic',[])):
                est=float(np.mean(ds['Epileptic'])-np.mean(ds['Control']))
                boots=bootstrap_2sample(ds['Epileptic'],ds['Control'],lambda a,b:float(np.mean(a)-np.mean(b)),B,seed+len(rows)); ci=percentile_ci(boots)
                rows.append({'Metric':metric,'ZT':zt,'N_ControlPaired':len(ds['Control']),'N_EpilepticPaired':len(ds['Epileptic']),
                             'Mean_VHminusDH_Control':float(np.mean(ds['Control'])),'Mean_VHminusDH_Epileptic':float(np.mean(ds['Epileptic'])),
                             'DifferenceInDifferences_EpiMinusControl':est,'BootstrapCI95_Low':ci[0],'BootstrapCI95_High':ci[1],
                             'ExactPermutationP':exact_label_permutation(ds['Epileptic'],ds['Control'],'mean')})
    out=pd.DataFrame(rows)
    if len(out) and multipletests is not None:
        out['FDR_BH_P']=multipletests(out.ExactPermutationP,method='fdr_bh')[1]
    return out

def biological_variance_decomposition(primary,techsum):
    """Approximate observed vs technical vs biological log-EF variance.

    Method-of-moments correction subtracts the estimated technical variance of
    the animal-region mean (sigma_tech^2 / number_of_clean_repeats) from the
    observed between-animal variance. It is descriptive at n~5-6, not a formal
    random-effects variance-component estimate.
    """
    p=primary.copy(); p['LogEF']=pd.to_numeric(p.EF_AccumulationOverClearance,errors='coerce').map(logpos)
    techmap={}
    if len(techsum):
        for _,r in techsum.iterrows():
            if r.Condition in ('Control','Epileptic'): techmap[str(r.Condition)]=fnum(r.WithinUnitSD_LogEF)
        if 'All' in techsum.Condition.astype(str).values: techmap['All']=fnum(techsum.loc[techsum.Condition.astype(str)=='All','WithinUnitSD_LogEF'].iloc[0])
    rows=[]
    for key,g in p.groupby(['ZT','Condition','Region']):
        x=g.LogEF.dropna(); n=len(x)
        if n<2: continue
        obs=float(x.var(ddof=1)); sigtech=techmap.get(str(key[1]),techmap.get('All',np.nan))
        reps=pd.to_numeric(g.loc[x.index,'TechnicalRepeatCount'],errors='coerce').replace(0,np.nan) if 'TechnicalRepeatCount' in g else pd.Series([1]*n,index=x.index,dtype=float)
        meas=float((sigtech**2)*np.nanmean(1/reps)) if np.isfinite(sigtech) else np.nan
        bio=max(0.0,obs-meas) if np.isfinite(meas) else np.nan
        rows.append({'ZT':key[0],'Condition':key[1],'Region':key[2],'N':n,'ObservedSD_LogEF':math.sqrt(obs),
                     'TechnicalSD_Trial_LogEF':sigtech,'MeanCleanRepeatCount':float(np.nanmean(reps)),
                     'EstimatedMeasurementVarianceInAnimalMean':meas,'MoM_BiologicalSD_LogEF':math.sqrt(bio) if np.isfinite(bio) else np.nan,
                     'FractionObservedVarianceAboveTechnical':bio/obs if obs>0 and np.isfinite(bio) else np.nan})
    return pd.DataFrame(rows)

def leave_one_animal_out(primary):
    p=primary.copy(); p['LogEF']=pd.to_numeric(p.EF_AccumulationOverClearance,errors='coerce').map(logpos); rows=[]
    for zt in sorted(p.ZT.dropna().unique()):
        q=p[p.ZT==zt]
        def inter(data):
            ds={}
            for cond in ['Control','Epileptic']:
                w=data[data.Condition==cond].pivot_table(index='AnimalID',columns='Region',values='LogEF',aggfunc='mean')
                if not {'DH','VH'}.issubset(set(w.columns)):
                    ds[cond]=np.array([],dtype=float)
                else:
                    w=w.dropna(subset=['DH','VH']); ds[cond]=(w.VH-w.DH).to_numpy()
            return float(np.mean(ds['Epileptic'])-np.mean(ds['Control'])) if len(ds.get('Control',[])) and len(ds.get('Epileptic',[])) else np.nan
        rows.append({'ZT':zt,'OmittedAnimal':'None','LogInteraction':inter(q)})
        for animal in q.AnimalID.unique(): rows.append({'ZT':zt,'OmittedAnimal':animal,'LogInteraction':inter(q[q.AnimalID!=animal])})
    out=pd.DataFrame(rows); out['RatioOfRatios']=np.exp(out.LogInteraction); return out

def zt_model(primary):
    """Cross-ZT inference with the design encoded correctly.

    The confirmatory cross-ZT model first reduces each complete animal to its
    paired regional contrast D=log(EF_VH)-log(EF_DH). Control and epileptic
    cohorts are then compared as independent animals with ZT categorical. A
    marginal row-level model is retained as a sensitivity analysis only.
    """
    p=primary.copy(); p['LogEF']=pd.to_numeric(p.EF_AccumulationOverClearance,errors='coerce').map(logpos); rows=[]
    if smf is None or p.ZT.nunique()<2:
        return pd.DataFrame([{'Status':'NOT_ESTIMABLE_ONE_ZT_ONLY'}])
    wide=p.pivot_table(index=['AnimalID','Condition','ZT'],columns='Region',values='LogEF',aggfunc='mean').reset_index()
    if {'DH','VH'}.issubset(set(wide.columns)):
        complete=wide.dropna(subset=['DH','VH']).copy(); complete['DV_LogRatio']=complete['VH']-complete['DH']
    else:
        complete=pd.DataFrame(columns=['AnimalID','Condition','ZT','DH','VH','DV_LogRatio'])
    if len(complete)>=6:
        try:
            fit=smf.ols('DV_LogRatio ~ C(Condition)*C(ZT)',complete).fit(cov_type='HC3')
            ci=fit.conf_int()
            for term in fit.params.index:
                rows.append({'Model':'Animal-level paired DV contrast ~ Condition x ZT','Term':term,
                             'Estimate':fit.params[term],'SE':fit.bse[term],'P':fit.pvalues[term],
                             'CI95Low':ci.loc[term,0],'CI95High':ci.loc[term,1],
                             'N':int(fit.nobs),'AnimalClusters':int(complete.AnimalID.nunique())})
        except Exception as e:
            rows.append({'Model':'Animal-level paired DV contrast ~ Condition x ZT','Status':f'FAILED:{e}'})
    else:
        rows.append({'Model':'Animal-level paired DV contrast ~ Condition x ZT','Status':'INSUFFICIENT_COMPLETE_ANIMALS','N':len(complete)})
    try:
        q=p.dropna(subset=['LogEF']).copy()
        fit=smf.ols('LogEF ~ C(Condition)*C(Region)*C(ZT)',q).fit(cov_type='cluster',cov_kwds={'groups':q.AnimalID})
        ci=fit.conf_int()
        for term in fit.params.index:
            rows.append({'Model':'Marginal row-level sensitivity: Condition x Region x ZT','Term':term,
                         'Estimate':fit.params[term],'SE':fit.bse[term],'P':fit.pvalues[term],
                         'CI95Low':ci.loc[term,0],'CI95High':ci.loc[term,1],
                         'N':int(fit.nobs),'AnimalClusters':int(q.AnimalID.nunique())})
    except Exception as e:
        rows.append({'Model':'Marginal row-level sensitivity: Condition x Region x ZT','Status':f'FAILED:{e}'})
    return pd.DataFrame(rows)

def write_report(out,desc,contr,varcomp,techsum,metricsum,metrictests,loo,primary,strict_info):
    lines=['# Small-N K⁺ buffering inference report','',f'Pipeline version: `{VERSION}`','',
           '## Inferential design','',
           'The animal is the biological replicate. Technical trials are used to quantify repeatability and are aggregated before biological inference. DH and VH are paired only within the same animal. Control and epileptic animals are independent cohorts; the condition×region statistic compares the distribution of within-animal DH–VH contrasts between cohorts, not animal-to-animal pairs across conditions.','',
           'The primary statistical variable is `log(EF)` where `EF = accumulation rate / clearance rate`. All major effects are reported with resampling intervals as well as exact small-N randomization tests where the design permits them.','',
           '## Strict-QC dataset','',strict_info,'']
    if len(desc):
        lines += ['## Primary EF reference distributions','', '| ZT | Condition | Region | n | geometric mean | bootstrap 95% CI | SD(log EF) | 95% PI for a new animal |','|---|---|---|---:|---:|---|---:|---|']
        for _,r in desc.iterrows(): lines.append(f"| {r.ZT:g} | {r.Condition} | {r.Region} | {int(r.N)} | {r.GeometricMean:.3g} | {r.GeometricMeanCI_Low:.3g}–{r.GeometricMeanCI_High:.3g} | {r.SD_LogEF:.3g} | {r.PI95_Low:.3g}–{r.PI95_High:.3g} |")
        lines.append('')
    if len(contr):
        lines += ['## Primary exact contrasts','']
        for _,r in contr.iterrows():
            ci='' if not np.isfinite(fnum(r.get('CI95_Low_Ratio'))) else f"; bootstrap 95% CI {r.CI95_Low_Ratio:.3g}–{r.CI95_High_Ratio:.3g}"
            lines.append(f"- **{r.Contrast} (ZT{int(r.ZT)})**: ratio={r.EF_Ratio:.3g}{ci}; exact p={r.ExactP:.4g}.")
        lines.append('')
    if len(varcomp):
        lines += ['## Biological variability','', 'The variance comparison is performed on `log(EF)`, so it tests proportional biological dispersion rather than raw-scale heteroscedasticity. Prediction intervals above describe expected animal-to-animal range; they are not confidence intervals for the mean.','']
        for _,r in varcomp.iterrows(): lines.append(f"- ZT{int(r.ZT)} {r.Region}: epileptic/control SD(log EF) ratio={r.SDRatio_EpiOverControl:.3g} (bootstrap 95% CI {r.SDRatio_BootCI95_Low:.3g}–{r.SDRatio_BootCI95_High:.3g}); exact variance-label p={r.ExactVarianceP:.4g}; Cliff's delta={r.CliffsDelta:.3g}.")
        lines.append('')
    if len(techsum):
        lines += ['## Technical-repeat layer','']
        for _,r in techsum.iterrows(): lines.append(f"- {r.Condition}: {int(r.NPairs)} clean primary repeat pairs; within-unit SD(log EF)={r.WithinUnitSD_LogEF:.3g}; approximate ICC={r.ICC_Approx:.3g}.")
        lines.append('')
    if len(metricsum):
        lines += ['## Robustness, resilience and vulnerability components','',
                  '`RobustnessAbsSlope` is |d log(EF)/d log(relative K peak)|; smaller values indicate a more load-invariant balance. `ResilienceResidual` is positive when recovery is faster than expected from the healthy amplitude-conditioned reference. `VulnerabilitySlope` is positive when resilience deteriorates as the K challenge grows. These raw components should be preferred over any arbitrary composite score.','']
    if len(loo):
        z=loo[loo.OmittedAnimal!='None'];
        if len(z): lines += ['## Influence analysis','',f"Across leave-one-animal-out analyses, the condition×region ratio-of-ratios ranged from {z.RatioOfRatios.min():.3g} to {z.RatioOfRatios.max():.3g}.",'']
    lines += ['## Degeneracy interpretation','',
              'For degeneracy analysis, the relevant experimental target is not a single EF mean. Each animal/region is represented by a phenotype vector containing balance (log EF), amplitude-conditioned recovery, load sensitivity, exposure and healthy-manifold distance. Model configurations can therefore be called functionally degenerate only if they reproduce the same phenotype vector within the experimental predictive range while differing in their mechanistic local/spatial buffering coordinates. Different robustness or vulnerability slopes among otherwise phenotype-matched mechanisms represent different homeostatic reserve.','']
    (out/'SMALLN_20LAYER_REPORT.md').write_text('\n'.join(lines),encoding='utf-8')

def main(argv=None):
    ap=argparse.ArgumentParser(); ap.add_argument('--trace-csv',required=True); ap.add_argument('--protocol-csv',required=True); ap.add_argument('--output',required=True); ap.add_argument('--bootstrap',type=int,default=20000); ap.add_argument('--seed',type=int,default=20260817); args=ap.parse_args(argv)
    out=ensure(args.output); tables=ensure(out/'tables'); audit=ensure(out/'audit')
    trace=admit_rows(pd.read_csv(args.trace_csv,dtype={'DateCode':str}))
    protocol=admit_rows(pd.read_csv(args.protocol_csv,dtype={'DateCode':str}), kind='protocol')
    for d in (trace,protocol): d['ZT']=pd.to_numeric(d.ZT,errors='coerce')
    primary=protocol[(protocol.ProtocolID=='10Hz_30s')&(protocol.ProtocolFamily=='Primary300Pulse')&protocol.ExtensionUsable.fillna(False)].copy()
    # layer 1 technical repeatability
    techpairs,techsum=technical_repeatability(trace)
    # layer 2/3 reference distributions + bootstrap/PI
    descrows=[]; bayesrows=[]
    for key,g in primary.groupby(['ZT','Condition','Region']):
        x=pd.to_numeric(g.EF_AccumulationOverClearance,errors='coerce').dropna().to_numpy(); row={'ZT':key[0],'Condition':key[1],'Region':key[2]}|group_reference_stats(x,args.bootstrap,args.seed+len(descrows)); descrows.append(row); bayesrows.append({'ZT':key[0],'Condition':key[1],'Region':key[2]}|bayes_reference_posterior(x,50000,args.seed+99+len(bayesrows)))
    desc=pd.DataFrame(descrows); bayes=pd.DataFrame(bayesrows)
    # layers 4-6 primary contrasts, direction, variability
    contr=primary_contrasts(primary,args.bootstrap,args.seed); varcomp=variability_comparisons(primary,args.bootstrap,args.seed)
    # layers 7-10 load, Wallraff/resilience, robustness
    robustness=animal_protocol_slopes(protocol); resid_protocol,refmodels=healthy_reference_resilience(protocol); vuln=vulnerability_from_resilience(resid_protocol)
    primary_resid=resid_protocol[(resid_protocol.ProtocolID=='10Hz_30s')&(resid_protocol.ProtocolFamily=='Primary300Pulse')].copy(); manifold,manmeta=healthy_manifold(primary_resid)
    # merge animal phenotype components
    phen=primary[['ZT','Condition','DateCode','AnimalID','Region','EF_AccumulationOverClearance','RiseTime_25_75_s','DecayTime_75_25_s','T1e_Direct_s','Peak_RelativeTo2p5Hz','K_AUC_Fixed_Positive_per_Peak_s','UndershootPerPeak']].copy()
    phen=phen.merge(primary_resid[['ZT','Condition','AnimalID','Region','PrimaryResilienceResidual','ResilienceResidual']],on=['ZT','Condition','AnimalID','Region'],how='left')
    phen=phen.merge(robustness,on=['ZT','Condition','AnimalID','Region'],how='left').merge(vuln,on=['ZT','Condition','AnimalID','Region'],how='left').merge(manifold[['ZT','Condition','AnimalID','Region','HealthyManifoldDistance']],on=['ZT','Condition','AnimalID','Region'],how='left')
    metrics=['RobustnessAbsSlope','RobustnessScore_Descriptive','LogEF_SD_AcrossProtocols','PrimaryResilienceResidual','VulnerabilitySlope','WorstResilienceResidual','HealthyManifoldDistance']
    metricsum=pd.concat([summarize_metric_by_group(phen,m,args.bootstrap,args.seed+200+i) for i,m in enumerate(metrics) if m in phen],ignore_index=True) if len(phen) else pd.DataFrame()
    test_metrics=['RobustnessAbsSlope','RobustnessScore_Descriptive','LogEF_SD_AcrossProtocols','PrimaryResilienceResidual','VulnerabilitySlope']; metrictests=pairwise_metric_condition_tests(phen,test_metrics,args.bootstrap,args.seed+500)
    compinter=component_region_condition_interactions(phen,['RobustnessAbsSlope','LogEF_SD_AcrossProtocols','PrimaryResilienceResidual','VulnerabilitySlope'],args.bootstrap,args.seed+700)
    vardec=biological_variance_decomposition(primary,techsum)
    loo=leave_one_animal_out(primary); ztmod=zt_model(primary)
    # layer 11 sensitivity all rows is supplied by caller as a separate run if desired; record strict selection audit here
    # layer 12 multiple-comparison tables already Holm/FDR adjusted
    # layer 13 Bayesian secondary reference posterior above
    # layer 14 healthy manifold distance
    # layer 15 missingness
    miss=primary.groupby(['ZT','Condition','Region']).agg(NAnimals=('AnimalID','nunique')).reset_index()
    # outputs
    techpairs.to_csv(tables/'01_technical_repeat_pairs.csv',index=False); techsum.to_csv(tables/'01_technical_repeatability_summary.csv',index=False)
    primary.to_csv(tables/'02_primary_animal_phenotypes.csv',index=False); desc.to_csv(tables/'03_primary_reference_distributions_frequentist.csv',index=False); bayes.to_csv(tables/'03b_primary_reference_distributions_bayesian.csv',index=False)
    contr.to_csv(tables/'04_primary_exact_contrasts.csv',index=False); varcomp.to_csv(tables/'05_biological_variability_comparison.csv',index=False)
    robustness.to_csv(tables/'06_animal_robustness_slopes.csv',index=False); resid_protocol.to_csv(tables/'07_protocol_resilience_residuals.csv',index=False); refmodels.to_csv(tables/'07b_healthy_reference_models.csv',index=False); vuln.to_csv(tables/'08_animal_vulnerability_slopes.csv',index=False)
    manifold.to_csv(tables/'09_primary_healthy_manifold_distances.csv',index=False); manmeta.to_csv(audit/'09_healthy_manifold_method.csv',index=False); phen.to_csv(tables/'10_integrated_animal_phenotype_vectors.csv',index=False)
    metricsum.to_csv(tables/'11_component_group_summaries.csv',index=False); metrictests.to_csv(tables/'12_component_condition_tests.csv',index=False); compinter.to_csv(tables/'12b_component_region_condition_interactions.csv',index=False); vardec.to_csv(tables/'12c_biological_variance_decomposition.csv',index=False); loo.to_csv(tables/'13_leave_one_animal_out.csv',index=False); ztmod.to_csv(tables/'14_multiZT_condition_region_model.csv',index=False); miss.to_csv(audit/'15_primary_sample_sizes.csv',index=False)
    strict_info='; '.join(f"ZT{int(r.ZT)} {r.Condition} {r.Region}: n={int(r.NAnimals)}" for _,r in miss.iterrows())
    write_report(out,desc,contr,varcomp,techsum,metricsum,metrictests,loo,primary,strict_info)
    summary={'Version':VERSION,'PrimaryAnimals':int(primary.AnimalID.nunique()),'PrimaryRows':len(primary),'ZTs':sorted(primary.ZT.dropna().unique().tolist()),'BootstrapIterations':args.bootstrap,'StrictSampleSizes':miss.to_dict('records')}
    (out/'RUN_SUMMARY.json').write_text(json.dumps(summary,indent=2),encoding='utf-8'); (out/'SUCCESS.txt').write_text('SUCCESS\n')
    print(json.dumps(summary,indent=2)); return 0
if __name__=='__main__': raise SystemExit(main())
