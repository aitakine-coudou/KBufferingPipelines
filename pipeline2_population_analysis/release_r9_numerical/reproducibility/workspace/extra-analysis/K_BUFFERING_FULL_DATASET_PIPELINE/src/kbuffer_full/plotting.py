from __future__ import annotations

import math
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from .interfaces import discover_branches, read_table


def ensure(p: Path) -> Path:
    p.mkdir(parents=True, exist_ok=True); return p


def plot_primary_ef(protocol: pd.DataFrame, output: Path, domain: str) -> list[str]:
    out=ensure(output/'plots'); files=[]
    p=protocol[(protocol.ProtocolID=='10Hz_30s') & protocol.ExtensionUsable.fillna(False)].copy()
    p['EF']=pd.to_numeric(p.EF_AccumulationOverClearance,errors='coerce')
    for zt in sorted(p.ZT.dropna().unique()):
        q=p[p.ZT==zt]
        fig,axes=plt.subplots(1,2,figsize=(10,4.8),sharey=True)
        for ax,cond in zip(axes,['Control','Epileptic']):
            g=q[q.Condition==cond]
            for animal,a in g.groupby('AnimalID'):
                w=a.groupby('Region').EF.mean()
                xs=[];ys=[]
                for x,r in enumerate(['DH','VH']):
                    if r in w and np.isfinite(w[r]): xs.append(x);ys.append(w[r])
                if xs: ax.plot(xs,ys,'o-',alpha=.75)
            ax.set_xticks([0,1],['DH','VH']);ax.set_title(cond);ax.set_yscale('log');ax.grid(alpha=.25)
            ax.set_ylabel('EF = accumulation / clearance' if ax is axes[0] else '')
        fig.suptitle(f'{domain}: primary EF, ZT{int(zt)}')
        fig.tight_layout();f=out/f'primary_EF_ZT{int(zt)}.png';fig.savefig(f,dpi=180,bbox_inches='tight');plt.close(fig);files.append(str(f))
    return files


def plot_robustness(robustness_csv: Path, output: Path, domain: str) -> list[str]:
    if not robustness_csv.exists(): return []
    d=pd.read_csv(robustness_csv); out=ensure(output/'plots');files=[]
    if 'RobustnessAbsSlope' not in d:return files
    for zt in sorted(pd.to_numeric(d.ZT,errors='coerce').dropna().unique()):
        q=d[pd.to_numeric(d.ZT,errors='coerce')==zt]
        fig,axes=plt.subplots(1,2,figsize=(10,4.8),sharey=True)
        for ax,cond in zip(axes,['Control','Epileptic']):
            g=q[q.Condition==cond]
            for animal,a in g.groupby('AnimalID'):
                w=a.groupby('Region').RobustnessAbsSlope.mean();xs=[];ys=[]
                for x,r in enumerate(['DH','VH']):
                    if r in w and np.isfinite(w[r]):xs.append(x);ys.append(w[r])
                if xs:ax.plot(xs,ys,'o-',alpha=.75)
            ax.set_xticks([0,1],['DH','VH']);ax.set_title(cond);ax.grid(alpha=.25)
            ax.set_ylabel('|d log(EF) / d log(relative K peak)|' if ax is axes[0] else '')
        fig.suptitle(f'{domain}: buffering robustness, ZT{int(zt)}\n(smaller = more load-invariant)')
        fig.tight_layout();f=out/f'robustness_ZT{int(zt)}.png';fig.savefig(f,dpi=180,bbox_inches='tight');plt.close(fig);files.append(str(f))
    return files


def plot_reference(reference_csv: Path, output: Path, domain: str) -> list[str]:
    if not reference_csv.exists():return []
    d=pd.read_csv(reference_csv);out=ensure(output/'plots');files=[]
    if d.empty:return files
    for zt in sorted(pd.to_numeric(d.ZT,errors='coerce').dropna().unique()):
        q=d[pd.to_numeric(d.ZT,errors='coerce')==zt].copy();q['Label']=q.Condition.astype(str)+' '+q.Region.astype(str)
        x=np.arange(len(q));gm=q.GeometricMean.to_numpy(float);lo=q.GeometricMeanCI_Low.to_numpy(float);hi=q.GeometricMeanCI_High.to_numpy(float)
        pi_lo=q.PI95_Low.to_numpy(float);pi_hi=q.PI95_High.to_numpy(float)
        fig,ax=plt.subplots(figsize=(9,5));
        for i in range(len(q)):
            if np.isfinite(pi_lo[i]) and np.isfinite(pi_hi[i]):ax.vlines(i,pi_lo[i],pi_hi[i],linewidth=5,alpha=.25)
            if np.isfinite(lo[i]) and np.isfinite(hi[i]):ax.vlines(i,lo[i],hi[i],linewidth=2)
            ax.plot(i,gm[i],'o')
        ax.set_xticks(x,q.Label,rotation=25,ha='right');ax.set_yscale('log');ax.set_ylabel('EF');ax.grid(alpha=.25)
        ax.set_title(f'{domain}: center CI and 95% new-animal prediction interval, ZT{int(zt)}')
        fig.tight_layout();f=out/f'reference_ranges_ZT{int(zt)}.png';fig.savefig(f,dpi=180,bbox_inches='tight');plt.close(fig);files.append(str(f))
    return files


def plot_scaling(protocol: pd.DataFrame, output: Path, domain: str) -> list[str]:
    out=ensure(output/'plots');files=[]
    d=protocol[protocol.ExtensionUsable.fillna(False)].copy();d['x']=pd.to_numeric(d.Peak_RelativeTo2p5Hz,errors='coerce');d['y']=pd.to_numeric(d.EF_AccumulationOverClearance,errors='coerce')
    d=d[(d.x>0)&(d.y>0)]
    for zt in sorted(d.ZT.dropna().unique()):
        q=d[d.ZT==zt];fig,axes=plt.subplots(1,2,figsize=(10,4.8),sharex=True,sharey=True)
        for ax,cond in zip(axes,['Control','Epileptic']):
            g=q[q.Condition==cond]
            for region,marker in [('DH','o'),('VH','s')]:
                h=g[g.Region==region];ax.scatter(h.x,h.y,label=region,marker=marker,alpha=.75)
            ax.set_xscale('log');ax.set_yscale('log');ax.grid(alpha=.25);ax.set_title(cond);ax.set_xlabel('Peak relative to 2.5 Hz × 40 s')
            ax.legend()
        axes[0].set_ylabel('EF');fig.suptitle(f'{domain}: EF–load relationship, ZT{int(zt)}')
        fig.tight_layout();f=out/f'EF_vs_relative_load_ZT{int(zt)}.png';fig.savefig(f,dpi=180,bbox_inches='tight');plt.close(fig);files.append(str(f))
    return files


def generate_domain_plots(protocol_csv: Path, domain_output: Path, domain: str) -> list[str]:
    protocol=read_table(protocol_csv,domain,'protocol')
    files=[];files+=plot_primary_ef(protocol,domain_output,domain);files+=plot_scaling(protocol,domain_output,domain)
    files+=plot_robustness(domain_output/'tables'/'06_animal_robustness_slopes.csv',domain_output,domain)
    files+=plot_reference(domain_output/'tables'/'03_primary_reference_distributions_frequentist.csv',domain_output,domain)
    return files


def cross_domain_analysis(extraction_dir: Path, analysis_dir: Path) -> dict:
    branches={b.domain:b for b in discover_branches(extraction_dir)}
    vd=read_table(branches['VoltagePXP'].protocol,'VoltagePXP','protocol')
    kd=read_table(branches['ExactHistoricalK'].protocol,'ExactHistoricalK','protocol')
    out=ensure(analysis_dir/'cross_domain');tables=ensure(out/'tables');plots=ensure(out/'plots')
    keys=['Condition','ZT','DateCode','AnimalID','Region','ProtocolID']
    cols=keys+['EF_AccumulationOverClearance','PeakAmplitude','T1e_Direct_s','PositiveExposure']
    m=vd[cols].merge(kd[cols],on=keys,suffixes=('_V','_K'))
    m['EF_K_over_V']=m.EF_AccumulationOverClearance_K/m.EF_AccumulationOverClearance_V
    m['PercentChangeEF_K_vs_V']=100*(m.EF_K_over_V-1)
    m.to_csv(tables/'calibration_effect_all_protocols.csv',index=False)
    m[m.ProtocolID=='10Hz_30s'].to_csv(tables/'calibration_effect_primary_EF.csv',index=False)
    rv=analysis_dir/'VoltagePXP'/'tables'/'06_animal_robustness_slopes.csv';rk=analysis_dir/'ExactHistoricalK'/'tables'/'06_animal_robustness_slopes.csv'
    robust_rows=0
    if rv.exists() and rk.exists():
        a=pd.read_csv(rv);b=pd.read_csv(rk);kk=['ZT','Condition','AnimalID','Region']
        r=a.merge(b,on=kk,suffixes=('_V','_K'));r['CalibrationChange_Robustness']=r.RobustnessAbsSlope_K-r.RobustnessAbsSlope_V
        r.to_csv(tables/'calibration_effect_robustness.csv',index=False);robust_rows=len(r)
    p=m[m.ProtocolID=='10Hz_30s'].copy()
    if len(p):
        fig,ax=plt.subplots(figsize=(6,6));ax.scatter(p.EF_AccumulationOverClearance_V,p.EF_AccumulationOverClearance_K,alpha=.8)
        positive=np.r_[p.EF_AccumulationOverClearance_V,p.EF_AccumulationOverClearance_K];positive=positive[np.isfinite(positive)&(positive>0)]
        if len(positive):
            lo,hi=positive.min(),positive.max();ax.plot([lo,hi],[lo,hi],'--');ax.set_xscale('log');ax.set_yscale('log')
        ax.set_xlabel('Voltage-domain EF');ax.set_ylabel('Historical-K EF');ax.set_title('Calibration sensitivity of primary EF');ax.grid(alpha=.25)
        fig.tight_layout();fig.savefig(plots/'primary_EF_voltage_vs_exactK.png',dpi=180,bbox_inches='tight');plt.close(fig)
    return {'Status':'SUCCESS','MatchedProtocolRows':len(m),'MatchedPrimaryRows':int((m.ProtocolID=='10Hz_30s').sum()),'MatchedRobustnessRows':robust_rows}
