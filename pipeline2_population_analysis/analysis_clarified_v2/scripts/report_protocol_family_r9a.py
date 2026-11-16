#!/usr/bin/env python3
"""Scientific figures and integrated report from frozen R9 and added inference."""
from pathlib import Path
import argparse,csv,hashlib,json,shutil
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

COLORS={'Control':'#246c99','Epileptic':'#c34c32'}
DOMAINS=['HistoricalAppliedK','VoltagePXP']
LABELS={'HistoricalAppliedK':'Historical transformation (hKU; physical mM not certified)',
        'VoltagePXP':'Voltage domain (V; cross-sensor amplitude qualification)'}
CELLS=[(z,r) for z in [3,8,15] for r in ['DH','VH']]
TRAITS=['Robustness_SignedSlope','Robustness_RobustnessAbsSlope','ClearanceAmplitude_SignedSlope',
        'ClearanceRise_SignedSlope','WallraffRecoveryAmplitude_SignedSlope','BuskilaClearanceAmplitude_90_10_SignedSlope',
        'AccumulationClearance_10_90_SignedSlope','Robustness_LogEF_SD_AcrossProtocols']
TITLES=['Signed EF-load slope','Absolute EF-load sensitivity','Clearance 75-25 vs amplitude',
        'Clearance vs accumulation 25-75','Direct t1/e vs amplitude','Clearance 90-10 vs amplitude',
        'Clearance vs accumulation 10-90','SD(log EF) across protocols']
TRAIN=['PeakAmplitude','RiseTime_25_75_s','DecayTime_75_25_s','EF_AccumulationOverClearance',
       'T1e_Direct_s','PositiveExposure','UndershootMagnitude','EBF_AccumulationDominance']
TT=['Peak','Rise time 25-75','Decay time 75-25','EF accumulation/clearance',
    'Direct t1/e','Positive exposure','Undershoot magnitude','EBF accumulation dominance']

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return pd.read_csv(p,dtype={'DateCode':str},low_memory=False)
def fmt(v):
    return f'{v:.3g}' if pd.notna(v) and np.isfinite(float(v)) else 'NA'


def panels(values,groups,metrics,titles,domain,title,out,name,manifest,notes):
    fig,axes=plt.subplots(2,4,figsize=(17.2,9.3),layout='constrained')
    fig.suptitle(title+'\n'+LABELS[domain],fontsize=15)
    for ax,metric,label in zip(axes.flat,metrics,titles):
        ax.set_title(label,fontsize=10.5);v=values[(values.Domain==domain)&(values.Metric==metric)&values.Eligible]
        s=groups[(groups.Domain==domain)&(groups.Metric==metric)]
        counts=[]
        for i,(z,r) in enumerate(CELLS):
            ns=[]
            for condition,offset in [('Control',-.14),('Epileptic',.14)]:
                q=v[(v.ZT==z)&(v.Region==r)&(v.Condition==condition)].sort_values('AnimalID')
                x=i+offset;ax.scatter(x+np.linspace(-.045,.045,len(q)),q.Value,s=13,alpha=.52,color=COLORS[condition])
                row=s[(s.ZT==z)&(s.Region==r)&(s.Condition==condition)]
                if len(row):
                    p=row.iloc[0]
                    if np.isfinite(p.Center):ax.scatter(x,p.Center,marker='D',s=27,color=COLORS[condition],edgecolor='white',linewidth=.5,zorder=4)
                    if np.isfinite(p.CenterCI95Low) and np.isfinite(p.CenterCI95High):ax.plot([x,x],[p.CenterCI95Low,p.CenterCI95High],color=COLORS[condition],lw=1.8)
                ns.append(len(q))
            counts.append(f'{ns[0]}/{ns[1]}')
        ax.axhline(0,lw=.7,color='#777777');ax.set_xticks(range(6),[f'ZT{z}\n{r}' for z,r in CELLS],fontsize=8)
        for i,n in enumerate(counts):ax.text(i,.015,n,transform=ax.get_xaxis_transform(),ha='center',fontsize=7)
        ax.grid(axis='y',alpha=.18);ax.spines[['top','right']].set_visible(False)
        ax.tick_params(axis='y',labelsize=8)
    fig.supxlabel(notes,fontsize=8)
    save(fig,out,name,manifest,title+'; '+notes)


def save(fig,out,name,manifest,caption):
    for ext in ['png','pdf']:
        p=out/(name+'.'+ext);fig.savefig(p,dpi=200,bbox_inches='tight')
        manifest.append(dict(Path=str(p),SHA256=sha(p),Figure=name,Format=ext,Caption=caption))
    plt.close(fig)


def equal_companion(a,r9groups,domain,out,manifest):
    protocols=['2.5Hz_40s','5Hz_20s','10Hz_10s'];metric='EF_AccumulationOverClearance'
    fig,axes=plt.subplots(2,3,figsize=(13.8,8.2),layout='constrained')
    fig.suptitle('Equal pulse count: three distinct temporal patterns\n'+LABELS[domain],fontsize=14)
    for ir,region in enumerate(['DH','VH']):
        for iz,z in enumerate([3,8,15]):
            ax=axes[ir,iz];ax.set_title(f'ZT{z} - {region}')
            for condition,offset in [('Control',-.07),('Epileptic',.07)]:
                q=a[(a.Domain==domain)&(a.Metric==metric)&(a.Region==region)&(a.ZT==z)&(a.Condition==condition)&a.Eligible&a.ProtocolID.isin(protocols)]
                for _,g in q.groupby('AnimalID'):
                    x=[protocols.index(p)+offset for p in g.ProtocolID];order=np.argsort(x)
                    ax.plot(np.array(x)[order],g.Value.to_numpy()[order],color=COLORS[condition],lw=.55,alpha=.18)
                means=[]
                for i,p in enumerate(protocols):
                    g=q[q.ProtocolID==p];s=r9groups[(r9groups.Domain==domain)&(r9groups.Metric==metric)&(r9groups.Region==region)&(r9groups.ZT==z)&(r9groups.Condition==condition)&(r9groups.ProtocolID==p)].iloc[0]
                    x=i+offset;ax.scatter(x+np.linspace(-.02,.02,len(g)),g.Value,color=COLORS[condition],s=12,alpha=.6)
                    ax.plot([x,x],[s.CenterCI95Low,s.CenterCI95High],color=COLORS[condition],lw=1.8)
                    means.append(s.Center)
                    ax.text(i,.02+(0.055 if condition=='Epileptic' else 0),f'{"C" if condition=="Control" else "E"}:{len(g)}',transform=ax.get_xaxis_transform(),ha='center',fontsize=7,color=COLORS[condition])
                ax.plot(np.arange(3)+offset,means,'D-',color=COLORS[condition],lw=1.5,label=condition,markersize=4)
            ax.set_yscale('log');ax.set_xticks(range(3),['2.5 Hz /40 s','5 Hz /20 s','10 Hz /10 s'],fontsize=8)
            ax.set_ylabel('EF (dimensionless; log display)');ax.grid(axis='y',alpha=.17);ax.spines[['top','right']].set_visible(False)
    axes[0,0].legend(fontsize=8)
    notes='100 pulses each; frequency and duration covary. Thin lines: same animal; diamonds/bars: frozen protocol-specific geometric mean/pointwise 95% animal CI.\nProtocols are not technical repeats. Equal pulse count does not establish equal charge, neuronal activation or K release.'
    fig.supxlabel(notes,fontsize=8);save(fig,out,'equal100_temporal_patterns_'+domain,manifest,notes)


def reference_coverage(ref,domain,out,manifest):
    fig,axes=plt.subplots(1,2,figsize=(13.5,5.4),layout='constrained')
    fig.suptitle('Supported matched-reference opportunities\n'+LABELS[domain],fontsize=13)
    for ax,(name,label) in zip(axes,[('equal100_vulnerability','All3 equal100 vulnerability'),('train_extension_recovery_residual','Both 10-Hz matched recovery residuals')]):
        q=ref[name];q=q[q.Domain==domain]
        for c,off in [('Control',-.18),('Epileptic',.18)]:
            n=[int(q[(q.ZT==z)&(q.Region==r)&(q.Condition==c)].Eligible.sum()) for z,r in CELLS]
            total=[len(q[(q.ZT==z)&(q.Region==r)&(q.Condition==c)]) for z,r in CELLS]
            ax.bar(np.arange(6)+off,n,width=.34,color=COLORS[c],label=c)
            for i,(a,b) in enumerate(zip(n,total)):ax.text(i+off,a+.12,f'{a}/{b}',ha='center',fontsize=7)
        ax.set_xticks(range(6),[f'ZT{z}\n{r}' for z,r in CELLS]);ax.set_ylim(0,12);ax.set_ylabel('Eligible animals /design animal-regions');ax.set_title(label,fontsize=10);ax.spines[['top','right']].set_visible(False)
    axes[0].legend(fontsize=8);notes='Exact Control reference strata and original load support retained. No extrapolation. Coverage is not a physical calibration certificate.'
    fig.supxlabel(notes,fontsize=8);save(fig,out,'reference_support_'+domain,manifest,notes)


def main():
    p=argparse.ArgumentParser();p.add_argument('--r9',type=Path,required=True);p.add_argument('--addendum',type=Path,required=True);a=p.parse_args()
    out=a.addendum/'report/figures';out.mkdir(parents=True,exist_ok=False)
    db=a.r9/'05_corrected_database';animals=read(db/'animal_protocol_metrics.csv');r9groups=read(db/'protocol_inference/group_summaries.csv')
    equal=read(a.addendum/'equal100/challenge_metric_long.csv');eg=read(a.addendum/'equal100/population_inference/group_summaries.csv')
    train=read(a.addendum/'train_extension/animal_train_extension.csv');tg=read(a.addendum/'train_extension/population_inference/group_summaries.csv')
    delta=read(a.addendum/'mixed_minus_equal100_animal_metrics.csv');dg=read(a.addendum/'mixed_minus_equal100/population_inference/group_summaries.csv')
    refs={n:read(a.addendum/'reference'/(n+'.csv')) for n in ['equal100_vulnerability','train_extension_recovery_residual']}
    manifest=[]
    for domain in DOMAINS:
        equal_companion(animals,r9groups,domain,out,manifest)
        panels(equal,eg,TRAITS,TITLES,domain,'Equal100 observed-response challenge fits',out,'equal100_challenge_'+domain,manifest,
          'Blue: Control; red: Epileptic. Dots: one animal; diamonds/bars: mean/pointwise 95% animal-bootstrap CI. Counts C/E.\nExactly3 distinct100-pulse protocols; observed-response predictor, not frequency or equal-input activation. Signed and absolute slopes differ.')
        panels(train,tg,['TrainExtension__'+x for x in TRAIN],TT,domain,'Paired 10-Hz train-extension response:30s versus10s',out,'train_extension_'+domain,manifest,
          'Blue: Control; red: Epileptic. One within-animal protocol contrast; counts C/E. Bars: pointwise95% animal CI.\nAll panels log(long/short) except EBF difference. Zero=nochange. No division by3 or cross-protocol trial pairing; total AUC windows differ.')
        panels(delta,dg,['MixedMinusEqual100__'+x for x in TRAITS],TITLES,domain,'Matched scope impact: mixed minus equal100',out,'mixed_equal100_difference_'+domain,manifest,
          'Same animals and unchanged common-trial aggregates in shared protocols. Dots: animal fit differences; mean and pointwise95% CI; counts C/E.\nMixed=MIXED_PROTOCOL_RESPONSE_AMPLITUDE_ASSOCIATION; delta=Mixed minusEqual100. Missing equal100 points are not replaced.')
        reference_coverage(refs,domain,out,manifest)
    pd.DataFrame(manifest).to_csv(out/'FIGURE_MANIFEST.csv',index=False)
    sources=[db/'animal_protocol_metrics.csv',db/'protocol_inference/group_summaries.csv',a.addendum/'equal100/challenge_metric_long.csv',
      a.addendum/'train_extension/animal_train_extension.csv',a.addendum/'mixed_minus_equal100_animal_metrics.csv']
    sources += [a.addendum/folder/'population_inference/group_summaries.csv' for folder in ['equal100','train_extension','mixed_minus_equal100']]
    sources += [a.addendum/'reference'/(n+'.csv') for n in refs]
    pd.DataFrame([dict(Path=str(s),SHA256=sha(s)) for s in sources]).to_csv(out/'INPUT_SHA256.csv',index=False)
    print(json.dumps(dict(FigurePairs=len(manifest)//2,Assets=len(manifest),Output=str(out)),indent=2))
if __name__=='__main__':main()
