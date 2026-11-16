#!/usr/bin/env python3
"""Scientific figures and a compact audit summary of existing R9 results.

No waveforms, calibration selection or inferential statistics are recomputed.
All dots represent animals. Existing pointwise animal-bootstrap intervals are
shown only with their matching population center; no normal prediction range
is substituted for a confidence interval or clipped to a metric's support.
"""
from pathlib import Path
import argparse
import hashlib
import json
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
BASE = ROOT/'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE'
sys.path.insert(0, str(BASE/'src'))
from kbuffer_full.ingress import strict_bool

EF = 'EF_AccumulationOverClearance'
DOMAINS = ('VoltagePXP', 'HistoricalAppliedK')
PROTOCOLS = ('2.5Hz_40s', '5Hz_20s', '10Hz_10s', '10Hz_30s')
ZTS = (3, 8, 15)
CONDITIONS = ('Control', 'Epileptic')
REGIONS = ('DH', 'VH')
COLORS = {'Control':'#286B9C', 'Epileptic':'#B74731'}
DOMAIN_TEXT = {'VoltagePXP':'Voltage domain (V)',
               'HistoricalAppliedK':'Historical transformation domain (hKU; physical mM not certified)'}
METRIC_LABELS = {
    'EF_AccumulationOverClearance':'EF = rise / clearance',
    'LogEF_AccumulationOverClearance':'log EF',
    'AccumulationRate_25_75':'Rise rate 25–75%',
    'ClearanceRate_75_25':'Clearance rate 75–25%',
    'RiseTime_25_75_s':'Rise time 25–75%',
    'DecayTime_75_25_s':'Decay time 75–25%',
    'T1e_Direct_s':'Direct t1/e', 'T50_Direct_s':'Direct t50',
    'TauDecay_s':'Fitted decay tau', 'PositiveExposure':'Positive exposure',
    'PositiveExposurePerPeak_s':'Exposure / peak',
    'EBF_AccumulationDominance':'Bounded accumulation dominance',
    'BuskilaAccumulationRate_10_90':'Rise rate 10–90%',
    'BuskilaClearanceRate_90_10':'Clearance rate 90–10%',
    'AUC_NegativePositive_Ratio_Fixed':'Negative / positive exposure',
    'ReturnDelayFromPeak_s':'Return delay from peak',
}


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read(path, inputs):
    if not Path(path).is_file():
        raise FileNotFoundError(path)
    inputs.append(dict(Path=str(Path(path).resolve()), SHA256=sha(path)))
    try:
        return pd.read_csv(path, dtype={'DateCode':str}, low_memory=False)
    except pd.errors.EmptyDataError:
        return pd.DataFrame()


def flags(values):
    return pd.Series([strict_bool(v, field='figure eligibility') for v in values], index=values.index)


def jitter(animal, width=.045):
    n = int.from_bytes(hashlib.sha256(str(animal).encode()).digest()[:4], 'little')
    return width*(2*n/(2**32-1)-1)


def save(fig, output, name, caption, manifest):
    fig.supxlabel(caption, fontsize=8, color='#444444')
    for suffix in ('png','pdf'):
        path = output/(name+'.'+suffix)
        fig.savefig(path, dpi=180, bbox_inches='tight', facecolor='white')
        manifest.append(dict(Path=str(path), SHA256=sha(path), Figure=name, Format=suffix, Caption=caption))
    plt.close(fig)


def style(axis):
    axis.spines[['right','top']].set_visible(False)
    axis.grid(axis='y', color='#DFDFDF', linewidth=.6, zorder=0)
    axis.tick_params(labelsize=8)


def point_interval(axis, x, center, low, high, color, marker='D'):
    if not np.isfinite(center):
        return
    axis.scatter([x], [center], s=35, color=color, marker=marker, edgecolor='white', linewidth=.7, zorder=5)
    if np.isfinite(low) and np.isfinite(high):
        axis.plot([x,x], [low,high], color=color, linewidth=1.8, zorder=4)
        axis.plot([x-.025,x+.025], [low,low], color=color, linewidth=1.3, zorder=4)
        axis.plot([x-.025,x+.025], [high,high], color=color, linewidth=1.3, zorder=4)


def coverage_figures(animals, output, manifest):
    n = animals.groupby(['Domain','ProtocolID','Metric','ZT','Condition','Region'],dropna=False).agg(
        NAnimals=('Eligible','sum'), NExpected=('AnimalID','nunique')).reset_index()
    n.to_csv(output/'actual_metric_animal_n.csv',index=False)
    columns = [(zt,condition,region) for zt in ZTS for condition in CONDITIONS for region in REGIONS]
    for domain in DOMAINS:
        domain_n = n[n.Domain.eq(domain)]; metrics = sorted(domain_n.Metric.unique())
        fig, axes = plt.subplots(2,2,figsize=(18,17), layout='constrained')
        fig.suptitle(DOMAIN_TEXT[domain]+'\nActual animal n for every metric and primary protocol',fontsize=15)
        for axis, protocol in zip(axes.flat, PROTOCOLS):
            q = domain_n[domain_n.ProtocolID.eq(protocol)].set_index(['Metric','ZT','Condition','Region'])
            matrix = np.zeros((len(metrics),len(columns)))
            for i,metric in enumerate(metrics):
                for j,cell in enumerate(columns):
                    if (metric,*cell) in q.index:
                        matrix[i,j] = q.loc[(metric,*cell),'NAnimals']
            image = axis.imshow(matrix, cmap='Blues', vmin=0, vmax=10, aspect='auto')
            for i in range(len(metrics)):
                for j in range(len(columns)):
                    value = int(matrix[i,j]); axis.text(j,i,str(value),ha='center',va='center',fontsize=7,
                                                       color='white' if value>=6 else '#222222')
            axis.set_title(protocol,fontsize=11)
            axis.set_yticks(range(len(metrics)),[METRIC_LABELS.get(m,m) for m in metrics],fontsize=7)
            axis.set_xticks(range(len(columns)),[f'ZT{z}\n{"C" if c=="Control" else "E"}\n{r}' for z,c,r in columns],fontsize=7)
        fig.colorbar(image, ax=axes, shrink=.45, label='Independent animals with eligible measurement')
        save(fig,output,'animal_n_'+domain,
             'C = Control; E = Epileptic. Missing metrics remain explicit. Technical trials are not independent animals.\n'
             '352 possible animal–region–protocol slots per domain; an individual metric has its own QC denominator.',manifest)
    return n


def ef_figures(animals, groups, output, manifest):
    for domain in DOMAINS:
        q = animals[animals.Domain.eq(domain)&animals.ProtocolID.eq('10Hz_30s')&animals.Metric.eq(EF)&animals.Eligible]
        s = groups[groups.Domain.eq(domain)&groups.ProtocolID.eq('10Hz_30s')&groups.Metric.eq(EF)]
        fig,axes = plt.subplots(2,3,figsize=(13,8),sharey=True,layout='constrained')
        fig.suptitle('Primary 10Hz30 EF by animal\n'+DOMAIN_TEXT[domain],fontsize=14)
        for i,region in enumerate(REGIONS):
            for j,zt in enumerate(ZTS):
                axis=axes[i,j];style(axis)
                for x,condition in enumerate(CONDITIONS):
                    g=q[q.ZT.eq(zt)&q.Region.eq(region)&q.Condition.eq(condition)]
                    axis.scatter([x+jitter(a) for a in g.AnimalID],g.Value,s=22,color=COLORS[condition],alpha=.65,zorder=3)
                    summary=s[s.ZT.eq(zt)&s.Region.eq(region)&s.Condition.eq(condition)]
                    if len(summary):
                        r=summary.iloc[0];point_interval(axis,x,r.GeometricMean,r.CenterCI95Low,r.CenterCI95High,COLORS[condition])
                    axis.text(x,.02,f'n={g.AnimalID.nunique()}',transform=axis.get_xaxis_transform(),ha='center',fontsize=8)
                axis.set_xticks([0,1],CONDITIONS);axis.set_xlim(-.4,1.4);axis.set_yscale('log')
                axis.set_title(f'ZT{zt} · {region}',fontsize=11)
                if j==0:axis.set_ylabel('EF (dimensionless; log display)')
        save(fig,output,'primary_EF_'+domain,
             'Dots: one animal–region estimate; diamonds: geometric mean; bars: pointwise 95% animal-bootstrap CI.\n'
             'EF is a rise-to-clearance balance. Its direction alone is not a ranking of homeostatic quality.',manifest)
        fig,axes=plt.subplots(2,3,figsize=(13,8),sharey=True,layout='constrained')
        fig.suptitle('Measured regional pairing within each animal · 10Hz30 EF\n'+DOMAIN_TEXT[domain],fontsize=14)
        for i,condition in enumerate(CONDITIONS):
            for j,zt in enumerate(ZTS):
                axis=axes[i,j];style(axis);g=q[q.Condition.eq(condition)&q.ZT.eq(zt)]
                wide=g.pivot(index='AnimalID',columns='Region',values='Value')
                pairs=0
                for animal,row in wide.iterrows():
                    if all(r in row.index and np.isfinite(row[r]) for r in REGIONS):
                        pairs+=1;axis.plot([0,1],[row.DH,row.VH],color=COLORS[condition],alpha=.45,linewidth=.9)
                    for x,region in enumerate(REGIONS):
                        if region in row.index and np.isfinite(row[region]):
                            axis.scatter(x,row[region],s=20,color=COLORS[condition],zorder=3)
                axis.set_xticks([0,1],REGIONS);axis.set_xlim(-.25,1.25);axis.set_yscale('log')
                axis.set_title(f'{condition} · ZT{zt} · pairs={pairs}',fontsize=10)
                if j==0:axis.set_ylabel('EF (dimensionless; log display)')
        save(fig,output,'paired_DH_VH_EF_'+domain,
             'Lines connect DH and VH only within the same identified animal. Single-region observations retain dots.\n'
             'Control/Epileptic cohorts and different ZT cohorts are independent.',manifest)


def strata_points(axis, data, value, *, groups=None, metric=None, zero=False):
    labels=[]
    for x,(zt,region) in enumerate((z,r) for z in ZTS for r in REGIONS):
        labels.append(f'ZT{zt}\n{region}')
        counts=[]
        for condition,offset in [('Control',-.16),('Epileptic',.16)]:
            q=data[data.ZT.eq(zt)&data.Region.eq(region)&data.Condition.eq(condition)]
            q=q[np.isfinite(pd.to_numeric(q[value],errors='coerce'))]
            counts.append(q.AnimalID.nunique() if 'AnimalID' in q else len(q))
            axis.scatter([x+offset+jitter(a,.035) for a in q.get('AnimalID',q.index)],q[value],
                         color=COLORS[condition],s=18,alpha=.65,zorder=3)
            if groups is not None:
                s=groups[groups.ZT.eq(zt)&groups.Region.eq(region)&groups.Condition.eq(condition)]
                if metric is not None:s=s[s.Metric.eq(metric)]
                if len(s):
                    r=s.iloc[0];point_interval(axis,x+offset,r.Center,r.CenterCI95Low,r.CenterCI95High,COLORS[condition])
        axis.text(x,.01,f'{counts[0]}/{counts[1]}',transform=axis.get_xaxis_transform(),ha='center',fontsize=7)
    axis.set_xticks(range(6),labels);axis.set_xlim(-.5,5.5);style(axis)
    if zero:axis.axhline(0,color='#777777',linewidth=.7)


def challenge_figures(fits, groups, output, manifest):
    panels=[('Robustness','SignedSlope','Signed EF–load scaling'),
            ('Robustness','RobustnessAbsSlope','Absolute EF–load sensitivity'),
            ('ClearanceAmplitude','SignedSlope','Clearance 75–25% versus amplitude'),
            ('ClearanceRise','SignedSlope','Clearance versus accumulation 25–75%'),
            ('WallraffRecoveryAmplitude','SignedSlope','Direct t1/e versus amplitude'),
            ('BuskilaClearanceAmplitude_90_10','SignedSlope','Clearance 90–10% versus amplitude'),
            ('AccumulationClearance_10_90','SignedSlope','Clearance versus accumulation 10–90%'),
            ('Robustness','LogEF_SD_AcrossProtocols','Within-animal SD(log EF) across challenges')]
    for domain in DOMAINS:
        fig,axes=plt.subplots(2,4,figsize=(19,9),layout='constrained')
        fig.suptitle('Animal challenge phenotypes · '+DOMAIN_TEXT[domain],fontsize=14)
        for axis,(model,field,title) in zip(axes.flat,panels):
            q=fits[fits.Domain.eq(domain)&fits.Model.eq(model)&fits.FitStatus.eq('ESTIMATED')]
            s=groups[groups.Domain.eq(domain)]
            strata_points(axis,q,field,groups=s,metric=model+'_'+field,zero=field=='SignedSlope')
            axis.set_title(title,fontsize=10);axis.set_ylabel('Log–log slope' if 'Slope' in field else 'SD(log EF)')
        save(fig,output,'challenge_phenotypes_'+domain,
             'Each dot is one animal–region fit using ≥3 distinct primary protocols. Diamonds/bars: arithmetic center/pointwise animal-bootstrap CI.\n'
             'Blue: Control; red: Epileptic. Counts below each stratum are Control/Epileptic animals. Load is observed baseline-relative peak.\n'
             'Three or four challenge points give limited within-animal slope precision; signed and absolute slopes answer different questions.',manifest)


def variability_figures(groups, technical, output, manifest):
    for domain in DOMAINS:
        q=groups[groups.Domain.eq(domain)&groups.ProtocolID.eq('10Hz_30s')&groups.Metric.eq(EF)]
        t=technical[technical.Domain.eq(domain)&technical.ProtocolID.eq('10Hz_30s')&technical.Metric.eq(EF)]
        fig,axes=plt.subplots(1,3,figsize=(15,5),layout='constrained')
        fig.suptitle('Biological dispersion and technical repeatability · 10Hz30 EF\n'+DOMAIN_TEXT[domain],fontsize=13)
        for axis,frame,value,title in [(axes[0],q,'InferenceScaleSD','Observed between-animal SD(log EF)'),
                                       (axes[1],t,'WithinUnitSD','Within-animal technical SD(log EF)'),
                                       (axes[2],t,'ICC','Technical repeatability ICC(1,1)')]:
            labels=[]
            for x,(zt,region) in enumerate((z,r) for z in ZTS for r in REGIONS):
                labels.append(f'ZT{zt}\n{region}')
                for condition,offset in [('Control',-.13),('Epileptic',.13)]:
                    sel=frame[frame.ZT.eq(zt)&frame.Region.eq(region)&frame.Condition.eq(condition)]
                    if not len(sel):continue
                    r=sel.iloc[0];n=int(r.get('NAnimals',r.get('NRepeatAnimals',0)))
                    if np.isfinite(r[value]):
                        lo,hi=(r.ICC_CI95Low,r.ICC_CI95High) if value=='ICC' else (np.nan,np.nan)
                        point_interval(axis,x+offset,r[value],lo,hi,COLORS[condition],marker='o')
                    axis.text(x+offset,.01,str(n),transform=axis.get_xaxis_transform(),ha='center',fontsize=7,color=COLORS[condition])
            axis.set_xticks(range(6),labels);axis.set_title(title,fontsize=10);style(axis)
            if value=='ICC':axis.axhline(0,color='#777777',linewidth=.7)
        save(fig,output,'variability_repeatability_'+domain,
             'Biological and technical SD are separate; all repeatability estimates use exact ZT × condition × region × protocol strata.\n'
             'Blue: Control; red: Epileptic. Numbers: valid animals or animals with ≥2 valid repeats (technical SD/ICC). ICC requires ≥3 repeated animals.\n'
             'Negative ICC is retained. ICC bars are animal-repeat-block bootstrap intervals; SD panels do not show a mismatched raw-EF CI.',manifest)


def reference_figures(reference, vulnerability, challenge, output, manifest):
    for domain in DOMAINS:
        fig,axes=plt.subplots(1,3,figsize=(16,5),layout='constrained')
        fig.suptitle('Healthy references matched to ZT, region and protocol\n'+DOMAIN_TEXT[domain],fontsize=13)
        q=reference[reference.Domain.eq(domain)&reference.ProtocolID.eq('10Hz_30s')&flags(reference.PrimaryEligible)]
        strata_points(axes[0],q,'ResilienceResidual',zero=True)
        axes[0].set_title('Primary amplitude-conditioned resilience',fontsize=10)
        axes[0].set_ylabel('Expected minus observed log(t1/e)')
        v=vulnerability[vulnerability.Domain.eq(domain)&vulnerability.VulnerabilityStatus.str.startswith('ESTIMATED')]
        strata_points(axes[1],v,'VulnerabilitySlope',zero=True)
        axes[1].set_title('Load-related deterioration of resilience',fontsize=10)
        axes[1].set_ylabel('Vulnerability slope (dimensionless)')
        c=challenge[challenge.Domain.eq(domain)&challenge.Metric.eq('Robustness_SignedSlope')]
        c=c[c.ReferenceStatus.str.startswith('ESTIMATED')]
        strata_points(axes[2],c,'TargetMinusControlMean',zero=True)
        axes[2].set_title('Signed robustness versus healthy phenotype',fontsize=10)
        axes[2].set_ylabel('Animal slope minus matched Control mean')
        save(fig,output,'healthy_reference_phenotypes_'+domain,
             'Blue: Control; red: Epileptic. Dots: animals with estimable matched references; counts are Control/Epileptic. Missing/out-of-support cases remain missing.\n'
             'Controls use their own animal-out model; disease uses matched-size healthy animal-out models. Reference uncertainty is exported separately.\n'
             'Resilience: positive means faster recovery than expected for measured load. Vulnerability: positive means deterioration as load rises.',manifest)


def challenge_coverage_figures(fits, output, manifest):
    models=list(dict.fromkeys(fits.Model));cells=[(z,c,r) for z in ZTS for c in CONDITIONS for r in REGIONS]
    palette=['#E8E8E8','#C4C4C4','#969696','#D6AF50','#4D8F87']
    for domain in DOMAINS:
        fig,axes=plt.subplots(2,3,figsize=(18,9),layout='constrained')
        fig.suptitle('Challenge model coverage and protocol sparsity\n'+DOMAIN_TEXT[domain],fontsize=14)
        for axis,model in zip(axes.flat,models):
            q=fits[fits.Domain.eq(domain)&fits.Model.eq(model)];bottom=np.zeros(len(cells))
            for npoints in range(5):
                counts=[]
                for z,c,r in cells:
                    g=q[q.ZT.eq(z)&q.Condition.eq(c)&q.Region.eq(r)]
                    counts.append(int(g.NProtocolPoints.eq(npoints).sum()))
                axis.bar(range(len(cells)),counts,bottom=bottom,color=palette[npoints],width=.8)
                bottom+=counts
            estimable=[int(q[q.ZT.eq(z)&q.Condition.eq(c)&q.Region.eq(r)].FitStatus.eq('ESTIMATED').sum()) for z,c,r in cells]
            axis.scatter(range(len(cells)),estimable,marker='v',color='#222222',s=18,zorder=4)
            axis.set_xticks(range(len(cells)),[f'{z}\n{"C" if c=="Control" else "E"}\n{r}' for z,c,r in cells],fontsize=7)
            axis.set_title(model,fontsize=10);axis.set_ylabel('Animal–region fits');style(axis)
        save(fig,output,'challenge_protocol_coverage_'+domain,
             'Stacked bars: animals with 0, 1, 2 eligible protocols (light to dark grey), 3 protocols (gold), or 4 protocols (teal).\n'
             'Black triangle: estimable fits after source/scale and predictor-variation gates. C = Control; E = Epileptic.\n'
             'A protocol point is a within-animal challenge, not an independent biological replicate.',manifest)


def reference_coverage_figure(reference, output, manifest):
    cells=[(z,c,r) for z in ZTS for c in CONDITIONS for r in REGIONS]
    fig,axes=plt.subplots(2,2,figsize=(16,10),layout='constrained')
    fig.suptitle('Healthy recovery reference coverage · eligible and non-estimable cases',fontsize=14)
    for i,domain in enumerate(DOMAINS):
        for j,primary_only in enumerate([True,False]):
            axis=axes[i,j];q=reference[reference.Domain.eq(domain)].copy()
            if primary_only:q=q[q.ProtocolID.eq('10Hz_30s')]
            q['Class']=np.where(flags(q.PrimaryEligible),'Estimated within support',
                np.where(q.ReferenceStatus.str.contains('OUTSIDE_TRAINING_SUPPORT'),'Outside healthy load support','Missing inputs / reference not estimable'))
            bottom=np.zeros(len(cells))
            for label,color in [('Estimated within support','#4D8F87'),('Outside healthy load support','#D6AF50'),
                                ('Missing inputs / reference not estimable','#C4C4C4')]:
                values=[int(q[q.ZT.eq(z)&q.Condition.eq(c)&q.Region.eq(r)].Class.eq(label).sum()) for z,c,r in cells]
                axis.bar(range(len(cells)),values,bottom=bottom,color=color,width=.8,label=label);bottom+=values
            axis.set_xticks(range(len(cells)),[f'{z}\n{"C" if c=="Control" else "E"}\n{r}' for z,c,r in cells],fontsize=7)
            axis.set_title(('10Hz30 primary' if primary_only else 'All four primary protocols')+' · '+domain,fontsize=10)
            axis.set_ylabel('Animal–region–protocol reference opportunities');style(axis)
            if i==0 and j==0:axis.legend(fontsize=7,loc='upper left')
    save(fig,output,'healthy_reference_coverage',
         'Counts are reference opportunities, not independent animals. Four protocols can contribute up to four opportunities per animal–region.\n'
         'No extrapolation fills an unsupported healthy load range. Historical hKU remains distinct from independently physically validated mM.',manifest)


def reference_contrast_figures(contrasts, output, manifest):
    names={'Epileptic-Control_DH':'Epileptic−Control · DH',
           'Epileptic-Control_VH':'Epileptic−Control · VH',
           'VH-DH_Control':'VH−DH · Control', 'VH-DH_Epileptic':'VH−DH · Epileptic',
           '(VH-DH)_Epileptic-Control':'Condition × Region'}
    order=list(names)
    for domain in DOMAINS:
        fig,axes=plt.subplots(3,2,figsize=(15,12),layout='constrained')
        fig.suptitle('Reference-adjusted animal effects with healthy-reference uncertainty\n'+DOMAIN_TEXT[domain],fontsize=13)
        for i,zt in enumerate(ZTS):
            for j,metric in enumerate(['PrimaryResilienceResidual','VulnerabilitySlope']):
                axis=axes[i,j];q=contrasts[contrasts.Domain.eq(domain)&contrasts.ZT.eq(zt)&contrasts.Metric.eq(metric)]
                labels=[]
                for k,name in enumerate(order):
                    sel=q[q.Contrast.eq(name)]
                    if not len(sel):
                        labels.append(names[name]);continue
                    r=sel.iloc[0];labels.append(f"{names[name]} · n={int(r.N_Control)}/{int(r.N_Epileptic)}")
                    if np.isfinite(r.Difference):
                        axis.scatter(r.Difference,k,color='#394E68',s=30,zorder=3)
                        if np.isfinite(r.CI95Low) and np.isfinite(r.CI95High):
                            axis.plot([r.CI95Low,r.CI95High],[k,k],color='#394E68',linewidth=1.6)
                    else:
                        axis.text(.03,k,'not estimable',transform=axis.get_yaxis_transform(),va='center',fontsize=8,color='#777777')
                axis.set_yticks(range(5),labels,fontsize=7);axis.set_ylim(4.4,-.4);axis.axvline(0,color='#777777',linewidth=.8)
                axis.set_title(f'ZT{zt} · '+('Primary resilience' if j==0 else 'Vulnerability slope'),fontsize=11)
                axis.set_xlabel('Difference in log-recovery residual' if j==0 else 'Difference in dimensionless slope');style(axis)
        save(fig,output,'healthy_reference_group_uncertainty_'+domain,
             'Dots: animal effects; bars: pointwise 95% intervals among estimable joint target-animal/healthy-reference resamples. No significance labels are inferred.\n'
             'n = Control/Epileptic animals contributing to the stated contrast; regional terms require complete within-animal DH/VH pairs.\n'
             'Unsupported-load and missing-reference cases remain non-estimable. These intervals are not physical-calibration certificates.',manifest)


def sensitivity_figures(primary, sensitivity, output, manifest):
    keep=(sensitivity.ProtocolID.eq('10Hz_30s') & sensitivity.Metric.eq(EF) &
          sensitivity.ContrastType.isin(['CONDITION','PAIRED_REGION','CONDITION_REGION']))
    q=pd.concat([primary.assign(Sensitivity='MAIN'),sensitivity[keep]],ignore_index=True)
    q.to_csv(output/'primary_EF_contrast_sensitivity.csv',index=False)
    names={'MAIN':'Main adjudicated analysis',
           'omit_250506_VH_recording_layer':'Omit 250506 VH recording layer',
           'omit_250415_no_notebook_animal':'Omit 250415 (no notebook)',
           '230925_DH2p5_repeat1_only':'230925 DH2.5Hz repeat 1 only',
           '230925_DH10_repeat1_only':'230925 DH10Hz10 repeat 1 only',
           'matched_domain_same_trials':'Match voltage/historical trial IDs',
           'noisy_voltage_binomial100':'Additional binomial-100 voltage'}
    contrasts=['Epileptic-Control within DH','Epileptic-Control within VH','VH-DH within Control',
               'VH-DH within Epileptic','Condition x Region difference-in-differences']
    labels=['Epileptic−Control · DH','Epileptic−Control · VH','VH−DH · Control','VH−DH · Epileptic','Condition × Region']
    cases=list(dict.fromkeys(q.Sensitivity));palette=['#222222','#6E78AF','#BD8B24','#579E9A','#AD686D','#806F96','#6A9B45']
    for domain in DOMAINS:
        fig,axes=plt.subplots(1,3,figsize=(16,7),sharey=True,sharex=True,layout='constrained')
        fig.suptitle('Primary EF effects under prespecified sensitivity analyses\n'+DOMAIN_TEXT[domain],fontsize=13)
        handles=[]
        for j,zt in enumerate(ZTS):
            axis=axes[j]
            for k,case in enumerate(cases):
                g=q[q.Domain.eq(domain)&q.ZT.eq(zt)&q.Sensitivity.eq(case)]
                offset=(k-(len(cases)-1)/2)*.075
                for y,name in enumerate(contrasts):
                    sel=g[g.Contrast.eq(name)]
                    if not len(sel) or not np.isfinite(sel.Ratio.iloc[0]):continue
                    artist=axis.scatter(sel.Ratio.iloc[0],y+offset,color=palette[k%len(palette)],
                        marker='D' if case=='MAIN' else 'o',s=35 if case=='MAIN' else 20,zorder=5 if case=='MAIN' else 3)
                    if j==0 and y==0:handles.append((artist,names.get(case,case)))
            axis.set_title(f'ZT{zt}');axis.set_xscale('log');axis.axvline(1,color='#888888',linewidth=.8)
            axis.set_yticks(range(5),labels,fontsize=8);axis.set_xlabel('EF ratio / ratio of ratios');style(axis)
        axes[0].invert_yaxis()
        if handles:fig.legend([h[0] for h in handles],[h[1] for h in handles],loc='outside upper right',fontsize=7)
        save(fig,output,'primary_EF_sensitivity_'+domain,
             'These are point-estimate sensitivity comparisons, not additional independent experiments or calibration choices. No significance filtering is used.\n'
             'A sensitivity can affect challenge models while leaving 10Hz30 unchanged. Main and sensitivity animal counts remain in the numerical tables.',manifest)
    return q


def manifold_figure(data, output, manifest):
    fig,axes=plt.subplots(2,2,figsize=(16,10),layout='constrained')
    fig.suptitle('Exploratory nested healthy-phenotype distance and estimability',fontsize=14)
    cells=[(z,c,r) for z in ZTS for c in CONDITIONS for r in REGIONS]
    for i,domain in enumerate(DOMAINS):
        all_rows=data[data.Domain.eq(domain)]
        estimated=all_rows[all_rows.ManifoldStatus.eq('ESTIMATED_EXPLORATORY_NESTED_REFERENCE_DISTANCE')]
        axis=axes[i,0];strata_points(axis,estimated,'HealthyManifoldDistance')
        axis.set_title(DOMAIN_TEXT[domain],fontsize=10);axis.set_ylabel('Regularized phenotype distance (dimensionless)')
        axis.set_ylim(bottom=0)
        axis=axes[i,1];yes=[];no=[]
        for z,c,r in cells:
            q=all_rows[all_rows.ZT.eq(z)&all_rows.Condition.eq(c)&all_rows.Region.eq(r)]
            n=int(q.ManifoldStatus.eq('ESTIMATED_EXPLORATORY_NESTED_REFERENCE_DISTANCE').sum())
            yes.append(n);no.append(len(q)-n)
        axis.bar(range(12),yes,color='#4D8F87',label='Exploratory distance estimable')
        axis.bar(range(12),no,bottom=yes,color='#C4C4C4',label='Missing / nested support or training insufficient')
        axis.set_xticks(range(12),[f'{z}\n{"C" if c=="Control" else "E"}\n{r}' for z,c,r in cells],fontsize=7)
        axis.set_ylabel('Animal–region observations');axis.set_title('Complete nested reference coverage');style(axis)
        if i==0:axis.legend(fontsize=7,loc='upper left')
    save(fig,output,'nested_healthy_manifold',
         'Blue: Control; red: Epileptic. Each dot is one estimable animal–region phenotype; counts are Control/Epileptic. No group test or biological CI is assigned.\n'
         'Features: log EF, nested amplitude-conditioned resilience, log exposure/peak. Robust scaling and Ledoit–Wolf covariance are learned inside animal-out folds.\n'
         'Small healthy training sets, overlapping inner reference fits and sparse load support make these distances exploratory; no physical mM certification.',manifest)


def json_clean(value):
    if isinstance(value,dict):return {str(k):json_clean(v) for k,v in value.items()}
    if isinstance(value,(list,tuple)):return [json_clean(v) for v in value]
    if isinstance(value,np.generic):value=value.item()
    if isinstance(value,float) and not np.isfinite(value):return None
    return value


def run(args):
    args.output.mkdir(parents=True,exist_ok=False)
    inputs=[];manifest=[]
    animals=read(args.input/'animal_protocol_metrics.csv',inputs);animals['Eligible']=flags(animals.Eligible)
    fits=read(args.input/'animal_challenge_fits.csv',inputs)
    groups=read(args.input/'protocol_inference/group_summaries.csv',inputs)
    technical=read(args.input/'protocol_inference/technical_repeatability.csv',inputs)
    contrasts=read(args.input/'protocol_inference/contrasts.csv',inputs)
    challenge_groups=read(args.input/'challenge_inference/group_summaries.csv',inputs)
    if animals.duplicated(['Domain','Condition','ZT','AnimalID','Region','ProtocolID','Metric']).any():
        raise ValueError('Figure input duplicates animal-level measurements')
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'pdf.fonttype':42,'axes.titlesize':11})
    if args.only in ('all','main'):
        coverage_figures(animals,args.output,manifest)
        ef_figures(animals,groups,args.output,manifest)
        challenge_figures(fits,challenge_groups,args.output,manifest)
        challenge_coverage_figures(fits,args.output,manifest)
        variability_figures(groups,technical,args.output,manifest)
    reference=None
    if args.only=='reference' and not args.reference:
        raise ValueError('Reference-only figure task needs --reference')
    if args.reference and args.only in ('all','reference'):
        reference=read(args.reference/'protocol_resilience_residuals.csv',inputs)
        vulnerability=read(args.reference/'animal_vulnerability_slopes.csv',inputs)
        challenge=read(args.reference/'matched_challenge_healthy_reference.csv',inputs)
        reference_contrasts=read(args.reference/'matched_reference_group_contrasts.csv',inputs)
        reference_figures(reference,vulnerability,challenge,args.output,manifest)
        reference_coverage_figure(reference,args.output,manifest)
        reference_contrast_figures(reference_contrasts,args.output,manifest)
        if args.manifold:
            manifold=read(args.manifold/'nested_healthy_manifold_distances.csv',inputs)
            manifold_figure(manifold,args.output,manifest)
    primary=contrasts[contrasts.MultiplicityFamily.eq('PRIMARY_10HZ30_EF_15_WITHIN_ZT_CONTRASTS')]
    sensitivity=None
    if args.only=='sensitivity' and not args.sensitivity:
        raise ValueError('Sensitivity-only figure task needs --sensitivity')
    if args.sensitivity and args.only in ('all','sensitivity'):
        sensitivity=read(args.sensitivity/'sensitivity_contrasts.csv',inputs)
        sensitivity_figures(primary,sensitivity,args.output,manifest)
    summary=dict(InputDatabase=str(args.input.resolve()),PhysicalCalibrationCertified=False,
        Domains=list(DOMAINS),SourceInputs=inputs,ExpectedAnimalCounts=animals.groupby('Domain').AnimalID.nunique().to_dict(),
        AnimalsWithAnyEligibleMetric=animals[animals.Eligible].groupby('Domain').AnimalID.nunique().to_dict(),
        ExpectedAnimalRegionCounts=animals[['Domain','AnimalID','Region']].drop_duplicates().groupby('Domain').size().to_dict(),
        AnimalRegionsWithAnyEligibleMetric=animals[animals.Eligible][['Domain','AnimalID','Region']].drop_duplicates().groupby('Domain').size().to_dict(),
        Metrics=sorted(animals.Metric.unique()),NMetricSlots=len(animals),NEligibleMetricSlots=int(animals.Eligible.sum()),
        PrimaryEF=groups[groups.Metric.eq(EF)&groups.ProtocolID.eq('10Hz_30s')][['Domain','ZT','Condition','Region','NAnimals','GeometricMean','CenterCI95Low','CenterCI95High','InferenceScaleSD']].to_dict('records'),
        PrimaryEFContrasts=primary[['Domain','ZT','Contrast','InferenceScale','Estimate','CI95Low','CI95High',
            'Ratio','RatioCI95Low','RatioCI95High','N_A','N_B','CellN_JSON','PValue','AdjustedP','FamilySizeDeclared']].to_dict('records'),
        ChallengeFitCounts=fits.groupby(['Domain','Model','FitStatus']).size().rename('N').reset_index().to_dict('records'),
        PrimaryMultiplicity='FIVE_WITHIN_ZT_CONTRASTS_TIMES_THREE_ZTS_HOLM_15_PER_DOMAIN',
        ReferenceStatusCounts=reference.groupby(['Domain','ReferenceStatus']).size().rename('N').reset_index().to_dict('records') if reference is not None else None,
        Figures=manifest, NoNewInferenceComputed=True, AllDotsAreAnimalLevel=True,
        PredictionIntervalsUsedInFigures=False, BoundedEBFNormalPredictionIntervalsUsed=False)
    (args.output/'SCIENTIFIC_SUMMARY.json').write_text(json.dumps(json_clean(summary),indent=2,allow_nan=False))
    pd.DataFrame(inputs).to_csv(args.output/'input_sha256.csv',index=False)
    pd.DataFrame(manifest).to_csv(args.output/'figure_manifest.csv',index=False)
    print(json.dumps(dict(FigureFiles=len(manifest),UniqueFigures=len({r['Figure'] for r in manifest}),
        IndependentAnimals=animals.AnimalID.nunique(),AnimalMetricRows=len(animals),Output=str(args.output)),indent=2))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',type=Path,required=True)
    parser.add_argument('--reference',type=Path)
    parser.add_argument('--manifold',type=Path)
    parser.add_argument('--sensitivity',type=Path)
    parser.add_argument('--only',choices=['all','main','reference','sensitivity'],default='all')
    parser.add_argument('--output',type=Path,required=True)
    run(parser.parse_args())
