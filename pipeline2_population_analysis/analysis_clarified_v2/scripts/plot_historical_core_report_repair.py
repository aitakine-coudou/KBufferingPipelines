#!/usr/bin/env python3
"""Figures/data/omission ledgers from frozen scalar and reference results.

This module never opens a recording, extracts a feature, or reruns inference.
HistoricalAppliedK is the default main-report domain. Voltage is an explicitly
separate supplementary invocation and uses its own directory.
"""
from __future__ import annotations
import argparse
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

DOMAIN='HistoricalAppliedK'
PRIMARY=('2.5Hz_40s','5Hz_20s','10Hz_10s','10Hz_30s')
CELLS=[(z,r) for z in (3,8,15) for r in ('DH','VH')]
COLORS={'Control':'#216b9c','Epileptic':'#bb4336'}
DISPLAY={'Control':'Control','Epileptic':'Pilocarpine'}
EF='EF_AccumulationOverClearance'
PANELS=[
 [('PeakAmplitude','Peak (hKU)'),('RiseTime_25_75_s','Rise 25–75% (s)'),
  ('DecayTime_75_25_s','Decay 75–25% (s)'),('AccumulationRate_25_75','Accumulation 25–75% (hKU/s)'),
  ('ClearanceRate_75_25','Clearance 75–25% (hKU/s)'),(EF,'EF accumulation/clearance'),
  ('TimeToPeakFromStim_s','Time to peak from onset (s)'),('EBF_AccumulationDominance','EBF accumulation dominance')],
 [('T1e_Direct_s','Direct t1/e recovery (s)'),('T50_Direct_s','Direct T50 recovery (s)'),
  ('TauDecay_s','Fitted decay tau (s)'),('ReturnDelayFromPeak_s','Return delay from peak (s)'),
  ('PositiveExposure','Positive exposure (hKU·s)'),('PositiveExposurePerPeak_s','Exposure / peak (s)'),
  ('UndershootMagnitude','Detected undershoot (hKU)'),('UndershootPresence','Undershoot presence proportion')],
 [('BuskilaAccumulationRate_10_90','Accumulation 10–90% (hKU/s)'),
  ('BuskilaClearanceRate_90_10','Clearance 90–10% (hKU/s)'),
  ('PeakOverTau_ClearanceRate','Peak / fitted tau (hKU/s)'),
  ('NegativeExposureMagnitude','Negative exposure magnitude (hKU·s)'),
  ('AUC_NegativePositive_Ratio_Fixed','Negative / positive exposure'),
  ('UndershootPerPeak','Detected undershoot / peak'),
  ('LogEF_AccumulationOverClearance','Natural log EF')]]


def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def omission_category(reason,metric=''):
    text=str(reason).upper()
    if 'NOT_SELECTED' in text:return 'NOT_SELECTED_FOR_THIS_FIGURE'
    if 'CACHE' in text or 'EXPORT_MISSING' in text:return 'CACHE_OR_EXPORT_MISSING'
    if 'OUTSIDE' in text or 'OUT_OF_SUPPORT' in text:return 'REFERENCE_LOAD_OUT_OF_SUPPORT'
    if 'FEWER_THAN_3' in text or 'ALL_THREE' in text or 'INSUFFICIENT_PROTOCOL' in text:return 'INSUFFICIENT_VALID_PROTOCOLS'
    if ('NOT_DETECTED' in text or 'NO_SIGNIFICANT_UNDERSHOOT' in text) and metric in ('UndershootMagnitude','UndershootPerPeak'):
        return 'UNDERSHOOT_NOT_DETECTED'
    if any(x in text for x in ['SOURCE_NOT','SOURCE_STATE','REPLAY','SMOOTH60','NO_CURRENT','NO_RECORDED',
                               'CALIBRATION','HISTORICAL_TRANSFORMATION','SOURCE_FEATURE']):return 'SOURCE_STATE_UNRESOLVED'
    if 'UNCERTAINTY' in text or 'REFIT' in text:return 'INSUFFICIENT_REFERENCE_UNCERTAINTY'
    return 'METRIC_QC_FAILED'


def interval_state(value,low,high,valid_fraction=1.):
    if not np.isfinite(value):return 'NON_ESTIMABLE'
    if not (np.isfinite(low) and np.isfinite(high)):return 'POINT_ONLY_INSUFFICIENT_REFERENCE_UNCERTAINTY'
    return 'CONDITIONAL_LOW_VALID_REFIT' if not np.isfinite(valid_fraction) or valid_fraction<.8 else 'CONDITIONAL_SUPPORTED_REFITS'


def domain_label(domain):
    return ('HistoricalAppliedK | baseline-relative hKU; physical mM not independently certified'
            if domain=='HistoricalAppliedK' else 'VoltagePXP | sensor voltage V; cross-sensor amplitude qualification')


class Output:
    def __init__(self,path,domain):
        self.path=path;self.domain=domain;path.mkdir(parents=True,exist_ok=False)
        (path/'figure_data').mkdir();self.inputs={};self.ledger=[];self.figures=[]
        self.source_exists={}
    def read(self,path):
        path=Path(path);self.inputs[str(path.resolve())]=sha(path)
        return pd.read_csv(path,dtype={'DateCode':str},low_memory=False)
    def record(self,fig,panel,row,*,eligible,scope=True,plotted=False,reason='',value=np.nan,
               low=np.nan,high=np.nan,uncertainty='',analysis='ANIMAL',source=None):
        animal=row.get('AnimalID','');key=(animal,row.get('Region',''))
        exists=self.source_exists.get(key,True) if source is None else source
        category='' if plotted else omission_category(reason,row.get('Metric',''))
        rec={k:row.get(k,'') for k in ['Domain','Condition','ZT','AnimalID','Region','ProtocolID','Metric','Units']}
        rec.update(FigureID=fig,PanelID=panel,SourceExists=bool(exists),MeasurementEligible=bool(eligible),
                   ProcessedWaveformOrExportExists=bool(np.isfinite(value)),Plotted=bool(plotted),ExpectedInFigure=bool(scope),
                   OmissionCategory=category,ExactReason=reason,UncertaintyStatus=uncertainty,
                   ExportType='FROZEN_SCALAR_OR_SCORE',AnalysisUnit=analysis,Value=value,CI95Low=low,CI95High=high,
                   NTrials=row.get('NTrials',row.get('NEligibleTrials',np.nan)),RepeatIDsUsed=row.get('RepeatIDsUsed',''),
                   InputTable=row.get('_InputTable',''),InputSHA256=row.get('_InputSHA256',''),
                   SourceExistenceScope='Frozen recording path existence; not source-state certification')
        self.ledger.append(rec);return rec
    def save(self,fig,name,caption):
        fig.supxlabel(caption,fontsize=8)
        for ext in ('png','pdf'):
            path=self.path/(name+'.'+ext);fig.savefig(path,dpi=190,bbox_inches='tight',pad_inches=.14)
            self.figures.append(dict(FigureID=name,Domain=self.domain,Path=str(path.resolve()),SHA256=sha(path),Caption=caption))
        plt.close(fig)
        pd.DataFrame([r for r in self.ledger if r['FigureID']==name]).to_csv(self.path/'figure_data'/(name+'_complete_values.csv'),index=False)
    def finish(self):
        pd.DataFrame(self.ledger).to_csv(self.path/'FIGURE_TO_DATA_COMPLETENESS_LEDGER.csv',index=False)
        pd.DataFrame(self.figures).to_csv(self.path/'FIGURE_MANIFEST.csv',index=False)
        pd.DataFrame([dict(Path=p,SHA256=s) for p,s in self.inputs.items()]).to_csv(self.path/'INPUT_SHA256.csv',index=False)


def tag(d,path):
    d=d.copy();d['_InputTable']=str(path.resolve());d['_InputSHA256']=sha(path);return d


def group_figure(out,values,groups,panels,name,title,protocol='10Hz_30s'):
    fig,axes=plt.subplots(2,4,figsize=(17.4,10),layout='constrained')
    fig.suptitle(title+' | 10 Hz × 30 s\n'+domain_label(out.domain),fontsize=14)
    selected={m for m,_ in panels}
    for row in values.to_dict('records'):
        scope=row['Metric'] in selected and row['ProtocolID']==protocol
        good=bool(row['Eligible']) and np.isfinite(row['Value'])
        why='' if scope and good else row['MissingReason'] if scope else 'NOT_SELECTED_FOR_THIS_FIGURE: metric/protocol scope'
        out.record(name,row['Metric'] if row['Metric'] in selected else 'NOT_SELECTED',row,eligible=good,scope=scope,
                   plotted=scope and good,reason=why,value=row['Value'],uncertainty='INDIVIDUAL_ANIMAL_POINT_NO_CI')
    selected_groups=[]
    for ax,(metric,label) in zip(axes.flat,panels):
        ax.set_title(label if out.domain=='HistoricalAppliedK' else label.replace('hKU','V'),fontsize=10);ns=[]
        for i,(zt,region) in enumerate(CELLS):
            count=[]
            for condition,dx in [('Control',-.15),('Epileptic',.15)]:
                q=values[values.Metric.eq(metric)&values.ProtocolID.eq(protocol)&values.ZT.eq(zt)&values.Region.eq(region)&values.Condition.eq(condition)&values.Eligible]
                x=i+dx;ax.scatter(x+np.linspace(-.035,.035,len(q)),q.Value,s=15,color=COLORS[condition],alpha=.6)
                g=groups[groups.Metric.eq(metric)&groups.ProtocolID.eq(protocol)&groups.ZT.eq(zt)&groups.Region.eq(region)&groups.Condition.eq(condition)].iloc[0]
                assert len(q)==g.NAnimals
                selected_groups.append(g.to_dict())
                if np.isfinite(g.Center):ax.scatter(x,g.Center,marker='D',color=COLORS[condition],s=27,zorder=4)
                if np.isfinite(g.CenterCI95Low):ax.plot([x,x],[g.CenterCI95Low,g.CenterCI95High],color=COLORS[condition],lw=1.7)
                count.append(len(q))
            ns.append('/'.join(map(str,count)))
        ax.set_xticks(range(6),[f'ZT{z}\n{r}' for z,r in CELLS],fontsize=8)
        for i,n in enumerate(ns):ax.text(i,.012,n,transform=ax.get_xaxis_transform(),ha='center',fontsize=7)
        if metric==EF:ax.set_yscale('log')
        ax.grid(axis='y',alpha=.16);ax.spines[['right','top']].set_visible(False)
    for ax in axes.flat[len(panels):]:ax.set_visible(False)
    pd.DataFrame(selected_groups).to_csv(out.path/'figure_data'/(name+'_frozen_group_statistics.csv'),index=False)
    out.save(fig,name,'Blue: Control; red: Pilocarpine. Each dot is one animal; diamonds/bars are frozen mean/pointwise 95% animal-bootstrap CI. Counts C/P.\nEF center is geometric (log display); other centers are arithmetic. '+domain_label(out.domain)+'. No new inference.')


def matched_recovery(out,contrasts):
    name='core_protocol_matched_recovery_effects';metrics=['T1e_Direct_s','T50_Direct_s','TauDecay_s','DecayTime_75_25_s']
    titles=['Direct t1/e','Direct T50','Fitted tau','Decay 75–25%']
    d=contrasts[contrasts.Metric.isin(metrics)&contrasts.ContrastType.eq('CONDITION')].copy()
    fig,axes=plt.subplots(1,4,figsize=(18,11.6),layout='constrained')
    fig.suptitle('Protocol-matched recovery: Pilocarpine − Control\n'+out.domain+'; exact ZT × region × protocol; no amplitude-support restriction',fontsize=14)
    proto_colors=dict(zip(PRIMARY,['#5865a3','#4b9668','#a16c32','#a63e55']))
    for ax,metric,title in zip(axes,metrics,titles):
        q=d[d.Metric.eq(metric)].copy();q['Order']=q.ZT.map({3:0,8:1,15:2})*8+q.Region.map({'DH':0,'VH':4})+q.ProtocolID.map(dict(zip(PRIMARY,range(4))))
        q=q.sort_values('Order');labels=[]
        for i,row in enumerate(q.to_dict('records')):
            good=np.isfinite(row['Estimate']);ci=np.isfinite(row['CI95Low'])
            if good:
                ax.plot([row['CI95Low'],row['CI95High']],[i,i],color=proto_colors[row['ProtocolID']],lw=1.2) if ci else None
                ax.scatter(row['Estimate'],i,color=proto_colors[row['ProtocolID']],marker='o' if ci else 'D',s=20)
            n=json.loads(row['CellN_JSON']);nc=next((v for k,v in n.items() if k.startswith('Control@')),0);ne=next((v for k,v in n.items() if k.startswith('Epileptic@')),0)
            labels.append(f"ZT{int(row['ZT'])} {row['Region']} {row['ProtocolID']}  {nc}/{ne}")
            item=dict(row,Value=row['Estimate'],AnimalID='',Condition='Pilocarpine-Control')
            out.record(name,metric,item,eligible=good,plotted=good,value=row['Estimate'],low=row['CI95Low'],high=row['CI95High'],
                       reason='' if good else row['Status'],uncertainty='POINTWISE_FROZEN_POPULATION_CI' if ci else 'POINT_ONLY_LOW_N',analysis='INDEPENDENT_ANIMAL_COHORT_CONTRAST')
        ax.set_yticks(range(len(labels)),labels,fontsize=6.4);ax.invert_yaxis();ax.axvline(0,color='#777777',lw=.8)
        ax.set_title(title+' (s)',fontsize=11);ax.set_xlabel('Mean difference (s)');ax.grid(axis='x',alpha=.15);ax.spines[['right','top']].set_visible(False)
    d.to_csv(out.path/'figure_data'/(name+'_exact_frozen_contrasts.csv'),index=False)
    out.save(fig,name,'Rows retain all four distinct protocols. C/P biological n shown in row labels. Positive effect: slower/longer recovery in Pilocarpine.\nBars: existing pointwise 95% animal-bootstrap CI; frozen raw/adjusted p-values and families remain in the exported table. No refitting or new tests.')


def variability(out,groups,technical):
    name='core_biological_and_technical_variability';metrics=['PeakAmplitude','RiseTime_25_75_s','DecayTime_75_25_s',EF]
    labels=['Peak (hKU)','Rise 25–75% (s)','Decay 75–25% (s)','EF (log scale for SD)']
    fig,axes=plt.subplots(4,3,figsize=(15.5,13),layout='constrained');fig.suptitle('Sustained 10 Hz × 30 s variability and repeatability | '+out.domain,fontsize=14)
    all_rows=[]
    for g in groups[groups.ProtocolID.eq('10Hz_30s')].to_dict('records'):
        q=technical[technical.ProtocolID.eq('10Hz_30s')&technical.Metric.eq(g['Metric'])&technical.ZT.eq(g['ZT'])&technical.Region.eq(g['Region'])&technical.Condition.eq(g['Condition'])].iloc[0]
        for field,label in [('BIO_SD','Between-animal SD'),('TECH_SD','Within-animal SD'),('ICC','ICC(1,1)')]:
            val=g['InferenceScaleSD'] if field=='BIO_SD' else q.WithinUnitSD if field=='TECH_SD' else q.ICC
            low=g['SD_CI95Low'] if field=='BIO_SD' and g['Metric']!=EF else q.ICC_CI95Low if field=='ICC' else np.nan
            high=g['SD_CI95High'] if field=='BIO_SD' and g['Metric']!=EF else q.ICC_CI95High if field=='ICC' else np.nan
            row=dict(g,AnimalID='',Metric=g['Metric']+'__'+field,Value=val)
            good=np.isfinite(val);scope=g['Metric'] in metrics
            rec=out.record(name,g['Metric']+'__'+field,row,eligible=good,scope=scope,plotted=scope and good,value=val,low=low,high=high,
              reason='' if scope and good else (q.ICCStatus if field=='ICC' else q.TechnicalStatus) if scope else 'NOT_SELECTED_FOR_THIS_FIGURE: focused variability metrics',
              uncertainty='DESCRIPTIVE_SD_OR_ICC; EXISTING_ANIMAL_BOOTSTRAP_CI_WHERE_DISPLAYED',analysis='STRATUM_VARIABILITY')
            rec.update(NAnimals=g['NAnimals'],NRepeatAnimals=q.NRepeatAnimals,NTechnicalTrials=q.NTrialsInRepeatability,TechnicalScale=q.TechnicalScale)
            all_rows.append(rec)
    for ir,(metric,label) in enumerate(zip(metrics,labels)):
        for ic,(field,title) in enumerate([('BIO_SD','Between-animal SD'),('TECH_SD','Technical within-animal SD'),('ICC','ICC(1,1)')]):
            ax=axes[ir,ic];d=pd.DataFrame(all_rows);d=d[d.Metric.eq(metric+'__'+field)]
            for i,(z,r) in enumerate(CELLS):
                for condition,dx in [('Control',-.15),('Epileptic',.15)]:
                    row=d[d.ZT.eq(z)&d.Region.eq(r)&d.Condition.eq(condition)].iloc[0]
                    if np.isfinite(row.Value):
                        ax.scatter(i+dx,row.Value,color=COLORS[condition],s=23)
                        if np.isfinite(row.CI95Low):ax.plot([i+dx,i+dx],[row.CI95Low,row.CI95High],color=COLORS[condition],lw=1)
            ax.set_title((label if out.domain=='HistoricalAppliedK' else label.replace('hKU','V'))+' | '+title,fontsize=9);ax.set_xticks(range(6),[f'ZT{z}\n{r}' for z,r in CELLS],fontsize=7)
            ax.axhline(0,color='#777777',lw=.5);ax.grid(axis='y',alpha=.14);ax.spines[['right','top']].set_visible(False)
    groups.to_csv(out.path/'figure_data/ALL_METRIC_BIOLOGICAL_DISTRIBUTIONS.csv',index=False)
    technical.to_csv(out.path/'figure_data/ALL_METRIC_TECHNICAL_REPEATABILITY.csv',index=False)
    out.save(fig,name,'Blue: Control; red: Pilocarpine. Animal n, repeated-animal n and technical-trial n are separate in complete point ledger.\nEF SD uses log EF for both biological and technical dispersion; its log-SD CI is not substituted from a raw-EF SD interval. Negative ICC retained; no reliability threshold or new inference.')


def score_scatter(out,sets,name,title):
    fig,axes=plt.subplots(2,2,figsize=(15.5,11.7))
    fig.subplots_adjust(left=.07,right=.98,top=.86,bottom=.15,hspace=.33,wspace=.24)
    axes=axes.ravel();fig.suptitle(title+'\n'+out.domain+'; exact healthy-reference matching and original support retained',fontsize=13,y=.995)
    for ax,(panel,d) in zip(axes,sets):
        counts=[]
        for i,(zt,region) in enumerate(CELLS):
            ns=[]
            for condition,dx in [('Control',-.16),('Epileptic',.16)]:
                q=d[d.ZT.eq(zt)&d.Region.eq(region)&d.Condition.eq(condition)]
                good=q[q.ScoreEligible]
                ns.append(len(good));positions=np.linspace(-.07,.07,max(len(good),1));j=0
                for row in q.to_dict('records'):
                    eligible=bool(row['ScoreEligible']) and np.isfinite(row['Value'])
                    state=interval_state(row['Value'],row['Low'],row['High'],row['ValidFraction'])
                    out.record(name,panel,row,eligible=eligible,plotted=eligible,value=row['Value'],low=row['Low'],high=row['High'],
                      reason='' if eligible else row['Reason'],uncertainty=state)
                    if not eligible:continue
                    x=i+dx+positions[j];j+=1;color=COLORS[condition]
                    marker='o' if state=='CONDITIONAL_SUPPORTED_REFITS' else '^' if state=='CONDITIONAL_LOW_VALID_REFIT' else 'D'
                    if np.isfinite(row['Low']) and np.isfinite(row['High']):
                        ax.plot([x,x],[row['Low'],row['High']],color=color,lw=.7,alpha=.38,
                                ls=':' if state=='CONDITIONAL_LOW_VALID_REFIT' else '-')
                    ax.scatter(x,row['Value'],color=color,marker=marker,s=27,
                               facecolors='none' if state.startswith('POINT_ONLY') else color,zorder=3)
            counts.append('/'.join(map(str,ns)))
        ax.axhline(0,color='#777777',lw=.7);ax.set_title(panel,fontsize=10)
        ax.set_xticks(range(6),[f'ZT{z}\n{r}' for z,r in CELLS],fontsize=8)
        for i,n in enumerate(counts):ax.text(i,.01,n,transform=ax.get_xaxis_transform(),ha='center',fontsize=8)
        ax.set_ylabel('Supported reference score (dimensionless)');ax.grid(axis='y',alpha=.15);ax.spines[['right','top']].set_visible(False)
    for ax in axes[len(sets):]:ax.set_visible(False)
    handles=[Line2D([],[],color=c,marker='o',ls='',label=DISPLAY[k]) for k,c in COLORS.items()]
    handles += [Line2D([],[],color='black',marker=m,ls=':' if m=='^' else '',markerfacecolor='none' if m=='D' else 'black',label=l)
                for m,l in [('o','Conditional reference CI'),('^','Low valid-refit fraction; conditional CI'),('D','Point only; insufficient uncertainty')]]
    fig.legend(handles=handles,loc='upper center',bbox_to_anchor=(.5,.95),ncol=3,fontsize=8)
    out.save(fig,name,'One point per supported animal-region; counts C/P. Whiskers propagate saved reference-refit uncertainty conditional on target measurements, not new population CIs.\nCircle: valid fraction≥0.8; triangle/dotted whisker: <0.8; hollow diamond: point only. Non-estimable slots and exact omission reasons remain in the complete ledger; no extrapolation.')


def reference_figures(out,r9,addendum):
    base=r9/'07_matched_reference/final'
    p=base/'protocol_resilience_residuals.csv';d=tag(out.read(p),p);d=d[d.Domain.eq(out.domain)]
    d['Metric']='AmplitudeConditionedRecoveryResidual';d['Units']='dimensionless';d['Value']=d.ResilienceResidual
    d['ScoreEligible']=d.PrimaryEligible;d['Low']=d.ReferenceUncertaintyCI95Low;d['High']=d.ReferenceUncertaintyCI95High
    d['ValidFraction']=d.BootstrapValidFraction;d['Reason']=d.ReferenceStatus
    score_scatter(out,[(p,d[d.ProtocolID.eq(p)]) for p in PRIMARY],
                  'supported_amplitude_conditioned_recovery','Amplitude-conditioned recovery: prediction − observed log(t1/e); positive = faster than reference')
    p=base/'animal_vulnerability_slopes.csv';v=tag(out.read(p),p);v=v[v.Domain.eq(out.domain)]
    v['Metric']='MixedProtocolVulnerabilitySlope';v['ProtocolID']='MIXED_PROTOCOL';v['Value']=v.VulnerabilitySlope
    v['ScoreEligible']=v.VulnerabilityStatus.eq('ESTIMATED');v['Low']=v.ReferenceUncertaintyCI95Low;v['High']=v.ReferenceUncertaintyCI95High
    v['ValidFraction']=v.BootstrapValidFraction;v['Reason']=v.VulnerabilityStatus
    sets=[('Mixed-protocol vulnerability (secondary)',v)]
    for fn,label in [('equal100_vulnerability','Equal100 vulnerability (three required)'),('train_extension_recovery_residual','Train-extension recovery residual difference')]:
        p=addendum/'reference'/(fn+'.csv');q=tag(out.read(p),p);q=q[q.Domain.eq(out.domain)]
        q['ProtocolID']='EQUAL100' if fn.startswith('equal') else 'TRAIN_EXTENSION_10HZ'
        q['ScoreEligible']=q.Eligible;q['Low']=q.ReferenceUncertaintyCI95Low;q['High']=q.ReferenceUncertaintyCI95High
        q['ValidFraction']=q.BootstrapValidFraction;q['Reason']=q.MissingReason;sets.append((label,q))
    score_scatter(out,sets,'supported_vulnerability_and_extension_reference','Actual supported vulnerability and matched-reference train-extension scores')
    p=base/'matched_reference_group_contrasts.csv';g=tag(out.read(p),p);g=g[g.Domain.eq(out.domain)]
    name='matched_reference_group_effects';fig,axes=plt.subplots(1,2,figsize=(16,9),layout='constrained')
    fig.suptitle('Supported healthy-reference group contrasts | '+out.domain+'\nConditional reference uncertainty; point-only results remain distinct',fontsize=14)
    for ax,metric in zip(axes,['PrimaryResilienceResidual','VulnerabilitySlope']):
        q=g[g.Metric.eq(metric)].copy();labels=[]
        for i,row in enumerate(q.to_dict('records')):
            val=row['Difference'];lo=row['CI95Low'];hi=row['CI95High'];fraction=row['BootstrapValidDraws']/row['BootstrapRequestedDraws']
            state=interval_state(val,lo,hi,fraction);good=np.isfinite(val)
            item=dict(row,Value=val,Metric=metric,ProtocolID='10Hz_30s' if metric=='PrimaryResilienceResidual' else 'MIXED_PROTOCOL',
                      Condition=row['Contrast'],Region='REGIONAL_CONTRAST',Units='dimensionless',AnimalID='')
            out.record(name,metric,item,eligible=good,plotted=good,value=val,low=lo,high=hi,
                       reason='' if good else row['InferenceStatus'],uncertainty=state,analysis='ANIMAL_COHORT_OR_PAIRED_REGION_REFERENCE_CONTRAST')
            if good:
                if np.isfinite(lo):ax.plot([lo,hi],[i,i],color='#666666',lw=1.3,ls=':' if fraction<.8 else '-')
                ax.scatter(val,i,marker='o' if state=='CONDITIONAL_SUPPORTED_REFITS' else '^' if state=='CONDITIONAL_LOW_VALID_REFIT' else 'D',
                           facecolors='none' if state.startswith('POINT_ONLY') else '#333333',edgecolors='#333333',s=28)
            labels.append(f"ZT{int(row['ZT'])} {row['Contrast']} C{row['N_Control']}/P{row['N_Epileptic']}")
        ax.set_yticks(range(len(labels)),labels,fontsize=7);ax.invert_yaxis();ax.axvline(0,color='#777777',lw=.7)
        ax.set_title(metric,fontsize=11);ax.set_xlabel('Frozen group contrast');ax.grid(axis='x',alpha=.15);ax.spines[['right','top']].set_visible(False)
    g.to_csv(out.path/'figure_data/matched_reference_group_contrasts_frozen.csv',index=False)
    out.save(fig,name,'Circle: conditional target-and-reference bootstrap CI; triangle/dotted CI: valid refit fraction<0.8; hollow diamond: point only (n<2 or interval unavailable).\nExact self-exclusion and load support retained. These are not unconditional population intervals. No reference p-values, extrapolated predictions or new scores are added.')
    return d,v


def mixed_challenge(out,r9):
    db=r9/'05_corrected_database';p=db/'challenge_metric_long.csv';v=tag(out.read(p),p);v=v[v.Domain.eq(out.domain)]
    p=db/'challenge_inference/group_summaries.csv';g=tag(out.read(p),p);g=g[g.Domain.eq(out.domain)]
    specs=[('Robustness_SignedSlope','Signed EF–response amplitude slope'),('Robustness_RobustnessAbsSlope','Absolute EF–response sensitivity'),
           ('ClearanceAmplitude_SignedSlope','Clearance 75–25 vs amplitude'),('ClearanceRise_SignedSlope','Clearance vs accumulation 25–75'),
           ('WallraffRecoveryAmplitude_SignedSlope','Direct t1/e vs amplitude'),('BuskilaClearanceAmplitude_90_10_SignedSlope','Clearance 90–10 vs amplitude'),
           ('AccumulationClearance_10_90_SignedSlope','Clearance vs accumulation 10–90'),('Robustness_LogEF_SD_AcrossProtocols','SD(log EF) across protocols')]
    name='frozen_mixed_protocol_challenge_secondary';fig,axes=plt.subplots(2,4,figsize=(17.4,10),layout='constrained')
    fig.suptitle('Secondary mixed-protocol response-amplitude associations\n'+domain_label(out.domain),fontsize=14)
    for ax,(metric,label) in zip(axes.flat,specs):
        q=v[v.Metric.eq(metric)];ns=[]
        for row in q.to_dict('records'):
            good=bool(row['Eligible']) and np.isfinite(row['Value'])
            out.record(name,metric,row,eligible=good,plotted=good,value=row['Value'],reason='' if good else row['MissingReason'],
                       uncertainty='INDIVIDUAL_ANIMAL_FIT; CONDITIONAL_PROTOCOL_FIT_UNCERTAINTY_SEPARATE')
        for i,(z,r) in enumerate(CELLS):
            nn=[]
            for c,dx in [('Control',-.15),('Epileptic',.15)]:
                d=q[q.ZT.eq(z)&q.Region.eq(r)&q.Condition.eq(c)&q.Eligible];x=i+dx
                ax.scatter(x+np.linspace(-.04,.04,len(d)),d.Value,color=COLORS[c],s=13,alpha=.6)
                stat=g[g.Metric.eq(metric)&g.ZT.eq(z)&g.Region.eq(r)&g.Condition.eq(c)].iloc[0]
                assert stat.NAnimals==len(d)
                if np.isfinite(stat.Center):ax.scatter(x,stat.Center,color=COLORS[c],marker='D',s=26)
                if np.isfinite(stat.CenterCI95Low):ax.plot([x,x],[stat.CenterCI95Low,stat.CenterCI95High],color=COLORS[c],lw=1.6)
                nn.append(len(d))
            ns.append('/'.join(map(str,nn)))
        ax.set_title(label,fontsize=9);ax.set_xticks(range(6),[f'ZT{z}\n{r}' for z,r in CELLS],fontsize=7)
        for i,n in enumerate(ns):ax.text(i,.012,n,transform=ax.get_xaxis_transform(),ha='center',fontsize=7)
        ax.axhline(0,color='#777777',lw=.5);ax.grid(axis='y',alpha=.15);ax.spines[['right','top']].set_visible(False)
    g.to_csv(out.path/'figure_data/frozen_mixed_challenge_group_statistics.csv',index=False)
    out.save(fig,name,'Blue: Control; red: Pilocarpine; one fit per animal-region, actual C/P n. Diamonds/bars: frozen mean/pointwise 95% animal-bootstrap CI.\nMIXED_PROTOCOL_RESPONSE_AMPLITUDE_ASSOCIATION uses 3/4 protocols including sustained300 pulses where eligible; it is not equal-input frequency sensitivity. Signed slope and absolute sensitivity are distinct.')


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--r9',type=Path,required=True)
    p.add_argument('--addendum',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--domain',choices=['HistoricalAppliedK','VoltagePXP'],default=DOMAIN);a=p.parse_args()
    out=Output(a.output,a.domain);db=a.r9/'05_corrected_database'
    path=db/'animal_protocol_metrics.csv';values=tag(out.read(path),path);values=values[values.Domain.eq(a.domain)].copy()
    path=db/'protocol_inference/group_summaries.csv';groups=tag(out.read(path),path);groups=groups[groups.Domain.eq(a.domain)].copy()
    path=db/'trial_features.csv';sources=out.read(path)
    for key,q in sources.groupby(['AnimalID','Region']):
        out.source_exists[key]=any(Path(str(s)).exists() for s in q.PXPFile.dropna().unique())
    for i,panels in enumerate(PANELS):group_figure(out,values,groups,panels,'core_sustained_metrics_'+str(i+1),
       ['Accumulation, clearance and kinetic balance','Recovery, exposure and undershoot','Additional kinetic and balance components'][i])
    assert {m for panel in PANELS for m,_ in panel}==set(values.Metric)
    path=db/'protocol_inference/contrasts.csv';contrasts=tag(out.read(path),path);contrasts=contrasts[contrasts.Domain.eq(a.domain)]
    matched_recovery(out,contrasts)
    path=db/'protocol_inference/technical_repeatability.csv';technical=tag(out.read(path),path);technical=technical[technical.Domain.eq(a.domain)]
    variability(out,groups,technical)
    mixed_challenge(out,a.r9)
    reference_figures(out,a.r9,a.addendum)
    out.finish()
    status={'Domain':a.domain,'FigurePairs':len(out.figures)//2,'LedgerRows':len(out.ledger),
            'ScalarMetricsCovered':23,'Inputs':len(out.inputs),'NewScientificAnalysis':False,
            'RawRecordingRead':False,'PhysicalCertification':False}
    (out.path/'STATUS.json').write_text(json.dumps(status,indent=2)+'\n');print(json.dumps(status,indent=2))


if __name__=='__main__':main()
