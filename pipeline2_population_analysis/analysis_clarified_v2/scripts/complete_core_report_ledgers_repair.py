#!/usr/bin/env python3
"""Complete report-only overlay/uncertainty/root-cause ledgers; no inference."""
from __future__ import annotations
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

from plot_historical_core_report_repair import PANELS, omission_category


def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def root_category(status_counts):
    text=';'.join(str(k) for k,v in status_counts.items() if v)
    if 'OUTSIDE' in text or 'OUT_OF_SUPPORT' in text:return 'REFERENCE_LOAD_OUT_OF_SUPPORT'
    if 'FEWER_THAN_3' in text or 'ALL_THREE' in text:return 'INSUFFICIENT_VALID_PROTOCOLS'
    if any(x in text for x in ('SOURCE','TRANSFORMATION','REPLAY','SMOOTH')):return 'SOURCE_STATE_UNRESOLVED'
    return 'METRIC_QC_FAILED'


def source_context(residuals,vulnerability,row):
    q=residuals[residuals.Domain.eq(row.Domain)&residuals.ZT.eq(row.ZT)].copy()
    if row.Metric=='PrimaryResilienceResidual':q=q[q.ProtocolID.eq('10Hz_30s')]
    contrast=str(row.Condition)
    if contrast.endswith('_DH'):q=q[q.Region.eq('DH')]
    elif contrast.endswith('_VH'):q=q[q.Region.eq('VH')]
    elif contrast=='VH-DH_Control':q=q[q.Condition.eq('Control')]
    elif contrast=='VH-DH_Epileptic':q=q[q.Condition.eq('Epileptic')]
    counts={}
    for (c,r,s),g in q.groupby(['Condition','Region','ReferenceStatus']):counts[f'{c}|{r}|{s}']=len(g)
    if row.Metric=='VulnerabilitySlope':
        v=vulnerability[vulnerability.Domain.eq(row.Domain)&vulnerability.ZT.eq(row.ZT)]
        if contrast.endswith('_DH'):v=v[v.Region.eq('DH')]
        elif contrast.endswith('_VH'):v=v[v.Region.eq('VH')]
        elif contrast=='VH-DH_Control':v=v[v.Condition.eq('Control')]
        elif contrast=='VH-DH_Epileptic':v=v[v.Condition.eq('Epileptic')]
        for (c,r,s),g in v.groupby(['Condition','Region','VulnerabilityStatus']):counts[f'{c}|{r}|Vulnerability:{s}']=len(g)
    return counts


def group_overlays(core,domain):
    rows=[]
    figures=[('core_sustained_metrics_'+str(i+1),[m for m,_ in p],
              core/'figure_data'/('core_sustained_metrics_'+str(i+1)+'_frozen_group_statistics.csv')) for i,p in enumerate(PANELS)]
    figures.append(('frozen_mixed_protocol_challenge_secondary',None,core/'figure_data/frozen_mixed_challenge_group_statistics.csv'))
    for fig,metrics,path in figures:
        d=pd.read_csv(path);d=d[d.Domain.eq(domain)]
        if metrics is not None:d=d[d.Metric.isin(metrics)&d.ProtocolID.eq('10Hz_30s')]
        for r in d.to_dict('records'):
            finite=np.isfinite(r['Center']);ci=finite and np.isfinite(r['CenterCI95Low']) and np.isfinite(r['CenterCI95High'])
            rows.append({k:r[k] for k in ['Domain','Condition','ZT','Region','ProtocolID','Metric','Units']}|dict(
             FigureID=fig,PanelID=r['Metric'],AnimalID='__GROUP__',AnalysisUnit='GROUP_SUMMARY_OVERLAY',
             SourceExists=True,SourceExistenceScope='Verified frozen group-summary export; recording paths are covered by animal-point ledger',
             MeasurementEligible=finite,ProcessedWaveformOrExportExists=True,ScalarRecordExists=True,ValueAvailable=finite,
             ExportType='FROZEN_SCALAR_OR_SCORE',Plotted=finite,ExpectedInFigure=True,
             OmissionCategory='' if finite else 'METRIC_QC_FAILED',ExactReason='' if finite else 'NO_VALID_ANIMALS_IN_FROZEN_GROUP_SUMMARY',
             Value=r['Center'],CI95Low=r['CenterCI95Low'],CI95High=r['CenterCI95High'],CIPlotted=ci,
             IntervalOmissionCategory='' if ci else 'INSUFFICIENT_REFERENCE_UNCERTAINTY',
             IntervalOmissionReason='' if ci else 'N_LT_2_OR_FROZEN_CENTER_CI_UNAVAILABLE; NO_INTERVAL_FABRICATED',
             NAnimals=r['NAnimals'],NTechnicalTrials=r['NTechnicalTrials'],AnimalsUsed=r.get('AnimalsUsed',''),
             CenterEstimator=r['CenterEstimator'],UncertaintyStatus='FROZEN_POINTWISE_ANIMAL_MEAN_CI' if ci else 'POINT_ONLY_NO_POPULATION_CI',
             InputTable=r.get('_InputTable',str(path.resolve())),InputSHA256=r.get('_InputSHA256',sha(path)),
             GroupExportFile=str(path.resolve()),GroupExportSHA256=sha(path)))
    d=pd.DataFrame(rows);assert len(d)==372 and d.Domain.eq(domain).all()
    return d


def run(r9,core,output):
    output.mkdir(parents=True,exist_ok=False)
    ledger_path=core/'FIGURE_TO_DATA_COMPLETENESS_LEDGER.csv';d=pd.read_csv(ledger_path,low_memory=False)
    domains=d.Domain.unique();assert len(domains)==1;domain=domains[0]
    refpath=r9/'07_matched_reference/final/protocol_resilience_residuals.csv'
    vulpath=r9/'07_matched_reference/final/animal_vulnerability_slopes.csv'
    ref=pd.read_csv(refpath);vul=pd.read_csv(vulpath)
    d['OriginalExportFlag']=d.ProcessedWaveformOrExportExists
    d['ScalarRecordExists']=True;d['ProcessedWaveformOrExportExists']=True;d['ValueAvailable']=np.isfinite(d.Value)
    d['CIPlotted']=d.Plotted&np.isfinite(d.CI95Low)&np.isfinite(d.CI95High)
    d['IntervalOmissionCategory']='';d['IntervalOmissionReason']='';d['ReferenceRootCausesJSON']=''
    d['BootstrapValidFraction']=np.nan
    group=d.FigureID.eq('matched_reference_group_effects')
    frozen_groups=pd.read_csv(r9/'07_matched_reference/final/matched_reference_group_contrasts.csv')
    for idx,row in d[group].iterrows():
        counts=source_context(ref,vul,row);d.loc[idx,'ReferenceRootCausesJSON']=json.dumps(counts,sort_keys=True)
        source=frozen_groups[frozen_groups.Domain.eq(row.Domain)&frozen_groups.ZT.eq(row.ZT)&frozen_groups.Metric.eq(row.Metric)&frozen_groups.Contrast.eq(row.Condition)].iloc[0]
        fraction=source.BootstrapValidDraws/source.BootstrapRequestedDraws
        d.loc[idx,'BootstrapValidFraction']=fraction
        d.loc[idx,'N_Control']=source.N_Control;d.loc[idx,'N_Pilocarpine']=source.N_Epileptic
        d.loc[idx,'NPairedControl']=source.NPairedControl;d.loc[idx,'NPairedPilocarpine']=source.NPairedEpileptic
        if not row.Plotted:
            d.loc[idx,'OmissionCategory']=root_category(counts)
            d.loc[idx,'ExactReason']=str(source.InferenceStatus)+'; COMPONENT_REFERENCE_ROOT_CAUSES='+json.dumps(counts,sort_keys=True)
        elif not d.loc[idx,'CIPlotted']:
            d.loc[idx,'IntervalOmissionCategory']='INSUFFICIENT_REFERENCE_UNCERTAINTY'
            d.loc[idx,'IntervalOmissionReason']=source.InferenceStatus
    # Individual reference rows retain actual per-target successful-refit
    # fractions and separate point-versus-interval availability.
    reference=d.FigureID.isin(['supported_amplitude_conditioned_recovery','supported_vulnerability_and_extension_reference'])
    for idx,row in d[reference].iterrows():
        if row.Plotted and not row.CIPlotted:
            d.loc[idx,'IntervalOmissionCategory']='INSUFFICIENT_REFERENCE_UNCERTAINTY'
            d.loc[idx,'IntervalOmissionReason']='POINT_ESTIMATE_SUPPORTED; FROZEN_REFERENCE_INTERVAL_UNAVAILABLE'
    overlays=group_overlays(core,domain)
    overlays.to_csv(output/'GROUP_OVERLAY_LEDGER.csv',index=False)
    d.to_csv(output/'FIGURE_DATA_LEDGER_COMPLETED.csv',index=False)
    pairs=pd.read_csv(core/'FIGURE_PAIR_MANIFEST.csv');pairs['Ledger']=str((output/'FIGURE_DATA_LEDGER_COMPLETED.csv').resolve())
    pairs['OverlayLedger']=str((output/'GROUP_OVERLAY_LEDGER.csv').resolve());pairs.to_csv(output/'FIGURE_PAIR_MANIFEST_COMPLETED.csv',index=False)
    allowed={'CACHE_OR_EXPORT_MISSING','NOT_SELECTED_FOR_THIS_FIGURE','SOURCE_STATE_UNRESOLVED','METRIC_QC_FAILED',
             'UNDERSHOOT_NOT_DETECTED','REFERENCE_LOAD_OUT_OF_SUPPORT','INSUFFICIENT_VALID_PROTOCOLS','INSUFFICIENT_REFERENCE_UNCERTAINTY'}
    assert d.loc[~d.Plotted,'OmissionCategory'].isin(allowed).all()
    assert d.loc[~d.Plotted,'ExactReason'].notna().all()
    assert not (d.Plotted&~d.ValueAvailable).any()
    assert not (d.ExpectedInFigure&d.MeasurementEligible&d.ValueAvailable&~d.Plotted).any()
    assert d.loc[d.ExpectedInFigure&d.FigureID.str.startswith('core_sustained_metrics'),'Metric'].nunique()==23
    status={'Domain':domain,'CompletedLedgerRows':len(d),'GroupOverlayRows':len(overlays),
            'DisplayedAnimalOrStatisticPoints':int(d.Plotted.sum()),'DisplayedGroupOverlays':int(overlays.Plotted.sum()),
            'ExpectedCoreMetricSlots':int((d.ExpectedInFigure&d.FigureID.str.startswith('core_sustained_metrics')).sum()),
            'MissingSelectedCategories':d.loc[d.ExpectedInFigure&~d.Plotted,'OmissionCategory'].value_counts().to_dict(),
            'NoNewScientificAnalysis':True,'Pass':True}
    (output/'STATUS.json').write_text(json.dumps(status,indent=2)+'\n')
    pd.DataFrame([{'Path':str(p.resolve()),'SHA256':sha(p)} for p in [ledger_path,refpath,vulpath,Path(__file__)]]).to_csv(output/'INPUT_SHA256.csv',index=False)
    print(json.dumps(status,indent=2))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--r9',type=Path,required=True);p.add_argument('--core',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);a=p.parse_args();run(a.r9,a.core,a.output)
