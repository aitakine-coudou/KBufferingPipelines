#!/usr/bin/env python3
"""Join animal, trial, group and diagnostic figure provenance without inference."""
from pathlib import Path
import argparse,hashlib,json
import numpy as np
import pandas as pd

def read(p):return pd.read_csv(p,low_memory=False)
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def protocol_overlays(run):
    out=[];base=run/'protocol_results';data=base/'input_data'
    specs=[('equal100_temporal_patterns','r9groups',['EF_AccumulationOverClearance'],['2.5Hz_40s','5Hz_20s','10Hz_10s']),
      ('equal100_challenge','equalgroups',None,None),('train_extension','traingroups',None,None),('mixed_equal100_difference','deltagroups',None,None)]
    points=read(base/'FIGURE_DATA_LEDGER.csv')
    for figure,filename,metrics,protocols in specs:
        path=data/(filename+'.csv');g=read(path);hashval=sha(path)
        for domain in ['HistoricalAppliedK','VoltagePXP']:
            fid=figure+'_'+domain;q=g[g.Domain.eq(domain)]
            selected=points[points.FigureID.eq(fid)&points.ExpectedInFigure]
            q=q[q.Metric.isin(metrics if metrics else selected.Metric.unique())]
            if protocols:q=q[q.ProtocolID.isin(protocols)]
            for r in q.to_dict('records'):
                available=bool(np.isfinite(r['Center']));ci=bool(np.isfinite(r['CenterCI95Low']) and np.isfinite(r['CenterCI95High']))
                p=selected[selected.Condition.eq(r['Condition'])&selected.ZT.eq(r['ZT'])&selected.Region.eq(r['Region'])&selected.Metric.eq(r['Metric'])&selected.ProtocolID.eq(r['ProtocolID'])]
                assert int(r['NAnimals'])==int(p.Plotted.sum()),'Frozen group n disagrees with displayed animal points'
                out.append(dict(FigureID=fid,PanelID=f"{r['Metric']}__ZT{r['ZT']}__{r['Region']}",Domain=domain,Condition=r['Condition'],ZT=r['ZT'],AnimalID='__GROUP__',Region=r['Region'],ProtocolID=r['ProtocolID'],Metric=r['Metric'],Units=r['Units'],
                  AnalysisUnit='GROUP_SUMMARY_OVERLAY',SourceExists=bool(p.SourceExists.any()),SourceExistenceScope='ANY_ACTUAL_SOURCE_FILE_IN_CONTRIBUTING_DESIGN_CELL',
                  MeasurementEligible=available,ProcessedWaveformOrExportExists=True,ScalarRecordExists=True,ValueAvailable=available,ExportType='FROZEN_SCALAR_OR_SCORE',
                  ExpectedInFigure=True,Plotted=available,OmissionCategory='' if available else 'INSUFFICIENT_VALID_PROTOCOLS',ExactReason='' if available else 'No eligible frozen animal estimate in displayed cell',
                  Value=r['Center'],CI95Low=r['CenterCI95Low'],CI95High=r['CenterCI95High'],CIPlotted=available and ci,
                  IntervalOmissionCategory='' if ci else 'INSUFFICIENT_REFERENCE_UNCERTAINTY',IntervalOmissionReason='' if ci else 'Frozen population center interval not estimable',
                  NAnimals=r['NAnimals'],NTechnicalTrials=r['NTechnicalTrials'],AnimalsUsed=r['AnimalsUsed'],CenterEstimator=r['CenterEstimator'],
                  InputTable=str(path.resolve()),InputSHA256=hashval,UncertaintyStatus='FROZEN_POINTWISE_ANIMAL_CI',PhysicalAdmission=False))
    return pd.DataFrame(out)

def main():
    p=argparse.ArgumentParser();p.add_argument('--run',type=Path,required=True);a=p.parse_args();run=a.run;report=run/'report'
    files=[run/'protocol_results/FIGURE_DATA_LEDGER.csv',run/'waveform_figures/FIGURE_DATA_LEDGER.csv',run/'waveform_figures/WAVEFORM_TRIAL_LEDGER.csv',run/'qc_gaps/processed_qc_v2/QC_FIGURE_TO_DATA_LEDGER.csv']
    for branch in ['layout_v2','voltage']:
        files += [run/'core_results'/branch/'ledger_completion'/name for name in ['FIGURE_DATA_LEDGER_COMPLETED.csv','GROUP_OVERLAY_LEDGER.csv']]
    frames=[read(path).assign(LedgerOrigin=str(path.resolve())) for path in files]
    overlays=protocol_overlays(run);overlays.to_csv(report/'PROTOCOL_GROUP_OVERLAY_LEDGER.csv',index=False);frames.append(overlays.assign(LedgerOrigin='PROTOCOL_GROUP_OVERLAY_LEDGER.csv'))
    counts=read(run/'waveform_figures/WAVEFORM_PANEL_ACTUAL_N.csv');path=run/'waveform_figures/WAVEFORM_GROUP_CENTERS.csv'
    wgroups=[]
    for r in counts.to_dict('records'):
        have=r['NWaveformAnimals']>0
        wgroups.append(dict(FigureID='processed_tableau_'+r['Domain'],PanelID=f"{r['Condition']}__ZT{r['ZT']}",Domain=r['Domain'],Condition=r['Condition'],ZT=r['ZT'],AnimalID='__GROUP__',Region=r['Region'],ProtocolID='10Hz_30s',Metric='GROUP_MEAN_PROCESSED_RESPONSE',Units=r['Units'],
          SourceExists=True,MeasurementEligible=bool(r['FrozenPeakEligibleAnimals']>0),ProcessedWaveformOrExportExists=have,ValueAvailable=have,ScalarRecordExists=False,ExportType='ACTUAL_GROUP_MEAN_PROCESSED_WAVEFORM',
          ExpectedInFigure=True,Plotted=have,OmissionCategory='' if have else 'CACHE_OR_EXPORT_MISSING',ExactReason='' if have else 'No processed group vector available',AnalysisUnit='GROUP_TRAJECTORY_OVERLAY',
          NAnimals=r['NWaveformAnimals'],NTrials=r['NWaveformTrials'],AnimalsUsed=r['AnimalIDs'],CenterEstimator='ARITHMETIC_TECHNICAL_MEAN_THEN_EQUAL_ANIMAL_MEAN',InputTable=str(path.resolve()),InputSHA256=sha(path),PhysicalAdmission=False))
    frames.append(pd.DataFrame(wgroups).assign(LedgerOrigin='WAVEFORM_GROUP_CENTERS.csv'))
    ledger=pd.concat(frames,ignore_index=True,sort=False)
    waveform_rows=ledger.ExportType.fillna('').str.contains('WAVEFORM')
    ledger.loc[waveform_rows,'ValueAvailable']=ledger.loc[waveform_rows,'ProcessedWaveformOrExportExists'].astype(bool)
    qc=ledger.PlotRole.fillna('').str.contains('DIAGNOSTIC') if 'PlotRole' in ledger else pd.Series(False,index=ledger.index)
    qcpath=run/'qc_gaps/processed_qc_v2/QC_THRESHOLD_WINDOW_AND_PROVENANCE.csv'
    if not qcpath.exists():qcpath=run/'qc_gaps/processed_qc/QC_THRESHOLD_WINDOW_AND_PROVENANCE.csv'
    ledger.loc[qc,'InputTable']=str(qcpath.resolve());ledger.loc[qc,'InputSHA256']=sha(qcpath)
    # Explicit NA scalar rows are exported records, not absent cache files.
    scalars=ledger.ExportType.eq('FROZEN_SCALAR_OR_SCORE')
    ledger.loc[scalars,'OriginalExportFlag']=ledger.loc[scalars,'ProcessedWaveformOrExportExists']
    ledger.loc[scalars,'ScalarRecordExists']=True
    ledger.loc[scalars,'ProcessedWaveformOrExportExists']=True
    ledger.loc[scalars,'ValueAvailable']=np.isfinite(pd.to_numeric(ledger.loc[scalars,'Value'],errors='coerce'))
    ledger['ScientificPrimaryContribution']=ledger.Plotted & ~ledger.get('PlotRole',pd.Series('',index=ledger.index)).fillna('').str.contains('DIAGNOSTIC')
    index=read(report/'FINAL_FIGURE_INDEX.csv')
    maps=index[['FigureID','Domain','Report','ReportFigureNumber']].drop_duplicates()
    assert not maps.duplicated(['FigureID','Domain']).any()
    ledger=ledger.merge(maps,on=['FigureID','Domain'],how='left',validate='many_to_one')
    assert ledger.Report.notna().all(),'Ledger references a non-delivered candidate figure'
    ledger.to_csv(report/'FIGURE_TO_DATA_COMPLETENESS_LEDGER.csv',index=False)
    omission=ledger[ledger.ExpectedInFigure & ~ledger.Plotted]
    omission.to_csv(report/'EXPECTED_BUT_NOT_PLOTTED.csv',index=False)
    ledger.groupby(['Report','ReportFigureNumber','FigureID','Domain'],dropna=False).agg(ExpectedItems=('ExpectedInFigure','sum'),PlottedItems=('Plotted','sum'),LedgerRows=('FigureID','size')).reset_index().to_csv(report/'FIGURE_COMPLETENESS_COUNTS.csv',index=False)
    interval=ledger[ledger.get('IntervalOmissionCategory',pd.Series('',index=ledger.index)).notna() & ledger.get('IntervalOmissionCategory',pd.Series('',index=ledger.index)).ne('')]
    interval.to_csv(report/'INTERVAL_OMISSIONS_POINT_AVAILABILITY_PRESERVED.csv',index=False)
    pd.DataFrame([dict(Path=str(path.resolve()),SHA256=sha(path)) for path in files]).to_csv(report/'LEDGER_INPUT_SHA256.csv',index=False)
    status=dict(Rows=len(ledger),Figures=len(maps),ExpectedItems=int(ledger.ExpectedInFigure.sum()),PlottedItems=int(ledger.Plotted.sum()),
      ExpectedOmissionCategories=omission.OmissionCategory.value_counts(dropna=False).to_dict(),IntervalOmissions=len(interval),
      ExportDefinition='Row/file exists for scalar exports including explicit NA; finite ValueAvailable separate. Full-rate vector export required for waveform rows.',
      GroupRowsAreNotBiologicalReplicates=True,NewScientificInference=False)
    (report/'COMPLETENESS_STATUS.json').write_text(json.dumps(status,indent=2));print(json.dumps(status,indent=2))
if __name__=='__main__':main()
