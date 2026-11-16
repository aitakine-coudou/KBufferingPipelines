#!/usr/bin/env python3
"""Revalidate captured frozen QC states and render exact rule illustrations.

Reads the preserved eight-trial exports only; no waveform feature rerun. The
helper's optional-text serialization handling is distinct from required flags.
"""
import argparse,hashlib,json,shutil
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from kbuffer_full.processed_waveform_report_repair import compare_features,array_sha

CASES=[('250327','VH','5Hz_20s'),('250211','VH','2.5Hz_40s'),('250402','VH','2.5Hz_40s'),('250127','DH','10Hz_10s')]
CAPTIONS={
'250327':'Processed traces dip below25%, but full-window isotonic decay envelopes do not.\nThe accepted landmark rule uses the envelopes; no crossing is fabricated.',
'250211':'Both SNR values are below5; a finite repeat2EF does not establish usability.\nSNR is peak / filtered baseline MAD (legacy field name RawSNR).',
'250402':'The full-window envelope lacks25% in both repeats and75% in repeat1.\nA later rise in the processed trace affects isotonic pooling; tau does not replace crossings.',
'250127':'Peak repeat1 and EF repeat2 have disjoint eligibility.\nRepeat2 amplitude is diagnostic only; no peak/EF cross-repeat joining.',
}


def ser(v):
    if isinstance(v,np.generic):return v.item()
    raise TypeError(type(v).__name__)


def compare_captured_metadata(actual, frozen, domain):
    # CSV serialization loses empty optional note text. Normalize this ONE
    # note field only, retaining the original value in the audit. Required
    # Booleans and every numerical/missing measurement are untouched.
    expected=dict(frozen)
    normalize=(actual.get('AutomatedQCFlags',None)=='' and
               pd.isna(expected.get('AutomatedQCFlags',np.nan)))
    if normalize:expected['AutomatedQCFlags']=''
    reg=compare_features(actual,expected,domain)
    reg['OptionalTextCSVNormalization']=False
    if normalize:
        ix=reg.Feature.eq('AutomatedQCFlags')
        reg.loc[ix,'OptionalTextCSVNormalization']=True
        reg.loc[ix,'FrozenValue']=frozen.get('AutomatedQCFlags',np.nan)
        reg.loc[ix,'ComparisonType']='OPTIONAL_NOTE_CSV_EMPTY_EQUIVALENCE'
    return reg


def draw(ax,row,arr,q):
    onset=float(row['StimOnset_s']);duration=float(row['StimOffset_s']-onset)
    ax.axvspan(-20,-1,color='#dddddd',alpha=.7,label='baseline window')
    ax.axvspan(0,duration,color='#f3cf73',alpha=.5,label='stimulation')
    ax.plot(arr['time']-onset,arr['processed_response'],color='#234d71',lw=.85,label='exact processed trace')
    ax.plot(arr['decay_time']-onset,arr['decay_envelope'],color='#b33c38',lw=1.3,ls='--',label='full-window isotonic envelope')
    ax.hlines([.25*q['PeakAmplitude_hKU'],.75*q['PeakAmplitude_hKU']],q['DecayWindowStart_s']-onset,q['DecayWindowEnd_s']-onset,
        colors=['#843e9f','#4e9658'],linestyles=':',linewidths=1.1,label='25% /75% peak thresholds')
    if row['DateCode']=='250211':ax.axhline(q['FiveSigmaThreshold_hKU'],color='#ca51a4',ls='-.',lw=1,label='5×filtered-baseline MAD')
    for col,marker in [('DecayHighTime_25_75_s','o'),('DecayLowTime_25_75_s','s')]:
        if np.isfinite(row[col]):ax.plot(float(row[col])-onset,(.75 if 'High' in col else .25)*q['PeakAmplitude_hKU'],marker,color='#333333',ms=4)
    ax.axhline(0,color='black',lw=.5,alpha=.5);ax.axvline(q['DecayWindowEnd_s']-onset,color='#666666',lw=.6)
    ax.set_xlim(-20,float(row['TraceEnd_s'])-onset)
    ax.set_title(f"{row['DateCode']} {row['Region']} {row['ProtocolID'].replace('_',' ')} — repeat{row['Repeat']}",fontsize=10,loc='left')
    status=f"peak {'eligible' if q['PeakEligible'] else 'EXCLUDED'}; EF {'eligible' if q['EFEligible'] else 'EXCLUDED'}"
    text=f"peak={q['PeakAmplitude_hKU']:.5g}; SNR={q['SNRField']:.4g} (requires≥5)\n{status}"
    if row['DateCode']=='250127' and row['Repeat']==2:text+='\nUnresolved prefactor: amplitude not admitted'
    ax.text(.98,.96,text,transform=ax.transAxes,ha='right',va='top',fontsize=8,
       bbox=dict(facecolor='white',edgecolor='#bbbbbb',alpha=.94,pad=3))
    ax.set_ylabel('Processed historical signal (hKU)',fontsize=9);ax.set_xlabel('Time from stimulation onset (s)',fontsize=9)
    ax.tick_params(labelsize=8);ax.spines[['top','right']].set_visible(False)


def main():
    par=argparse.ArgumentParser(description=__doc__);par.add_argument('--captured',type=Path,required=True)
    par.add_argument('--output',type=Path,required=True);a=par.parse_args();a.output.mkdir(exist_ok=False)
    table=pd.read_csv(a.captured/'QC_THRESHOLD_WINDOW_AND_PROVENANCE.csv',dtype={'DateCode':str})
    rows=[];regress=[];records={};inputs=[];plotledger=[]
    for q in table.to_dict('records'):
        key=q['TrialKey'];zpath=a.captured/(key+'.npz');jpath=a.captured/(key+'_lineage.json')
        lineage=json.loads(jpath.read_text());row=lineage['FrozenFeatureRow']
        assert hashlib.sha256(Path(lineage['FrozenFeatureFile']).read_bytes()).hexdigest()==lineage['FrozenFeatureFileSHA256']
        with np.load(zpath,allow_pickle=False) as z:arr={k:z[k] for k in z.files}
        assert array_sha(arr['accepted_input_signal'])==row['SourceWaveSHA256']
        actual=lineage['RecomputedProducerFeatures'];reg=compare_captured_metadata(actual,row,row['Domain'])
        reg['TrialKey']=key;regress.append(reg)
        q.update(StrictFeatureAgreement=bool(reg.StrictAgreement.all()),ExistingContractFeatureAgreement=bool(reg.ExistingContractAgreement.all()),
                 NFeatureAssertions=len(reg),NStrictFailures=int((~reg.StrictAgreement).sum()),
                 NExistingContractFailures=int((~reg.ExistingContractAgreement).sum()))
        mask=(arr['time']>=q['DecayWindowStart_s'])&(arr['time']<=q['DecayWindowEnd_s'])
        trace=arr['processed_response'][mask];tt=arr['time'][mask]
        below25=np.flatnonzero(trace<q['Decay25Threshold_hKU'])
        q.update(ProcessedTraceMinimumDuringDecayWindow_hKU=float(trace.min()),
          ProcessedTraceDipsBelow25=bool(len(below25)),FirstProcessedBelow25_s=float(tt[below25[0]]) if len(below25) else np.nan,
          AcceptedEnvelopeMinimum_hKU=float(arr['decay_envelope'].min()),
          ThresholdRule='Crossings on decreasing isotonic envelope of the full frozen peak-to-return/trace-end window; not a first crossing on raw processed samples')
        assert q['StrictFeatureAgreement'] and q['ExistingContractFeatureAgreement'],'No numerical contract weakened'
        np.savez_compressed(a.output/(key+'.npz'),**arr)
        lineage.update(CapturedInput=str(zpath.resolve()),CapturedInputSHA256=hashlib.sha256(zpath.read_bytes()).hexdigest(),
          RecomparisonOnlyNoFeatureRerun=True,FeatureRegressionNote='Optional empty AutomatedQCFlags normalizes CSV blank/NA only; numeric and required Boolean contracts unchanged')
        (a.output/(key+'_lineage.json')).write_text(json.dumps(lineage,indent=2,default=ser))
        records[key]=(row,arr,q);rows.append(q)
        for pp in [zpath,jpath]:inputs.append(dict(Path=str(pp.resolve()),SHA256=hashlib.sha256(pp.read_bytes()).hexdigest(),Role='PRESERVED_EXACT_PROCESSED_QC_CAPTURE'))
        plotledger.append(dict(Figure='TARGETED_PROCESSED_QC',Panel=f"{row['DateCode']} repeat{row['Repeat']}",
           AnimalID=row['AnimalID'],Condition=row['Condition'],ZT=row['ZT'],Region=row['Region'],
           ProtocolID=row['ProtocolID'],Repeat=row['Repeat'],Metric='ProcessedResponseDiagnostic',Domain=row['Domain'],
           SourceExists=True,PeakEligible=bool(q['PeakEligible']),EFEligible=bool(q['EFEligible']),
           ProcessedExportExists=True,ActuallyPlotted=True,ExactReason='QC_DIAGNOSTIC; frozen metric-specific admission preserved',
           PlotRole='QC_ILLUSTRATION_NOT_PRIMARY_WAVEFORM_AGGREGATE',PhysicalAdmission=False))
    fig,axs=plt.subplots(4,2,figsize=(13,13))
    for ri,(date,reg,pid) in enumerate(CASES):
        for ci,repeat in enumerate([1,2]):
            row,arr,q=records[f'{date}_{reg}_{pid}_r{repeat}'];draw(axs[ri,ci],row,arr,q)
        axs[ri,0].text(0,-.37,CAPTIONS[date],transform=axs[ri,0].transAxes,fontsize=8,va='top')
        case,axes=plt.subplots(1,2,figsize=(12,4.6))
        for ci,repeat in enumerate([1,2]):
            row,arr,q=records[f'{date}_{reg}_{pid}_r{repeat}'];draw(axes[ci],row,arr,q)
        handles,labels=axes[0].get_legend_handles_labels()
        case.legend(handles,labels,loc='lower center',bbox_to_anchor=(.5,.015),ncol=3,fontsize=8,frameon=False)
        case.suptitle(f'{date} {reg}: unchanged processed K-domain QC',fontsize=13,y=.98)
        case.text(.08,.17,CAPTIONS[date],fontsize=9,va='top')
        case.subplots_adjust(left=.07,right=.985,top=.85,bottom=.32,wspace=.23)
        for ext in ['png','pdf']:case.savefig(a.output/(f'QC_{date}_{reg}.{ext}'),dpi=180)
        plt.close(case)
    handles,labels=axs[1,0].get_legend_handles_labels()
    fig.legend(handles,labels,loc='lower center',bbox_to_anchor=(.5,.01),ncol=3,fontsize=8,frameon=False)
    fig.suptitle('Four unavailable historical equal-100 fits: eight exact processed QC traces\n'
       'Processed response and full-window monotonic envelope are different objects; all frozen rules preserved',fontsize=13,y=.99)
    fig.subplots_adjust(left=.075,right=.985,top=.93,bottom=.12,hspace=.8,wspace=.2)
    for ext in ['png','pdf']:fig.savefig(a.output/('TARGETED_PROCESSED_QC.'+ext),dpi=180)
    plt.close(fig)
    tab=pd.DataFrame(rows);tab.to_csv(a.output/'QC_THRESHOLD_WINDOW_AND_PROVENANCE.csv',index=False)
    pd.concat(regress,ignore_index=True).to_csv(a.output/'ALL_FEATURE_REGRESSION.csv',index=False)
    ledger=pd.DataFrame(plotledger)
    paired=ledger.copy()
    paired['Figure']='QC_'+paired.AnimalID.str.rsplit('_',n=1).str[-1]+'_'+paired.Region
    paired['Panel']='repeat'+paired.Repeat.astype(str)
    ledger=pd.concat([ledger,paired],ignore_index=True)
    ledger['FigureID']=ledger.Figure;ledger['PanelID']=ledger.Panel
    ledger['MeasurementEligible']=True
    ledger['MeasurementEligibilityScope']='Exact processed input valid for QC illustration; primary Peak/EF eligibility remains separate'
    ledger['ProcessedWaveformOrExportExists']=True;ledger['Plotted']=ledger.ActuallyPlotted;ledger['ExpectedInFigure']=True
    ledger['OmissionCategory']='';ledger['PlotRole']='QC_DIAGNOSTIC_NOT_PRIMARY_MEASUREMENT'
    ledger['Units']='hKU';ledger['AnalysisUnit']='technical trace shown as diagnostic; not independent biological n'
    ledger['ValueAvailable']=True;ledger['ScalarRecordExists']=True
    ledger.to_csv(a.output/'QC_FIGURE_TO_DATA_LEDGER.csv',index=False)
    if (a.captured/'QC_FIGURE_DATA.csv.gz').exists():
        shutil.copyfile(a.captured/'QC_FIGURE_DATA.csv.gz',a.output/'QC_FIGURE_DATA.csv.gz')
    manifests=[]
    for asset in sorted(a.output.iterdir()):
        if asset.suffix not in ['.png','.pdf']:continue
        overview=asset.stem=='TARGETED_PROCESSED_QC'
        date=asset.stem.split('_')[1] if not overview else ''
        caption=('Supplementary overview of eight frozen processed diagnostics from four equal100 gaps.' if overview else CAPTIONS[date].replace('\n',' '))
        caption+=' Technical traces are diagnostics, not independent animals; hKU is not physically certified mM.'
        manifests.append(dict(FigureID=asset.stem,Domain='HistoricalAppliedK',Path=str(asset.resolve()),
          SHA256=hashlib.sha256(asset.read_bytes()).hexdigest(),Format=asset.suffix[1:],
          ExpectedTrials=8 if overview else 2,ActuallyPlottedTrials=8 if overview else 2,
          Caption=caption,ReportSection='SUPPLEMENTARY_QC_OVERVIEW' if overview else 'MAIN_TARGETED_QC',
          Role='DIAGNOSTIC_ONLY_NO_PRIMARY_PROMOTION'))
    pd.DataFrame(manifests).to_csv(a.output/'QC_FIGURE_MANIFEST.csv',index=False)
    (a.output/'CAPTURE_INPUT_SHA256.json').write_text(json.dumps(inputs,indent=2))
    status=dict(Status='PASS',Trials=8,ProducerFeatureAssertions=sum(r['NFeatureAssertions'] for r in rows),
      StrictFeatureFailures=sum(r['NStrictFailures'] for r in rows),ExistingContractFailures=sum(r['NExistingContractFailures'] for r in rows),
      OriginalFeatureProcessingRerun=False,AllNumericAndRequiredBooleanAssertionsUnchanged=True,
      OptionalAutomatedQCFlagsSerializationOnly=True,ScientificAdmissionChanged=False,PhysicalCalibrationCertified=False)
    (a.output/'STATUS.json').write_text(json.dumps(status,indent=2));print(json.dumps(status,indent=2))


if __name__=='__main__':main()
