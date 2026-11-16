#!/usr/bin/env python3
"""Eight exact processed QC illustrations; unchanged frozen recipe/admission."""
import argparse,hashlib,json
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from kbuffer_full.processed_waveform_report_repair import FrozenWaveformResolver,process_frozen_trial

CASES=[('250327','VH','5Hz_20s'),('250211','VH','2.5Hz_40s'),
       ('250402','VH','2.5Hz_40s'),('250127','DH','10Hz_10s')]
CAPTIONS={
'250327':'Both peaks are eligible; neither decay envelope reaches the25% threshold. No EF point is admitted.',
'250211':'Both SNR values are below5. Finite repeat2EF does not rescue an unusable response.',
'250402':'r1 lacks75% and25% decay crossings; r2 lacks25%. Fitted tau is not a substitute.',
'250127':'r1 peak eligible, EF missing; r2 EF eligible, peak rejected for unresolved prefactor. No cross-repeat join.',
}


def ser(v):
    if isinstance(v,np.generic):return v.item()
    if isinstance(v,Path):return str(v)
    raise TypeError(type(v).__name__)


def main():
    par=argparse.ArgumentParser(description=__doc__);par.add_argument('--r9',type=Path,required=True)
    par.add_argument('--output',type=Path,required=True);a=par.parse_args()
    features=a.r9/'05_corrected_database/trial_features.csv'
    f=pd.read_csv(features,dtype={'DateCode':str},low_memory=False)
    mask=np.zeros(len(f),bool)
    for date,reg,pid in CASES:mask|=f.DateCode.eq(date)&f.Region.eq(reg)&f.ProtocolID.eq(pid)&f.Domain.eq('HistoricalAppliedK')
    requested=f[mask].copy();assert len(requested)==8
    requirements=pd.read_csv(a.output/'TARGETED_PROCESSED_QC_TRIAL_REQUIREMENTS.csv',dtype={'DateCode':str})
    resolver=FrozenWaveformResolver(a.r9,requested)
    target=a.output/'processed_qc';target.mkdir(exist_ok=False)
    regress=[];rows=[];plotdata=[];records={}
    try:
        for row in requested.to_dict('records'):
            key=f"{row['DateCode']}_{row['Region']}_{row['ProtocolID']}_r{row['Repeat']}"
            t,y,source=resolver.recover(row)
            arrays,actual,reg,cfg=process_frozen_trial(t,y,row,target,enforce=False)
            np.savez_compressed(target/(key+'.npz'),**arrays)
            reg['TrialKey']=key;regress.append(reg)
            req=requirements[requirements.DateCode.eq(row['DateCode'])&requirements.Region.eq(row['Region'])
                 &requirements.ProtocolID.eq(row['ProtocolID'])&requirements.Repeat.eq(row['Repeat'])].iloc[0]
            noise=float(row['BaselineNoiseFiltered_MAD_hKU'])
            decay_t=arrays['decay_time'];decay_y=arrays['decay_envelope'];peak=float(row['PeakAmplitude'])
            assert np.isclose(peak/noise,row['RawSNR'],rtol=1e-10,atol=1e-10)
            s=dict(TrialKey=key,DateCode=row['DateCode'],AnimalID=row['AnimalID'],Region=row['Region'],
                ProtocolID=row['ProtocolID'],Repeat=row['Repeat'],SourceFile=row['SourceFile'],SourceSHA256=row['SourceSHA256'],
                Wave=row['PXPWave'],SourceWaveSHA256=row['SourceWaveSHA256'],
                PeakAmplitude_hKU=peak,SNRField=float(row['RawSNR']),SNRRequired=5.,
                SNRDefinition='PeakAmplitude / filtered baseline MAD (legacy producer field name RawSNR)',
                FilteredBaselineMAD_hKU=noise,FiveSigmaThreshold_hKU=5*noise,
                PeakEligible=bool(req.PeakEligible),EFEligible=bool(req.EFEligible),PeakReason=req.PeakReason,EFReason=req.EFReason,
                PeakTime_s=row['PeakTime_s'],DecayWindowStart_s=float(decay_t[0]),DecayWindowEnd_s=float(decay_t[-1]),
                DecayEnvelopeStart_hKU=float(decay_y[0]),DecayEnvelopeEnd_hKU=float(decay_y[-1]),
                Decay25Threshold_hKU=.25*peak,Decay75Threshold_hKU=.75*peak,
                Decay75Crossing_s=row['DecayHighTime_25_75_s'],Decay25Crossing_s=row['DecayLowTime_25_75_s'],
                SourceDecision=row['SourceDecision'],StrictFeatureAgreement=bool(reg.StrictAgreement.all()),
                ExistingContractFeatureAgreement=bool(reg.ExistingContractAgreement.all()),
                NFeatureAssertions=len(reg),NStrictFailures=int((~reg.StrictAgreement).sum()),
                NExistingContractFailures=int((~reg.ExistingContractAgreement).sum()),
                NoHistoricalSmoothingReapplication=True,PrimaryAdmissionChanged=False,PhysicalCalibrationCertified=False)
            if np.isnan(s['Decay25Crossing_s']):assert decay_y.min()>.25*peak
            if np.isnan(s['Decay75Crossing_s']):assert decay_y.min()>.75*peak
            rows.append(s)
            (target/(key+'_lineage.json')).write_text(json.dumps(dict(FrozenFeatureFile=str(features.resolve()),
                FrozenFeatureFileSHA256=hashlib.sha256(features.read_bytes()).hexdigest(),
                FrozenFeatureRow=row,SourceRecovery=source,ExactConfiguration=cfg,RecomputedProducerFeatures=actual,
                ScientificInterpretation='Frozen-state QC illustration only; all original source/metric eligibility retained'),
                indent=2,default=ser))
            records[key]=(row,arrays,s)
            for ti,yi,ei in zip(decay_t,decay_y,np.arange(len(decay_t))):
                plotdata.append(dict(TrialKey=key,Trace='exact_isotonic_decay_envelope',Time_s=float(ti),
                    TimeFromStimulusOnset_s=float(ti-row['StimOnset_s']),Value_hKU=float(yi)))
            # Full processed vectors remain inNPZ; CSV records every processed sample.
            for ti,yi in zip(arrays['time'],arrays['processed_response']):
                plotdata.append(dict(TrialKey=key,Trace='exact_processed_response',Time_s=float(ti),
                    TimeFromStimulusOnset_s=float(ti-row['StimOnset_s']),Value_hKU=float(yi)))
    finally:resolver.close()
    allreg=pd.concat(regress,ignore_index=True);allreg.to_csv(target/'ALL_FEATURE_REGRESSION.csv',index=False)
    tab=pd.DataFrame(rows);tab.to_csv(target/'QC_THRESHOLD_WINDOW_AND_PROVENANCE.csv',index=False)
    pd.DataFrame(plotdata).to_csv(target/'QC_FIGURE_DATA.csv.gz',index=False,compression='gzip')
    (target/'READ_ONLY_SOURCE_AND_CACHE_INPUTS.json').write_text(json.dumps(list(resolver.inputs.values()),indent=2))
    fig,axs=plt.subplots(4,2,figsize=(13,12),constrained_layout=False)
    for ri,(date,reg,pid) in enumerate(CASES):
        for ci,repeat in enumerate([1,2]):
            key=f'{date}_{reg}_{pid}_r{repeat}';row,arr,q=records[key];ax=axs[ri,ci]
            onset=float(row['StimOnset_s']);duration=float(row['StimOffset_s']-onset)
            ax.axvspan(-20,-1,color='#dddddd',alpha=.7,label='baseline window')
            ax.axvspan(0,duration,color='#f3cf73',alpha=.5,label='stimulation')
            ax.plot(arr['time']-onset,arr['processed_response'],color='#234d71',lw=.8,label='frozen processed response')
            ax.plot(arr['decay_time']-onset,arr['decay_envelope'],color='#b33c38',lw=1.3,ls='--',label='isotonic decay window')
            ax.hlines([.25*q['PeakAmplitude_hKU'],.75*q['PeakAmplitude_hKU']],
                q['DecayWindowStart_s']-onset,q['DecayWindowEnd_s']-onset,
                colors=['#843e9f','#4e9658'],linestyles=':',linewidths=1.1,label='25% /75% peak thresholds')
            if date=='250211':
                ax.axhline(q['FiveSigmaThreshold_hKU'],color='#ca51a4',ls='-.',lw=1,label='5×filtered-baseline MAD')
            for col,marker in [('DecayHighTime_25_75_s','o'),('DecayLowTime_25_75_s','s')]:
                if np.isfinite(row[col]):
                    ax.plot(float(row[col])-onset,(.75 if 'High' in col else .25)*q['PeakAmplitude_hKU'],marker,color='#333333',ms=4)
            ax.axhline(0,color='black',lw=.5,alpha=.5)
            ax.axvline(q['DecayWindowEnd_s']-onset,color='#666666',lw=.6)
            ax.set_xlim(-20,float(row['TraceEnd_s'])-onset)
            ax.set_title(f"{date} {reg} {pid.replace('_',' ')} — repeat{repeat}",fontsize=10,loc='left')
            status=f"peak {'eligible' if q['PeakEligible'] else 'EXCLUDED'}; EF {'eligible' if q['EFEligible'] else 'EXCLUDED'}"
            text=f"peak={q['PeakAmplitude_hKU']:.5g}; SNR={q['SNRField']:.4g} (requires≥5)\n{status}"
            if date=='250127' and repeat==2:text+='\nAmplitude not admitted: unresolved prefactor'
            ax.text(.98,.96,text,transform=ax.transAxes,ha='right',va='top',fontsize=7.6,
                    bbox=dict(facecolor='white',edgecolor='#bbbbbb',alpha=.92,pad=3))
            ax.set_ylabel('Processed historical signal (hKU)',fontsize=8)
            ax.set_xlabel('Time from stimulation onset (s)',fontsize=8)
            ax.tick_params(labelsize=8);ax.spines[['top','right']].set_visible(False)
            ax.text(.01,-.35,CAPTIONS[date],transform=ax.transAxes,fontsize=7.4,va='top',wrap=True)
    handles,labels=axs[1,0].get_legend_handles_labels()
    fig.legend(handles,labels,loc='lower center',bbox_to_anchor=(.5,.005),ncol=3,fontsize=8,frameon=False)
    fig.suptitle('Why eight historical equal-100 robustness fits are unavailable: targeted processed QC\n'
                 'Exact frozen recipe and thresholds; no source promotion, no manufactured crossings, no physical mM claim',fontsize=13,y=.99)
    fig.subplots_adjust(left=.075,right=.985,top=.93,bottom=.085,hspace=.72,wspace=.2)
    for suffix in ['png','pdf']:fig.savefig(target/('TARGETED_PROCESSED_QC.'+suffix),dpi=180)
    plt.close(fig)
    status=dict(Status='PASS' if allreg.ExistingContractAgreement.all() else 'FEATURE_REGRESSION_FAILURE_PRESERVED',
        TargetedTrials=len(tab),ProducerFeatureAssertions=len(allreg),StrictFeatureFailures=int((~allreg.StrictAgreement).sum()),
        ExistingContractFailures=int((~allreg.ExistingContractAgreement).sum()),
        SourceAndCacheFilesRead=len(resolver.inputs),AllOriginalSourceHashesMatched=True,
        ScientificAdmissionChanged=False,HistoricalSmoothingReapplications=0,PhysicalCalibrationCertified=False)
    (target/'STATUS.json').write_text(json.dumps(status,indent=2));print(json.dumps(status,indent=2))
    if not allreg.ExistingContractAgreement.all():raise AssertionError('Frozen existing numerical contract failed; no promotion')


if __name__=='__main__':main()
