#!/usr/bin/env python3
"""Bounded 10Hz30 accepted-state waveform export with full feature regression."""
from __future__ import annotations
import argparse
import datetime
import json
from pathlib import Path
import shutil
import sys
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[3]
BASE=ROOT/'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE'
sys.path.insert(0,str(BASE/'src'))
from kbuffer_full.ingress import strict_bool
from kbuffer_full.processed_waveform_report_repair import FrozenWaveformResolver,process_frozen_trial,sha,array_sha

KEYS=['Domain','Condition','ZT','AnimalID','Region','ProtocolID','Repeat']


def omitted(reason,source):
    if str(reason).startswith('SOURCE_') or str(source).startswith('REJECT_'):return 'SOURCE_STATE_UNRESOLVED'
    return 'METRIC_QC_FAILED'


def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--frozen',type=Path,required=True);ap.add_argument('--output',type=Path,required=True)
    ap.add_argument('--resume-captured',type=Path);ap.add_argument('--partition',type=int,default=0);ap.add_argument('--partitions',type=int,default=1);args=ap.parse_args()
    args.output.mkdir(parents=True,exist_ok=False);(args.output/'trials').mkdir()
    start=datetime.datetime.now(datetime.timezone.utc).isoformat()
    files=[args.frozen/'05_corrected_database/trial_features.csv',args.frozen/'05_corrected_database/per_trial_metric_eligibility.csv']
    recorded=[{'Path':str(p.resolve()),'SHA256':sha(p),'Role':'FROZEN_NUMERICAL_AUTHORITY'} for p in files]
    f=pd.read_csv(files[0],dtype={'DateCode':str},low_memory=False);e=pd.read_csv(files[1],dtype={'DateCode':str},low_memory=False)
    selected=f[f.ProtocolID.eq('10Hz_30s')].copy();g=e[e.ProtocolID.eq('10Hz_30s')&e.Metric.eq('PeakAmplitude')]
    selected=selected.merge(g[KEYS+['Eligible','Reason']],on=KEYS,validate='one_to_one')
    if len(selected)!=352 or selected.duplicated(KEYS).any():raise AssertionError('Expected exact 352 10Hz30 domain/trial identities')
    if not 0<=args.partition<args.partitions:raise ValueError('Invalid bounded execution partition')
    selected=selected.iloc[[i for i in range(len(selected)) if i%args.partitions==args.partition]]
    resolver=FrozenWaveformResolver(args.frozen,selected);ledger=[];regressions=[];features=[];failures=[]
    try:
        for i,row in enumerate(selected.to_dict('records')):
            identity={k:row[k] for k in KEYS};eligible=strict_bool(row['Eligible'],field='FrozenPeakEligible')
            rec=identity|{'DateCode':row['DateCode'],'Metric':'PeakAmplitude','Units':row['Units'],
                'Figure':'MAIN_K_TABLEAU' if row['Domain']=='HistoricalAppliedK' else 'SUPPLEMENT_VOLTAGE_TABLEAU',
                'Panel':row['Condition']+'_ZT'+str(int(row['ZT'])),'PXPFile':row['PXPFile'],'PXPWave':row['PXPWave'],
                'SourceWaveSHA256':row['SourceWaveSHA256'],'OriginalSourceExists':Path(row['PXPFile']).is_file(),
                'MeasurementEligible':eligible,'FrozenEligibilityReason':row['Reason'],'SourceDecision':row['SourceDecision'],
                'AnalysisInputState':row.get('AnalysisInputState',''),'HistoricalTransformationReproduced':row.get('HistoricalTransformationReproduced'),
                'DerivedTransformationVerified':row.get('DerivedTransformationVerified'),'PhysicalAdmission':False,
                'ProcessedExportExists':False,'PlotDataReady':False,'ActuallyPlotted':False,'FeatureRegressionStatus':'NOT_RUN_INELIGIBLE',
                'OmissionCategory':omitted(row['Reason'],row['SourceDecision']) if not eligible else '',
                'OmissionDetail':row['Reason'] if not eligible else ''}
            if not eligible:ledger.append(rec);continue
            try:
                key=f"{row['Domain']}__{row['AnimalID']}__{row['Region']}__10Hz_30s__{int(row['Repeat'])}"
                cached_path=args.resume_captured/'trials'/(key+'.npz') if args.resume_captured else None
                cached=None
                if cached_path and cached_path.exists():
                    with np.load(cached_path,allow_pickle=False) as z:cached={k:z[k] for k in z.files}
                    t,y=cached['time'],cached['accepted_input_signal']
                    provenance={'RecoveryStatus':'RESUMED_EXACT_CAPTURED_PRODUCER_INTERMEDIATES','ArrayFile':str(cached_path.resolve()),
                        'ArrayKey':'accepted_input_signal','TimeCoordinate':'PRESERVED_ORIGINAL_PRODUCER_TIME_ARRAY','RecoveryAttempts':'',
                        'CapturedIntermediateFileSHA256':sha(cached_path)}
                else:t,y,provenance=resolver.recover(row)
                arrays,feat,regression,config=process_frozen_trial(t,y,row,args.output,enforce=False,captured_arrays=cached)
                if cached is None:
                    npz=args.output/'trials'/(key+'.npz');np.savez_compressed(npz,**arrays)
                else:npz=cached_path
                csv=args.output/'trials'/(key+'.csv.gz')
                names=['time','time_from_stimulus_onset','accepted_input_signal','deglitched_input_signal','baseline_drift_estimate','baseline_relative_before_analysis_filter','processed_response']
                prior_csv=args.resume_captured/'trials'/(key+'.csv.gz') if args.resume_captured else None
                prior_config=args.resume_captured/'trials'/(key+'.json') if args.resume_captured else None
                if cached is not None and prior_csv.exists() and prior_config.exists():csv=prior_csv
                elif len(t)<100000:pd.DataFrame({name:arrays[name] for name in names}).to_csv(csv,index=False,compression='gzip')
                else:csv=None
                cfgpath=args.output/'trials'/(key+'.json');cfgpath.write_text(json.dumps(config,indent=2,default=str)+'\n')
                regression=pd.concat([pd.DataFrame([identity]*len(regression)),regression],axis=1);regressions.append(regression)
                features.append(identity|feat)
                passed=bool(regression.StrictAgreement.all());existing=bool(regression.ExistingContractAgreement.all())
                rec.update(provenance,ProcessedExportExists=True,PlotDataReady=passed,
                    ExportNPZ=str(npz.resolve()),ExportNPZSHA256=sha(npz),ExportCSV=str(csv.resolve()) if csv else '',ExportCSVSHA256=sha(csv) if csv else '',
                    CSVStatus='FULL_RATE_CSV_PRESENT' if csv else 'FULL_RATE_ARRAYS_IN_NPZ_CSV_NOT_DUPLICATED',
                    ConfigJSON=str(cfgpath.resolve()),ConfigJSONSHA256=sha(cfgpath),VerifiedInputArraySHA256=array_sha(y),
                    ProcessedResponseSHA256=array_sha(arrays['processed_response']),Samples=len(y),
                    FeatureRegressionStatus='STRICT_PASS' if passed else 'STRICT_FAIL_EXISTING_PASS' if existing else 'EXISTING_CONTRACT_FAIL',
                    NProducerFeatures=len(regression),NStrictFeatureFailures=int((~regression.StrictAgreement).sum()),
                    ExistingContractPass=existing,StimOnset_s=row['StimOnset_s'],StimOffset_s=row['StimOffset_s'],
                    OmissionCategory='' if passed else 'SOURCE_STATE_UNRESOLVED',
                    OmissionDetail='' if passed else 'FEATURE_REGRESSION_MISMATCH:'+','.join(regression.loc[~regression.StrictAgreement,'Feature']))
                if not passed:failures.append(identity|{'Error':rec['OmissionDetail']})
            except Exception as exc:
                rec.update(FeatureRegressionStatus='RECOVERY_OR_PROCESSING_FAILED',OmissionCategory='SOURCE_STATE_UNRESOLVED',OmissionDetail=repr(exc))
                failures.append(identity|{'Error':repr(exc)})
            ledger.append(rec)
            print(json.dumps({'TrialIndex':i+1,**identity,'Status':rec['FeatureRegressionStatus']}),flush=True)
    finally:resolver.close()
    table=pd.DataFrame(ledger);table.to_csv(args.output/'PROCESSED_WAVEFORM_TRIAL_MANIFEST.csv',index=False)
    pd.concat(regressions,ignore_index=True).to_csv(args.output/'FEATURE_REGRESSION.csv',index=False)
    pd.DataFrame(features).to_csv(args.output/'RECOMPUTED_FEATURES_REGRESSION_ONLY.csv',index=False)
    pd.DataFrame(failures).to_csv(args.output/'FAILURES.csv',index=False)
    table.groupby(['Domain','Condition','ZT','Region'],dropna=False).agg(ExpectedTrials=('Repeat','size'),
        EligibleTrials=('MeasurementEligible','sum'),ProcessedExports=('ProcessedExportExists','sum'),PlotDataReadyTrials=('PlotDataReady','sum')).reset_index().to_csv(args.output/'ACTUAL_EXPORT_COUNTS.csv',index=False)
    sources=[Path(__file__),BASE/'src/kbuffer_full/processed_waveform_report_repair.py',BASE/'src/kbuffer_full/pipeline.py',BASE/'src/kbuffer_full/local_trace.py',ROOT/'pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_processed_waveform_report_repair.py']
    snap=args.output/'executed_sources';snap.mkdir()
    for path in sources:
        target=snap/path.name;shutil.copyfile(path,target);recorded.append({'Path':str(path.resolve()),'SHA256':sha(path),'Role':'UNCHANGED_RECIPE_OR_NEW_EXPORT_WRAPPER','Snapshot':str(target.resolve())})
    recorded+=list(resolver.inputs.values())
    if args.resume_captured:
        used=table.loc[table.get('RecoveryStatus',pd.Series(index=table.index,dtype=str)).eq('RESUMED_EXACT_CAPTURED_PRODUCER_INTERMEDIATES'),'ArrayFile'].drop_duplicates()
        recorded+=[{'Path':str(Path(path).resolve()),'SHA256':sha(path),'Role':'IMMUTABLE_EARLIER_UNCHANGED_PRODUCER_CAPTURE'} for path in used]
    for rec in recorded:
        if sha(rec['Path'])!=rec['SHA256']:raise AssertionError('Read-only input or recipe changed during export')
    (args.output/'INPUT_SOURCE_SHA256.json').write_text(json.dumps(recorded,indent=2,default=str)+'\n')
    status={'Command':[sys.executable,*sys.argv],'StartedUTC':start,'FinishedUTC':datetime.datetime.now(datetime.timezone.utc).isoformat(),
        'ExpectedTrialSlots':len(selected),'ExpectedFullGridTrialSlots':352,'ExecutionPartition':args.partition,'ExecutionPartitions':args.partitions,
        'FrozenPeakEligibleTrials':int(table.MeasurementEligible.sum()),'ProcessedExports':int(table.ProcessedExportExists.sum()),
        'StrictFeatureRegressionPassedTrials':int(table.PlotDataReady.sum()),'Failures':len(failures),
        'Statuses':table.FeatureRegressionStatus.value_counts().to_dict(),'PhysicalCertification':False,'ScientificRecipeChanged':False,
        'PopulationResultsChanged':False,'HistoricalSmoothingReapplied':False,'RenderingExecutedByThisDriver':False}
    (args.output/'STATUS.json').write_text(json.dumps(status,indent=2)+'\n');print(json.dumps(status,indent=2))
    if failures:raise SystemExit(1)


if __name__=='__main__':main()
