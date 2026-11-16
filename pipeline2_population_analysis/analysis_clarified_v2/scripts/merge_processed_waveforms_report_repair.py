#!/usr/bin/env python3
"""Validate and join bounded waveform-export partitions without reprocessing."""
from pathlib import Path
import argparse,json,sys
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src'))
from kbuffer_full.processed_waveform_report_repair import sha
KEYS=['Domain','Condition','ZT','AnimalID','Region','ProtocolID','Repeat']


def main():
 ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--parts',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);args=ap.parse_args()
 paths=sorted(args.parts.glob('part[0-9]'));assert len(paths)==4
 manifests=[];inputs=[];statuses=[]
 for path in paths:
  status=json.loads((path/'STATUS.json').read_text());assert status['Failures']==0,status
  statuses.append(status);manifests.append(pd.read_csv(path/'PROCESSED_WAVEFORM_TRIAL_MANIFEST.csv',dtype={'DateCode':str},low_memory=False))
  inputs+=json.loads((path/'INPUT_SOURCE_SHA256.json').read_text())
 table=pd.concat(manifests,ignore_index=True).sort_values(KEYS)
 assert len(table)==352 and not table.duplicated(KEYS).any()
 frozen_path=next(Path(r['Path']) for r in inputs if r['Path'].endswith('/05_corrected_database/trial_features.csv'))
 frozen=pd.read_csv(frozen_path,low_memory=False)
 details=['SourceVerified','SourceIdentityVerified','ReconstructionStatus','HistoricalTransformationState','OriginalStoredWave','SourceSelectionReason','CalibrationExpression','HistoryEvent']
 detail=frozen[KEYS+details].rename(columns={name:'Frozen'+name for name in details})
 table=table.merge(detail,on=KEYS,validate='one_to_one',how='left')
 def issue(r):
  if r.MeasurementEligible:return 'NONE_FROZEN_PEAK_ELIGIBLE'
  if r.SourceDecision=='REJECT_DUPLICATED_TRIAL_ARRAY':return 'DUPLICATE_TECHNICAL_SOURCE_NOT_AN_INDEPENDENT_REPEAT'
  if r.SourceDecision=='MISMATCH_RECORDED_STATE':return 'IDENTITY_VERIFIED_HISTORICAL_PROCESSING_REPLAY_MISMATCH'
  if r.SourceDecision=='INPUT_STATE_UNRESOLVED':return 'IDENTITY_VERIFIED_HISTORICAL_INPUT_STATE_UNRESOLVED'
  return 'FROZEN_SOURCE_OR_METRIC_ADMISSION_FAILED'
 table['SourceIssueKind']=table.apply(issue,axis=1)
 for path in paths:
  for name in ['PROCESSED_WAVEFORM_TRIAL_MANIFEST.csv','FEATURE_REGRESSION.csv','RECOMPUTED_FEATURES_REGRESSION_ONLY.csv','STATUS.json','INPUT_SOURCE_SHA256.json']:
   f=path/name;inputs.append({'Path':str(f.resolve()),'SHA256':sha(f),'Role':'IMMUTABLE_PARTITION_EXPORT'})
 for r in table[table.MeasurementEligible].to_dict('records'):
  assert r['ProcessedExportExists'] and r['PlotDataReady']
  assert r['SourceWaveSHA256']==r['VerifiedInputArraySHA256']
  path=Path(r['ExportNPZ']);assert sha(path)==r['ExportNPZSHA256']
  with np.load(path,allow_pickle=False) as z:
   assert {'time','accepted_input_signal','baseline_drift_estimate','processed_response','time_from_stimulus_onset'}<=set(z.files)
  inputs.append({'Path':str(path.resolve()),'SHA256':r['ExportNPZSHA256'],'Role':'FULL_RATE_VERIFIED_PROCESSED_WAVEFORM'})
 assert table.loc[~table.MeasurementEligible,'PlotDataReady'].eq(False).all()
 args.output.mkdir(parents=True,exist_ok=False)
 table.to_csv(args.output/'PROCESSED_WAVEFORM_TRIAL_MANIFEST.csv',index=False)
 for name in ['FEATURE_REGRESSION.csv','RECOMPUTED_FEATURES_REGRESSION_ONLY.csv']:
  pd.concat([pd.read_csv(path/name,low_memory=False) for path in paths],ignore_index=True).to_csv(args.output/name,index=False)
 n=table.groupby(['Domain','Condition','ZT','Region'],dropna=False).agg(ExpectedTrials=('Repeat','size'),EligibleTrials=('MeasurementEligible','sum'),ProcessedExports=('ProcessedExportExists','sum'),PlotDataReadyTrials=('PlotDataReady','sum')).reset_index()
 animals=table[table.PlotDataReady].groupby(['Domain','Condition','ZT','Region']).AnimalID.nunique().rename('WaveformBiologicalN').reset_index()
 n=n.merge(animals,on=['Domain','Condition','ZT','Region'],how='left',validate='one_to_one');n.WaveformBiologicalN=n.WaveformBiologicalN.fillna(0).astype(int)
 n.to_csv(args.output/'ACTUAL_EXPORT_COUNTS.csv',index=False)
 inputs.append({'Path':str(Path(__file__).resolve()),'SHA256':sha(__file__),'Role':'EXECUTED_READ_ONLY_MERGE_VALIDATOR'})
 unique={r['Path']:r for r in inputs}
 for r in unique.values():assert sha(r['Path'])==r['SHA256'],r['Path']
 (args.output/'INPUT_SOURCE_SHA256.json').write_text(json.dumps(list(unique.values()),indent=2,default=str)+'\n')
 reg=pd.read_csv(args.output/'FEATURE_REGRESSION.csv',low_memory=False)
 result={'ExpectedTrialSlots':352,'FrozenPeakEligibleTrials':int(table.MeasurementEligible.sum()),'ProcessedExports':int(table.ProcessedExportExists.sum()),'PlotDataReadyTrials':int(table.PlotDataReady.sum()),
  'ExactSourceHashMatchedEligibleTrials':int((table.MeasurementEligible&table.SourceWaveSHA256.eq(table.VerifiedInputArraySHA256)).sum()),
  'ProducerFeatureAssertions':len(reg),'StrictFeatureAssertionsPassed':int(reg.StrictAgreement.sum()),'ExistingFeatureContractAssertionsPassed':int(reg.ExistingContractAgreement.sum()),
  'OptionalQCTextCSVSerializationComparisons':int(reg.ComparisonType.eq('CSV_EMPTY_OPTIONAL_QC_TEXT').sum()),
  'ReadOnlyOriginalRecoveryZT3VTrials':int((table.Domain.eq('VoltagePXP')&table.ZT.eq(3)&table.PlotDataReady).sum()),
  'AllFrozenEligibleMeasurementsExported':bool(table.loc[table.MeasurementEligible,'PlotDataReady'].all()),
  'ScientificRecipeChanged':False,'PopulationResultsChanged':False,'HistoricalSmoothingReapplied':False,'PhysicalCertification':False,
  'PartitionStatus':statuses}
 (args.output/'STATUS.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))


if __name__=='__main__':main()
