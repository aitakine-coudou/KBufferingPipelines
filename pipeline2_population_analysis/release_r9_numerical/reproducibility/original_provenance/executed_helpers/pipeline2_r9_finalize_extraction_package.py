from pathlib import Path
import hashlib,json,shutil,pandas as pd,sys
root=Path.cwd();r=Path(Path('/tmp/pipeline2_r9_current').read_text().strip());dst=r/'provenance/executed_helpers';dst.mkdir(exist_ok=True)
helpers=['pipeline2_r9_dat_probe.py','pipeline2_r9_extra_source_probe.py','pipeline2_r9_250424_native_export.py','pipeline2_r9_250211_probe.py','pipeline2_r9_merge_primary.py','pipeline2_r9_qualify_shape_candidate.py','pipeline2_r9_classify_empty_wave_errors.py','r9_make_tests.py']
manifest=[]
for name in helpers:
 src=Path('/tmp')/name
 if not src.is_file():raise FileNotFoundError(src)
 target=dst/name;shutil.copyfile(src,target);manifest.append(dict(Original=str(src),Archive=str(target.relative_to(r)),SHA256=hashlib.sha256(target.read_bytes()).hexdigest(),Status='DIRECT_COPY_OF_EXECUTED_HELPER'))
# Preserve exact failed first attempt as the inverse of its recorded three-line
# guard addition; distinguish this reconstruction from a direct source copy.
fixed=(dst/'pipeline2_r9_250424_native_export.py').read_text();initial=fixed.replace("count=int(se.hd['SeSeriesCount'])\n  if len(se[0])<2:continue\n  tr=se[0][1];fs=1/tr.hd['TrXInterval']","count=int(se.hd['SeSeriesCount']);tr=se[0][1];fs=1/tr.hd['TrXInterval']")
target=dst/'native_export_INITIAL_FAILED_RECONSTRUCTED.py';target.write_text(initial);manifest.append(dict(Original='/tmp/pipeline2_r9_250424_native_export.py before empty-series guard',Archive=str(target.relative_to(r)),SHA256=hashlib.sha256(target.read_bytes()).hexdigest(),Status='RECONSTRUCTED_FROM_RECORDED_EXACT_GUARD_EDIT;FAILED_NO_VALID_SCIENTIFIC_OUTPUT'))
for src in [r/'provenance/extraction_initial_executed_source.py',r/'provenance/source_extensions_initial_executed_source.py']:
 target=dst/src.name;shutil.copyfile(src,target);manifest.append(dict(Original=str(src),Archive=str(target.relative_to(r)),SHA256=hashlib.sha256(target.read_bytes()).hexdigest(),Status='DIRECT_COPY_PRESERVED_BEFORE_SUBSEQUENT_EDIT'))
(dst/'HELPER_SHA256.json').write_text(json.dumps(manifest,indent=2));shutil.copyfile('/tmp/r9_extraction_red.log',dst/'initial_extraction_red_5_failed.log');shutil.copyfile('/tmp/r9_extraction_green.log',dst/'initial_extraction_green_38_passed.log')
# Enumerate exact current primary exceptions without treating per-metric edits
# or absent historical candidates as additional excluded animals.
main=r/'03_supported_extension';H=pd.read_csv(main/'historical_trial_features.csv',dtype={'DateCode':str});V=pd.read_csv(main/'voltage_trial_features.csv',dtype={'DateCode':str});E=pd.read_csv(main/'per_trial_metric_eligibility.csv',dtype={'DateCode':str});d=pd.concat([H,V],ignore_index=True);bad=d[~d.SourceVerified].copy();assert len(bad)==23
keys=['Condition','ZT','DateCode','AnimalID','Region','ProtocolID','Repeat','Domain'];fields=keys+['PXPFile','PXPFileSHA256','PXPWave','SourceWaveSHA256','SourceDecision','HistoricalTransformationReproduced','DerivedTransformationVerified','SourceIdentityVerified','ReconstructionStatus','MaxAbsoluteError','RMSE','CalibrationExpression','HistoryEvent','InputNames','InputOrigins','SourceRenameEvidence','SourceVerified','PhysicalCalibrationValidated']
bad=bad.reindex(columns=fields);bad['CurrentPrimaryAdmission']=False;bad['CurrentEligibleMetricCount']=0
bad['ExceptionClass']=['DUPLICATE_TECHNICAL_TRIAL' if row.SourceDecision=='REJECT_DUPLICATED_TRIAL_ARRAY' else 'WRONG_REPEAT_SENSOR_ASSIGNMENT' if row.SourceDecision=='REJECT_IDENTITY_MISMATCH_OR_UNRESOLVED' else 'UNAVAILABLE_HISTORICAL_INPUT_STATE' if row.ReconstructionStatus=='INPUT_STATE_UNRESOLVED' else 'STRICT_WAVEFORM_REPLAY_MISMATCH' for row in bad.itertuples()];bad.to_csv(r/'provenance/CURRENT_SOURCE_EXCEPTION_LEDGER.csv',index=False)
prec=pd.read_csv(r/'strict_replay_endpoint_impact/strict_replay_failed_wave_ledger.csv',dtype={'DateCode':str});actual=H[keys+['HistoricalTransformationReproduced','SourceVerified','SourceDecision']];prec=prec.merge(actual,on=keys,how='left',suffixes=('_OriginalPXPOnly','_Current03'),validate='one_to_one');prec['ResolvedByBoundedDATRecovery']=prec.AnimalID.eq('Epileptic_ZT15_250211')&prec.Region.eq('VH')&prec.ProtocolID.eq('10Hz_10s')&prec.Repeat.eq(1);prec.to_csv(r/'provenance/REPLAY_FAILURE_CURRENT_STATUS.csv',index=False)
owned=['extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/metric_eligibility.py','extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/historical_zt3.py','pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/extract_population_r9.py','pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/audit_population_replay_precision_r9.py','pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/build_population_source_extensions_r9.py','pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_population_extraction_r9.py'];pd.DataFrame([dict(Path=x,SHA256=hashlib.sha256((root/x).read_bytes()).hexdigest(),Category='TEST' if '/tests/' in x else 'PREEXISTING_SOURCE_EXPLICIT_SCOPE_ONLY' if x.endswith(('metric_eligibility.py','historical_zt3.py')) else 'NEW_SOURCE') for x in owned]).to_csv(r/'provenance/EXTRACTION_CHANGED_SOURCE_INVENTORY.csv',index=False)
# Freeze only this agent's final source copy; other agents own their files.
snapshot=r/'provenance/extraction_final_source_snapshot'
for name in owned:
 target=snapshot/name;target.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(root/name,target)
print(json.dumps(dict(CurrentHistoricalSourceFailures=int(bad.Domain.eq('HistoricalAppliedK').sum()),CurrentVoltageSourceFailures=int(bad.Domain.eq('VoltagePXP').sum()),ArchivedHelpers=len(manifest),ChangedOwnedFiles=len(owned),NoPrimaryH5=True,AllFilesUnstagedUncommitted=True),indent=2))
