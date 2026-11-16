#!/usr/bin/env python3
"""Versioned full-population database and inference from adjudicated features.

This driver consumes metadata/features only; it never reads a raw recording.
Historical numerical units are hKU, with physical concentration admission false.
"""
from __future__ import annotations
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
import pandas as pd
from kbuffer_full.ingress import strict_bool
from kbuffer_full.metric_eligibility import KEYS
from kbuffer_full.scoped_zt3 import GROUP
from kbuffer_full.population_analysis_r9 import (supplemental_eligibility,
    validate_population_eligibility, aggregate_population, challenge_fits, reference_protocols,
    technical_challenge_uncertainty)
from kbuffer_full.population_inference_r9 import analyze_population, challenge_to_long
ROOT=Path(__file__).resolve().parents[3]


def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda:stream.read(1024*1024),b''):h.update(block)
    return h.hexdigest()


def selected_provenance(animals,eligibility,trace):
    """Attach the exact metric-specific admitted trial lineage to aggregates."""
    selected=eligibility.loc[eligibility.Eligible,KEYS+['Metric']].merge(trace,on=KEYS,how='left',
        validate='many_to_one',indicator=True)
    if not selected._merge.eq('both').all():raise ValueError('Admitted metric lacks source trace')
    fields=['Repeat','SourceFile','SourceSHA256','PXPFile','PXPFileSHA256','PXPWave',
            'SourceWaveSHA256','SourceType','SourceScaleID','SourceDecision',
            'CalibrationExpression','HistoryEvent','AnalysisInputState','AnalysisFilter',
            'HistoricalTransformationReproduced','DerivedTransformationVerified',
            'SourceIdentityVerified','PhysicalValidationUncertainty']
    records=[]
    for key,g in selected.groupby(GROUP+['Metric'],dropna=False):
        details=g.sort_values('Repeat')[[c for c in fields if c in g]].replace({np.nan:None}).to_dict('records')
        records.append(dict(zip(GROUP+['Metric'],key))|{'SelectedTrialProvenance_JSON':json.dumps(details,default=str,sort_keys=True)})
    return animals.merge(pd.DataFrame(records),on=GROUP+['Metric'],how='left',validate='one_to_one').fillna({'SelectedTrialProvenance_JSON':'[]'})


def save_tables(tables,out,run_id):
    out.mkdir(parents=True,exist_ok=False)
    for name,frame in tables.items():
        d=frame.copy();d['RunID']=run_id
        d['EvidenceScope']='HISTORICAL_NUMERICAL_TRANSFORMATION_NOT_PHYSICAL_MM;VOLTAGE_SEPARATE_DOMAIN'
        d.to_csv(out/(name+'.csv'),index=False)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True)
    ap.add_argument('--bootstrap',type=int,default=20000);ap.add_argument('--seed',type=int,default=20261017)
    ap.add_argument('--run-id',required=True);args=ap.parse_args()
    if args.output.exists():raise FileExistsError('Refusing to overwrite an existing analysis directory')
    names=['voltage_trial_features.csv','historical_trial_features.csv','per_trial_metric_eligibility.csv']
    inputs={name:sha(args.input/name) for name in names}
    v,h,core=[pd.read_csv(args.input/name,dtype={'DateCode':str,'AnimalID':str},low_memory=False) for name in names]
    trace=pd.concat([v,h],ignore_index=True)
    ledgerpath=args.input/'source_decision_ledger.csv'
    if ledgerpath.exists():
        inputs[ledgerpath.name]=sha(ledgerpath)
        ledger=pd.read_csv(ledgerpath,dtype={'DateCode':str},low_memory=False)
        # R7 historical features and their already-preserved source ledger have
        # complementary schemas. Fill only absent canonical metadata, never a
        # numerical feature or a source-admission decision.
        for target,source in [('CalibrationExpression','SelectedExpression'),('HistoryEvent','HistoryEvent')]:
            if source not in ledger:continue
            meta=ledger[KEYS+[source]].rename(columns={source:'_LedgerValue'})
            trace=trace.merge(meta,on=KEYS,how='left',validate='one_to_one')
            if target not in trace:trace[target]=pd.NA
            missing=trace[target].isna()|trace[target].astype(str).str.strip().eq('')
            trace.loc[missing,target]=trace.loc[missing,'_LedgerValue']
            trace=trace.drop(columns='_LedgerValue')
        r6path=ROOT/'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_applied_calibration_r6_20261015T191034Z/14_delivery/per_wave_applied_calibration.csv'
        r6=pd.read_csv(r6path);inputs[str(r6path)]=sha(r6path)
        history=r6.set_index(['AnimalID','OutputWave'])
        lineage=ledger.set_index(KEYS)
        for idx,row in trace[trace.Domain.eq('HistoricalAppliedK')&trace.ZT.eq(3)].iterrows():
            old=lineage.loc[tuple(row[k] for k in KEYS)];key=(row.AnimalID,old.get('OriginalStoredWave'))
            if key not in history.index:raise ValueError('Accepted R7 row lacks its original R6 lineage')
            event=history.loc[key]
            if pd.isna(row.get('HistoryEvent')):
                derived=strict_bool(row.DerivedTransformationVerified,field='DerivedTransformationVerified')
                trace.loc[idx,'HistoryEvent']=(('ORIGINAL_HISTORY_AUDIT_ONLY: '+str(event.HistoryEvent)+'; R7_AUTHORIZED_DERIVATION: '+str(old.get('ParentEvidence'))) if derived else event.HistoryEvent)
            for target in ['InputCoordinateTransformation','PostCalibrationOperations']:
                if target not in trace:trace[target]=pd.NA
                if pd.isna(trace.loc[idx,target]):trace.loc[idx,target]=event[target]
    # R7's accepted selected-source fields name a genuine DAT recovery where
    # PXPFile names only its historical workspace. Preserve both conventions.
    for target,legacy,fallback in [('SourceFile','SelectedSourceDataFile','PXPFile'),
                                   ('SourceSHA256','SelectedSourceDataFileSHA256','PXPFileSHA256')]:
        if target not in trace:trace[target]=pd.NA
        missing=trace[target].isna()|trace[target].astype(str).str.strip().eq('')
        if legacy in trace:
            use=missing&trace[legacy].notna()&trace[legacy].astype(str).str.strip().ne('')
            trace.loc[use,target]=trace.loc[use,legacy]
        missing=trace[target].isna()|trace[target].astype(str).str.strip().eq('')
        trace.loc[missing,target]=trace.loc[missing,fallback]
    if trace.duplicated(KEYS).any():raise ValueError('Duplicate source trial')
    core=validate_population_eligibility(core)
    eligibility=validate_population_eligibility(pd.concat([core,supplemental_eligibility(trace,core)],ignore_index=True))
    for field in ['PhysicalAdmission','PhysicalCalibrationValidated','CalibrationValid']:
        if field in trace and any(strict_bool(x,field=field,optional=True) is True for x in trace[field]):
            raise ValueError('Historical/voltage database cannot certify physical concentration')
    animals=selected_provenance(aggregate_population(eligibility,trace),eligibility,trace)
    # NAvailableTrials in the historical aggregator counts eligibility records.
    # Retain that definition explicitly and separately count recorded sources.
    animals=animals.rename(columns={'NAvailableTrials':'NTrialEligibilityRecords'})
    available=trace.copy()
    available['Recorded']=available.get('ExtractionStatus',pd.Series('',index=available.index)).isin(['SUCCESS','FAILED'])
    sourcecounts=available.groupby(GROUP,dropna=False).agg(NRecordedTrials=('Recorded','sum')).reset_index()
    animals=animals.merge(sourcecounts,on=GROUP,how='left',validate='many_to_one')
    animals['NRecordedTrials']=animals.NRecordedTrials.fillna(0).astype(int)
    if (animals.NTrials>animals.NRecordedTrials).any():raise ValueError('More admitted than recorded trials')
    protocols,fits=challenge_fits(eligibility,trace)
    challenge=challenge_to_long(fits);reference=reference_protocols(eligibility,trace)
    args.output.mkdir(parents=True,exist_ok=False)
    base={'trial_features':trace,'per_trial_metric_eligibility':eligibility,
          'animal_protocol_metrics':animals,'joint_challenge_protocols':protocols,
          'animal_challenge_fits':fits,'challenge_metric_long':challenge,'joint_peak_T1e_long':reference,
          'challenge_technical_uncertainty':technical_challenge_uncertainty(eligibility,fits)}
    for name,d in base.items():
        d=d.copy();d['RunID']=args.run_id;d['PhysicalAdmission']=False
        d.to_csv(args.output/(name+'.csv'),index=False)
    print(json.dumps({'Stage':'DATABASE','Animals':trace.AnimalID.nunique(),'TrialRows':len(trace),
       'AnimalProtocolMetricRows':len(animals),'Metrics':eligibility.Metric.nunique(),
       'ChallengeFits':len(fits),'EstimatedChallengeFits':int(fits.FitStatus.eq('ESTIMATED').sum())}),flush=True)
    tables=analyze_population(animals,trial_metrics=eligibility,bootstrap=args.bootstrap,seed=args.seed)
    save_tables(tables,args.output/'protocol_inference',args.run_id)
    print('PROTOCOL_INFERENCE_COMPLETE',flush=True)
    challenge_tables=analyze_population(challenge,bootstrap=args.bootstrap,seed=args.seed,
                                      family_kind='challenge')
    save_tables(challenge_tables,args.output/'challenge_inference',args.run_id)
    # Each row is one animal-region, with protocol endpoints and challenge
    # phenotypes in separate columns. Missing values remain explicit.
    ident=['Domain','Condition','ZT','DateCode','AnimalID','Region']
    wide=animals.assign(Phenotype=animals.ProtocolID+'__'+animals.Metric).pivot(index=ident,columns='Phenotype',values='Value').reset_index()
    cwide=challenge.pivot(index=['Domain','Condition','ZT','AnimalID','Region'],columns='Metric',values='Value').reset_index()
    wide=wide.merge(cwide,on=['Domain','Condition','ZT','AnimalID','Region'],how='left',validate='one_to_one')
    wide['PhysicalAdmission']=False;wide['RunID']=args.run_id
    wide['MetricStatusContract']='SEE_ANIMAL_PROTOCOL_METRICS_AND_ANIMAL_CHALLENGE_FITS'
    wide.to_csv(args.output/'animal_region_phenotype_vectors.csv',index=False)
    contract={'Schema':'Pipeline2-R9-1','RunID':args.run_id,'InputsSHA256':inputs,
      'BiologicalUnit':'Animal','TechnicalAggregation':'geometric EF; arithmetic other scalar metrics; one valid trial sufficient',
      'Domains':{'VoltagePXP':'V and compatible time/rate units; diagnostic across sensors',
                 'HistoricalAppliedK':'hKU; supported historical numerical transformations, not independently certified mM'},
      'PhysicalAdmission':False,'ReferenceBaseline':'recording-specific pre-stimulus baseline after established drift correction; no fixed3.5 subtraction',
      'ChallengeLoad':'actual baseline-relative peak, common eligible technical trials for predictor and response',
      'BootstrapDraws':args.bootstrap,'Seed':args.seed,'PermutationMonteCarloCap':100000,
      'PrimaryFamily':'EF at 10Hz30: 5 contrasts at each of3ZT, Holm15; other comparisons declared secondary BH families',
      'ReferenceInference':'separate matched-reference module propagates reference uncertainty; no generic p-values on learned residuals',
      'LegacyInterface':'explicit R9 schema; does not overwrite downstream legacy tables or change their schemas',
      'PhysicalConcentrationInterface':'NOT_EXPORTABLE_AS_PHYSICAL_MM_UNTIL_INDEPENDENT_CALIBRATION_CERTIFICATION'}
    (args.output/'DATABASE_CONTRACT.json').write_text(json.dumps(contract,indent=2))
    pd.DataFrame([{'Table':name+'.csv','Rows':len(d),'Columns':len(d.columns),'SHA256':sha(args.output/(name+'.csv'))} for name,d in base.items()]).to_csv(args.output/'database_table_inventory.csv',index=False)
    print('ADVANCED_DATABASE_AND_INFERENCE_COMPLETE',flush=True)


if __name__=='__main__':main()
