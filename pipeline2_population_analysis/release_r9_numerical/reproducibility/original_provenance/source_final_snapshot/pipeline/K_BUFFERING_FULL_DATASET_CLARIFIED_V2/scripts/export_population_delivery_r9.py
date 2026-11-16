#!/usr/bin/env python3
"""Assemble explicit R9 phenotype/reference interfaces without re-estimation."""
from pathlib import Path
import argparse,hashlib,json
import numpy as np
import pandas as pd

IDENT=['Domain','Condition','ZT','AnimalID','Region']


def read(path):
    return pd.read_csv(path,dtype={'DateCode':str,'AnimalID':str,'RepeatIDsUsed':str},low_memory=False)


def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda:stream.read(1024*1024),b''):h.update(block)
    return h.hexdigest()


def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--database',type=Path,required=True)
    ap.add_argument('--reference',type=Path,required=True);ap.add_argument('--manifold',type=Path)
    ap.add_argument('--output',type=Path,required=True);args=ap.parse_args()
    args.output.mkdir(parents=True,exist_ok=False)
    a=read(args.database/'animal_protocol_metrics.csv');t=read(args.database/'trial_features.csv')
    e=read(args.database/'per_trial_metric_eligibility.csv');fits=read(args.database/'animal_challenge_fits.csv')
    r=read(args.reference/'protocol_resilience_residuals.csv');v=read(args.reference/'animal_vulnerability_slopes.csv')
    challenge=read(args.reference/'matched_challenge_healthy_reference.csv')
    summary=read(args.database/'protocol_inference/group_summaries.csv')
    primary=a[a.ProtocolID.eq('10Hz_30s')&a.Metric.eq('EF_AccumulationOverClearance')]
    assert len(a)==16192 and a.AnimalID.nunique()==45 and len(primary)==176
    assert not a.PhysicalAdmission.any()
    keys=IDENT+['ProtocolID','Metric']
    assert not a.duplicated(keys).any()
    # Long database is authoritative for eligibility, units, uncertainty,
    # technical repeats and provenance; a wide vector never replaces it.
    wide=read(args.database/'animal_region_phenotype_vectors.csv')
    for field in ['ResilienceResidual','ReferenceStatus','PrimaryEligible','ReferenceUncertaintyCI95Low','ReferenceUncertaintyCI95High']:
        w=r.pivot(index=IDENT,columns='ProtocolID',values=field).add_prefix(field+'__').reset_index()
        wide=wide.merge(w,on=IDENT,how='left',validate='one_to_one')
    wide=wide.merge(v[IDENT+['VulnerabilitySlope','VulnerabilityStatus','NProtocolPoints','ProtocolsUsed',
       'ReferenceUncertaintyCI95Low','ReferenceUncertaintyCI95High']],on=IDENT,how='left',validate='one_to_one',suffixes=('','_Vulnerability'))
    for field in ['TargetMinusControlMean','ControlPercentile','ReferenceStatus']:
        w=challenge.pivot(index=IDENT,columns='Metric',values=field).add_prefix('ChallengeReference_'+field+'__').reset_index()
        wide=wide.merge(w,on=IDENT,how='left',validate='one_to_one')
    if args.manifold:
        m=read(args.manifold)
        wide=wide.merge(m,on=IDENT,how='left',validate='one_to_one',suffixes=('','_Manifold'))
    assert len(wide)==176 and wide.AnimalID.nunique()==45
    wide['PhysicalAdmission']=False
    wide.to_csv(args.output/'animal_region_phenotype_vectors_with_references.csv',index=False)
    # Make bounded-domain prediction limitations enforceable for consumers.
    # Preserve the originally computed normal-model intervals unchanged.
    references=summary.copy();references['PreferredPI95Low']=references.PI95Low
    references['PreferredPI95High']=references.PI95High
    references['PredictionAdmissionStatus']='QUALIFIED_MODEL_BASED_INTERVAL_SMALL_N'
    bounded=references.Metric.isin(['UndershootPresence','EBF_AccumulationDominance'])
    positive=~references.Metric.isin(['LogEF_AccumulationOverClearance','EBF_AccumulationDominance'])
    outside=positive&references.PI95Low.lt(0)
    missing=references.PI95Low.isna()|references.PI95High.isna()
    references.loc[bounded|outside|missing,['PreferredPI95Low','PreferredPI95High']]=np.nan
    references.loc[bounded,'PredictionAdmissionStatus']='NOT_ADMITTED_UNBOUNDED_NORMAL_MODEL_FOR_BOUNDED_METRIC'
    references.loc[outside&~bounded,'PredictionAdmissionStatus']='NOT_ADMITTED_NORMAL_INTERVAL_EXCEEDS_NONNEGATIVE_SUPPORT'
    references.loc[missing&~bounded,'PredictionAdmissionStatus']='NOT_ESTIMABLE_PREDICTION_INTERVAL'
    references['PhysicalAdmission']=False
    references.to_csv(args.output/'group_distributions_with_prediction_admission.csv',index=False)
    references[references.Condition.eq('Control')].to_csv(args.output/'healthy_control_reference_distributions.csv',index=False)
    summary[['Domain','Condition','ZT','Region','ProtocolID','Metric','Units','NAnimals','NMissingAnimals','NTechnicalTrials','AnimalsUsed']].to_csv(args.output/'actual_metric_sample_sizes.csv',index=False)
    primary.to_csv(args.output/'primary_10Hz30_EF_animal_values.csv',index=False)
    trialflags=e.groupby(['Domain','Condition','ZT','DateCode','AnimalID','Region','ProtocolID','Repeat']).agg(NMetricsEligible=('Eligible','sum'),NMetricsEvaluated=('Metric','size')).reset_index()
    trialflags=trialflags.merge(t,on=['Domain','Condition','ZT','DateCode','AnimalID','Region','ProtocolID','Repeat'],validate='one_to_one')
    trialflags['MetricAdmissionContract']='Metric-specific; source identity, transformation and QC are separate states'
    trialflags['LegacyFinalReadFieldsScope']=np.where(trialflags.SourceType.eq('DAT_RAW'),'ORIGINAL_PXP_STATE_AUDIT_CONTEXT_NOT_CURRENT_DAT_PARENT','PXP_HISTORY_CONTEXT')
    trialflags.to_csv(args.output/'trial_source_qc_database.csv',index=False)
    missing=a.loc[~a.Eligible,keys+['Units','MissingReason','NRecordedTrials','NTrialEligibilityRecords']]
    missing.to_csv(args.output/'nonestimable_animal_protocol_metrics.csv',index=False)
    pd.concat([e[e.Eligible].groupby(['Domain','Metric','Units']).size().rename('EligibleTrialMetrics').reset_index(),
               a[a.Eligible].groupby(['Domain','Metric','Units']).size().rename('EstimableAnimalProtocolSlots').reset_index()],ignore_index=True).groupby(['Domain','Metric','Units']).sum().reset_index().to_csv(args.output/'metric_coverage_summary.csv',index=False)
    contract={
      'Schema':'Pipeline2-R9-1','PrimaryDatabase':'../05_corrected_database/animal_protocol_metrics.csv',
      'BiologicalUnit':'AnimalID; date-folder proxy pending independent cross-ZT animal-identity confirmation',
      'Cohort':{'Animals':45,'AnimalRegionsPerDomain':88,'ProtocolSlotsPerDomain':352,'Excluded':['Control_ZT3_250401','Epileptic_ZT8_240515']},
      'NumericalDomains':{'VoltagePXP':'V; gain-dependent cross-sensor amplitude reference is diagnostic',
       'HistoricalAppliedK':'hKU; source-supported historical numerical coordinate, conditional cross-session comparison, not physical mM'},
      'MeasurementAdmission':'per_trial_metric_eligibility.csv Eligible true plus exact source lineage; finite rejected values remain audit only',
      'AnimalAggregation':'geometric technical mean for EF_AC; arithmetic other metrics; one valid trial sufficient',
      'NTrials':'number of metric-eligible technical trials; never biological N',
      'JointModelTrials':'predictor and response share precisely the same eligible technical repeats',
      'AbsoluteRestingPotassium':'NOT_ESTABLISHED','PhysicalDeltaK':'NOT_CERTIFIED','PhysicalAdmission':False,
      'Resilience':'predicted log(t1/e) minus observed log(t1/e) at actual peak load; exact Control ZT x Region x Protocol',
      'Vulnerability':'negative slope of resilience versus log(actual peak), at least3 supported protocols',
      'ReferenceUncertainty':'shared Control-animal bootstrap with held-out Control training; n<2 population cells have no population CI',
      'PredictionIntervals':'use PreferredPI columns only; original normal-model intervals retained for diagnostics, never clipped',
      'Manifold':'separate nested exploratory status; only estimable point distances may be consumed; never equate distance with homeostatic quality',
      'LegacyInterfaces':'no legacy downstream table overwritten; explicit versioned schema requires consumer opt-in',
      'PrimaryMissingValues':'must retain missing reason; never fill from extrapolation or conditional candidate tables',
      'Conditional250424':'5Hz shape candidate separate, not primary; 2.5Hz not forced',
    }
    (args.output/'DOWNSTREAM_CONTRACT.json').write_text(json.dumps(contract,indent=2))
    overview={'Animals':45,'AnimalRegionRows':176,'ScalarMetrics':int(a.Metric.nunique()),
       'AnimalProtocolMetricRows':len(a),'EstimableAnimalProtocolMetrics':int(a.Eligible.sum()),
       'OneTrialAnimalProtocolMetrics':int((a.Eligible&a.NTrials.eq(1)).sum()),'TrialRows':len(t),
       'ChallengeFits':len(fits),'EstimatedChallengeFits':int(fits.FitStatus.eq('ESTIMATED').sum()),
       'ReferenceSupportedProtocolSlots':int(r.PrimaryEligible.sum()),
       'VulnerabilityEstimable':int(v.VulnerabilityStatus.eq('ESTIMATED').sum()),'PhysicalAdmission':False}
    (args.output/'STATUS.json').write_text(json.dumps(overview,indent=2))
    inventory=[]
    for folder in [args.database,args.reference,args.output]:
        for path in sorted(folder.rglob('*')):
            if path.is_file() and path.suffix in {'.csv','.json'}:
                inventory.append({'Path':str(path),'Bytes':path.stat().st_size,'SHA256':sha(path)})
    pd.DataFrame(inventory).to_csv(args.output/'table_interface_sha256.csv',index=False)
    print(json.dumps(overview,indent=2))


if __name__=='__main__':main()
