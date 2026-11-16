#!/usr/bin/env python3
"""Animal-level metadata and matched-domain sensitivity; no raw processing."""
from pathlib import Path
import argparse,json
import numpy as np
import pandas as pd
from kbuffer_full.population_analysis_r9 import (aggregate_population,challenge_fits,
    validate_population_eligibility,supplemental_eligibility)
from kbuffer_full.population_inference_r9 import population_contrasts,challenge_to_long,validate_animal_metrics
from kbuffer_full.metric_eligibility import KEYS
from kbuffer_full.scoped_zt3 import GROUP
EF='EF_AccumulationOverClearance'


def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--input',type=Path,required=True)
    ap.add_argument('--output',type=Path,required=True);ap.add_argument('--noise',type=Path)
    ap.add_argument('--bootstrap',type=int,default=20000);ap.add_argument('--seed',type=int,default=20261017)
    args=ap.parse_args();args.output.mkdir(parents=True,exist_ok=False)
    read=lambda name:pd.read_csv(args.input/name,dtype={'DateCode':str,'AnimalID':str},low_memory=False)
    e=validate_population_eligibility(read('per_trial_metric_eligibility.csv'));trace=read('trial_features.csv')
    base=read('animal_protocol_metrics.csv');basefits=read('animal_challenge_fits.csv')
    cases={}
    layer=e.AnimalID.eq('Epileptic_ZT8_250506')&e.Region.eq('VH')
    no_notebook=e.AnimalID.eq('Epileptic_ZT8_250415')
    repaired=e.AnimalID.eq('Control_ZT3_230925')&e.Region.eq('DH')&e.ProtocolID.eq('2.5Hz_40s')&e.Repeat.eq(2)
    recovered=e.AnimalID.eq('Control_ZT3_230925')&e.Region.eq('DH')&e.ProtocolID.eq('10Hz_10s')&e.Repeat.eq(2)
    for name,mask in [('omit_250506_VH_recording_layer',layer),('omit_250415_no_notebook_animal',no_notebook),
                      ('230925_DH2p5_repeat1_only',repaired),('230925_DH10_repeat1_only',recovered)]:
        alt=e.copy();alt.loc[mask,'Eligible']=False;alt.loc[mask,'Reason']='SENSITIVITY_'+name
        cases[name]=(alt,trace)
    # Compare domains only after matching the same technical trial for each
    # metric. Different eligible trial sets must not masquerade as transforms.
    matchkeys=[k for k in KEYS if k!='Domain']+['Metric']
    common=e.groupby(matchkeys).agg(NDomains=('Domain','nunique'),BothEligible=('Eligible','all')).reset_index()
    common['MatchedEligible']=common.NDomains.eq(2)&common.BothEligible
    c=e.merge(common[matchkeys+['MatchedEligible']],on=matchkeys,validate='many_to_one')
    c['Eligible']=c.Eligible&c.MatchedEligible
    c.loc[~c.Eligible,'Reason']='NO_COMMON_ELIGIBLE_VOLTAGE_AND_HISTORICAL_TRIAL'
    cases['matched_domain_same_trials']=(c,trace)
    # Optional reprocessing candidates cannot rescue any failed primary metric.
    if args.noise:
        alttrace=pd.read_csv(args.noise/'alternate_trial_features.csv',dtype={'DateCode':str},low_memory=False)
        altcore=pd.read_csv(args.noise/'alternate_metric_eligibility.csv',dtype={'DateCode':str},low_memory=False)
        alt=pd.concat([altcore,supplemental_eligibility(alttrace,altcore)],ignore_index=True)
        replacement=alt[KEYS+['Metric','Value','Eligible','Reason']].rename(columns={x:'Alt_'+x for x in ['Value','Eligible','Reason']})
        q=e.merge(replacement,on=KEYS+['Metric'],how='left',validate='one_to_one')
        changed=q.Alt_Eligible.notna()
        q.loc[changed,'Value']=q.loc[changed,'Alt_Value']
        q.loc[changed,'Eligible']=q.loc[changed,'Eligible']&q.loc[changed,'Alt_Eligible'].eq(True)
        q.loc[changed,'Reason']='ALTERNATE_PROCESSING_NO_RESCUE_OF_PRIMARY_FAILED_METRIC'
        q=q.drop(columns=['Alt_Value','Alt_Eligible','Alt_Reason'])
        t=trace.set_index(KEYS);at=alttrace.set_index(KEYS)
        t=pd.concat([t.loc[~t.index.isin(at.index)],at]).reset_index()
        cases['noisy_voltage_binomial100']=(q,t)
    comparisons=[];fitcomparisons=[];contrasts=[];coverage=[]
    mainindex=GROUP+['Metric','Units']
    for name,(alt,t) in cases.items():
        folder=args.output/name;folder.mkdir()
        a=aggregate_population(alt,t);a.to_csv(folder/'animal_protocol_metrics.csv',index=False)
        _,fits=challenge_fits(alt,t);fits.to_csv(folder/'animal_challenge_fits.csv',index=False)
        q=a.merge(base[mainindex+['Value','NTrials','RepeatIDsUsed']],on=mainindex,how='left',validate='one_to_one',suffixes=('_Sensitivity','_Main'))
        q['Sensitivity']=name;q['ValueChange']=q.Value_Sensitivity-q.Value_Main
        comparisons.append(q)
        fk=['Domain','Condition','ZT','AnimalID','Region','Model']
        f=fits.merge(basefits[fk+['SignedSlope','RobustnessAbsSlope','FitStatus','NProtocolPoints']],on=fk,validate='one_to_one',suffixes=('_Sensitivity','_Main'))
        f['Sensitivity']=name;f['SignedSlopeChange']=f.SignedSlope_Sensitivity-f.SignedSlope_Main
        fitcomparisons.append(f)
        # Primary EF and all challenge contrasts are predeclared sensitivity
        # comparisons. No selection based on significance or re-ranking occurs.
        ac=validate_animal_metrics(a[a.Metric.eq(EF)])
        primary,_=population_contrasts(ac,bootstrap=args.bootstrap,seed=args.seed)
        cc=validate_animal_metrics(challenge_to_long(fits))
        fc,_=population_contrasts(cc,bootstrap=args.bootstrap,seed=args.seed,family_kind='challenge')
        for frame in [primary,fc]:frame['Sensitivity']=name;contrasts.append(frame)
        coverage.append({'Sensitivity':name,'AnimalsWithAnyMetric':a[a.Eligible].AnimalID.nunique(),
                         'EligibleAnimalProtocolMetricRows':int(a.Eligible.sum()),'EstimableChallengeFits':int(fits.FitStatus.eq('ESTIMATED').sum())})
        print(json.dumps(coverage[-1]),flush=True)
    pd.concat(comparisons,ignore_index=True).to_csv(args.output/'metric_sensitivity_comparison.csv',index=False)
    pd.concat(fitcomparisons,ignore_index=True).to_csv(args.output/'challenge_sensitivity_comparison.csv',index=False)
    pd.concat(contrasts,ignore_index=True).to_csv(args.output/'sensitivity_contrasts.csv',index=False)
    pd.DataFrame(coverage).to_csv(args.output/'sensitivity_coverage.csv',index=False)
    # Trial-by-trial domain comparison keeps dimensional differences explicit.
    comparison=e.pivot(index=matchkeys,columns='Domain',values=['Value','Eligible','Units']).reset_index()
    comparison.columns=['__'.join(x).strip('_') for x in comparison.columns]
    same=comparison.Units__VoltagePXP.eq(comparison.Units__HistoricalAppliedK)
    comparison['UnitsDirectlyComparable']=same
    both=comparison.Eligible__VoltagePXP.eq(True)&comparison.Eligible__HistoricalAppliedK.eq(True)
    comparison['BothDomainsEligible']=both
    comparison['HistoricalMinusVoltage_SameUnitsOnly']=np.where(same&both,comparison.Value__HistoricalAppliedK-comparison.Value__VoltagePXP,np.nan)
    comparison['DomainDifferenceInterpretation']=np.where(same,'MATCHED_TRIAL_TRANSFORMATION_AND_RECORDED_PROCESSING_DIFFERENCE','V_AND_hKU_ARE_DIFFERENT_UNITS_NO_DIRECT_AMPLITUDE_ERROR_OR_RATIO')
    comparison.to_csv(args.output/'matched_trial_voltage_historical_comparison.csv',index=False)
    # Difference between common-trial and main aggregates quantifies selection;
    # waveform-transform effects are compared only on that common-trial set.
    cagg=pd.concat(comparisons,ignore_index=True)
    cagg[cagg.Sensitivity.eq('matched_domain_same_trials')].to_csv(args.output/'domain_trial_selection_aggregation_decomposition.csv',index=False)
    (args.output/'SENSITIVITY_CONTRACT.json').write_text(json.dumps({'BootstrapDraws':args.bootstrap,'Seed':args.seed,
      'PrimaryPointEstimatesOverwritten':False,'PrimaryFailedMetricsRescued':False,
      'NoiseProcessing':'separate empirical binomial100 sensitivity on voltage; original historical Smooth never applied twice',
      'PhenotypeInterpretation':'actual sample sizes and preserved missingness; adjusted p values belong to declared sensitivity families, not discovery evidence',
      'HistoricalPhysicalAdmission':False},indent=2))


if __name__=='__main__':main()
