#!/usr/bin/env python3
"""Project and independently check existing Pipeline 2 results for release.

No recordings, waveform extraction, randomization distributions, bootstrap
analyses or learned references are rerun. Numerical checks use saved animal
measurements, saved cell definitions and independent elementary calculations.
"""
from pathlib import Path
import argparse
import hashlib
import json
import math
import re

import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests

EF='EF_AccumulationOverClearance'
BASE=Path(__file__).resolve().parents[3]/'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE'
SERIES=['Domain','ProtocolID','Metric','Units']
CONTEXT=['ZT','ZT_A','ZT_B','Condition','Region','ContrastType','Contrast']
KEY=SERIES+CONTEXT
PRIMARY_TYPES=['CONDITION','PAIRED_REGION','CONDITION_REGION']
INTERACTIONS=['CONDITION_ZT','REGION_ZT','CONDITION_REGION_ZT']


def flag(value):
    if isinstance(value,(bool,np.bool_)):return bool(value)
    if isinstance(value,(int,float,np.integer,np.floating)) and value in (0,1):return bool(value)
    if isinstance(value,str) and value.strip().lower() in ('true','false','1','0'):
        return value.strip().lower() in ('true','1')
    raise ValueError('Required eligibility Boolean is missing/malformed')


def read(path,inputs):
    path=Path(path)
    inputs.append(dict(Path=str(path.resolve()),SHA256=hashlib.sha256(path.read_bytes()).hexdigest()))
    return pd.read_csv(path,dtype={'AnimalID':str,'DateCode':str},low_memory=False)


def adjusted_independent(pvalues,method):
    original=np.asarray(pvalues,float)
    p=np.where(np.isfinite(original),original,1.)
    values=multipletests(p,method='holm' if method=='HOLM' else 'fdr_bh')[1]
    values[~np.isfinite(original)]=np.nan
    return values


def inference_classification(row):
    if not np.isfinite(row['Estimate']):return 'NON_ESTIMABLE'
    ns=list(json.loads(row['CellN_JSON']).values())
    if not ns or min(ns)<2:return 'DESCRIPTIVE_POINT_ONLY_LOW_N'
    return 'ACCEPTED_WITH_QUALIFICATIONS'


def classify_contrasts(frame,component):
    d=frame.copy()
    d['AnalysisComponent']=component
    d['EvidenceTier']=np.where(d.MultiplicityFamily.eq('PRIMARY_10HZ30_EF_15_WITHIN_ZT_CONTRASTS'),
                               'PRIMARY','SECONDARY')
    d['AcceptanceClass']=[inference_classification(r) for r in d.to_dict('records')]
    d['EffectUnits']=np.where(d.InferenceScale.eq('LOG_EF'),'log EF ratio',d.Units)
    d['DisplayEffect']=np.where(d.InferenceScale.eq('LOG_EF'),d.Ratio,d.Estimate)
    d['DisplayCI95Low']=np.where(d.InferenceScale.eq('LOG_EF'),d.RatioCI95Low,d.CI95Low)
    d['DisplayCI95High']=np.where(d.InferenceScale.eq('LOG_EF'),d.RatioCI95High,d.CI95High)
    d['DisplayUnits']=np.where(d.InferenceScale.eq('LOG_EF'),'EF ratio / ratio of ratios',d.Units)
    d['CIInterpretation']='POINTWISE_ANIMAL_BOOTSTRAP_POPULATION_EFFECT_NOT_SIMULTANEOUS_OR_PREDICTION_INTERVAL'
    d['PValueQualification']=np.where(d.PMethod.str.contains('APPROXIMATE',na=False),
        'APPROXIMATE_CENTERED_ANIMAL_CELL_BOOTSTRAP_INTERACTION_NULL',
        'EXACT_OR_MC_ANIMAL_RANDOMIZATION_REQUIRES_LABEL_EXCHANGEABILITY_OR_PAIRED_DIFFERENCE_SYMMETRY')
    d['CalibrationQualification']=np.where(d.Domain.eq('HistoricalAppliedK'),
        'HISTORICAL_NUMERICAL_TRANSFORM; physical mM and cross-session burden comparability not independently certified',
        'VOLTAGE_ELECTRODE_RESPONSE; amplitude across heterogeneous sensors is diagnostic, not calibrated tissue concentration')
    d['EquivalenceConclusionSupported']=False
    d['CausalAstrocyteMechanismSupported']=False
    return d


def check_saved_inference(animals,protocol,challenge_long,challenge):
    """Check effects/n/families from saved cells; no randomization rerun."""
    checks=[]
    for component,observations,contrasts in [('PROTOCOL',animals,protocol),('CHALLENGE',challenge_long,challenge)]:
        valid=observations[observations.Eligible].copy()
        lookup={(r.Domain,r.ProtocolID,r.Metric,r.AnimalID,r.Region):float(r.Value)
                for r in valid.itertuples()}
        max_effect=max_cell=max_std=max_cliff=0.;exact_rows=0
        for row in contrasts.to_dict('records'):
            cells=json.loads(row['CellValues_JSON']);ids=json.loads(row['AnimalsByCell_JSON'])
            counts=json.loads(row['CellN_JSON']);coefs=json.loads(row['CellCoefficients_JSON'])
            assert set(cells)==set(ids)==set(counts)==set(coefs)
            assert row['NAnimalsContributing']==len({a for group in ids.values() for a in group})
            paired='paired' in row['AnalysisUnit'].lower()
            for name,values in cells.items():
                assert len(values)==len(ids[name])==counts[name]
                for value,animal in zip(values,ids[name]):
                    prefix=(row['Domain'],row['ProtocolID'],row['Metric'],animal)
                    transform=lambda x:math.log(x) if row['Metric']==EF else x
                    expected=(transform(lookup[(*prefix,'VH')])-transform(lookup[(*prefix,'DH')])
                              if paired else transform(lookup[(*prefix,row['Region'])]))
                    max_cell=max(max_cell,abs(expected-value))
                    assert np.isclose(value,expected,rtol=2e-11,atol=2e-11)
            arrays=[np.asarray(cells[name],float) for name in cells]
            if all(len(x) for x in arrays):
                effect=sum(coefs[name]*np.mean(cells[name]) for name in cells)
                max_effect=max(max_effect,abs(effect-row['Estimate']))
                assert np.isclose(effect,row['Estimate'],rtol=2e-11,atol=2e-11)
                if row['Metric']==EF:
                    assert np.isclose(row['Ratio'],np.exp(effect),rtol=2e-12)
                    if np.isfinite(row['CI95Low']):
                        assert np.isclose(row['RatioCI95Low'],np.exp(row['CI95Low']),rtol=2e-12)
                        assert np.isclose(row['RatioCI95High'],np.exp(row['CI95High']),rtol=2e-12)
            if np.isfinite(row['PValue']):
                assert 0<=row['PValue']<=1
            if str(row['PermutationMode']).startswith('EXACT'):
                n=int(row['PermutationDraws']);assert n>0 and row['PValue']>=1/n-1e-14
                assert abs(row['PValue']*n-round(row['PValue']*n))<1e-7
                if len(arrays)==1:assert n==2**len(arrays[0])
                else:assert n==math.comb(len(arrays[0])+len(arrays[1]),len(arrays[0]))
                exact_rows+=1
            if np.isfinite(row['CI95Low']):
                assert row['CI95Low']<=row['CI95High']
                assert all(len(x)>=2 for x in arrays)
            if len(arrays)==2 and all(len(x)>=2 for x in arrays):
                a,b=arrays;df=len(a)+len(b)-2
                sd=np.sqrt(((len(a)-1)*a.var(ddof=1)+(len(b)-1)*b.var(ddof=1))/df)
                if sd>0 and np.isfinite(row['StandardizedEffect']):
                    expected=(1-3/(4*df-1))*row['Estimate']/sd
                    max_std=max(max_std,abs(expected-row['StandardizedEffect']))
                    assert np.isclose(expected,row['StandardizedEffect'],rtol=2e-11,atol=2e-11)
                cliff=sum(1 if a0>b0 else -1 if a0<b0 else 0 for a0 in a for b0 in b)/(len(a)*len(b))
                max_cliff=max(max_cliff,abs(cliff-row['CliffsDelta']))
                assert np.isclose(cliff,row['CliffsDelta'],atol=1e-14)
        family_checks=[]
        for (domain,family),g in contrasts.groupby(['Domain','MultiplicityFamily']):
            method=g.AdjustmentMethod.iloc[0];expected=adjusted_independent(g.PValue,method)
            assert np.allclose(g.AdjustedP,expected,rtol=2e-11,atol=2e-11,equal_nan=True)
            assert g.FamilySizeDeclared.eq(len(g)).all()
            if family=='PRIMARY_10HZ30_EF_15_WITHIN_ZT_CONTRASTS':assert len(g)==15 and method=='HOLM'
            family_checks.append(dict(Domain=domain,Family=family,N=len(g),Method=method))
        checks.append(dict(Component=component,NContrasts=len(contrasts),NExactTests=exact_rows,
            MaxSavedCellDiscrepancy=max_cell,MaxPointEffectDiscrepancy=max_effect,
            MaxHedgesGDiscrepancy=max_std,MaxCliffsDeltaDiscrepancy=max_cliff,Families=family_checks,Pass=True))
    return checks


def stability_tables(main,sensitivity,loo):
    """Effect ranges and sign stability, never a significance-only decision."""
    s=sensitivity.merge(main[KEY+['Estimate','AdjustedP']],on=KEY,how='left',
                        validate='many_to_one',suffixes=('_Sensitivity','_Main'))
    s['EffectChange']=s.Estimate_Sensitivity-s.Estimate_Main
    s['SignReversal']=(s.Estimate_Sensitivity*s.Estimate_Main).lt(0)&s.Estimate_Sensitivity.notna()&s.Estimate_Main.notna()
    summaries=[]
    for key,g in s.groupby(KEY,dropna=False,sort=False):
        values=g.Estimate_Sensitivity.dropna();base=g.Estimate_Main.iloc[0]
        summaries.append(dict(zip(KEY,key))|dict(MainEffect=base,NSensitivityCases=len(g),
            NComparableCases=int(g.EffectChange.notna().sum()),
            SensitivityMin=float(values.min()) if len(values) else np.nan,
            SensitivityMax=float(values.max()) if len(values) else np.nan,
            MaxAbsEffectChange=float(g.EffectChange.abs().max()),
            NSignReversals=int(g.SignReversal.sum()),
            MaxChangeCase=g.loc[g.EffectChange.abs().idxmax(),'Sensitivity'] if g.EffectChange.notna().any() else '',
            StabilityMeaning='EFFECT_RANGE_AND_DIRECTION; not equivalence or merely unchanged significance'))
    sens_summary=pd.DataFrame(summaries)
    lo=[]
    for key,g in loo.groupby(KEY,dropna=False,sort=False):
        values=g.OmissionEstimate.dropna();base=g.FullEstimate.iloc[0]
        lo.append(dict(zip(KEY,key))|dict(MainEffect=base,NOmissions=len(g),NEstimableOmissions=len(values),
            OmissionEffectMin=float(values.min()) if len(values) else np.nan,
            OmissionEffectMax=float(values.max()) if len(values) else np.nan,
            MaxAbsOmissionChange=float(g.Change.abs().max()),
            NDirectionReversals=int((values*base<0).sum()),
            MostInfluentialAnimal=g.loc[g.Change.abs().idxmax(),'OmittedAnimal'] if g.Change.notna().any() else '',
            Inference='POINT_ESTIMATE_INFLUENCE_ONLY_NO_NEW_TESTS'))
    return s,sens_summary,pd.DataFrame(lo)


def group_tables(groups):
    d=groups.copy()
    d['EvidenceTier']='DESCRIPTIVE_ANIMAL_DISTRIBUTION'
    d['AcceptanceClass']=np.where(d.NAnimals.eq(0),'NON_ESTIMABLE',
        np.where(d.NAnimals.lt(2),'DESCRIPTIVE_POINT_ONLY_LOW_N','ACCEPTED_WITH_QUALIFICATIONS'))
    # A table heading with six strata means six ZT×region pairs, each retaining
    # both independent conditions, not six combined biological groups.
    values=['NAnimals','NExpectedAnimalRows','Center','CenterCI95Low','CenterCI95High',
            'Median','IQR','SD','InferenceScaleSD','NTechnicalTrials']
    parts=[]
    for condition,g in d.groupby('Condition'):
        parts.append(g[SERIES+['ZT','Region']+values].rename(columns={c:condition+'_'+c for c in values}))
    six=parts[0].merge(parts[1],on=SERIES+['ZT','Region'],how='outer',validate='one_to_one')
    return d,six


def reference_acceptance(frame):
    d=frame.copy();d['ValidRefitFraction']=d.BootstrapValidDraws/d.BootstrapRequestedDraws.replace(0,np.nan)
    d['AcceptanceClass']=np.where(d.Difference.isna(),'NON_ESTIMABLE',
        np.where(d.CI95Low.isna(),'DESCRIPTIVE_POINT_ONLY_LOW_N',
        np.where(d.ValidRefitFraction.lt(.8),'CONDITIONAL_INTERVAL_LOW_REFIT_FRACTION',
                 'ACCEPTED_WITH_QUALIFICATIONS_CONDITIONAL_REFERENCE_INTERVAL')))
    d['EvidenceTier']='CONDITIONAL_MATCHED_REFERENCE_COMPARISON'
    d['IntervalInterpretation']='PERCENTILES_CONDITIONAL_ON_ESTIMABLE_JOINT_TARGET_REFERENCE_REFITS_NOT_GUARANTEED_UNCONDITIONAL_95_PERCENT'
    d['Multiplicity']='NO_REFERENCE_P_VALUES_OR_DISCOVERIES_ASSIGNED'
    assert d.PValue.isna().all()
    return d


def run(args):
    args.output.mkdir(parents=True,exist_ok=False);inputs=[]
    get=lambda folder,name:read(folder/name,inputs)
    animals=get(args.database,'animal_protocol_metrics.csv');animals['Eligible']=animals.Eligible.map(flag)
    assert len(animals)==16192 and animals.AnimalID.nunique()==45
    assert len(animals[['AnimalID','Region']].drop_duplicates())==88 and animals.Metric.nunique()==23
    assert not animals.PhysicalAdmission.map(flag).any()
    group=get(args.database/'protocol_inference','group_summaries.csv')
    raw_protocol=get(args.database/'protocol_inference','contrasts.csv')
    raw_challenge=get(args.database/'challenge_inference','contrasts.csv')
    challenge_long=get(args.database,'challenge_metric_long.csv');challenge_long['Eligible']=challenge_long.Eligible.map(flag)
    audit=check_saved_inference(animals,raw_protocol,challenge_long,raw_challenge)
    protocol=classify_contrasts(raw_protocol,'PROTOCOL_METRIC');challenge=classify_contrasts(raw_challenge,'CHALLENGE_PHENOTYPE')
    all_effects=pd.concat([protocol,challenge],ignore_index=True)
    primary=protocol[protocol.EvidenceTier.eq('PRIMARY')]
    distributions,six=group_tables(group)
    distributions.to_csv(args.output/'ALL_METRIC_GROUP_DISTRIBUTIONS.csv',index=False)
    six.to_csv(args.output/'SIX_ZT_REGION_STRATA_BOTH_CONDITIONS_ALL_METRICS.csv',index=False)
    distributions[distributions.Metric.eq(EF)&distributions.ProtocolID.eq('10Hz_30s')].to_csv(args.output/'PRIMARY_EF_12_GROUPS_PER_DOMAIN.csv',index=False)
    primary.to_csv(args.output/'PRIMARY_15_CONTRASTS_PER_DOMAIN.csv',index=False)
    protocol.to_csv(args.output/'ALL_SCALAR_METRIC_CONTRASTS_CLASSIFIED.csv',index=False)
    challenge.to_csv(args.output/'ALL_CHALLENGE_CONTRASTS_CLASSIFIED.csv',index=False)
    all_effects[all_effects.ContrastType.isin(INTERACTIONS)].to_csv(args.output/'CROSS_ZT_INTERACTIONS_SEPARATE.csv',index=False)
    challenge_groups=get(args.database/'challenge_inference','group_summaries.csv')
    group_tables(challenge_groups)[1].to_csv(args.output/'SIX_ZT_REGION_STRATA_CHALLENGE_CENTERS.csv',index=False)
    scalar_loo=get(args.database/'protocol_inference','leave_one_animal_out.csv')
    challenge_loo=get(args.database/'challenge_inference','leave_one_animal_out.csv')
    sensitivity=get(args.sensitivity,'sensitivity_contrasts.csv')
    full_sens,sens_summary,loo_summary=stability_tables(all_effects,sensitivity,pd.concat([scalar_loo,challenge_loo],ignore_index=True))
    full_sens.to_csv(args.output/'PRESPECIFIED_SENSITIVITY_EFFECT_CHANGES.csv',index=False)
    sens_summary.to_csv(args.output/'SENSITIVITY_STABILITY_ALL_CONTRASTS.csv',index=False)
    loo_summary.to_csv(args.output/'LEAVE_ONE_ANIMAL_OUT_EFFECT_STABILITY.csv',index=False)
    reference=reference_acceptance(get(args.reference,'matched_reference_group_contrasts.csv'))
    reference.to_csv(args.output/'REFERENCE_CONTRAST_ACCEPTANCE.csv',index=False)
    technical=get(args.database/'protocol_inference','technical_repeatability.csv')
    technical.to_csv(args.output/'TECHNICAL_REPEATABILITY_STRATIFIED.csv',index=False)
    variability=get(args.database/'protocol_inference','variability_contrasts.csv')
    variability['AcceptanceClass']='DESCRIPTIVE_DISPERSION_QUALIFIED'
    variability['NullQualification']='RAW_LABEL_TEST_REQUIRES_FULL_DISTRIBUTION_EXCHANGEABILITY_NOT_ISOLATED_EQUAL_VARIANCE'
    variability.to_csv(args.output/'VARIABILITY_CONTRASTS_QUALIFIED.csv',index=False)
    summary=dict(Database=str(args.database.resolve()),NumericalStatus='ACCEPTED_WITH_QUALIFICATIONS_PENDING_OTHER_SOURCE_REFERENCE_RELEASE_CHECKS',
        PhysicalConcentrationCertification='NOT_CERTIFIED; historical agreement and numerical consistency do not establish physical mM',
        IndependentChecks=audit,NAnimals=45,NAnimalRegions=88,NMetricRows=len(animals),NEligible=int(animals.Eligible.sum()),
        ScalarContrasts=len(protocol),ChallengeContrasts=len(challenge),
        PrimaryAdjustedPBelow005=int(primary.AdjustedP.le(.05).sum()),
        SecondaryScalarAdjustedPBelow005=int(protocol[protocol.EvidenceTier.eq('SECONDARY')].AdjustedP.le(.05).sum()),
        ChallengeAdjustedPBelow005=int(challenge.AdjustedP.le(.05).sum()),
        ReferenceAcceptance=reference.AcceptanceClass.value_counts().to_dict(),
        StatisticalAnalysisRerun=False,SourceFilesModified=False,Inputs=inputs)
    (args.output/'STATISTICAL_ACCEPTANCE.json').write_text(json.dumps(summary,indent=2,allow_nan=False))
    pd.DataFrame(inputs).to_csv(args.output/'INPUT_SHA256.csv',index=False)
    print(json.dumps({k:v for k,v in summary.items() if k not in ['Inputs','IndependentChecks']},indent=2))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--database',type=Path,required=True)
    parser.add_argument('--reference',type=Path,required=True)
    parser.add_argument('--sensitivity',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    run(parser.parse_args())
