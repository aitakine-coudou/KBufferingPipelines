#!/usr/bin/env python3
"""Independent arithmetic/identity audit of saved protocol-family results.

No waveform extraction, bootstrap, permutation distribution or reference fit
is rerun. This checks scientific interfaces against frozen animal measurements.
"""
from __future__ import annotations
import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests

from audit_protocol_family_r9a import EQUAL, equal100_slope

ID=['Domain','Condition','ZT','AnimalID','Region']
DIFFERENCE={'LogEF_AccumulationOverClearance','UndershootPresence',
            'NegativeExposureMagnitude','AUC_NegativePositive_Ratio_Fixed','EBF_AccumulationDominance'}
MODEL={
 'Robustness':('PeakAmplitude','EF_AccumulationOverClearance'),
 'ClearanceAmplitude':('PeakAmplitude','ClearanceRate_75_25'),
 'ClearanceRise':('AccumulationRate_25_75','ClearanceRate_75_25'),
 'WallraffRecoveryAmplitude':('PeakAmplitude','T1e_Direct_s'),
 'BuskilaClearanceAmplitude_90_10':('PeakAmplitude','BuskilaClearanceRate_90_10'),
 'AccumulationClearance_10_90':('BuskilaAccumulationRate_10_90','BuskilaClearanceRate_90_10')}


def check_close(a,b):
    assert np.isclose(a,b,rtol=3e-11,atol=3e-11,equal_nan=True),(a,b)


def expected_extension(short,long,metric):
    if metric in DIFFERENCE:return long-short
    if not (np.isfinite(short) and np.isfinite(long) and short>0 and long>0):return np.nan
    return math.log(long/short)


def review_figures(frozen,addendum,output):
    """Check saved figure hashes, plotted group n/centers and CI contracts."""
    output.mkdir(parents=True,exist_ok=False)
    rows=[]
    root=addendum/'report/figures'
    tableau=addendum/'figures/waveform_tableau_v3'
    for manifest in [root/'FIGURE_MANIFEST.csv',tableau/'FIGURE_INDEX.csv',
                     root/'INPUT_SHA256.csv',tableau/'INPUT_SHA256.csv']:
        frame=pd.read_csv(manifest)
        for r in frame.to_dict('records'):
            path=Path(r['Path'])
            actual=hashlib.sha256(path.read_bytes()).hexdigest()
            assert actual==r['SHA256'],str(path)
            rows.append({'Manifest':str(manifest.resolve()),'Path':str(path.resolve()),
                         'SHA256':actual,'Pass':True})
    counts=[]
    for family,file in [('equal100','challenge_metric_long.csv'),('train_extension','animal_train_extension.csv'),
                        ('mixed_minus_equal100','../mixed_minus_equal100_animal_metrics.csv')]:
        values=pd.read_csv(addendum/family/file)
        groups=pd.read_csv(addendum/family/'population_inference/group_summaries.csv')
        for r in groups.to_dict('records'):
            q=values
            mask=np.ones(len(q),bool)
            for col in ['Domain','Condition','ZT','Region','ProtocolID','Metric','Units']:
                mask&=q[col].eq(r[col])
            q=q[mask&q.Eligible]
            assert len(q)==r['NAnimals'] and q.AnimalID.nunique()==len(q)
            expected=q.Value.mean()
            check_close(r['Center'],expected)
            if len(q)<2:assert not np.isfinite(r['CenterCI95Low'])
            else:assert r['CenterCI95Low']<=r['CenterCI95High']
            counts.append({'Family':family,**{k:r[k] for k in ['Domain','Condition','ZT','Region','Metric']},
                           'ActualAnimalN':len(q),'Center':expected,'Pass':True})
    # Equal100 temporal-pattern figure uses unchanged frozen EF geometric
    # centers/intervals separately for every protocol, never a combined mean.
    original=pd.read_csv(frozen/'05_corrected_database/animal_protocol_metrics.csv')
    groups=pd.read_csv(frozen/'05_corrected_database/protocol_inference/group_summaries.csv')
    q=groups[groups.Metric.eq('EF_AccumulationOverClearance')&groups.ProtocolID.isin(EQUAL)]
    for r in q.to_dict('records'):
        mask=np.ones(len(original),bool)
        for col in ['Domain','Condition','ZT','Region','ProtocolID','Metric']:
            mask&=original[col].eq(r[col])
        v=original[mask&original.Eligible]
        assert len(v)==r['NAnimals'];check_close(r['Center'],np.exp(np.log(v.Value).mean()))
    pd.DataFrame(rows).to_csv(output/'FIGURE_AND_INPUT_HASH_CHECKS.csv',index=False)
    pd.DataFrame(counts).to_csv(output/'PLOTTED_GROUP_N_AND_CENTER_CHECKS.csv',index=False)
    summary={'RootFigureAssets':20,'TableauAssets':4,'HashChecks':len(rows),
             'NewGroupNAndCenterChecks':len(counts),'FrozenProtocolEFCenterChecks':len(q),
             'RootPNGsVisuallyInspected':10,'TableauPNGsAndRasterizedPDFsVisuallyInspected':4,
             'CIContract':'Pointwise animal-mean CIs, no prediction interval or simultaneous-CI claim; tableau has no CI',
             'WaveformLimit':'Ordinary ZT3 Voltage caches absent; explicit missing panels, no source fallback',
             'ScientificNumericalAnalysisRerun':False,'Pass':True}
    (output/'FIGURE_ACCEPTANCE.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2))


def validate_contrasts(observations,contrasts,expected_family_size):
    q=observations[observations.Eligible].copy()
    lookup={(r.Domain,r.ProtocolID,r.Metric,r.AnimalID,r.Region):float(r.Value) for r in q.itertuples()}
    animals={r.AnimalID:(r.Condition,int(r.ZT)) for r in observations.itertuples()}
    max_cell=max_effect=0.
    for row in contrasts.to_dict('records'):
        cells=json.loads(row['CellValues_JSON']);ids=json.loads(row['AnimalsByCell_JSON'])
        counts=json.loads(row['CellN_JSON']);coeff=json.loads(row['CellCoefficients_JSON'])
        assert set(cells)==set(ids)==set(counts)==set(coeff)
        assert row['NAnimalsContributing']==len({x for v in ids.values() for x in v})
        region_pair=row['ContrastType'] in {'PAIRED_REGION','CONDITION_REGION','REGION_ZT','CONDITION_REGION_ZT'}
        for cell,values in cells.items():
            assert len(values)==counts[cell]==len(ids[cell])
            assert len(ids[cell])==len(set(ids[cell]))
            condition,zt=cell.split('@ZT');zt=int(zt)
            for animal,value in zip(ids[cell],values):
                assert animals[animal]==(condition,zt)
                pre=(row['Domain'],row['ProtocolID'],row['Metric'],animal)
                expected=lookup[(*pre,'VH')]-lookup[(*pre,'DH')] if region_pair else lookup[(*pre,row['Region'])]
                check_close(value,expected);max_cell=max(max_cell,abs(value-expected))
        if all(len(x) for x in cells.values()):
            estimate=sum(coeff[k]*np.mean(v) for k,v in cells.items())
            check_close(estimate,row['Estimate']);max_effect=max(max_effect,abs(estimate-row['Estimate']))
        else:assert not np.isfinite(row['Estimate'])
        if np.isfinite(row['CI95Low']):
            assert row['CI95Low']<=row['CI95High'] and min(counts.values())>=2
        if str(row['PermutationMode']).startswith('EXACT'):
            n=int(row['PermutationDraws']);p=row['PValue'];assert p>=1/n-1e-14
            assert abs(p*n-round(p*n))<1e-7
            sizes=list(counts.values())
            assert n==(2**sizes[0] if len(sizes)==1 else math.comb(sum(sizes),sizes[0]))
        if len(cells)==1 and np.isfinite(row['StandardizedEffect']):
            values=np.array(next(iter(cells.values())))
            check_close(row['StandardizedEffect'],np.mean(values)/np.std(values,ddof=1))
        assert row['EvidenceTier']=='DESIGN_MOTIVATED_EXPLORATORY_POST_R9_FREEZE'
        assert not bool(row['PhysicalAdmission'])
    for domain,g in contrasts.groupby('Domain'):
        assert len(g)==expected_family_size
        assert g.FamilySizeDeclared.eq(expected_family_size).all()
        p=g.PValue.to_numpy(float);good=np.isfinite(p)
        adjusted=multipletests(np.where(good,p,1),method='fdr_bh')[1]
        assert np.allclose(g.AdjustedP[good],adjusted[good],rtol=3e-11,atol=3e-11)
        assert g.AdjustedP[~good].isna().all()
        assert g.AdjustmentMethod.eq('BH_FDR').all()
    return {'Contrasts':len(contrasts),'MaxCellDiscrepancy':max_cell,'MaxEffectDiscrepancy':max_effect,
            'FamilySizePerDomain':expected_family_size,'Pass':True}


def run(frozen,addendum,output):
    output.mkdir(parents=True,exist_ok=False)
    inputs=[]
    def get(path):
        path=Path(path);inputs.append({'Path':str(path.resolve()),'SHA256':hashlib.sha256(path.read_bytes()).hexdigest()})
        return pd.read_csv(path,dtype={'DateCode':str},low_memory=False)
    db=frozen/'05_corrected_database'
    original=get(db/'animal_protocol_metrics.csv')
    eligibility=get(db/'per_trial_metric_eligibility.csv')
    train=get(addendum/'train_extension/animal_train_extension.csv')
    equal=get(addendum/'equal100/challenge_metric_long.csv')
    fits=get(addendum/'equal100/animal_equal100_challenge_fits.csv')
    selected=get(addendum/'equal100/selected_equal100_protocols.csv')
    mixed=get(addendum/'mixed_minus_equal100_animal_metrics.csv')
    frozen_mixed=get(db/'challenge_metric_long.csv')
    assert len(original)==16192 and original.Eligible.sum()==15183
    assert original.AnimalID.nunique()==45 and len(original[ID].drop_duplicates())==176
    assert not original.AnimalID.isin(['Control_ZT3_250401','Epileptic_ZT8_240515']).any()
    look={tuple(r[k] for k in ID+['ProtocolID','Metric']):r for r in original.to_dict('records')}
    for r in train.to_dict('records'):
        key=tuple(r[k] for k in ID)
        short=look[(*key,'10Hz_10s',r['SourceMetric'])];long=look[(*key,'10Hz_30s',r['SourceMetric'])]
        check_close(r['ShortValue'],short['Value']);check_close(r['LongValue'],long['Value'])
        assert bool(r['ShortEligible'])==bool(short['Eligible']) and bool(r['LongEligible'])==bool(long['Eligible'])
        expected=expected_extension(short['Value'],long['Value'],r['SourceMetric'])
        valid=bool(short['Eligible']) and bool(long['Eligible']) and np.isfinite(expected)
        assert bool(r['Eligible'])==valid
        check_close(r['Value'],expected if valid else np.nan)
        assert r['Transform']==('LONG_MINUS_SHORT' if r['SourceMetric'] in DIFFERENCE else 'LOG_LONG_OVER_SHORT')
        assert r['TechnicalPairing']=='NOT_ASSUMED_ACROSS_PROTOCOLS'
        assert int(r['ShortNTrials'])==int(short['NTrials']) and int(r['LongNTrials'])==int(long['NTrials'])
        assert int(r['NTrials'])==int(short['NTrials'])+int(long['NTrials'])
        if not valid:assert isinstance(r['MissingReason'],str) and len(r['MissingReason'])
    # Independently recover the exact common eligible trial sets from frozen
    # long eligibility, rather than trusting affirmative verification columns.
    gates={}
    for key,g in eligibility.groupby(ID+['ProtocolID'],sort=False):
        gates[key]={m:set(q.loc[q.Eligible,'Repeat'].astype(int)) for m,q in g.groupby('Metric')}
    max_joint=0.
    for r in selected.to_dict('records'):
        assert r['ProtocolID'] in EQUAL
        key=tuple(r[k] for k in ID)+ (r['ProtocolID'],)
        x,y=MODEL[r['Model']]
        # Expected slots without any recorded trial rows (e.g. 250424 VH
        # low frequency) correctly have an empty eligible-trial intersection.
        available=gates.get(key,{})
        reps=available.get(x,set())&available.get(y,set())
        used=set(int(v) for v in str(r['RepeatIDsUsed']).split(';')) if pd.notna(r['RepeatIDsUsed']) else set()
        assert used==reps and len(used)==r['NEligibleTrials']
        for metric in (x,y):
            if not reps:
                assert not np.isfinite(r[metric]);continue
            q=eligibility
            mask=np.ones(len(q),bool)
            for col,val in zip(ID+['ProtocolID'],key):mask&=q[col].eq(val)
            values=q.loc[mask&q.Metric.eq(metric)&q.Repeat.isin(reps),'Value'].to_numpy(float)
            expected=float(np.exp(np.mean(np.log(values)))) if metric=='EF_AccumulationOverClearance' else float(np.mean(values))
            check_close(r[metric],expected);max_joint=max(max_joint,abs(r[metric]-expected))
    slopes=[]
    for r in fits.to_dict('records'):
        obs=json.loads(r['ProtocolObservationsJSON']);estimate=equal100_slope(obs)
        if r['FitStatus']=='ESTIMATED':
            assert len(obs)==3 and set(x['ProtocolID'] for x in obs)==set(EQUAL)
            assert r['NProtocolPoints']==3 and r['ResidualDF']==1
            check_close(r['SignedSlope'],estimate);slopes.append(abs(r['SignedSlope']-estimate))
        else:
            assert not np.isfinite(r['SignedSlope'])
    for r in mixed.to_dict('records'):
        key=tuple(r[k] for k in ID)
        e=equal[(equal[ID]==pd.Series(key,index=ID)).all(axis=1)&equal.Metric.eq(r['SourceMetric'])].iloc[0]
        m=frozen_mixed[(frozen_mixed[ID]==pd.Series(key,index=ID)).all(axis=1)&frozen_mixed.Metric.eq(r['SourceMetric'])].iloc[0]
        valid=bool(e.Eligible) and bool(m.Eligible);assert bool(r['Eligible'])==valid
        check_close(r['Value'],float(m.Value-e.Value) if valid else np.nan)
    results=[]
    for folder,frame,n in [('equal100',equal,336),('train_extension',train,1242),('mixed_minus_equal100',mixed,432)]:
        contrasts=get(addendum/folder/'population_inference/contrasts.csv')
        results.append({'Component':folder}|validate_contrasts(frame,contrasts,n))
    two=get(addendum/'equal100/two_point_deletion_diagnostics.csv')
    assert two.DiagnosticOnly.all() and not two.SupportedFit.any() and two.SlopeCI95Low.isna().all()
    plan=json.loads((addendum/'DECLARED_ANALYSIS_PLAN.json').read_text())
    assert plan['R9InferenceUnchanged'] and not plan['PhysicalCertification']
    status={'SourceAnimalMetricRows':len(original),'SourceEligible':int(original.Eligible.sum()),
            'TrainRows':len(train),'TrainEligible':int(train.Eligible.sum()),
            'Equal100FitSlots':len(fits),'Equal100Estimated':len(slopes),
            'MaxIndependentEqual100SlopeDiscrepancy':max(slopes),
            'MaxCommonTrialAggregationDiscrepancy':max_joint,'SelectedProtocolRows':len(selected),
            'PopulationChecks':results,'ScientificAnalysisRerun':False,'RawRecordingsRead':False,
            'NumericalVerdict':'ACCEPTED_WITH_QUALIFICATIONS',
            'Qualifications':['Post-R9 design-motivated exploratory analyses; pointwise CIs and family BH are distinct',
              'Interaction P values are approximate centered-bootstrap tail estimates, not exact randomization',
              'Rare-tail 20k estimates at 1/20001 have Monte Carlo resolution limits',
              'Physical mM and equal charge/activation/release are not certified']}
    (output/'INDEPENDENT_NUMERICAL_ACCEPTANCE.json').write_text(json.dumps(status,indent=2)+'\n')
    pd.DataFrame(inputs).to_csv(output/'INPUT_SHA256.csv',index=False)
    print(json.dumps(status,indent=2))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--frozen',type=Path,required=True);p.add_argument('--addendum',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--figures-only',action='store_true')
    a=p.parse_args()
    (review_figures if a.figures_only else run)(a.frozen,a.addendum,a.output)
