"""Bounded animal-level directional extension of accepted 10-Hz/30-s results.

Only admitted numerical tables and newly exported processed-wave features are
read. Existing comparisons are copied, never re-tested. New comparisons use
the accepted bootstrap/sign-flip/label-permutation implementations and a
separately declared BH family. No recordings or simulations are read.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
HERE = Path(__file__).resolve().parents[1]
R9 = ROOT / 'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_full_advanced_r9_20261017T183242Z'
SNAPSHOT = HERE/'accepted_methods'
if not SNAPSHOT.exists():
    SNAPSHOT = R9 / 'provenance/source_final_snapshot/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src'
sys.path.insert(0, str(SNAPSHOT))
from kbuffer_full import population_inference_r9 as accepted  # noqa: E402
from kbuffer_full.ingress import strict_bool  # noqa: E402

DOMAIN = 'HistoricalAppliedK'
PROTOCOL = '10Hz_30s'
EF = accepted.EF
UP = 'RiseTime_25_75_s_EFEligibleGeometric'
DOWN = 'DecayTime_75_25_s_EFEligibleGeometric'
LOG_METRICS = {'PeakAmplitude', 'TauDecay_s', UP, DOWN, EF}
NEW_LOG_METRICS = LOG_METRICS - {EF}
NEW_WAVE_METRICS = {'PeakBeforeOffset', 'FractionPeakRemainingAtOffset',
                    'Terminal10sMedianResponse'}
MAIN_EXISTING_METRICS = {EF, 'T1e_Direct_s', 'TimeToPeakFromStim_s',
                         'PositiveExposure', 'PositiveExposurePerPeak_s',
                         'UndershootPerPeak', 'AccumulationRate_25_75',
                         'UndershootMagnitude'}
AUDIT_EXISTING_METRICS = MAIN_EXISTING_METRICS | {'PeakAmplitude', 'TauDecay_s',
                                                'RiseTime_25_75_s', 'DecayTime_75_25_s'}
KEY = ['Condition', 'ZT', 'AnimalID', 'Region', 'ProtocolID']
TRIAL_KEY = KEY + ['Repeat']
FAMILY = 'APPENDIX_B_DIRECTIONAL_NEW_LOG_AND_WAVE_COMPARISONS'
BASE_SEED = 20261020
DRAWS = 20000


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def validate_cohort(frame, ledger):
    """Reject unexpected identities; never repair an input by dropping rows."""
    f = frame.copy()
    zt = pd.to_numeric(f.ZT, errors='raise')
    if zt.isna().any() or not np.isfinite(zt.to_numpy(float)).all() or not np.equal(zt, np.floor(zt)).all():
        raise ValueError('ZT must be a finite integer; fractional values cannot be truncated')
    f['ZT'] = zt.astype(int)
    included = ledger.loc[[strict_bool(v, field='FinalPrimaryInclude')
                           for v in ledger.FinalPrimaryInclude]]
    if len(included) != 45 or included.AnimalID.nunique() != 45:
        raise ValueError('Authoritative cohort must contain exactly 45 distinct animals')
    authority = included.set_index('AnimalID')
    observed = f[KEY].drop_duplicates()
    for r in observed.itertuples(index=False):
        if r.AnimalID not in authority.index:
            raise ValueError(f'Excluded or orphan animal {r.AnimalID}')
        a = authority.loc[r.AnimalID]
        if r.Condition != a.Condition or r.ZT != int(a.ZT):
            raise ValueError(f'Animal identity mismatch {r.AnimalID}')
        if r.Region not in a.ExpectedRegions.split(';'):
            raise ValueError(f'Unexpected region for {r.AnimalID}: {r.Region}')
        if r.ProtocolID != PROTOCOL:
            raise ValueError(f'Extension accepts only {PROTOCOL}')
    return f


def canonical_metrics(frame, ledger, *, trials=False):
    required = KEY + ['Domain', 'Metric', 'Value', 'Eligible', 'Units'] + (['Repeat'] if trials else [])
    if set(required) - set(frame):
        raise ValueError(f'Missing metric fields {sorted(set(required) - set(frame))}')
    f = validate_cohort(frame, ledger)
    if not f.Domain.eq(DOMAIN).all():
        raise ValueError(f'Extension requires the explicit {DOMAIN} domain; no domain relabelling or default')
    identity = KEY + ['Metric'] + (['Repeat'] if trials else [])
    if f[identity + ['Units']].isna().any().any() or f.duplicated(identity).any():
        raise ValueError('Missing or duplicate metric identity')
    f['Eligible'] = [strict_bool(v, field='Eligible') for v in f.Eligible]
    f['Value'] = pd.to_numeric(f.Value, errors='coerce')
    if (f.Eligible & ~np.isfinite(f.Value)).any():
        raise ValueError('Eligible metric must be finite')
    return f


def matched_ef_components(trials, animals):
    """Use exactly the EF repeats; preserve its log-ratio algebra at every level."""
    ef = trials[trials.Metric.eq(EF) & trials.Eligible].copy()
    component_rows, checks = [], []
    for key, g in ef.groupby(KEY, sort=True):
        context = dict(zip(KEY, key)); q = trials
        for field, value in context.items():
            q = q[q[field].eq(value)]
        repeats = sorted(g.Repeat.tolist())
        selected = q[q.Repeat.isin(repeats) & q.Metric.isin([EF, 'RiseTime_25_75_s', 'DecayTime_75_25_s'])]
        if not selected.Eligible.all():
            raise ValueError('EF-admitted repeat has an ineligible duration')
        wide = selected.pivot(index='Repeat', columns='Metric', values='Value').loc[repeats]
        if wide.isna().any().any() or (wide <= 0).any().any():
            raise ValueError('EF duration identity requires complete strictly positive measurements')
        trial_errors = np.log(wide[EF]) - np.log(wide.DecayTime_75_25_s) + np.log(wide.RiseTime_25_75_s)
        if np.max(np.abs(trial_errors)) > 1e-12:
            raise ValueError('Trial log(EF)=log(Tdown)-log(Tup) identity failed')
        means = np.log(wide).mean()
        original = animals
        for field, value in context.items():
            original = original[original[field].eq(value)]
        original = original[original.Metric.eq(EF)]
        if len(original) != 1 or not bool(original.Eligible.iloc[0]):
            raise ValueError('EF trial and animal admission disagree')
        error = float(np.log(original.Value.iloc[0])-means[EF])
        if abs(error) > 1e-12:
            raise ValueError('Accepted animal EF differs from geometric mean of its eligible repeats')
        for old, new in [('RiseTime_25_75_s', UP), ('DecayTime_75_25_s', DOWN)]:
            component_rows.append(context | dict(Domain=DOMAIN, Metric=new, Units='s',
                Value=float(np.exp(means[old])), Eligible=True, NTrials=len(repeats),
                RepeatIDsUsed=';'.join(map(str, repeats)),
                Aggregation='GEOMETRIC_MEAN_EXACT_EF_ELIGIBLE_REPEATS',
                MissingReason=''))
        checks.append(context | dict(NTrials=len(repeats), RepeatIDsUsed=';'.join(map(str, repeats)),
            MaxAbsTrialLogIdentityError=float(np.max(np.abs(trial_errors))),
            AnimalLogIdentityError=float(means[EF]-means.DecayTime_75_25_s+means.RiseTime_25_75_s),
            ExistingAnimalEFLogError=error))
    return pd.DataFrame(component_rows), pd.DataFrame(checks)


def aggregate_new_wave_metrics(trials):
    rows = []
    for key, g in trials[trials.Metric.isin(NEW_WAVE_METRICS)].groupby(KEY + ['Metric', 'Units'], sort=True):
        context = dict(zip(KEY + ['Metric', 'Units'], key)); valid = g[g.Eligible]
        rows.append(context | dict(Domain=DOMAIN,
            Value=float(valid.Value.mean()) if len(valid) else np.nan,
            Eligible=bool(len(valid)), NTrials=len(valid),
            RepeatIDsUsed=';'.join(map(str, valid.Repeat)), Aggregation='ARITHMETIC_MEAN',
            MissingReason='' if len(valid) else ';'.join(sorted(set(g.Reason.dropna().astype(str))))))
    return pd.DataFrame(rows)


def paired_values(animals, metric, condition, zt):
    g = animals[animals.Metric.eq(metric) & animals.Condition.eq(condition) & animals.ZT.eq(zt) & animals.Eligible]
    if g.duplicated(['AnimalID', 'Region']).any():
        raise ValueError('Technical rows must be aggregated before regional pairing')
    wide = g.pivot(index='AnimalID', columns='Region', values='Value')
    if not {'DH', 'VH'} <= set(wide):
        return np.array([]), np.array([]), []
    wide = wide.dropna(subset=['DH', 'VH']).sort_index()
    return wide.VH.to_numpy(float), wide.DH.to_numpy(float), wide.index.tolist()


def independent_values(animals, metric, *, kind, condition, region, zt=None, later=None):
    g = animals[animals.Metric.eq(metric) & animals.Region.eq(region) & animals.Eligible]
    if kind == 'CONDITION':
        a = g[g.Condition.eq('Epileptic') & g.ZT.eq(zt)]
        b = g[g.Condition.eq('Control') & g.ZT.eq(zt)]
    else:
        a = g[g.Condition.eq(condition) & g.ZT.eq(later)]
        b = g[g.Condition.eq(condition) & g.ZT.eq(3)]
    a = a.sort_values('AnimalID'); b = b.sort_values('AnimalID')
    if set(a.AnimalID) & set(b.AnimalID):
        raise ValueError('Independent contrast contains the same animal in both cells')
    return a.Value.to_numpy(float), b.Value.to_numpy(float), a.AnimalID.tolist(), b.AnimalID.tolist()


def planned_contexts():
    for zt in (3, 8, 15):
        for condition in ('Control', 'Epileptic'):
            yield dict(ContrastType='PAIRED_REGION', ZT=zt, ZT_A=np.nan, ZT_B=np.nan,
                       Condition=condition, Region='VH-DH', Orientation='X=VH;Y=DH')
        for region in ('DH', 'VH'):
            yield dict(ContrastType='CONDITION', ZT=zt, ZT_A=np.nan, ZT_B=np.nan,
                       Condition='Epileptic-Control', Region=region, Orientation='X=Epileptic;Y=Control')
    for later in (8, 15):
        for condition in ('Control', 'Epileptic'):
            for region in ('DH', 'VH'):
                yield dict(ContrastType='ZT', ZT=np.nan, ZT_A=3, ZT_B=later,
                           Condition=condition, Region=region, Orientation=f'X=ZT{later};Y=ZT3')


def values_for_context(animals, metric, context):
    if context['ContrastType'] == 'PAIRED_REGION':
        a, b, ids = paired_values(animals, metric, context['Condition'], context['ZT'])
        return a, b, ids, ids
    return independent_values(animals, metric, kind=context['ContrastType'],
        condition=context['Condition'], region=context['Region'], zt=context['ZT'], later=context['ZT_B'])


def scale_for(metric, values):
    values = np.asarray(values, float)
    if metric in LOG_METRICS:
        if (values <= 0).any():
            raise ValueError(f'{metric} requires strictly positive admitted values; no epsilon substitution')
        return np.log(values)
    return values


def new_contrasts(animals, metrics, *, draws=DRAWS, seed=BASE_SEED):
    rows = []
    for metric in sorted(metrics):
        unit_values = animals.loc[animals.Metric.eq(metric), 'Units'].drop_duplicates().tolist()
        if len(unit_values) != 1:
            raise ValueError(f'Expected one unit for {metric}')
        for c in planned_contexts():
            a, b, ai, bi = values_for_context(animals, metric, c)
            x, y = scale_for(metric, a), scale_for(metric, b)
            paired = c['ContrastType'] == 'PAIRED_REGION'
            s = accepted.stable_seed(seed, metric, *[f'{k}={v}' for k, v in sorted(c.items())])
            row = dict(Domain=DOMAIN, ProtocolID=PROTOCOL, Metric=metric, Units=unit_values[0]) | c | dict(
                N_A=len(a), N_B=len(b), NPairedAnimals=len(a) if paired else np.nan,
                N_VH_greater_DH=int((a>b).sum()) if paired else np.nan,
                N_VH_equal_DH=int((a==b).sum()) if paired else np.nan,
                Animals_X_JSON=json.dumps(ai), Animals_Y_JSON=json.dumps(bi),
                Values_X_JSON=json.dumps(a.tolist()), Values_Y_JSON=json.dumps(b.tolist()),
                InferenceScale='LOG_POSITIVE_METRIC' if metric in LOG_METRICS else 'RAW_METRIC',
                Estimate=np.nan, CI95Low=np.nan, CI95High=np.nan,
                Ratio=np.nan, RatioCI95Low=np.nan, RatioCI95High=np.nan, PValue=np.nan,
                PermutationMode='NOT_ESTIMABLE_EMPTY_CELL', PermutationDraws=0,
                Status='NOT_ESTIMABLE_EMPTY_CELL', BootstrapReplicates=draws, Seed=s,
                CIConvention='POINTWISE_PERCENTILE_ANIMAL_BOOTSTRAP_NOT_MULTIPLICITY_ADJUSTED',
                AnalysisUnit='animal paired VH-DH difference' if paired else 'independent animal',
                ReusedAcceptedContrast=False)
            if len(x) and len(y):
                d = x-y if paired else None
                row['Estimate'] = float(d.mean() if paired else x.mean()-y.mean())
                enough = len(x)>=2 and len(y)>=2
                if enough:
                    boot = accepted.bootstrap_linear_cells([d] if paired else [x,y], [1] if paired else [1,-1],
                                                           draws=draws, seed=s)
                    row['CI95Low'], row['CI95High'] = accepted._ci(boot)
                row.update(accepted.signflip(d, seed=s) if paired else accepted.label_permutation(x,y,seed=s))
                row['PMethod'] = ('TWO_SIDED_PAIRED_ANIMAL_SIGNFLIP_SYMMETRY_NULL' if paired else
                                  'TWO_SIDED_INDEPENDENT_ANIMAL_LABEL_EXCHANGEABILITY_NULL')
                row['Status'] = 'ESTIMATED' if enough else 'ESTIMATED_N_LT_2_CI_UNAVAILABLE'
                if metric in LOG_METRICS:
                    row['Ratio'], row['RatioCI95Low'], row['RatioCI95High'] = np.exp(
                        [row['Estimate'], row['CI95Low'], row['CI95High']])
            rows.append(row)
    out = pd.DataFrame(rows)
    # All 20 planned comparisons per new descriptor remain in the denominator.
    # Unavailable comparisons receive p=1 only for adjustment, never as an estimate.
    finite = np.isfinite(out.PValue)
    adjusted = accepted._adjust(out.PValue.fillna(1.), 'BH_FDR')
    out['AdjustedP'] = np.where(finite, adjusted, np.nan)
    out['AdjustmentMethod'] = 'BH_FDR'; out['MultiplicityFamily'] = FAMILY
    out['FamilySizeDeclared'] = len(out); out['FamilySizeEstimable'] = int(finite.sum())
    return out


def select_existing_contrasts(contrasts):
    q = contrasts[contrasts.Domain.eq(DOMAIN) & contrasts.ProtocolID.eq(PROTOCOL) &
                  contrasts.Metric.isin(AUDIT_EXISTING_METRICS)]
    return q[q.ContrastType.isin(['PAIRED_REGION', 'CONDITION']) |
             (q.ContrastType.eq('ZT') & q.ZT_A.eq(3) & q.ZT_B.isin([8,15]))].copy()


def accepted_directions(existing, animals):
    rows = []
    for row in existing[existing.ContrastType.eq('PAIRED_REGION')].to_dict('records'):
        a,b,ids = paired_values(animals, row['Metric'], row['Condition'], row['ZT'])
        if len(ids) != int(row['N_A']):
            raise ValueError('Existing paired animal count changed')
        actual = json.loads(row['AnimalsByCell_JSON'])
        expected = next(iter(actual.values()))
        if ids != expected:
            raise ValueError('Existing paired animal identities changed')
        # Confirm the accepted estimator without changing any reported inference.
        d = scale_for(row['Metric'], a)-scale_for(row['Metric'], b) if row['Metric']==EF else a-b
        if not np.isclose(d.mean(), row['Estimate'], rtol=1e-12, atol=1e-12):
            raise ValueError('Existing paired estimate no longer matches admitted animal values')
        rows.append(dict(Metric=row['Metric'], Condition=row['Condition'], ZT=row['ZT'],
            NPairedAnimals=len(ids), N_VH_greater_DH=int((a>b).sum()), N_VH_equal_DH=int((a==b).sum()),
            Animals_JSON=json.dumps(ids), ReusedAcceptedContrast=True,
            Estimate=row['Estimate'], CI95Low=row['CI95Low'], CI95High=row['CI95High'],
            Ratio=row['Ratio'], RatioCI95Low=row['RatioCI95Low'], RatioCI95High=row['RatioCI95High'],
            AdjustedP=row['AdjustedP'], MultiplicityFamily=row['MultiplicityFamily'],
            FamilySizeDeclared=row['FamilySizeDeclared'], Units=row['Units']))
    return pd.DataFrame(rows)


def probability_superiority(a, b, *, draws=DRAWS, seed=BASE_SEED):
    """Strict P(X>Y), with ties separate and independent-animal resampling."""
    a,b = np.asarray(a,float), np.asarray(b,float)
    if not len(a) or not len(b):
        return dict(ProbabilitySuperiority=np.nan, ProbabilityTie=np.nan, POS_CI95Low=np.nan, POS_CI95High=np.nan)
    if not np.isfinite(a).all() or not np.isfinite(b).all():
        raise ValueError('Probability comparison requires finite admitted animals')
    ps = float(np.mean(a[:,None]>b[None,:])); ties = float(np.mean(a[:,None]==b[None,:]))
    low=high=np.nan
    if min(len(a),len(b))>=2:
        rng=np.random.default_rng(seed); estimates=[]
        for start in range(0,draws,2048):
            count=min(2048,draws-start)
            x=a[rng.integers(0,len(a),size=(count,len(a)))]; y=b[rng.integers(0,len(b),size=(count,len(b)))]
            estimates.append((x[:,:,None]>y[:,None,:]).mean(axis=(1,2)))
        low,high=accepted._ci(np.concatenate(estimates))
    return dict(ProbabilitySuperiority=ps, ProbabilityTie=ties, POS_CI95Low=low, POS_CI95High=high)


def state_comparisons(animals, new, existing):
    rows=[]
    for metric in sorted(NEW_LOG_METRICS | NEW_WAVE_METRICS | MAIN_EXISTING_METRICS):
        for c in planned_contexts():
            if c['ContrastType']=='PAIRED_REGION':
                continue
            table=new if metric in NEW_LOG_METRICS|NEW_WAVE_METRICS else existing
            match=table[table.Metric.eq(metric)&table.ContrastType.eq(c['ContrastType'])&
                        table.Region.eq(c['Region'])&table.Condition.eq(c['Condition'])]
            if c['ContrastType']=='CONDITION':
                match=match[match.ZT.eq(c['ZT'])]
            else:
                match=match[match.ZT_A.eq(3)&match.ZT_B.eq(c['ZT_B'])]
            if len(match)!=1:
                raise ValueError(f'Expected one comparison for {metric} {c}')
            r=match.iloc[0].to_dict(); a,b,ai,bi=values_for_context(animals,metric,c)
            s=accepted.stable_seed(BASE_SEED,metric,'STRICT_PROBABILITY_SUPERIORITY',*[f'{k}={v}' for k,v in sorted(c.items())])
            r.update(probability_superiority(a,b,seed=s), Orientation=c['Orientation'], POS_Seed=s,
                     POS_Definition='STRICT_P_X_GREATER_THAN_Y_TIES_EXPORTED_SEPARATELY',
                     POS_CIConvention='POINTWISE_STRATIFIED_INDEPENDENT_ANIMAL_PERCENTILE_BOOTSTRAP',
                     ReusedAcceptedContrast=metric in MAIN_EXISTING_METRICS)
            if int(r['N_A'])!=len(ai) or int(r['N_B'])!=len(bi):
                raise ValueError('State comparison animal counts changed')
            rows.append(r)
    return pd.DataFrame(rows)


def paired_identity_checks(animals, new, existing):
    checks=[]
    for zt in (3,8,15):
        for condition in ('Control','Epileptic'):
            e=existing[existing.Metric.eq(EF)&existing.ContrastType.eq('PAIRED_REGION')&
                       existing.ZT.eq(zt)&existing.Condition.eq(condition)].iloc[0]
            u=new[new.Metric.eq(UP)&new.ContrastType.eq('PAIRED_REGION')&new.ZT.eq(zt)&new.Condition.eq(condition)].iloc[0]
            d=new[new.Metric.eq(DOWN)&new.ContrastType.eq('PAIRED_REGION')&new.ZT.eq(zt)&new.Condition.eq(condition)].iloc[0]
            eu,ed,ids=paired_values(animals,EF,condition,zt)
            au,bu,iu=paired_values(animals,UP,condition,zt); ad,bd,idn=paired_values(animals,DOWN,condition,zt)
            if not ids==iu==idn:
                raise ValueError('EF component regional pairing is not identical')
            animal_errors=np.log(eu/ed)-np.log(ad/bd)+np.log(au/bu)
            effect_error=float(e.Estimate-d.Estimate+u.Estimate)
            if max(float(np.max(np.abs(animal_errors))),abs(effect_error))>1e-12:
                raise ValueError('Paired component decomposition failed')
            checks.append(dict(Condition=condition,ZT=zt,NPairedAnimals=len(ids),
                ExistingLogEFRatio=e.Estimate,LogTdownRatio=d.Estimate,LogTupRatio=u.Estimate,
                MaxAbsAnimalLogIdentityError=float(np.max(np.abs(animal_errors))),
                PairedContrastLogIdentityError=effect_error,Animals_JSON=json.dumps(ids),Passed=True))
    return pd.DataFrame(checks)


def control_zt3_summary(regional, old_directions):
    # Mixed present/absent 64-bit seeds must never pass through a float column.
    # Their integer values exceed binary64's exact-integer range.
    regional=regional.copy(); regional['Seed']=regional.Seed.map(str)
    summary=pd.concat([regional,old_directions],ignore_index=True)
    return summary[summary.Condition.eq('Control')&summary.ZT.eq(3)]


def main():
    parser=argparse.ArgumentParser(); parser.add_argument('--wave-features',type=Path,default=HERE/'data/new_trial_features.csv')
    args=parser.parse_args(); out=HERE/'results'; out.mkdir(exist_ok=True)
    files=dict(animal_metrics=HERE/'data/accepted_animal_metrics.csv',
               trial_metrics=HERE/'data/accepted_trial_metrics.csv',
               accepted_contrasts=HERE/'data/accepted_contrasts.csv',
               ledger=HERE/'data/authoritative_cohort_metadata.csv',
               new_wave_features=args.wave_features,
               accepted_inference_module=Path(accepted.__file__))
    ledger=pd.read_csv(files['ledger'],dtype={'DateCode':str})
    a=pd.read_csv(files['animal_metrics']); t=pd.read_csv(files['trial_metrics'])
    a=canonical_metrics(a[a.Domain.eq(DOMAIN)&a.ProtocolID.eq(PROTOCOL)],ledger)
    t=canonical_metrics(t[t.Domain.eq(DOMAIN)&t.ProtocolID.eq(PROTOCOL)],ledger,trials=True)
    w=canonical_metrics(pd.read_csv(args.wave_features),ledger,trials=True)
    if 'Domain' in w and not w.Domain.eq(DOMAIN).all():
        raise ValueError('Wave features must use the accepted historical numerical scale')
    # The waveform export duplicates peak time only to establish exact agreement;
    # its accepted comparisons are reused under the established metric name.
    alias=w[w.Metric.eq('TimeOfPeakFromOnset_s')]
    original=t[t.Metric.eq('TimeToPeakFromStim_s')]
    if len(alias):
        j=alias.merge(original,on=TRIAL_KEY,suffixes=('_new','_accepted'),validate='one_to_one')
        if len(j)!=len(alias) or len(j)!=len(original) or not j.Eligible_new.eq(j.Eligible_accepted).all():
            raise ValueError('Time-of-peak export changed accepted trial identities or eligibility')
        both=j.Eligible_new&j.Eligible_accepted
        if not np.allclose(j.loc[both,'Value_new'],j.loc[both,'Value_accepted'],rtol=0,atol=1e-12):
            raise ValueError('Time-of-peak export changed accepted values')
    components,trial_checks=matched_ef_components(t,a)
    extra=aggregate_new_wave_metrics(w)
    selected=a[a.Metric.isin(MAIN_EXISTING_METRICS|{'PeakAmplitude','TauDecay_s'})].copy()
    animals=pd.concat([selected,components,extra],ignore_index=True)
    animals=canonical_metrics(animals,ledger)
    existing=select_existing_contrasts(pd.read_csv(files['accepted_contrasts']))
    new=new_contrasts(animals,NEW_LOG_METRICS|NEW_WAVE_METRICS)
    directions=accepted_directions(existing,a)
    states=state_comparisons(animals,new,existing)
    identity=paired_identity_checks(animals,new,existing)
    regional=new[new.ContrastType.eq('PAIRED_REGION')].copy()
    old_directions=directions[directions.Metric.isin(MAIN_EXISTING_METRICS)].copy()
    for name,df in [('animal_metrics',animals),('ef_trial_identity_checks',trial_checks),
                    ('new_directional_contrasts',new),
                    ('existing_paired_direction_counts',directions),('state_comparisons_with_superiority',states),
                    ('paired_ef_component_identity_checks',identity),('new_paired_regional_comparisons',regional)]:
        df.to_csv(out/f'{name}.csv',index=False,float_format='%.17g')
    # Preserve every lexical field of reused accepted comparisons, including
    # numerical precision and their exact test/correction metadata.
    with files['accepted_contrasts'].open(newline='') as handle:
        reader=csv.DictReader(handle); names=reader.fieldnames
        copied=[row for row in reader if row['Metric'] in AUDIT_EXISTING_METRICS]
    with (out/'existing_requested_contrasts_verbatim.csv').open('w',newline='') as handle:
        writer=csv.DictWriter(handle,fieldnames=names);writer.writeheader();writer.writerows(copied)
    summary=control_zt3_summary(regional,old_directions)
    summary.to_csv(out/'control_zt3_summary.csv',index=False,float_format='%.17g')
    family=dict(MultiplicityFamily=FAMILY,AdjustmentMethod='BH_FDR',
        NDeclaredTests=len(new),NEstimableTests=int(new.PValue.notna().sum()),
        NUnavailableTests=int(new.PValue.isna().sum()),
        Metrics=sorted(NEW_LOG_METRICS|NEW_WAVE_METRICS),
        PlannedPerMetric={'PAIRED_REGION':6,'CONDITION':6,'ZT8_and_ZT15_vs_ZT3':8},
        MissingTestAdjustment='P_EQUALS_1_FOR_DENOMINATOR_ONLY_REPORTED_P_REMAINS_NA',
        ExistingFamilies='UNCHANGED_HOLM_15_AND_BH_3849',
        DifferenceFromExisting='GEOMETRIC_POSITIVE_COMPARISON_SCALE_AND_EXACT_EF_REPEAT_GEOMETRIC_DURATION_AGGREGATES_ARE_NEW')
    (out/'multiplicity_family.json').write_text(json.dumps(family,indent=2)+'\n')
    manifest=dict(Inputs={k:dict(Path=str(v.relative_to(ROOT)),SHA256=sha256(v)) for k,v in files.items()},
        ScriptSHA256=sha256(__file__),BaseSeed=BASE_SEED,BootstrapReplicates=DRAWS,
        ExactPermutationLimit=100000,MonteCarloPermutations=100000,
        TrialIdentityMaxError=float(trial_checks.MaxAbsTrialLogIdentityError.max()),
        AnimalIdentityMaxError=float(trial_checks.AnimalLogIdentityError.abs().max()),
        PairedIdentityMaxError=float(identity.PairedContrastLogIdentityError.abs().max()),
        OutputRows={'animals':len(animals),'new_contrasts':len(new),'existing_contrasts':len(existing),'states':len(states)},
        NoRawRecordingsRead=True,NoExistingInferenceRecomputed=True,
        PositiveLogPolicy='STRICTLY_POSITIVE_NO_EPSILON_OR_ZERO_IMPUTATION')
    (out/'inference_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print(json.dumps(manifest,indent=2))


if __name__=='__main__':
    main()
