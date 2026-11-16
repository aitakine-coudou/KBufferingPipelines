#!/usr/bin/env python3
"""Versioned ZT3 voltage analysis, with metric-specific denominators.

The scope and recorded source evidence are checked before inference. No other
ZT, concentration calibration or fitted healthy-reference model is used here.
"""
from pathlib import Path
import argparse
import hashlib
import json
import sys
import numpy as np
import pandas as pd
from scipy.stats import linregress

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / 'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src'))
from kbuffer_full.ingress import strict_bool
from kbuffer_full.scoped_zt3 import validate_scope, aggregate_metrics, GROUP
from kbuffer_full.metric_eligibility import metric_eligibility, KEYS
from kbuffer_full.challenge_slopes import fit_challenge_slopes
from kbuffer_full import statistics as stats
from reconcile_sources import aggregate

CORE = ['PeakAmplitude', 'RiseTime_25_75_s', 'DecayTime_75_25_s',
        'AccumulationRate_25_75', 'ClearanceRate_75_25',
        'EF_AccumulationOverClearance', 'LogEF_AccumulationOverClearance']


def affirmative(series, name):
    return pd.Series([strict_bool(v, field=name, optional=True) for v in series],
                     index=series.index, dtype='boolean').eq(True).fillna(False)


def scoped_preflight(trace, primary):
    validate_scope(trace)
    validate_scope(primary, kind='protocol')
    if not trace.Domain.eq('VoltagePXP').all() or not trace.Units.eq('V').all():
        raise ValueError('Voltage-only scope requires VoltagePXP/V')
    if not affirmative(trace.SourceVerified, 'SourceVerified').all():
        raise ValueError('Source verification missing or failed')
    if not trace.SourceType.eq('PXP_RAW_FALLBACK').all():
        raise ValueError('Unexpected source in scoped PXP analysis')
    shams = trace.DateCode.astype(str).isin(['240430', '240502'])
    if not affirmative(trace.loc[shams, 'PreBariumVerified'], 'PreBariumVerified').all():
        raise ValueError('Sham pre-barium verification missing or failed')
    expected = {('Control', 'DH'): 7, ('Control', 'VH'): 7,
                ('Epileptic', 'DH'): 5, ('Epileptic', 'VH'): 6}
    counts = primary.groupby(['Condition', 'Region']).AnimalID.nunique().to_dict()
    if counts != expected or len(primary) != 25 or not primary.ProtocolID.eq('10Hz_30s').all():
        raise ValueError(f'Incomplete or duplicate ZT3 primary coverage: {counts}')
    pairs = {c: int(g.groupby('AnimalID').Region.nunique().eq(2).sum())
             for c, g in primary.groupby('Condition')}
    if pairs != {'Control': 7, 'Epileptic': 5}:
        raise ValueError('Paired primary coverage mismatch')
    return dict(Scope='ZT3_ONLY', CoreVoltageStatus='PASS_SCOPED_SOURCE_AND_COVERAGE',
                ConcentrationStatus='SEPARATE_PER_RECORDING_ADMISSION',
                PrimaryAnimalRegionObservations=len(primary), PairedAnimals=pairs,
                Animals=13, IdentityIndependence='USER_ACQUIRER_CONFIRMED',
                OptionalReferenceStatus='DEFERRED_TOTAL_REFERENCE_REFIT_UNCERTAINTY',
                ManifoldStatus='DEFERRED_NOT_COMPUTED', Global45AnimalGO=False)


def run(args):
    out = args.output
    out.mkdir(parents=True, exist_ok=False)
    trace = validate_scope(pd.read_csv(args.input, dtype={'DateCode': str}))
    eligibility = metric_eligibility(trace)
    metric_protocol = aggregate_metrics(eligibility)
    # Same technical trials for every variable in the core joint models. Other
    # endpoints retain their own available-case aggregates in the long table.
    core = eligibility[eligibility.Metric.isin(CORE)].groupby(KEYS).Eligible.all().rename('CoreEligible').reset_index()
    selected = trace.merge(core, on=KEYS, validate='one_to_one')
    selected['StrictEvokedSelected'] = selected.CoreEligible
    selected['ExtensionUsable'] = selected.CoreEligible
    protocol = aggregate(selected)
    # The legacy aggregator also averages optional metrics without their own QC.
    # Omit those columns here; the metric-specific long table is their interface.
    optional = [c for c in protocol if c not in CORE and c in set(trace.columns)
                and c not in GROUP + ['Units', 'ProtocolFamily', 'FrequencyHz', 'StimDuration_s',
                                      'NominalPulses', 'ExtensionUsable', 'SourceChannelValidated']]
    protocol = protocol.drop(columns=optional)
    for name in ['SourceScaleID', 'Sham', 'PreBariumVerified']:
        meta = selected[GROUP + [name]].drop_duplicates()
        protocol = protocol.merge(meta, on=GROUP, validate='one_to_one')
    primary = protocol[protocol.ProtocolID.eq('10Hz_30s')].copy()
    status = scoped_preflight(trace, primary)
    (out / 'PREFLIGHT.json').write_text(json.dumps(status, indent=2))
    slopes = fit_challenge_slopes(protocol)
    slopes['Beta_A'] = slopes.SignedSlope.where(slopes.Model.eq('ClearanceAmplitude'))
    slopes['Beta_R'] = slopes.SignedSlope.where(slopes.Model.eq('ClearanceRise'))
    slopes['KappaAtReference'] = slopes.CoefficientAtReference.where(slopes.Model.eq('ClearanceRise'))
    products = {'metric_eligibility.csv': eligibility, 'metric_protocol_values.csv': metric_protocol,
                'core_protocol_values.csv': protocol, 'primary_10Hz30.csv': primary,
                'challenge_scaling_models.csv': slopes}
    counts = []
    for keys, g in metric_protocol.groupby(['Condition', 'Region', 'ProtocolID', 'Metric', 'Units']):
        counts.append(dict(zip(['Condition', 'Region', 'ProtocolID', 'Metric', 'Units'], keys)) |
                      dict(NEligibleAnimals=int(g.loc[g.NEligibleTrials.gt(0), 'AnimalID'].nunique()),
                           NAvailableAnimals=g.AnimalID.nunique(), NEligibleTrials=int(g.NEligibleTrials.sum())))
    products['metric_sample_sizes.csv'] = pd.DataFrame(counts)
    summaries = []
    for metric, g in metric_protocol[metric_protocol.ProtocolID.eq('10Hz_30s')].groupby('Metric'):
        q = g.rename(columns={'Value': metric})
        s = stats.summarize_metric_by_group(q, metric, args.bootstrap, args.seed + len(summaries))
        s['Units'] = g.Units.iloc[0]
        s['EstimateConvention'] = 'ARITHMETIC_MEAN_OF_ANIMAL_VALUES'
        summaries.append(s)
    products['primary_metric_descriptives.csv'] = pd.concat(summaries, ignore_index=True)
    references = []
    for key, g in primary.groupby(['ZT', 'Condition', 'Region']):
        references.append(dict(zip(['ZT', 'Condition', 'Region'], key)) |
                          stats.group_reference_stats(g.EF_AccumulationOverClearance.to_numpy(), args.bootstrap, args.seed + len(references)))
    products['primary_EF_reference_distributions.csv'] = pd.DataFrame(references)
    contrasts = stats.primary_contrasts(primary, args.bootstrap, args.seed)
    contrasts['MultiplicityFamily'] = 'FIVE_ZT3_PRIMARY_EF_CONTRASTS_HOLM'
    contrasts['CIConvention'] = 'POINTWISE_ANIMAL_BOOTSTRAP_95_PERCENT_NOT_MULTIPLICITY_ADJUSTED'
    products['primary_EF_contrasts.csv'] = contrasts
    products['primary_EF_variability.csv'] = stats.variability_comparisons(primary, args.bootstrap, args.seed)
    products['primary_EF_leave_one_animal_out.csv'] = stats.leave_one_animal_out(primary)
    pairs, repeatability = stats.technical_repeatability(selected)
    products['technical_repeat_pairs.csv'] = pairs
    products['technical_repeatability.csv'] = repeatability
    slope_summaries = []; slope_tests = []
    for model, g in slopes.groupby('Model'):
        for name in (['SignedSlope', 'RobustnessAbsSlope'] if model == 'Robustness' else ['SignedSlope']):
            s = stats.summarize_metric_by_group(g, name, args.bootstrap, args.seed)
            s['Model'] = model; slope_summaries.append(s)
            tests = stats.pairwise_metric_condition_tests(g, [name], args.bootstrap, args.seed)
            tests['Model'] = model
            tests['InferenceStatus'] = 'EXPLORATORY_BH_WITHIN_TWO_REGIONS_PER_METRIC_NOT_GLOBAL_FAMILY'
            slope_tests.append(tests)
    products['challenge_scaling_group_summaries.csv'] = pd.concat(slope_summaries, ignore_index=True)
    products['challenge_scaling_exploratory_tests.csv'] = pd.concat(slope_tests, ignore_index=True)
    # Independently compare the old normalized predictor to centered log A on
    # exactly the same admitted observations, including fitted values and R².
    checks = []
    for key, g in protocol.groupby(['AnimalID', 'Region']):
        lx = np.log(g.PeakAmplitude.to_numpy()); ly = np.log(g.EF_AccumulationOverClearance.to_numpy())
        base = g.loc[g.ProtocolID.eq('2.5Hz_40s'), 'PeakAmplitude']
        if not len(base): continue
        oldx = lx - np.log(float(base.iloc[0])); newx = lx - lx.mean()
        old = linregress(oldx, ly); new = linregress(newx, ly)
        delta = np.max(np.abs(old.intercept + old.slope * oldx - new.intercept - new.slope * newx))
        checks.append(dict(AnimalID=key[0], Region=key[1], NProtocols=len(g),
                           SlopeDifference=old.slope-new.slope, R2Difference=old.rvalue**2-new.rvalue**2,
                           MaxFittedLogEFDifference=delta))
        if not (abs(old.slope-new.slope) < 1e-10 and delta < 1e-10 and abs(old.rvalue**2-new.rvalue**2) < 1e-10):
            raise AssertionError('Normalization invariance failed')
    products['normalization_invariance.csv'] = pd.DataFrame(checks)
    for name, table in products.items(): table.to_csv(out / name, index=False)
    status.update(ExecutionState='EXECUTED_SCOPED_VOLTAGE_METRIC_QC', BootstrapReplicates=args.bootstrap,
                  Seed=args.seed, CoreTraceCount=int(selected.CoreEligible.sum()), CoreProtocolCount=len(protocol),
                  InputSHA256=hashlib.sha256(args.input.read_bytes()).hexdigest(),
                  OutputSHA256={p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(out.glob('*.csv'))})
    (out / 'STATUS.json').write_text(json.dumps(status, indent=2))
    print(json.dumps(status, indent=2))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--input', type=Path, required=True)
    ap.add_argument('--output', type=Path, required=True)
    ap.add_argument('--bootstrap', type=int, default=20000)
    ap.add_argument('--seed', type=int, default=20261015)
    args = ap.parse_args()
    if args.bootstrap < 1: raise ValueError('Bootstrap count must be positive')
    run(args)


if __name__ == '__main__': main()
