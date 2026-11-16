#!/usr/bin/env python3
"""Additional binomial-100 voltage sensitivity on three named noisy sessions.

This reads accepted selected arrays, not DAT/ABF recordings, and does not replay
historical calibration or smooth a historical K waveform a second time. The
accepted 230925 voltage arrays absent from its R7 archive are read by their
established PXP identity and SHA256; its genuine repeat 2 uses the R7 archive.
"""
from pathlib import Path
import argparse
import hashlib
import json
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
BASE = ROOT/'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE'
sys.path.insert(0, str(BASE/'src'))
from kbuffer_full import pipeline as p
from kbuffer_full.igor_pxp_reader import iter_pxp
from kbuffer_full.metric_eligibility import KEYS, METRICS, metric_eligibility
from kbuffer_full.ingress import strict_bool
from extract_dat_primary_protocols import binomial100, smoothing_comparison

ANIMALS = ('Control_ZT3_230925', 'Epileptic_ZT8_250505', 'Epileptic_ZT8_250506')


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda: f.read(8*1024*1024), b''):
            h.update(block)
    return h.hexdigest()


def array_sha(values):
    return hashlib.sha256(np.ascontiguousarray(values, dtype=float).tobytes()).hexdigest()


def number(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return np.nan


def load_230925(trace, r7, inputs):
    """Only select already accepted voltage states; no equation/source discovery."""
    ordinary = trace[~trace.PXPWave.eq('R7_RECOVERED_DAT_SERIES9')]
    paths = ordinary.PXPFile.dropna().unique()
    if len(paths) != 1:
        raise ValueError('230925 accepted source must have one original PXP')
    pxp = Path(paths[0]); expected = ordinary.PXPFileSHA256.unique()
    if len(expected) != 1 or sha(pxp) != expected[0]:
        raise ValueError('230925 original source hash differs from accepted R7')
    inputs.append(dict(Path=str(pxp), SHA256=sha(pxp), Role='READ_ONLY_ACCEPTED_PXP_VOLTAGE_STATES'))
    wanted = set(ordinary.PXPWave); arrays = {}
    for record in iter_pxp(pxp):
        if record['type'] != 'wave':
            continue
        wave = record['wave']
        if wave.full_path in wanted:
            if wave.full_path in arrays:
                raise ValueError('Duplicate exact accepted PXP path')
            arrays[wave.full_path] = (wave.x_values(), np.asarray(wave.data, float))
    if set(arrays) != wanted:
        raise ValueError('Missing accepted 230925 PXP voltage identity')
    recovered = r7/'03_230925_recovery/230925_DH10Hz10_repeat2_recovery.npz'
    inputs.append(dict(Path=str(recovered), SHA256=sha(recovered), Role='ACCEPTED_R7_GENUINE_DH10HZ10_REPEAT2'))
    with np.load(recovered) as archive:
        arrays['R7_RECOVERED_DAT_SERIES9'] = (archive['time'], archive['recovered_voltage'])
    return arrays


def run(args):
    args.output.mkdir(parents=True, exist_ok=False)
    source_table = args.input/'trial_features.csv'
    primary_table = args.input/'per_trial_metric_eligibility.csv'
    trace = pd.read_csv(source_table, dtype={'DateCode':str}, low_memory=False)
    trace = trace[trace.Domain.eq('VoltagePXP') & trace.AnimalID.isin(ANIMALS)].copy()
    if trace.duplicated(KEYS).any() or set(trace.AnimalID) != set(ANIMALS):
        raise ValueError('Noise sensitivity needs unique admitted trial identities from all three animals')
    primary = pd.read_csv(primary_table, dtype={'DateCode':str}, low_memory=False)
    primary = primary[primary.Domain.eq('VoltagePXP') & primary.AnimalID.isin(ANIMALS) & primary.Metric.isin(METRICS)].copy()
    primary['Eligible'] = [strict_bool(v, field='Eligible') for v in primary.Eligible]
    inputs = [dict(Path=str(path), SHA256=sha(path), Role=role) for path,role in
              [(source_table,'ACCEPTED_CURRENT_TRIAL_FEATURES'), (primary_table,'ACCEPTED_PRIMARY_METRIC_GATES')]]
    original = load_230925(trace[trace.AnimalID.eq(ANIMALS[0])], args.r7, inputs)
    alternatives, comparisons, arrays, equivalence = [], [], {}, []
    for animal, g in trace.groupby('AnimalID', sort=True):
        archive_path = args.extraction/'animals'/animal/'selected_waveforms.npz'
        if animal != ANIMALS[0]:
            inputs.append(dict(Path=str(archive_path), SHA256=sha(archive_path), Role='ACCEPTED_R9_SELECTED_VOLTAGE_ARRAYS'))
            archive = np.load(archive_path)
        else:
            archive = None
        try:
            for row in g.sort_values(['Region','ProtocolID','Repeat']).to_dict('records'):
                identity = {k:row[k] for k in KEYS}
                key = f"VoltagePXP__{row['Region']}__{row['ProtocolID']}__{int(row['Repeat'])}"
                if archive is not None:
                    y, t = archive[key], archive[key+'__time']
                else:
                    t, y = original[row['PXPWave']]
                t, y = np.asarray(t,float), np.asarray(y,float)
                if t.shape != y.shape or t.ndim != 1 or not np.all(np.diff(t)>0):
                    raise ValueError('Selected voltage has invalid timebase/shape')
                if array_sha(y) != row['SourceWaveSHA256']:
                    raise ValueError('Selected voltage differs from accepted source SHA256')
                cfg = p.make_config(ROOT/'Kabeer_data', args.output, float(row['StimOnset_s']), row['ProtocolID'])
                standard = p.feature_row(t, y, cfg)
                for metric in METRICS:
                    if metric == 'UndershootPresence':
                        continue
                    a, b = number(standard.get(metric)), number(row.get(metric))
                    same = (not np.isfinite(a) and not np.isfinite(b)) or np.isclose(a,b,rtol=1e-9,atol=1e-11)
                    equivalence.append(identity | dict(Metric=metric, AcceptedValue=b, RecomputedValue=a, Same=bool(same)))
                    if not same:
                        raise ValueError(f'Unchanged primary feature differs: {animal}/{key}/{metric}')
                alternate_y = binomial100(y)
                if len(alternate_y) != len(y):
                    raise AssertionError('Binomial sensitivity must not resample/downsample')
                alternate = p.feature_row(t, alternate_y, cfg)
                evidence = smoothing_comparison(standard, alternate)
                required = ('PeakAmplitude','EF_AccumulationOverClearance','RiseTime_25_75_s','DecayTime_75_25_s')
                valid = all(np.isfinite(number(record.get(name))) and number(record.get(name))>0
                            for record in (standard,alternate) for name in required)
                evidence['SmoothingEvidenceStatus'] = ('STABLE' if evidence['SmoothingStabilityPassed'] else 'UNSTABLE') if valid else 'INVALID_METRIC'
                if not valid:
                    evidence['SmoothingStabilityPassed'] = pd.NA
                alternatives.append(row | alternate | evidence | dict(
                    ExtractionStatus='SUCCESS', ExtractionError='',
                    Sensitivity='ADDITIONAL_BINOMIAL100_VOLTAGE_NO_PRIMARY_RESCUE',
                    AnalysisInputState='BINOMIAL100_ON_APPROVED_SELECTED_VOLTAGE',
                    AnalysisFilter='BINOMIAL100_THEN_EXISTING_HAMPEL_MEDIAN_1.5Hz_FILTER_ONCE',
                    AlternateWaveSHA256=array_sha(alternate_y), PhysicalAdmission=False))
                comparisons.append(identity | evidence | dict(Samples=len(y), SamplingHz=1/np.median(np.diff(t)),
                    SourceWaveSHA256=array_sha(y), AlternateWaveSHA256=array_sha(alternate_y),
                    SourceFile=row['PXPFile'], SourceWave=row['PXPWave'],
                    Unit='V', Resampled=False, HistoricalSmoothingReapplied=False))
                full_key = animal+'__'+key
                arrays[full_key] = alternate_y; arrays[full_key+'__time'] = t
        finally:
            if archive is not None:
                archive.close()
        print(json.dumps(dict(AnimalID=animal, NProcessedTrials=len(g))), flush=True)
    alt_trace = pd.DataFrame(alternatives)
    alt = metric_eligibility(alt_trace, allowed_zts=(3,8,15))
    alt['AlternativeMetricQCPassed'] = alt.Eligible
    old = primary[KEYS+['Metric','Value','Eligible','Reason']].rename(columns={k:'Original'+k for k in ['Value','Eligible','Reason']})
    alt = alt.merge(old, on=KEYS+['Metric'], validate='one_to_one')
    alt['CandidateWouldPassButPrimaryFailed'] = alt.Eligible & ~alt.OriginalEligible
    alt['Eligible'] = alt.Eligible & alt.OriginalEligible
    alt.loc[~alt.OriginalEligible, 'Reason'] = 'ORIGINAL_PRIMARY_METRIC_FAILED_NO_RESCUE'
    alt['DeltaValue_AlternateMinusPrimary'] = alt.Value-alt.OriginalValue
    alt['RelativeChange'] = alt.DeltaValue_AlternateMinusPrimary/alt.OriginalValue.replace(0,np.nan)
    alt['PhysicalAdmission'] = False
    if len(alt) != len(alt_trace)*len(METRICS):
        raise AssertionError('Incomplete alternative metric table')
    alt_trace.to_csv(args.output/'alternate_trial_features.csv',index=False)
    alt.to_csv(args.output/'alternate_metric_eligibility.csv',index=False)
    pd.DataFrame(comparisons).to_csv(args.output/'smoothing_evidence.csv',index=False)
    pd.DataFrame(equivalence).to_csv(args.output/'unchanged_primary_feature_equivalence.csv',index=False)
    pd.DataFrame(inputs).to_csv(args.output/'input_sha256.csv',index=False)
    np.savez_compressed(args.output/'alternate_voltage_waveforms.npz',**arrays)
    summary = alt.groupby(['AnimalID','Region','Metric'],dropna=False).agg(
        NOriginalEligible=('OriginalEligible','sum'), NAlternateEligible=('Eligible','sum'),
        NAlternativeQCPassed=('AlternativeMetricQCPassed','sum'),
        MaxAbsoluteChange=('DeltaValue_AlternateMinusPrimary',lambda x:float(x.abs().max())),
        MaxAbsoluteRelativeChange=('RelativeChange',lambda x:float(x.abs().max()))).reset_index()
    summary.to_csv(args.output/'metric_change_summary.csv',index=False)
    status = dict(SelectedTrials=len(alt_trace), Animals=list(ANIMALS), VoltageOnly=True,
        OriginalHistoricalSmoothReapplied=False, ResampledOrDownsampled=False,
        OldOutputsChanged=False, PhysicalAdmission=False,
        NPrimaryMetricRecords=len(alt), NOriginalEligible=int(alt.OriginalEligible.sum()),
        NAlternativeEligible=int(alt.Eligible.sum()),
        NPrimaryFailedAlternativePassNotRescued=int(alt.CandidateWouldPassButPrimaryFailed.sum()),
        SmoothingEvidenceCounts=pd.DataFrame(comparisons).SmoothingEvidenceStatus.value_counts().to_dict(),
        BinomialImplementation='EXISTING_100_TAP_BINOMIAL_N99_REFLECT_FFT_CONVOLUTION',
        Purpose='PRESPECIFIED_NOISE_PROCESSING_SENSITIVITY_NOT_PRIMARY_SOURCE_REPLACEMENT')
    (args.output/'STATUS.json').write_text(json.dumps(status,indent=2))
    print(json.dumps(status,indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',type=Path,required=True)
    parser.add_argument('--extraction',type=Path,required=True)
    parser.add_argument('--r7',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    run(parser.parse_args())
