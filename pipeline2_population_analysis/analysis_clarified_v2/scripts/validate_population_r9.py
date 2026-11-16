#!/usr/bin/env python3
"""Independent NumPy/table audit of R9; never reads scientific recordings.

No aggregation, feature, challenge-fitting, reference or inference function is
imported from the production pipeline.  The October policy and saved table
contracts are checked directly.  This audits numerical/interface consistency,
not physical calibration, raw waveform reconstruction or statistical power.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import re

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
DEFAULT_POLICY = ROOT/'updated_handover/KABEER_RESOLVED_DATA_LEDGER_2026-10-13.csv'
DOMAINS = ('HistoricalAppliedK', 'VoltagePXP')
PRIMARY = ('2.5Hz_40s', '5Hz_20s', '10Hz_10s', '10Hz_30s')
GROUP = ['Condition', 'ZT', 'DateCode', 'AnimalID', 'Region', 'ProtocolID', 'Domain']
TRACE = GROUP + ['Repeat']
ANIMAL_REGION = ['Domain', 'Condition', 'ZT', 'AnimalID', 'Region']
EF = 'EF_AccumulationOverClearance'
CORE = ['PeakAmplitude', 'RiseTime_25_75_s', 'DecayTime_75_25_s', 'AccumulationRate_25_75',
        'ClearanceRate_75_25', EF, 'LogEF_AccumulationOverClearance', 'T1e_Direct_s', 'TauDecay_s',
        'PositiveExposure', 'PositiveExposurePerPeak_s', 'UndershootPresence', 'UndershootMagnitude', 'UndershootPerPeak']
SUPPLEMENTAL = ['TimeToPeakFromStim_s', 'T50_Direct_s', 'BuskilaAccumulationRate_10_90',
                'BuskilaClearanceRate_90_10', 'PeakOverTau_ClearanceRate', 'NegativeExposureMagnitude',
                'AUC_NegativePositive_Ratio_Fixed', 'EBF_AccumulationDominance', 'ReturnDelayFromPeak_s']
MODEL_SPECS = {
    'Robustness': ('PeakAmplitude', EF),
    'ClearanceAmplitude': ('PeakAmplitude', 'ClearanceRate_75_25'),
    'ClearanceRise': ('AccumulationRate_25_75', 'ClearanceRate_75_25'),
    'WallraffRecoveryAmplitude': ('PeakAmplitude', 'T1e_Direct_s'),
    'BuskilaClearanceAmplitude_90_10': ('PeakAmplitude', 'BuskilaClearanceRate_90_10'),
    'AccumulationClearance_10_90': ('BuskilaAccumulationRate_10_90', 'BuskilaClearanceRate_90_10'),
}


def read(path):
    return pd.read_csv(path, dtype={'DateCode': str, 'AnimalID': str, 'RepeatIDsUsed': str}, low_memory=False)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def declared_family_adjustment(pvalues, method):
    """Independent standard adjustment; unestimable declared hypotheses are p=1."""
    original = np.asarray(pvalues, float)
    p = np.where(np.isfinite(original), original, 1.)
    order = np.argsort(p, kind='stable'); ordered = p[order]; m = len(p)
    if method == 'HOLM':
        adjusted = np.maximum.accumulate(ordered*(m-np.arange(m)))
    else:
        assert method == 'BH_FDR'
        adjusted = np.minimum.accumulate((ordered*m/(np.arange(m)+1))[::-1])[::-1]
    expected = np.empty(m); expected[order] = np.minimum(adjusted, 1.)
    expected[~np.isfinite(original)] = np.nan
    return expected


def flag(value, optional=False):
    # Deliberately independent of kbuffer_full.ingress.strict_bool.
    if pd.isna(value) or isinstance(value, str) and not value.strip():
        if optional:
            return None
        raise AssertionError('Required Boolean is missing')
    if isinstance(value, str):
        value = value.strip().lower()
        if value in ['true', '1']:
            return True
        if value in ['false', '0']:
            return False
    elif isinstance(value, (bool, np.bool_, int, float, np.integer, np.floating)) and value in [0, 1]:
        return bool(value)
    raise AssertionError(f'Malformed Boolean {value!r}')


def required_flags(frame, field='Eligible'):
    assert field in frame, f'Missing required {field}'
    return frame[field].map(flag).astype(bool)


def close(actual, expected, *, context='', rtol=1e-9, atol=1e-11):
    a, b = np.asarray(actual, float), np.asarray(expected, float)
    assert a.shape == b.shape, f'{context}: shape mismatch {a.shape} != {b.shape}'
    assert np.allclose(a, b, rtol=rtol, atol=atol, equal_nan=True), f'{context}: numerical mismatch'
    valid = np.isfinite(a) & np.isfinite(b)
    return float(np.max(np.abs(a[valid]-b[valid]))) if valid.any() else 0.


def expected_policy(policy_path=DEFAULT_POLICY):
    p = read(policy_path)
    assert len(p) == 47 and not p.AnimalID.duplicated().any(), 'Policy candidate identity mismatch'
    included = p.FinalPrimaryInclude.map(flag)
    assert set(p.loc[~included, 'AnimalID']) == {'Control_ZT3_250401', 'Epileptic_ZT8_240515'}
    p = p[included].copy()
    assert len(p) == 45
    counts = p.groupby(['Condition', 'ZT']).size().to_dict()
    assert counts == {('Control', 3): 7, ('Control', 8): 8, ('Control', 15): 6,
                      ('Epileptic', 3): 6, ('Epileptic', 8): 8, ('Epileptic', 15): 10}
    rows = []
    for r in p.to_dict('records'):
        for region in r['ExpectedRegions'].split(';'):
            for protocol in PRIMARY:
                for domain in DOMAINS:
                    rows.append({k: r[k] for k in ['Condition', 'ZT', 'DateCode', 'AnimalID']} |
                                dict(Region=region, ProtocolID=protocol, Domain=domain))
    expected = pd.DataFrame(rows)
    assert len(expected) == 704
    assert len(expected[ANIMAL_REGION].drop_duplicates()) == 176
    return p, expected


def assert_identities(frame, policy, name):
    required = {'Domain', 'Condition', 'ZT', 'AnimalID', 'Region'}
    assert required <= set(frame), f'{name}: identity fields missing'
    assert not frame[list(required)].isna().any().any(), f'{name}: missing identity'
    p = policy.set_index('AnimalID')
    assert set(frame.AnimalID) <= set(p.index), f'{name}: excluded/orphan animal admitted'
    assert set(frame.Domain) <= set(DOMAINS), f'{name}: domain conflict'
    for r in frame.itertuples():
        a = p.loc[r.AnimalID]
        assert r.Condition == a.Condition and int(r.ZT) == int(a.ZT), f'{name}: identity mismatch'
        assert r.Region in a.ExpectedRegions.split(';'), f'{name}: unexpected/singleton region'
        if 'DateCode' in frame:
            assert str(r.DateCode) == str(a.DateCode), f'{name}: date identity mismatch'
        if 'ProtocolID' in frame:
            assert r.ProtocolID in PRIMARY or r.ProtocolID == 'MULTI_PROTOCOL', f'{name}: nonprimary protocol'
    for field in ['PhysicalAdmission', 'PhysicalCalibrationValidated', 'CalibrationValid', 'CalibrationValidated']:
        if field in frame:
            assert not any(flag(v, optional=True) is True for v in frame[field]), f'{name}: physical admission asserted'


def _selected_groups(eligibility):
    selected = eligibility[eligibility.Eligible].copy()
    return {key: q.sort_values('Repeat') for key, q in selected.groupby(GROUP+['Metric'], sort=False)}


def metric_semantics(frame, *, trial_level=False):
    dimensionless = {EF, 'LogEF_AccumulationOverClearance', 'UndershootPresence', 'UndershootPerPeak',
                     'AUC_NegativePositive_Ratio_Fixed', 'EBF_AccumulationDominance'}
    rates = {'AccumulationRate_25_75', 'ClearanceRate_75_25', 'BuskilaAccumulationRate_10_90',
             'BuskilaClearanceRate_90_10', 'PeakOverTau_ClearanceRate'}
    amplitudes = {'PeakAmplitude', 'UndershootMagnitude'}
    exposure = {'PositiveExposure', 'NegativeExposureMagnitude'}
    strictly_positive = rates | {EF, 'PeakAmplitude', 'RiseTime_25_75_s', 'DecayTime_75_25_s', 'T1e_Direct_s', 'TauDecay_s', 'T50_Direct_s', 'ReturnDelayFromPeak_s'}
    for (domain, metric), q in frame.groupby(['Domain', 'Metric'], sort=False):
        base = 'hKU' if domain == 'HistoricalAppliedK' else 'V'
        expected = 'dimensionless' if metric in dimensionless else base+'/s' if metric in rates else base if metric in amplitudes else base+'*s' if metric in exposure else 's'
        assert q.Units.eq(expected).all(), f'Metric/domain unit mismatch {domain}/{metric}'
        valid = q[q.Eligible].Value.to_numpy(float)
        if metric in strictly_positive:
            assert (valid > 0).all(), f'Nonpositive admitted {metric}'
        if metric == 'UndershootPresence':
            if trial_level:
                assert np.isin(valid, [0, 1]).all(), 'Trial undershoot presence is not binary'
            else:
                assert ((valid >= 0) & (valid <= 1)).all(), 'Animal mean undershoot presence is not a fraction'
        if metric == 'EBF_AccumulationDominance':
            assert ((valid > -1) & (valid < 1)).all(), 'EBF outside its defined range'


def aggregation_checks(animals, eligibility, trace, expected):
    assert not animals.duplicated(GROUP+['Metric']).any(), 'Duplicate animal-protocol metric'
    assert not eligibility.duplicated(TRACE+['Metric']).any(), 'Duplicate trial-metric identity'
    assert not trace.duplicated(TRACE).any(), 'Duplicate source-trial identity'
    assert set(CORE+SUPPLEMENTAL) <= set(animals.Metric), 'Missing core/supplemental endpoint interface'
    expected_keys = set(map(tuple, expected[GROUP].to_numpy()))
    for (domain, metric), q in animals.groupby(['Domain', 'Metric'], sort=True):
        observed = set(map(tuple, q[GROUP].to_numpy()))
        domain_expected = {key for key in expected_keys if key[-1] == domain}
        assert observed == domain_expected, f'{domain}/{metric}: missing or extra design slot'
        assert len(q) == 352 and q.AnimalID.nunique() == 45
        assert len(q[ANIMAL_REGION].drop_duplicates()) == 88
    eligible = required_flags(eligibility)
    eligibility = eligibility.copy(); eligibility['Eligible'] = eligible
    animals = animals.copy(); animals['Eligible'] = required_flags(animals)
    metric_semantics(eligibility, trial_level=True)
    metric_semantics(animals)
    assert np.isfinite(eligibility.loc[eligible, 'Value']).all(), 'Nonfinite admitted trial metric'
    assert np.isfinite(animals.loc[animals.Eligible, 'Value']).all(), 'Nonfinite admitted animal metric'
    assert animals.loc[~animals.Eligible, 'Value'].isna().all(), 'Unusable animal metric fabricated as a scalar'
    assert animals.loc[~animals.Eligible, 'MissingReason'].fillna('').str.strip().ne('').all(), 'Missing NA reason'
    selected = _selected_groups(eligibility)
    available = eligibility.groupby(GROUP+['Metric']).size().to_dict()
    recorded = trace[trace.ExtractionStatus.isin(['SUCCESS', 'FAILED'])].groupby(GROUP).size().to_dict()
    max_error, singleton_count = 0., 0
    for r in animals.itertuples():
        key = tuple(getattr(r, k) for k in GROUP) + (r.Metric,)
        s = selected.get(key)
        values = s.Value.to_numpy(float) if s is not None else np.array([])
        n = len(values)
        expected_value = (float(np.exp(np.log(values).mean())) if r.Metric == EF else float(values.mean())) if n else np.nan
        max_error = max(max_error, close(r.Value, expected_value, context=f'aggregate {key}'))
        assert int(r.NTrials) == int(r.NEligibleTrials) == n, 'Technical count mismatch'
        assert bool(r.Eligible) == (n >= 1), 'One-valid-trial policy violated'
        assert r.MetricStatus == ('ESTIMATED' if n else 'NOT_ESTIMABLE'), 'Finite/NA status mismatch'
        if n == 1:
            singleton_count += 1
        ids = ';'.join(str(int(v)) for v in s.Repeat) if s is not None else ''
        actual_ids = str(r.RepeatIDsUsed) if pd.notna(r.RepeatIDsUsed) else ''
        assert actual_ids == ids, 'Selected technical-repeat IDs mismatch'
        assert int(r.NTrialEligibilityRecords) == available.get(key, 0), 'Trial eligibility record count mismatch'
        assert int(r.NRecordedTrials) == recorded.get(key[:-1], 0), 'Recorded source count mismatch'
        assert n <= int(r.NRecordedTrials) <= 2, 'Technical trial count exceeds source design'
        sd = float(values.std(ddof=1)) if n >= 2 else np.nan
        max_error = max(max_error, close(r.TechnicalSD, sd, context='technical SD'),
                        close(r.TechnicalSE, sd/np.sqrt(n) if n >= 2 else np.nan, context='technical SE'))
        if 'TechnicalLogSD' in animals:
            logsd = float(np.log(values).std(ddof=1)) if n >= 2 and (values > 0).all() else np.nan
            max_error = max(max_error, close(r.TechnicalLogSD, logsd, context='technical log SD'))
        if r.Metric == EF and n:
            assert (values > 0).all()
    return dict(MaximumAggregateOrTechnicalError=max_error, OneValidTrialAnimalProtocolMetrics=singleton_count,
                AnimalProtocolMetricRows=len(animals), MetricCount=int(animals.Metric.nunique()))


def ef_checks(eligibility):
    e = eligibility.pivot(index=TRACE, columns='Metric', values=['Value', 'Eligible'])
    good = e[('Eligible', EF)].map(flag)
    q = e.loc[good, 'Value'].apply(pd.to_numeric, errors='raise')
    assert (q[['RiseTime_25_75_s', 'DecayTime_75_25_s', 'AccumulationRate_25_75', 'ClearanceRate_75_25', EF]] > 0).all().all()
    error1 = close(q[EF], q.AccumulationRate_25_75/q.ClearanceRate_75_25, context='trial EF rate identity', rtol=1e-8)
    error2 = close(q[EF], q.DecayTime_75_25_s/q.RiseTime_25_75_s, context='trial EF time identity', rtol=1e-8)
    if 'LogEF_AccumulationOverClearance' in q:
        close(q.LogEF_AccumulationOverClearance, np.log(q[EF]), context='trial logEF identity', rtol=1e-8)
    return dict(EligibleEFTrials=len(q), MaximumEFRateIdentityError=error1, MaximumEFTimeIdentityError=error2)


def joint_and_slope_checks(eligibility, protocols, fits, reference):
    by_trace = eligibility.pivot(index=TRACE, columns='Metric', values=['Value', 'Eligible'])
    model_rows = {}
    max_joint_error, max_slope_error, estimated = 0., 0., 0
    assert set(fits.Model) == set(MODEL_SPECS), 'Missing/extra challenge model'
    assert len(fits) == 2*88*len(MODEL_SPECS), 'Challenge model universe dropped animals'
    assert not fits.duplicated(ANIMAL_REGION+['Model']).any()
    for r in protocols.itertuples():
        xname, yname = MODEL_SPECS[r.Model]
        key = tuple(getattr(r, k) for k in GROUP)
        try:
            q = by_trace.loc[key]
        except KeyError:
            q = pd.DataFrame(columns=by_trace.columns)
        if len(q):
            good = q[('Eligible', xname)].map(flag) & q[('Eligible', yname)].map(flag)
            q = q[good]
        n = len(q)
        ids = ';'.join(str(int(v)) for v in sorted(q.index)) if n else ''
        assert int(r.NEligibleTrials) == n, 'Joint predictor/response trial-count mismatch'
        actual_ids = str(r.RepeatIDsUsed) if pd.notna(r.RepeatIDsUsed) else ''
        assert actual_ids == ids, 'Joint predictor/response trial IDs differ'
        assert flag(r.ExtensionUsable) == (n >= 1), 'Joint one-trial policy mismatch'
        for metric in [xname, yname]:
            vals = q[('Value', metric)].to_numpy(float) if n else np.array([])
            value = (float(np.exp(np.log(vals).mean())) if metric == EF else float(vals.mean())) if n else np.nan
            max_joint_error = max(max_joint_error, close(getattr(r, metric), value, context=f'joint {r.Model}/{metric}'))
        if n:
            model_rows.setdefault(tuple(getattr(r, k) for k in ANIMAL_REGION)+(r.Model,), []).append(r)
    for r in fits.itertuples():
        key = tuple(getattr(r, k) for k in ANIMAL_REGION)+(r.Model,)
        rows = model_rows.get(key, [])
        assert int(r.NProtocolPoints) == len(rows), 'Challenge protocol n mismatch'
        if r.FitStatus != 'ESTIMATED':
            assert pd.isna(r.SignedSlope), 'Non-estimable challenge contains an admitted slope'
            continue
        estimated += 1
        assert len(rows) >= 3 and len({row.ProtocolID for row in rows}) == len(rows), 'Challenge needs >=3 distinct primary protocols'
        xname, yname = MODEL_SPECS[r.Model]
        x = np.log([float(getattr(row, xname)) for row in rows])
        y = np.log([float(getattr(row, yname)) for row in rows])
        xc, yc = x-x.mean(), y-y.mean()
        assert np.dot(xc, xc) > 0
        slope = float(np.dot(xc, yc)/np.dot(xc, xc))
        max_slope_error = max(max_slope_error, close(r.SignedSlope, slope, context=f'NumPy slope {key}', rtol=1e-9))
        intercept = float(y.mean()-slope*x.mean())
        max_slope_error = max(max_slope_error, close(r.InterceptAtReference, intercept, context='slope intercept'))
        if r.Model == 'Robustness':
            close(r.RobustnessAbsSlope, abs(slope), context='absolute robustness slope')
    assert len(reference) == 2*352*2, 'Joint healthy-reference input dropped design slots'
    assert not reference.duplicated(GROUP+['Metric']).any()
    assert set(reference.Metric) == {'PeakAmplitude', 'T1e_Direct_s'}
    for key, q in reference.groupby(GROUP, sort=False):
        try:
            t = by_trace.loc[key]
        except KeyError:
            t = pd.DataFrame(columns=by_trace.columns)
        if len(t):
            t = t[t[('Eligible', 'PeakAmplitude')].map(flag) & t[('Eligible', 'T1e_Direct_s')].map(flag)]
        n = len(t)
        for row in q.itertuples():
            expected = float(t[('Value', row.Metric)].mean()) if n else np.nan
            close(row.Value, expected, context='reference joint-trial value')
            assert flag(row.Eligible) == (n >= 1) and int(row.NTrials) == n
            wanted = ';'.join(str(int(v)) for v in sorted(t.index)) if n else ''
            actual = str(row.RepeatIDsUsed) if pd.notna(row.RepeatIDsUsed) else ''
            assert wanted == actual, 'Reference peak/time trial sets differ'
    return dict(EstimatedChallengeFits=estimated, MaximumJointAggregateError=max_joint_error,
                MaximumNumPySlopeOrInterceptError=max_slope_error, JointReferenceRows=len(reference))


def provenance_checks(animals, eligibility, trace, ledger):
    # Frozen R7/R9 extraction retains its original field names. The analysis
    # driver exposes this explicit metadata crosswalk; verify it independently
    # rather than requiring a rewrite of the preserved source ledger.
    ledger = ledger.copy()
    alias_counts = {}
    for canonical, legacy in [('SourceFile', 'SelectedSourceDataFile'),
                              ('SourceSHA256', 'SelectedSourceDataFileSHA256')]:
        if canonical in ledger and legacy in ledger:
            missing = ledger[canonical].isna() | ledger[canonical].astype(str).str.strip().eq('')
            usable = missing & ledger[legacy].notna() & ledger[legacy].astype(str).str.strip().ne('')
            alias_counts[canonical] = int(usable.sum())
            ledger.loc[usable, canonical] = ledger.loc[usable, legacy]
    reused_file_crosswalk = 0
    if 'ReusedR7FeatureFile' in ledger:
        for name, q in ledger[ledger.ReusedR7FeatureFile.notna()].groupby('ReusedR7FeatureFile'):
            saved = read(name)
            assert set(q.ReusedR7FeatureFileSHA256) == {sha(name)}, 'Accepted R7 feature file changed'
            saved = saved.set_index(TRACE)
            for idx, row in q.iterrows():
                original = saved.loc[tuple(row[k] for k in TRACE)]
                for canonical, legacy in [('SourceFile', 'SelectedSourceDataFile'),
                                          ('SourceSHA256', 'SelectedSourceDataFileSHA256')]:
                    if pd.isna(ledger.loc[idx, canonical]) or not str(ledger.loc[idx, canonical]).strip():
                        assert legacy in original and pd.notna(original[legacy]), 'Preserved R7 selected-source provenance missing'
                        ledger.loc[idx, canonical] = original[legacy]
                        reused_file_crosswalk += 1
    if {'CalibrationExpression', 'SelectedExpression'} <= set(ledger):
        missing = ledger.CalibrationExpression.isna() | ledger.CalibrationExpression.astype(str).str.strip().eq('')
        historical = ledger.Domain.eq('HistoricalAppliedK')
        usable = missing & historical & ledger.SelectedExpression.notna()
        alias_counts['CalibrationExpressionFromSelectedExpression'] = int(usable.sum())
        ledger.loc[usable, 'CalibrationExpression'] = ledger.loc[usable, 'SelectedExpression']
    selected_keys = eligibility[eligibility.Eligible][TRACE].drop_duplicates()
    selected = selected_keys.merge(trace, on=TRACE, validate='one_to_one', how='left', indicator=True)
    assert selected._merge.eq('both').all(), 'Admitted metric lacks a selected source trace'
    assert not ledger.duplicated(TRACE).any(), 'Source ledger duplicate identity'
    source = selected.merge(ledger, on=TRACE, suffixes=('', '_Ledger'), validate='one_to_one', how='left', indicator='LedgerMatch')
    assert source.LedgerMatch.eq('both').all(), 'Admitted source absent from adjudication ledger'
    required_source = ['SourceFile', 'SourceSHA256', 'PXPFile', 'PXPFileSHA256', 'SourceWaveSHA256']
    for column in required_source:
        assert column in source, f'Selected source missing canonical provenance field {column}'
        assert source[column].notna().all(), f'Selected source has missing {column}'
        if 'SHA256' in column:
            assert source[column].astype(str).str.fullmatch('[0-9a-f]{64}').all(), f'Malformed {column}'
        else:
            assert source[column].map(lambda x: Path(x).is_file()).all(), f'Source path missing: {column}'
        if column+'_Ledger' in source:
            assert source[column].astype(str).eq(source[column+'_Ledger'].astype(str)).all(), f'Ledger/source mismatch {column}'
    missing_canonical_expression = 0
    for row in source.itertuples():
        if row.Domain == 'HistoricalAppliedK':
            assert flag(row.PhysicalCalibrationValidated) is False and flag(row.CalibrationValid) is False, 'Historical physical-state evidence missing/conflicting'
            assert flag(row.SourceIdentityVerified), 'Historical source identity unverified'
            assert flag(row.HistoricalTransformationReproduced) or flag(row.DerivedTransformationVerified), 'Historical transform unsupported'
            expression = row.CalibrationExpression
            if pd.isna(expression) or not str(expression).strip():
                expression = getattr(row, 'CalibrationExpression_Ledger', np.nan)
                missing_canonical_expression += 1
            assert pd.notna(expression) and str(expression).strip(), 'Missing historical equation lineage'
        else:
            assert flag(row.SourceVerified), 'Voltage source unverified'
        if row.DateCode in {'240430', '240502'}:
            assert row.Condition == 'Control' and int(row.ZT) == 3 and flag(row.Sham) and flag(row.PreBariumVerified), 'Sham/post-barium source conflict'
        assert row.SourceDecision != 'REJECT_DUPLICATED_TRIAL_ARRAY'
    duplicated = source.duplicated(['Domain', 'AnimalID', 'Region', 'SourceWaveSHA256'], keep=False)
    assert not duplicated.any(), 'Identical source waveform counted as multiple admitted technical trials'
    lookup = trace.set_index(TRACE)
    lineage_rows = 0
    missing_lineage_fields = {}
    for row in animals.itertuples():
        records = json.loads(row.SelectedTrialProvenance_JSON)
        assert len(records) == int(row.NTrials), 'Aggregate source-lineage trial count mismatch'
        for item in records:
            key = tuple(getattr(row, k) for k in GROUP)+(int(item['Repeat']),)
            original = lookup.loc[key]
            for field in ['SourceFile', 'SourceSHA256', 'PXPFile', 'PXPFileSHA256', 'SourceWaveSHA256', 'SourceDecision']:
                if item.get(field) is None and pd.notna(original[field]):
                    missing_lineage_fields[field] = missing_lineage_fields.get(field, 0)+1
                else:
                    assert item.get(field) == original[field], f'Conflicting aggregate lineage {field}'
            lineage_rows += 1
    # Explicit author-adjudicated source cases stay intact.
    recover = source[source.AnimalID.eq('Control_ZT3_230925') & source.Region.eq('DH') & source.ProtocolID.eq('10Hz_10s') & source.Repeat.eq(2)]
    assert not recover.empty and recover.SourceDecision.eq('AUTHORIZED_ACQUISITION_RECOVERY').all()
    assert recover.SourceFile.str.endswith('slice1_DHC.dat').all(), 'Recovered repeat re-labelled as original PXP duplicate'
    badedit = eligibility[eligibility.AnimalID.eq('Epileptic_ZT3_250127') & eligibility.Region.eq('VH') & eligibility.ProtocolID.eq('10Hz_10s') & eligibility.Repeat.eq(2) & eligibility.Domain.eq('HistoricalAppliedK')]
    assert not badedit.Eligible.any(), 'Unresolved historical double division entered primary analysis'
    return dict(AdmittedUniqueSourceTrials=len(source), AggregateSelectedLineageRecords=lineage_rows,
                SourceFilesCheckedByExistenceOnly=int(source.SourceFile.nunique()),
                ExplicitFrozenSourceSchemaAliasRows=alias_counts,
                CanonicalSourceFieldsRecoveredFromPreservedR7FeatureFields=reused_file_crosswalk,
                CanonicalHistoricalExpressionMissingAdmittedTraceRows=missing_canonical_expression,
                AggregateCanonicalLineageMissingFields=missing_lineage_fields,
                MetadataInterfaceStatus='QUALIFIED_CANONICAL_METADATA_OVERLAY_REQUIRED' if missing_canonical_expression or missing_lineage_fields else 'COMPLETE_CANONICAL_PROVENANCE',
                RawRecordingsDecoded=False, PhysicalCalibrationCertified=False)


def inference_checks(folder, animals):
    summaries_path = folder/'group_summaries.csv'
    contrasts_path = folder/'contrasts.csv'
    assert summaries_path.is_file() and contrasts_path.is_file(), f'Inference tables not ready: {folder}'
    summary, contrasts = read(summaries_path), read(contrasts_path)
    summary_keys = ['Domain', 'Condition', 'ZT', 'Region', 'ProtocolID', 'Metric', 'Units']
    summary_groups = {key: q for key, q in animals.groupby(summary_keys, sort=False)}
    valid = animals[animals.Eligible]
    cell_keys = ['Domain', 'Metric', 'ProtocolID', 'Condition', 'ZT', 'Region']
    cell_lookup = {key: q.set_index('AnimalID').Value for key, q in valid.groupby(cell_keys, sort=False)}
    paired_keys = cell_keys[:-1]
    paired_lookup = {}
    for key, q in valid.groupby(paired_keys, sort=False):
        wide = q.pivot(index='AnimalID', columns='Region', values='Value')
        if {'DH', 'VH'} <= set(wide):
            wide = wide.dropna(subset=['DH', 'VH'])
            paired_lookup[key] = ((np.log(wide.VH)-np.log(wide.DH)) if key[1] == EF else (wide.VH-wide.DH))
    nsummary, max_error = 0, 0.
    for row in summary.itertuples():
        q = summary_groups[tuple(getattr(row, field) for field in summary_keys)]
        values = q[q.Eligible].Value.to_numpy(float)
        assert int(row.NExpectedAnimalRows) == len(q)
        assert int(row.NAnimals) == len(values) == q[q.Eligible].AnimalID.nunique()
        center = (float(np.exp(np.log(values).mean())) if row.Metric == EF else float(values.mean())) if len(values) else np.nan
        max_error = max(max_error, close(row.Center, center, context='group center'))
        assert int(row.NTechnicalTrials) == int(q.loc[q.Eligible, 'NTrials'].sum())
        nsummary += 1
    for row in contrasts.itertuples():
        ids = json.loads(row.AnimalsByCell_JSON)
        values = json.loads(row.CellValues_JSON)
        counts = json.loads(row.CellN_JSON)
        coefficients = json.loads(row.CellCoefficients_JSON)
        allids = set()
        for name, members in ids.items():
            assert len(members) == len(set(members)) == int(counts[name]) == len(values[name]), 'Inference counted trial/protocol rows as animals'
            allids.update(members)
            if 'paired' in row.AnalysisUnit.lower():
                assert not any(a in {'Epileptic_ZT3_240516', 'Epileptic_ZT8_250128'} for a in members), 'Unpaired singleton used in a paired contrast'
            label = re.fullmatch(r'(Control|Epileptic)@ZT(3|8|15)', name)
            assert label, 'Unrecognised animal inference cell label'
            condition, zt = label[1], int(label[2])
            key = (row.Domain, row.Metric, row.ProtocolID, condition, zt)
            if row.Region == 'VH-DH':
                wanted = paired_lookup[key].to_dict() if key in paired_lookup else {}
            else:
                q = cell_lookup.get(key+(row.Region,), pd.Series(dtype=float))
                wanted = (np.log(q) if row.Metric == EF else q).to_dict()
            assert set(members) == set(wanted), 'Inference cell omitted or invented eligible animals'
            max_error = max(max_error, close(values[name], [wanted[a] for a in members], context='independent inference cell values'))
        assert int(row.NAnimalsContributing) == len(allids)
        if all(counts.values()):
            estimate = sum(coefficients[name]*np.mean(values[name]) for name in counts)
            max_error = max(max_error, close(row.Estimate, estimate, context='contrast cell estimator'))
        else:
            assert pd.isna(row.Estimate), 'Empty contrast cell produced a scalar effect'
    finite_p = np.isfinite(contrasts.PValue)
    assert contrasts.loc[finite_p, 'PValue'].gt(0).all() and contrasts.loc[finite_p, 'PValue'].le(1).all(), 'Invalid/zero finite-sample P value'
    adjustment_error = 0.
    for (domain, family), g in contrasts.groupby(['Domain', 'MultiplicityFamily'], sort=False):
        assert g.FamilySizeDeclared.eq(len(g)).all(), 'Declared multiplicity family count mismatch'
        if family == 'PRIMARY_10HZ30_EF_15_WITHIN_ZT_CONTRASTS':
            assert len(g) == 15, 'Primary EF family must span all five contrasts at all three ZTs'
        q = g[np.isfinite(g.PValue)]
        assert g.FamilySizeEstimable.eq(len(q)).all(), 'Estimable multiplicity count mismatch'
        assert g.loc[~np.isfinite(g.PValue), 'AdjustedP'].isna().all()
        if len(q):
            expected = declared_family_adjustment(g.PValue, g.AdjustmentMethod.iloc[0])
            adjustment_error = max(adjustment_error, close(g.AdjustedP, expected, context='independent multiplicity adjustment'))
    return dict(GroupSummaryRows=nsummary, ContrastRows=len(contrasts), MaximumInferenceCenterOrContrastError=max_error,
                MaximumMultiplicityAdjustmentError=adjustment_error, FiniteSamplePValuesStrictlyPositive=True)


def validate(database, sources, policy_path=DEFAULT_POLICY, require_inference=False):
    policy, expected = expected_policy(policy_path)
    paths = {name: database/(name+'.csv') for name in ['animal_protocol_metrics', 'per_trial_metric_eligibility',
             'trial_features', 'animal_challenge_fits', 'joint_challenge_protocols', 'joint_peak_T1e_long', 'challenge_metric_long']}
    tables = {name: read(path) for name, path in paths.items()}
    ledger_path = sources/'source_decision_ledger.csv'
    ledger = read(ledger_path)
    for name, table in tables.items():
        assert_identities(table, policy, name)
        assert 'PhysicalAdmission' in table and table.PhysicalAdmission.map(flag).eq(False).all(), f'{name}: explicit false physical admission required'
        if 'Eligible' in table:
            table['Eligible'] = required_flags(table)
    assert_identities(ledger, policy, 'source_decision_ledger')
    a, e, t = tables['animal_protocol_metrics'], tables['per_trial_metric_eligibility'], tables['trial_features']
    result = dict(PolicySHA256=sha(policy_path), InputSHA256={str(path): sha(path) for path in paths.values()},
                  SourceLedgerSHA256=sha(ledger_path), BiologicalAnimals=45, AnimalRegionsPerDomain=88,
                  DesignProtocolSlotsPerDomain=352, AnalysisDomains=list(DOMAINS), Status='PASS')
    result['Aggregation'] = aggregation_checks(a, e, t, expected)
    result['EFIdentity'] = ef_checks(e)
    result['JointTrialsAndSlopes'] = joint_and_slope_checks(e, tables['joint_challenge_protocols'], tables['animal_challenge_fits'], tables['joint_peak_T1e_long'])
    result['SourceProvenance'] = provenance_checks(a, e, t, ledger)
    result['NumericalValidationStatus'] = 'PASS'
    if result['SourceProvenance']['MetadataInterfaceStatus'] != 'COMPLETE_CANONICAL_PROVENANCE':
        result['Status'] = 'QUALIFIED_NUMERICAL_PASS_METADATA_INTERFACE_GAPS'
    if require_inference:
        result['ProtocolInference'] = inference_checks(database/'protocol_inference', a)
        result['ChallengeInference'] = inference_checks(database/'challenge_inference', tables['challenge_metric_long'])
    result['ScopeLimits'] = ['metadata/numerical interface checks, not physical calibration certification',
                             'source paths/hashes crosschecked against saved ledger; raw recordings not opened',
                             'bootstrap intervals/permutation p-values not independently recomputed by this validator']
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--database', type=Path, required=True)
    parser.add_argument('--sources', type=Path, required=True)
    parser.add_argument('--policy', type=Path, default=DEFAULT_POLICY)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--require-inference', action='store_true')
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError('Refusing to overwrite an existing independent validation report')
    try:
        result = validate(args.database, args.sources, args.policy, args.require_inference)
    except Exception as exc:
        result = dict(Status='FAIL', ErrorType=type(exc).__name__, Error=str(exc),
                      Database=str(args.database), Sources=str(args.sources))
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(result, indent=2, default=str))
        raise
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, default=str))
    print(json.dumps(result, indent=2, default=str))


if __name__ == '__main__':
    main()
