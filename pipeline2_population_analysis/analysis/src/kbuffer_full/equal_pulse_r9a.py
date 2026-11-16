"""Equal-100-pulse challenge addendum using immutable R9 aggregates.

This module does no feature extraction, source admission, or population inference.
The original centered-log/intercept estimator is reused unchanged. Frozen trial
eligibility, rather than source-helper presence flags, proves the common trials.
"""
from __future__ import annotations

import json
import numpy as np
import pandas as pd

from .challenge_slopes import PRIMARY, _fit
from .ingress import strict_bool
from .population_analysis_r9 import (MODEL_SPECS, technical_challenge_uncertainty,
                                     validate_population_eligibility)
from .population_inference_r9 import challenge_to_long

EQUAL100 = ('2.5Hz_40s', '5Hz_20s', '10Hz_10s')
FAMILY = 'EQUAL100_TEMPORAL_PATTERN'
IDENTITY = ['Domain', 'Condition', 'ZT', 'DateCode', 'AnimalID', 'Region']
FITKEY = IDENTITY + ['Model']
PROOF = 'FROZEN_R9_METRIC_ELIGIBILITY_AND_EXACT_COMMON_TRIAL_AGGREGATION'


def _bools(values, field, optional=False):
    return pd.Series([strict_bool(v, field=field, optional=optional) for v in values],
                     index=values.index, dtype='boolean')


def _repeat_ids(value):
    if pd.isna(value) or str(value).strip() == '':
        return ()
    parts = str(value).split(';')
    if any(x not in {'1', '2'} for x in parts) or len(set(parts)) != len(parts):
        raise ValueError(f'Invalid technical trial IDs: {value!r}')
    return tuple(sorted(int(x) for x in parts))


def _independent_slope(g, x, y):
    lx = np.log(g[x].to_numpy(float)); ly = np.log(g[y].to_numpy(float))
    xc = lx - lx.mean()
    if np.ptp(xc) <= 64*np.finfo(float).eps*max(1., float(np.max(np.abs(lx)))):
        return np.nan
    return float(xc @ (ly-ly.mean()) / (xc @ xc))


def _validate_inputs(protocols, eligibility, mixed):
    p = protocols.copy(deep=True); e = validate_population_eligibility(eligibility.copy(deep=True))
    m = mixed.copy(deep=True)
    for name, frame, keys in [('protocol', p, FITKEY+['ProtocolID']), ('mixed fit', m, FITKEY)]:
        missing = set(keys)-set(frame)
        if missing: raise ValueError(f'Missing {name} identity: {sorted(missing)}')
        if frame.duplicated(keys).any(): raise ValueError(f'Duplicate {name} identity')
        if not frame.Domain.isin(['VoltagePXP', 'HistoricalAppliedK']).all():
            raise ValueError('Unknown analysis domain')
        if not frame.Model.isin(MODEL_SPECS).all(): raise ValueError('Unknown challenge model')
    if not p.ProtocolID.isin(PRIMARY).all(): raise ValueError('Unexpected protocol in frozen primary table')
    for frame in [p, e, m]:
        for flag in ['PhysicalAdmission', 'PhysicalCalibrationValidated']:
            if flag in frame and _bools(frame[flag], flag, optional=True).eq(True).any():
                raise ValueError('Unsupported physical calibration/admission claim')
    p['ExtensionUsable'] = _bools(p.ExtensionUsable, 'ExtensionUsable').astype(bool)
    p['StrictEvokedSelected'] = _bools(p.StrictEvokedSelected, 'StrictEvokedSelected').astype(bool)
    # All identity-bearing tables must describe precisely the same animals and regions.
    pg = set(map(tuple, p[FITKEY].to_numpy())); mg = set(map(tuple, m[FITKEY].to_numpy()))
    if pg != mg: raise ValueError('Frozen protocol/mixed-fit identity set mismatch')
    groups = list(p.groupby(IDENTITY, dropna=False))
    for _, g in groups:
        if set(g.Model) != set(MODEL_SPECS): raise ValueError('Missing expected challenge model')
    evidence = {key: g for key, g in e.groupby(IDENTITY+['ProtocolID'], dropna=False)}
    proofs = []
    for r in p.to_dict('records'):
        x, y = MODEL_SPECS[r['Model']]
        key = tuple(r[k] for k in IDENTITY+['ProtocolID'])
        q = evidence.get(key, e.iloc[:0]); q = q[q.Metric.isin([x, y])]
        if len(q):
            wide = q.pivot(index='Repeat', columns='Metric', values=['Value', 'Eligible'])
            if all(('Eligible', v) in wide for v in [x, y]):
                good = wide[('Eligible', x)].eq(True) & wide[('Eligible', y)].eq(True)
                common = wide.loc[good]
            else: common = wide.iloc[:0]
        else: common = pd.DataFrame()
        ids = tuple(sorted(int(v) for v in common.index))
        recorded = _repeat_ids(r['RepeatIDsUsed'])
        n = float(r['NEligibleTrials'])
        if not np.isfinite(n) or n != int(n) or int(n) != len(ids) or recorded != ids:
            raise ValueError(f'Frozen common trial selection mismatch: {key}, {r["Model"]}')
        if r['ExtensionUsable'] != bool(ids) or r['StrictEvokedSelected'] != bool(ids):
            raise ValueError(f'Frozen common trial usability mismatch: {key}, {r["Model"]}')
        for v in dict.fromkeys([x, y]):
            if ids:
                values = common[('Value', v)].to_numpy(float)
                expected = float(np.exp(np.log(values).mean())) if v == 'EF_AccumulationOverClearance' else float(values.mean())
                if not np.isclose(float(r[v]), expected, rtol=1e-12, atol=1e-14):
                    raise ValueError(f'Frozen aggregate mismatch: {key}, {r["Model"]}, {v}')
            elif pd.notna(r.get(v, np.nan)):
                raise ValueError(f'Frozen aggregate present without eligible trial: {key}, {v}')
        proofs.append({'CommonTrialIDsVerified': True, 'CommonTrialAggregationVerified': True,
                       'SourceVerificationScope': PROOF})
    p = pd.concat([p.reset_index(drop=True), pd.DataFrame(proofs)], axis=1)
    return p, e, m


def calculate_equal100(joint_protocols, eligibility, mixed_fits):
    """Return separate descriptive tables, retaining every animal/model slot.

    Exactly three distinct equal-pulse protocols are required. No 300-pulse
    substitution, point-level biological replication, or physical certification
    is introduced. Technical resampling is conditional on the fixed protocols.
    """
    p, e, m = _validate_inputs(joint_protocols, eligibility, mixed_fits)
    rows = []; comparisons = []; equivalence = []; diagnostics = []
    mixed_lookup = m.set_index(FITKEY).to_dict('index')
    for ident, g in p.groupby(FITKEY, sort=True, dropna=False):
        identity = dict(zip(FITKEY, ident)); model = identity['Model']; x, y = MODEL_SPECS[model]
        order = {pid: i for i, pid in enumerate(EQUAL100)}
        selected = g[g.ProtocolID.isin(EQUAL100)].copy()
        selected['_order'] = selected.ProtocolID.map(order); selected = selected.sort_values('_order')
        q = selected[selected.ExtensionUsable].copy()
        # _fit expects a nonempty schema to describe even an entirely missing fit.
        schema = selected if len(selected) else g.iloc[:1].assign(**{x: np.nan, y: np.nan})
        fit = _fit(q if len(q) else schema, model, x, y)
        available = set(q.loc[np.isfinite(q[x]) & q[x].gt(0) & np.isfinite(q[y]) & q[y].gt(0), 'ProtocolID'])
        missing = [pid for pid in EQUAL100 if pid not in available]
        if missing:
            fit['FitStatus'] = 'NOT_ESTIMABLE_MISSING_EQUAL100_PROTOCOLS'
            fit['SignedSlope'] = np.nan
        unit = 'hKU' if identity['Domain'] == 'HistoricalAppliedK' else 'V'
        fit['PredictorReferenceUnits'] = unit if x == 'PeakAmplitude' else unit+'/s'
        fit['ResponseReferenceUnits'] = 'dimensionless' if y == 'EF_AccumulationOverClearance' else 's' if y.endswith('_s') else unit+'/s'
        trialmap = {r.ProtocolID: ';'.join(map(str, _repeat_ids(r.RepeatIDsUsed))) for r in selected.itertuples()}
        fit.update(ProtocolFamily=FAMILY, Scope=FAMILY, MissingEqual100Protocols=';'.join(missing),
                   RequiredProtocolCount=3, RequiredProtocolIDs=';'.join(EQUAL100),
                   TechnicalTrialsByProtocolJSON=json.dumps(trialmap, sort_keys=True),
                   ActualTechnicalTrialCount=sum(len(_repeat_ids(v)) for v in trialmap.values()),
                   SourceVerificationScope=PROOF, PhysicalAdmission=False,
                   BiologicalReplicate='ANIMAL', ProtocolPointReplication='WITHIN_ANIMAL_DESIGN_POINTS',
                   UncertaintyCaveat='Three within-animal protocol points; OLS uncertainty is conditional and has one residual degree of freedom; not biological replication')
        rows.append(identity | fit)
        old = mixed_lookup[ident]
        old_protocols = str(old.get('ProtocolsUsed', '')).split(';')
        old_protocols = [v for v in old_protocols if v and v != 'nan']
        observations = json.loads(old.get('ProtocolObservationsJSON', '[]'))
        # Verify that the original fit's observations are the same frozen
        # model-specific aggregates, including the exact technical selection.
        for obs in observations:
            z = g[g.ProtocolID.eq(obs['ProtocolID'])]
            if len(z) != 1 or not z.ExtensionUsable.iloc[0]: raise ValueError('Mixed fit references unavailable frozen trial aggregate')
            if not np.isclose(obs['Predictor'], float(z[x].iloc[0]), rtol=1e-12, atol=1e-14) or not np.isclose(obs['Response'], float(z[y].iloc[0]), rtol=1e-12, atol=1e-14):
                raise ValueError('Mixed fit observations disagree with frozen trial aggregate')
        old_ids = {pid: ';'.join(map(str, _repeat_ids(g.loc[g.ProtocolID.eq(pid), 'RepeatIDsUsed'].iloc[0]))) for pid in old_protocols}
        same_ids = all(old_ids.get(pid, '') == ids for pid, ids in trialmap.items())
        old_slope = float(old.get('SignedSlope', np.nan)); new_slope = float(fit['SignedSlope'])
        both = old['FitStatus'] == 'ESTIMATED' and fit['FitStatus'] == 'ESTIMATED'
        comp = identity | {'MixedFitStatus': old['FitStatus'], 'Equal100FitStatus': fit['FitStatus'],
                           'MixedScope': 'MIXED_PROTOCOL_RESPONSE_AMPLITUDE_ASSOCIATION', 'Equal100Scope': FAMILY,
                           'ComparedSameAnimalRegion': True, 'BothEstimable': both,
                           'MixedProtocolsUsed': ';'.join(old_protocols), 'Equal100ProtocolsUsed': fit['ProtocolsUsed'],
                           'MixedTechnicalTrialsJSON': json.dumps(old_ids, sort_keys=True),
                           'Equal100TechnicalTrialsJSON': json.dumps(trialmap, sort_keys=True),
                           'SameEqual100TechnicalIDs': same_ids,
                           'MixedSignedSlope': old_slope, 'Equal100SignedSlope': new_slope,
                           'MixedAbsSlope': abs(old_slope), 'Equal100AbsSlope': abs(new_slope),
                           'MixedMinusEqualSignedSlope': old_slope-new_slope if both else np.nan,
                           'MixedMinusEqualAbsSlope': abs(old_slope)-abs(new_slope) if both else np.nan,
                           'EqualMinusMixedSignedSlope': new_slope-old_slope if both else np.nan,
                           'EqualMinusMixedAbsSlope': abs(new_slope)-abs(old_slope) if both else np.nan,
                           'PhysicalAdmission': False}
        comparisons.append(comp)
        all4 = old['FitStatus'] == 'ESTIMATED' and set(old_protocols) == set(PRIMARY) and len(old_protocols) == 4
        loo = [v['Slope'] for v in json.loads(old.get('LOOSlopesJSON', '[]')) if v['OmittedProtocol'] == '10Hz_30s']
        independent = _independent_slope(q, x, y) if len(q) == 3 else np.nan
        applicable = all4 and fit['FitStatus'] == 'ESTIMATED' and len(loo) == 1
        equal = bool(np.isclose(new_slope, loo[0], rtol=1e-12, atol=1e-12) and np.isclose(new_slope, independent, rtol=1e-12, atol=1e-12)) if applicable else pd.NA
        if applicable and not equal: raise AssertionError('Equal100 slope differs from frozen leave-30-out or independent centered OLS')
        equivalence.append(identity | {'All4MixedFit': all4, 'CheckApplicable': applicable,
                                       'Status': 'VERIFIED' if applicable else 'NOT_APPLICABLE',
                                       'Equal100Slope': new_slope, 'FrozenLeave30OutSlope': loo[0] if len(loo) == 1 else np.nan,
                                       'IndependentCenteredOLSSlope': independent, 'EquivalentWithinTolerance': equal,
                                       'ToleranceRelative': 1e-12, 'ToleranceAbsolute': 1e-12})
        if fit['FitStatus'] == 'ESTIMATED':
            for omit in EQUAL100:
                two = q[~q.ProtocolID.eq(omit)]
                diagnostics.append(identity | {'OmittedProtocol': omit, 'ProtocolsUsed': ';'.join(two.ProtocolID),
                                                'SignedSlope': _independent_slope(two, x, y), 'NProtocolPoints': 2,
                                                'ResidualDF': 0, 'DiagnosticOnly': True, 'SupportedFit': False,
                                                'SlopeCI95Low': np.nan, 'SlopeCI95High': np.nan,
                                                'Status': 'TWO_POINT_DIAGNOSTIC_NOT_A_SUPPORTED_CHALLENGE_FIT'})
    fits = pd.DataFrame(rows)
    estimated = fits[fits.FitStatus.eq('ESTIMATED')]
    technical = technical_challenge_uncertainty(e, estimated) if len(estimated) else pd.DataFrame()
    missing_technical = fits[~fits.FitStatus.eq('ESTIMATED')][FITKEY].copy()
    missing_technical['Status'] = 'POINT_FIT_NOT_ESTIMABLE'
    missing_technical['UncertaintyType'] = 'EXACT_EMPIRICAL_TECHNICAL_TRIAL_BOOTSTRAP_CONDITIONAL_ON_FIXED_PROTOCOLS'
    missing_technical['BiologicalCI'] = False
    for name in ['TechnicalSlopeQ025', 'TechnicalSlopeQ975', 'TechnicalSignChangeProbability', 'InvalidBootstrapProbability']:
        missing_technical[name] = np.nan
    missing_technical['NExactBootstrapStates'] = 0; missing_technical['NRepeatInformativeProtocols'] = 0
    technical = pd.concat([technical, missing_technical], ignore_index=True)
    technical['ProtocolFamily'] = FAMILY; technical['PhysicalAdmission'] = False
    long = challenge_to_long(fits); long['ProtocolFamily'] = FAMILY; long['Scope'] = FAMILY
    selected = p[p.ProtocolID.isin(EQUAL100)].copy(); selected['ProtocolFamily'] = FAMILY
    return {'animal_equal100_challenge_fits': fits, 'challenge_metric_long': long,
            'selected_equal100_protocols': selected, 'technical_sensitivity': technical,
            'mixed_vs_equal100': pd.DataFrame(comparisons), 'leave30out_equivalence': pd.DataFrame(equivalence),
            'two_point_deletion_diagnostics': pd.DataFrame(diagnostics)}
