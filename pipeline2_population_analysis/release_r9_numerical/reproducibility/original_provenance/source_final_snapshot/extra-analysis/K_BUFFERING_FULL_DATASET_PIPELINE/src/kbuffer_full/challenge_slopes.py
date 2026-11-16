"""Within-animal protocol slopes; never a pooled healthy-reference model.

OLS includes an intercept and centers the observed log predictor. A common
positive normalization changes only the intercept, so no 2.5-Hz denominator is
required. Nonlinear voltage-to-concentration transformations are not invariant.
Inputs are previously admitted animal-region-protocol aggregates, not trials.
The caller must choose its cohort/ZT and establish source provenance first.
"""
from __future__ import annotations

import json

import numpy as np
import pandas as pd
from scipy import stats

from .ingress import admit_rows, strict_bool

PRIMARY = ('2.5Hz_40s', '5Hz_20s', '10Hz_10s', '10Hz_30s')
GROUPS = ['Domain', 'Condition', 'ZT', 'AnimalID', 'Region']
MODELS = {
    'Robustness': ('PeakAmplitude', 'EF_AccumulationOverClearance'),
    'ClearanceAmplitude': ('PeakAmplitude', 'ClearanceRate_75_25'),
    'ClearanceRise': ('AccumulationRate_25_75', 'ClearanceRate_75_25'),
}


def _affirmative(series, field):
    return pd.Series([strict_bool(v, field=field, optional=True) for v in series],
                     index=series.index, dtype='boolean').eq(True).fillna(False)


def _source_status(g):
    domain = g.Domain.iloc[0]
    expected = {'VoltagePXP': 'V', 'ExactHistoricalK': 'mM', 'HistoricalAppliedK':'hKU'}.get(domain)
    if expected is None or not g.Units.eq(expected).all():
        return 'NOT_ESTIMABLE_DOMAIN_UNITS_CONFLICT', '', ''
    source = g.get('SelectedSourceTypes', g.get('SourceType', pd.Series(pd.NA, index=g.index)))
    if source.isna().any() or source.astype(str).str.strip().eq('').any():
        return 'NOT_ESTIMABLE_SOURCE_SCALE_UNKNOWN', '', ''
    sources = {v.strip() for value in source for v in str(value).split(';') if v.strip()}
    mapped_voltage=(domain=='VoltagePXP' and sources=={'DAT_RAW','PXP_RAW_FALLBACK'} and
                    'CommonVoltageCoordinateVerified' in g and
                    _affirmative(g.CommonVoltageCoordinateVerified,'CommonVoltageCoordinateVerified').all() and
                    'SourceScaleID' in g and g.SourceScaleID.notna().all() and g.SourceScaleID.nunique()==1)
    if len(sources) != 1 and not mapped_voltage:
        return 'NOT_ESTIMABLE_SOURCE_SCALE_CONFLICT', ';'.join(sorted(sources)), ''
    accepted = ({'PXP_HISTORICAL_APPLIED'} if domain=='HistoricalAppliedK' else
                {'DAT_RAW', 'ABF_RAW', 'PXP_RAW_FALLBACK'} if domain == 'VoltagePXP'
                else {'DAT_PLUS_HISTORICAL_CALIBRATION', 'PXP_STORED_HISTORICAL_K'})
    if not sources <= accepted:
        return 'NOT_ESTIMABLE_SOURCE_SCALE_UNKNOWN', ';'.join(sources), ''
    if any(x.startswith('DAT_') for x in sources):
        valid = g.get('SourceChannelValidated', pd.Series(pd.NA, index=g.index))
        if not _affirmative(valid, 'SourceChannelValidated').all():
            return 'NOT_ESTIMABLE_SOURCE_CHANNEL_UNVALIDATED', ';'.join(sources), ''
    evidence = 'RECORDED_SOURCE_TYPE_CONSISTENT_GAIN_NOT_INDEPENDENTLY_CERTIFIED'
    if mapped_voltage:evidence='HELD_OUT_WAVEFORM_VERIFIED_DAT_TO_PXP_COMMON_COORDINATE'
    if 'SourceScaleID' in g:
        if g.SourceScaleID.isna().any() or g.SourceScaleID.astype(str).str.strip().eq('').any():
            return 'NOT_ESTIMABLE_SOURCE_SCALE_UNKNOWN', ';'.join(sources), ''
        if g.SourceScaleID.nunique() != 1:
            return 'NOT_ESTIMABLE_SOURCE_SCALE_CONFLICT', ';'.join(sources), ''
        evidence = 'COMMON_RECORDED_SOURCE_SCALE_ID:' + str(g.SourceScaleID.iloc[0])
    if domain == 'ExactHistoricalK':
        valid = g.get('CalibrationValid', pd.Series(pd.NA, index=g.index))
        state = g.get('CalibrationValidationStatus', pd.Series('UNKNOWN', index=g.index))
        if not (_affirmative(valid, 'CalibrationValid') & state.eq('VALIDATED')).all():
            return 'NOT_ESTIMABLE_CALIBRATION_UNVALIDATED', ';'.join(sources), evidence
    if domain=='HistoricalAppliedK':
        for field in ['HistoricalTransformationSupported','SourceIdentityVerified']:
            if field not in g or not _affirmative(g[field],field).all():
                return 'NOT_ESTIMABLE_HISTORICAL_SOURCE_UNSUPPORTED',';'.join(sources),evidence
        if 'PhysicalCalibrationValidated' not in g or _affirmative(g.PhysicalCalibrationValidated,'PhysicalCalibrationValidated').any():
            return 'NOT_ESTIMABLE_HISTORICAL_PHYSICAL_STATE_CONFLICT',';'.join(sources),evidence
        evidence+=';HISTORICAL_TRANSFORMATION_ONLY_NO_PHYSICAL_mM_CERTIFICATION'
    return '', ';'.join(sources), evidence


def _fit(g, model, predictor, response):
    unit = g.Units.iloc[0]
    xunit = unit if predictor == 'PeakAmplitude' else unit + '/s'
    yunit = 'dimensionless' if response == 'EF_AccumulationOverClearance' else unit + '/s'
    x = pd.to_numeric(g.get(predictor, pd.Series(np.nan, index=g.index)), errors='coerce')
    y = pd.to_numeric(g.get(response, pd.Series(np.nan, index=g.index)), errors='coerce')
    selected = np.isfinite(x) & x.gt(0) & np.isfinite(y) & y.gt(0)
    policies = []
    for name in (predictor, response):
        eligible = name + '_Eligible'
        if eligible in g:
            selected &= _affirmative(g[eligible], eligible)
            policies.append(eligible)
    q = g.loc[selected].copy()
    x = x.loc[selected].to_numpy(float); y = y.loc[selected].to_numpy(float)
    base = {
        'Model': model, 'FitStatus': 'NOT_ESTIMABLE_FEWER_THAN_3_PROTOCOLS',
        'NProtocolPoints': len(q), 'ProtocolsUsed': ';'.join(q.ProtocolID.astype(str)),
        'PredictorColumn': predictor, 'ResponseColumn': response,
        'PredictorReferenceValue': 1., 'PredictorReferenceUnits': xunit,
        'ResponseReferenceValue': 1., 'ResponseReferenceUnits': yunit,
        'PredictorParameterization': 'log(x/reference)-mean(log(x/reference))',
        'EligibilityPolicy': ';'.join(policies) or 'ADMITTED_PROTOCOL_AND_FINITE_POSITIVE_MODEL_VARIABLES',
        'ProtocolObservationsJSON': json.dumps([{'ProtocolID': p, 'Predictor': float(a), 'Response': float(b)}
                                               for p, a, b in zip(q.ProtocolID, x, y)]),
        'PredictorMin': float(x.min()) if len(x) else np.nan,
        'PredictorMax': float(x.max()) if len(x) else np.nan,
        'PredictorLogRange': float(np.ptp(np.log(x))) if len(x) else np.nan,
        'LogPredictorMean': float(np.log(x).mean()) if len(x) else np.nan,
        'CenteredIntercept': np.nan, 'InterceptAtReference': np.nan,
        'CoefficientAtReference': np.nan, 'CoefficientCI95Low': np.nan, 'CoefficientCI95High': np.nan,
        'SignedSlope': np.nan, 'SlopeSE': np.nan, 'SlopeCI95Low': np.nan, 'SlopeCI95High': np.nan,
        'R2': np.nan, 'ResidualDF': max(len(q)-2, 0), 'SlopePDescriptive': np.nan,
        'RobustnessAbsSlope': np.nan, 'LogEF_SD_AcrossProtocols': np.nan,
        'UncertaintyType': 'OLS_MODEL_BASED_CONDITIONAL_ON_PROTOCOL_POINTS',
        'UncertaintyCaveat': '3-4 protocol points; descriptive fit, not biological replication or total measurement uncertainty',
        'LOOEstimableFits': 0, 'LOOStatus': 'NOT_ESTIMABLE_AFTER_OMISSION_FEWER_THAN_3_PROTOCOLS',
        'LOOSlopesJSON': '[]', 'LOOSignedSlopeMin': np.nan, 'LOOSignedSlopeMax': np.nan,
        'LOOAbsSlopeMin': np.nan, 'LOOAbsSlopeMax': np.nan, 'LOOSignStable': pd.NA,
    }
    source_status, sources, evidence = _source_status(q if len(q) else g)
    base.update(SourceTypes=sources, SourceScaleEvidence=evidence)
    if source_status:
        base['FitStatus'] = source_status
        return base
    if len(q) < 3:
        return base
    lx = np.log(x); ly = np.log(y); xc = lx-lx.mean()
    if np.ptp(xc) <= 64*np.finfo(float).eps*max(1., float(np.max(np.abs(lx)))):
        base['FitStatus'] = 'NOT_ESTIMABLE_PREDICTOR_NO_VARIATION'
        return base
    fit = stats.linregress(xc, ly)
    critical = stats.t.ppf(.975, len(q)-2)
    intercept = fit.intercept-fit.slope*lx.mean()
    residual = ly-(fit.intercept+fit.slope*xc)
    variance = float(np.dot(residual, residual)/(len(q)-2))
    intercept_se = np.sqrt(variance*(1/len(q)+lx.mean()**2/np.dot(xc, xc)))
    # Coefficient is the fitted response in response-reference units at x=1
    # predictor-reference unit. It is unit-dependent, unlike the log slope.
    with np.errstate(over='ignore'):
        coefficient, lo, hi = np.exp([intercept, intercept-critical*intercept_se,
                                      intercept+critical*intercept_se])
    base.update(FitStatus='ESTIMATED', CenteredIntercept=fit.intercept, InterceptAtReference=intercept,
                CoefficientAtReference=coefficient, CoefficientCI95Low=lo, CoefficientCI95High=hi,
                SignedSlope=fit.slope, SlopeSE=fit.stderr,
                SlopeCI95Low=fit.slope-critical*fit.stderr, SlopeCI95High=fit.slope+critical*fit.stderr,
                R2=fit.rvalue**2, SlopePDescriptive=fit.pvalue)
    if model == 'Robustness':
        base.update(RobustnessAbsSlope=abs(fit.slope), LogEF_SD_AcrossProtocols=float(np.std(ly, ddof=1)))
    loo = []
    if len(q) >= 4:
        for i, protocol in enumerate(q.ProtocolID):
            keep = np.arange(len(q)) != i
            if np.ptp(lx[keep]) <= 64*np.finfo(float).eps*max(1., float(np.max(np.abs(lx[keep])))):
                continue
            f = stats.linregress(lx[keep]-lx[keep].mean(), ly[keep])
            loo.append({'OmittedProtocol': protocol, 'Slope': float(f.slope)})
        base['LOOStatus'] = 'ALL_OMISSIONS_ESTIMABLE' if len(loo) == len(q) else 'SOME_OMISSIONS_NOT_ESTIMABLE'
    if loo:
        slopes = np.asarray([r['Slope'] for r in loo])
        base.update(LOOEstimableFits=len(loo), LOOSlopesJSON=json.dumps(loo),
                    LOOSignedSlopeMin=slopes.min(), LOOSignedSlopeMax=slopes.max(),
                    LOOAbsSlopeMin=np.abs(slopes).min(), LOOAbsSlopeMax=np.abs(slopes).max(),
                    LOOSignStable=bool(np.all(np.sign(slopes) == np.sign(fit.slope))))
    return base


def fit_challenge_slopes(protocol):
    """Return three model-specific fits per admitted animal-region-domain.

    Required stage Boolean fields remain strict. If model-specific
    ``<metric>_Eligible`` fields are supplied, only affirmative values enter;
    optional unknowns never provide evidence. Absent metric flags require the
    caller's already-QC'd aggregates; finite positivity alone is not new QC.
    Source-type consistency is reported as such, not certified gain provenance.
    """
    d = admit_rows(protocol, kind='protocol')
    required = set(GROUPS) | {'Units', 'ProtocolID', 'ExtensionUsable'}
    missing = required-set(d)
    if missing:
        raise ValueError(f'Challenge slopes missing columns: {sorted(missing)}')
    d = d[d.ProtocolID.isin(PRIMARY) & d.ExtensionUsable].copy()
    rows = []
    for key, g in d.groupby(GROUPS, sort=True, dropna=False):
        g = g.assign(_order=g.ProtocolID.map({p: i for i, p in enumerate(PRIMARY)})).sort_values('_order')
        identity = dict(zip(GROUPS, key))
        if 'DateCode' in g:
            identity['DateCode'] = g.DateCode.iloc[0]
        for model, (predictor, response) in MODELS.items():
            rows.append(identity | _fit(g, model, predictor, response))
    return pd.DataFrame(rows, columns=None if rows else GROUPS+['DateCode', 'Model', 'FitStatus',
                                                             'SignedSlope', 'RobustnessAbsSlope'])
