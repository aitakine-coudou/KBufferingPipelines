"""Exactly matched, cross-fitted healthy references for the R9 population run.

This is an explicit adaptation of statistics.healthy_reference_resilience:
log recovery is regressed on log measured baseline-relative peak *within*
Domain x ZT x Region x Protocol, rather than pooling regions/protocols or
requiring a 2.5-Hz denominator.  Control animals use their own animal-out
model; disease animals use the mean of all healthy animal-out models.  Point
models therefore contain the same number (N_Control - 1) of healthy animals.

All primary predictions must be inside every required point-model training
load range.  Extrapolated predictions are retained as diagnostics only.
Animal bootstrap counts are shared across regions and protocols within ZT;
every clone of an omitted source animal is removed before fitting.  The same
counts subsequently weight Control target animals in group inference.
Reference uncertainty is conditional on the measured target features; it does
not invent technical-repeat or physical-calibration uncertainty.
"""
from __future__ import annotations

from dataclasses import dataclass
import json

import numpy as np
import pandas as pd
from scipy import stats

from .ingress import strict_bool

PRIMARY = ('2.5Hz_40s', '5Hz_20s', '10Hz_10s', '10Hz_30s')
KEYS = ['Domain', 'Condition', 'ZT', 'AnimalID', 'Region', 'ProtocolID']
ANIMAL_KEYS = KEYS[:-1]
STRATA = ['Domain', 'ZT', 'Region', 'ProtocolID']
METHOD = 'exact ZT-region-protocol; Control own-animal-out; disease mean healthy animal-out'


@dataclass
class ReferenceResult:
    residuals: pd.DataFrame
    reference_models: pd.DataFrame
    reference_folds: pd.DataFrame
    residual_draws: np.ndarray
    # Each item is (ordered original source AnimalIDs, B x N integer counts).
    control_bootstrap_counts: dict
    seed: int


@dataclass
class VulnerabilityResult:
    animals: pd.DataFrame
    draws: np.ndarray


def _qualified_domain(domain):
    if domain == 'HistoricalAppliedK':
        return ('HISTORICAL_TRANSFORMATION_UNITS; between-session scale comparability conditional; '
                'not independently validated physical burden')
    if domain == 'VoltagePXP':
        return ('VOLTAGE_REFERENCE_DIAGNOSTIC; cross-animal electrode-response comparability '
                'not established; not equivalent physical potassium burden')
    raise ValueError(f'Unsupported R9 reference domain: {domain}')


def _finite_positive(x):
    return np.isfinite(x) & (x > 0)


def _json(values):
    return json.dumps([str(v) for v in values], separators=(',', ':'))


def _ci(values):
    values = np.asarray(values, float)
    values = values[np.isfinite(values)]
    return tuple(np.percentile(values, [2.5, 97.5])) if len(values) >= 2 else (np.nan, np.nan)


def _input_wide(protocol_long):
    required = set(KEYS + ['Metric', 'Value', 'Units', 'Eligible'])
    absent = required - set(protocol_long)
    if absent:
        raise ValueError(f'Reference input missing columns: {sorted(absent)}')
    d = protocol_long.copy()
    if d[KEYS].isna().any().any():
        raise ValueError('Reference identity fields may not be missing')
    d['AnimalID'] = d.AnimalID.astype(str)
    d['Eligible'] = [strict_bool(v, field='Eligible') for v in d.Eligible]
    if not d.Condition.isin(['Control', 'Epileptic']).all():
        raise ValueError('Reference Condition must be Control or Epileptic')
    if not d.ProtocolID.isin(PRIMARY).all():
        raise ValueError('Reference input must contain only the four primary protocols')
    for domain in d.Domain.unique():
        _qualified_domain(domain)
    if d.groupby('AnimalID')[['Condition', 'ZT']].nunique().gt(1).any().any():
        raise ValueError('An AnimalID has conflicting condition or ZT identity')
    d = d[d.Metric.isin(['PeakAmplitude', 'T1e_Direct_s'])].copy()
    if d.duplicated(KEYS + ['Metric']).any():
        raise ValueError('Duplicate animal-region-protocol-metric rows')
    # Preserve every supplied slot, including explicit missing metric values.
    wide = d[KEYS].drop_duplicates().sort_values(KEYS).reset_index(drop=True)
    for metric, name in [('PeakAmplitude', 'PeakAmplitude'), ('T1e_Direct_s', 'T1e_Direct_s')]:
        q = d[d.Metric.eq(metric)].copy()
        value = pd.to_numeric(q.Value, errors='coerce')
        if (q.Eligible & ~_finite_positive(value)).any():
            raise ValueError(f'Eligible {metric} must be finite and strictly positive')
        expected = q.Domain.map({'VoltagePXP': 'V', 'HistoricalAppliedK': 'hKU'}) if metric == 'PeakAmplitude' else 's'
        if not q.Units.eq(expected).all():
            raise ValueError(f'{metric} domain/units conflict')
        q[name] = value.where(q.Eligible, np.nan)
        q[name + '_Eligible'] = q.Eligible
        reason = q.get('MissingReason', q.get('Reason', pd.Series('', index=q.index)))
        q[name + '_MissingReason'] = reason.fillna('').astype(str)
        cols = KEYS + [name, name + '_Eligible', name + '_MissingReason']
        for column in ['RepeatIDsUsed', 'NTrials', 'NEligibleTrials']:
            if column in q:
                q[name + '_' + column] = q[column]
                cols.append(name + '_' + column)
        wide = wide.merge(q[cols], on=KEYS, how='left', validate='one_to_one')
    # A peak from one trial set and T1e from another is not a matched response.
    for suffix in ['RepeatIDsUsed', 'NTrials', 'NEligibleTrials']:
        a, b = 'PeakAmplitude_' + suffix, 'T1e_Direct_s_' + suffix
        if a in wide and b in wide:
            valid = wide.PeakAmplitude.notna() & wide.T1e_Direct_s.notna()
            if not wide.loc[valid, a].astype(str).eq(wide.loc[valid, b].astype(str)).all():
                raise ValueError(f'Peak/T1e must use the identical eligible trial intersection ({suffix})')
            wide[suffix] = wide[a]
    wide['LogLoad'] = np.log(wide.PeakAmplitude)
    wide['LogT1e'] = np.log(wide.T1e_Direct_s)
    wide['ReferenceRowID'] = np.arange(len(wide), dtype=int)
    return wide


def _fit(x, y, min_training=3):
    result = dict(Status='NOT_ESTIMABLE_FEWER_THAN_3_TRAINING_ANIMALS', NTraining=len(x),
                  Intercept=np.nan, Slope=np.nan, ResidualDF=max(len(x)-2, 0),
                  LoadLogMin=float(np.min(x)) if len(x) else np.nan,
                  LoadLogMax=float(np.max(x)) if len(x) else np.nan,
                  ResidualSD=np.nan, R2=np.nan)
    if len(x) < min_training:
        return result
    xc = x - np.mean(x)
    xx = np.dot(xc, xc)
    tolerance = 64 * np.finfo(float).eps * max(1., float(np.max(np.abs(x))))
    if np.ptp(x) <= tolerance or xx <= tolerance**2:
        result['Status'] = 'NOT_ESTIMABLE_REFERENCE_LOAD_NO_VARIATION'
        return result
    slope = float(np.dot(xc, y - np.mean(y)) / xx)
    intercept = float(np.mean(y) - slope * np.mean(x))
    residual = y - intercept - slope*x
    yy = float(np.dot(y-np.mean(y), y-np.mean(y)))
    result.update(Status='ESTIMATED', Intercept=intercept, Slope=slope,
                  ResidualSD=float(np.sqrt(np.dot(residual, residual)/(len(x)-2))),
                  R2=1-float(np.dot(residual, residual))/yy if yy > 0 else np.nan)
    return result


def _bootstrap_fit(x, y, counts):
    """Vectorized animal-weighted OLS; cloned animals never inflate unique n."""
    w = counts.astype(float)
    # Center on a fixed original mean to avoid cancellation in tiny ranges.
    center = float(np.mean(x)) if len(x) else 0.
    xc = x - center
    sw = w.sum(axis=1)
    sx, sy = w @ xc, w @ y
    sxx, sxy = w @ (xc*xc), w @ (xc*y)
    with np.errstate(invalid='ignore', divide='ignore'):
        denom = sxx - sx*sx/sw
        slope = (sxy-sx*sy/sw)/denom
        intercept = (sy-slope*sx)/sw-slope*center
    unique = (counts > 0).sum(axis=1)
    valid = (unique >= 3) & (sw > 2) & (denom > 64*np.finfo(float).eps*max(1., float(np.dot(xc, xc))))
    slope[~valid] = np.nan
    intercept[~valid] = np.nan
    return intercept, slope, unique, sw


def matched_resilience(protocol_long, B=20000, seed=20261017):
    """Return exact-stratum healthy residuals and shared-animal reference draws.

    Inputs are long animal-protocol aggregates. PeakAmplitude and T1e_Direct_s
    must come from the same eligible technical-trial intersection. Missing
    values remain rows. No numeric calibration is applied by this module.
    """
    if not isinstance(B, (int, np.integer)) or B < 0:
        raise ValueError('B must be a nonnegative integer')
    d = _input_wide(protocol_long)
    rng = np.random.default_rng(seed)
    bootstrap_counts = {}
    for key, q in d[d.Condition.eq('Control')].groupby(['Domain', 'ZT'], sort=True):
        ids = sorted(q.AnimalID.unique())
        counts = rng.multinomial(len(ids), np.full(len(ids), 1/len(ids)), size=B)
        bootstrap_counts[key] = (ids, counts)
    draws = np.full((B, len(d)), np.nan)
    model_rows, fold_rows = [], []
    d['ReferenceStatus'] = 'NOT_ESTIMABLE_TARGET_METRIC_MISSING'
    d['PrimaryEligible'] = False
    d['ReferencePredictedLogT1e'] = np.nan
    d['ResilienceResidual'] = np.nan
    d['ExtrapolationOnlyPredictedLogT1e'] = np.nan
    d['ExtrapolationOnlyResilienceResidual'] = np.nan
    d['ReferenceControlN'] = 0
    d['ReferenceFoldN'] = 0
    d['ReferenceTrainNMin'] = 0
    d['ReferenceTrainNMax'] = 0
    d['OutOfSupportFoldCount'] = 0
    d['ReferenceAnimalIDsJSON'] = '[]'
    for key, q in d.groupby(STRATA, sort=True):
        domain, zt, region, protocol = key
        ctrl = q[q.Condition.eq('Control') & q.LogLoad.notna() & q.LogT1e.notna()].copy()
        ids = ctrl.AnimalID.tolist()
        if ctrl.AnimalID.duplicated().any():
            raise ValueError('Reference training contains repeated animals')
        d.loc[q.index, 'ReferenceControlN'] = len(ctrl)
        global_ids, global_counts = bootstrap_counts.get((domain, zt), ([], np.zeros((B, 0), int)))
        fitted = {}
        for omitted in ids:
            train = ctrl[ctrl.AnimalID.ne(omitted)]
            x, y = train.LogLoad.to_numpy(float), train.LogT1e.to_numpy(float)
            fit = _fit(x, y)
            model_id = '|'.join(map(str, key)) + '|omit:' + omitted
            weights = global_counts[:, [global_ids.index(a) for a in train.AnimalID]]
            bi, bs, bu, bn = _bootstrap_fit(x, y, weights)
            fitted[omitted] = (fit, bi, bs, train.AnimalID.tolist(), model_id)
            row = dict(zip(STRATA, key))
            row.update(ModelID=model_id, OmittedAnimalID=omitted, TrainingAnimalIDsJSON=_json(train.AnimalID),
                       NControlAnimals=len(ctrl), CrossFitPolicy=METHOD, Formula='log(T1e_s) ~ log(actual_baseline_relative_peak)',
                       BootstrapValidFits=int(np.isfinite(bs).sum()), BootstrapDraws=B,
                       BootstrapMinimumUniqueAnimals=int(bu.min()) if B else 0,
                       BootstrapMaximumUniqueAnimals=int(bu.max()) if B else 0,
                       BootstrapMinimumWeightedN=int(bn.min()) if B else 0,
                       BootstrapMaximumWeightedN=int(bn.max()) if B else 0, **fit)
            model_rows.append(row)
        for idx, target in q.iterrows():
            if not (np.isfinite(target.LogLoad) and np.isfinite(target.LogT1e)):
                continue
            needed = [str(target.AnimalID)] if target.Condition == 'Control' else ids
            if not needed or any(a not in fitted for a in needed):
                d.loc[idx, 'ReferenceStatus'] = 'NOT_ESTIMABLE_NO_MATCHED_CONTROL_REFERENCE'
                continue
            d.loc[idx, 'ReferenceFoldN'] = len(needed)
            union_ids = sorted({a for omit in needed for a in fitted[omit][3]})
            d.loc[idx, 'ReferenceAnimalIDsJSON'] = _json(union_ids)
            d.loc[idx, 'ReferenceTrainNMin'] = min(fitted[a][0]['NTraining'] for a in needed)
            d.loc[idx, 'ReferenceTrainNMax'] = max(fitted[a][0]['NTraining'] for a in needed)
            predictions, bootstrap_predictions, statuses, supported = [], [], [], []
            for omitted in needed:
                fit, bi, bs, training_ids, model_id = fitted[omitted]
                tolerance = 64*np.finfo(float).eps*max(1., abs(target.LogLoad))
                inside = bool(fit['Status'] == 'ESTIMATED' and
                              fit['LoadLogMin']-tolerance <= target.LogLoad <= fit['LoadLogMax']+tolerance)
                prediction = fit['Intercept'] + fit['Slope']*target.LogLoad
                predictions.append(prediction)
                bootstrap_predictions.append(bi + bs*target.LogLoad)
                statuses.append(fit['Status'])
                supported.append(inside)
                fold_rows.append(dict(ReferenceRowID=int(idx), ModelID=model_id, OmittedAnimalID=omitted,
                                      TrainingAnimalIDsJSON=_json(training_ids), NTraining=fit['NTraining'],
                                      TargetAnimalID=str(target.AnimalID), TargetCondition=target.Condition,
                                      TargetLogLoad=float(target.LogLoad), TrainingLogLoadMin=fit['LoadLogMin'],
                                      TrainingLogLoadMax=fit['LoadLogMax'], InTrainingLoadSupport=inside,
                                      ReferenceModelStatus=fit['Status'], DiagnosticPredictedLogT1e=prediction,
                                      **dict(zip(STRATA, key))))
            if not all(s == 'ESTIMATED' for s in statuses):
                d.loc[idx, 'ReferenceStatus'] = next(s for s in statuses if s != 'ESTIMATED')
                continue
            prediction = float(np.mean(predictions))
            if not all(supported):
                d.loc[idx, 'ReferenceStatus'] = 'NOT_ESTIMABLE_REFERENCE_LOAD_OUTSIDE_TRAINING_SUPPORT'
                d.loc[idx, 'OutOfSupportFoldCount'] = len(supported)-sum(supported)
                d.loc[idx, 'ExtrapolationOnlyPredictedLogT1e'] = prediction
                d.loc[idx, 'ExtrapolationOnlyResilienceResidual'] = prediction-target.LogT1e
                continue
            d.loc[idx, 'ReferenceStatus'] = 'ESTIMATED_WITHIN_MATCHED_CONTROL_LOAD_SUPPORT'
            d.loc[idx, 'PrimaryEligible'] = True
            d.loc[idx, 'ReferencePredictedLogT1e'] = prediction
            d.loc[idx, 'ResilienceResidual'] = prediction-target.LogT1e
            if B:
                values = np.column_stack(bootstrap_predictions)
                if target.Condition == 'Control':
                    bp = values[:, 0]
                else:
                    # A cluster-bootstrap clone is not a new animal. The
                    # empirical LOO ensemble uses source-animal multiplicity.
                    weights = global_counts[:, [global_ids.index(a) for a in needed]]
                    valid = ~((weights > 0) & ~np.isfinite(values)).any(axis=1)
                    numerator = np.sum(np.where(weights > 0, values, 0)*weights, axis=1)
                    denominator = weights.sum(axis=1)
                    with np.errstate(divide='ignore', invalid='ignore'):
                        bp = numerator/denominator
                    bp[~valid | (denominator == 0)] = np.nan
                draws[:, idx] = bp-target.LogT1e
    lows, highs, valid_draws = [], [], []
    for idx in range(len(d)):
        lo, hi = _ci(draws[:, idx])
        lows.append(lo); highs.append(hi)
        valid_draws.append(int(np.isfinite(draws[:, idx]).sum()))
    d['ReferenceUncertaintyCI95Low'], d['ReferenceUncertaintyCI95High'] = lows, highs
    d['BootstrapValidDraws'] = valid_draws
    d['BootstrapRequestedDraws'] = B
    d['BootstrapValidFraction'] = d.BootstrapValidDraws/B if B else np.nan
    d['BootstrapPrecisionStatus'] = np.where(d.BootstrapValidFraction.ge(.8),
                                            'AT_LEAST_80_PERCENT_VALID', 'QUALIFIED_LOW_VALID_DRAW_FRACTION')
    d['UncertaintyType'] = 'ANIMAL_REFERENCE_BOOTSTRAP_CONDITIONAL_ON_TARGET_MEASUREMENTS'
    d['ReferenceMethod'] = METHOD
    d['LoadDefinition'] = 'recording-specific baseline-relative measured peak; natural logarithm'
    d['DomainInterpretation'] = d.Domain.map(_qualified_domain)
    d['PhysicalCalibrationCertifiedByReference'] = False
    return ReferenceResult(d, pd.DataFrame(model_rows), pd.DataFrame(fold_rows), draws, bootstrap_counts, seed)


def vulnerability_from_matched(reference):
    """Negative resilience-vs-log-load slope using >=3 primary protocols.

    Bootstrap draws use the identical point-estimate protocol set. A draw
    missing any required protocol is missing, never a silently changed fit.
    """
    d = reference.residuals
    rows, draws = [], []
    B = reference.residual_draws.shape[0]
    for key, q in d.groupby(ANIMAL_KEYS, sort=True):
        row = dict(zip(ANIMAL_KEYS, key))
        s = q[q.PrimaryEligible].copy()
        x, y = s.LogLoad.to_numpy(float), s.ResilienceResidual.to_numpy(float)
        row.update(NProtocolPoints=len(s), ProtocolsUsed=';'.join(s.ProtocolID),
                   VulnerabilityStatus='NOT_ESTIMABLE_FEWER_THAN_3_PROTOCOLS',
                   VulnerabilitySlope=np.nan, Resilience_vs_Load_Slope=np.nan,
                   MeanResilienceResidual=float(np.mean(y)) if len(y) else np.nan,
                   WorstResilienceResidual=float(np.min(y)) if len(y) else np.nan,
                   ResilienceSlope_R2=np.nan, ConditionalOLSSE=np.nan,
                   ConditionalOLSCI95Low=np.nan, ConditionalOLSCI95High=np.nan,
                   ReferenceUncertaintyCI95Low=np.nan, ReferenceUncertaintyCI95High=np.nan,
                   BootstrapValidDraws=0, BootstrapRequestedDraws=B,
                   PredictorDefinition='log(recording-specific baseline-relative peak)',
                   UncertaintyType='SHARED_ANIMAL_REFERENCE_BOOTSTRAP_CONDITIONAL_ON_TARGET_PROTOCOL_FEATURES',
                   Units='dimensionless', DomainInterpretation=_qualified_domain(key[0]))
        boot = np.full(B, np.nan)
        if len(s) >= 3:
            if len(s.ProtocolID.unique()) != len(s):
                raise ValueError('Vulnerability contains repeated protocols')
            xc = x-x.mean()
            denominator = float(np.dot(xc, xc))
            if np.ptp(x) <= 64*np.finfo(float).eps*max(1., float(np.max(np.abs(x)))):
                row['VulnerabilityStatus'] = 'NOT_ESTIMABLE_LOAD_NO_VARIATION'
            else:
                fit = stats.linregress(xc, y)
                critical = stats.t.ppf(.975, len(s)-2)
                row.update(VulnerabilityStatus='ESTIMATED', VulnerabilitySlope=-fit.slope,
                           Resilience_vs_Load_Slope=fit.slope, ResilienceSlope_R2=fit.rvalue**2,
                           ConditionalOLSSE=fit.stderr,
                           ConditionalOLSCI95Low=-fit.slope-critical*fit.stderr,
                           ConditionalOLSCI95High=-fit.slope+critical*fit.stderr)
                yd = reference.residual_draws[:, s.ReferenceRowID.to_numpy(int)]
                boot = -(yd @ xc)/denominator
                boot[~np.isfinite(yd).all(axis=1)] = np.nan
                lo, hi = _ci(boot)
                row.update(ReferenceUncertaintyCI95Low=lo, ReferenceUncertaintyCI95High=hi,
                           BootstrapValidDraws=int(np.isfinite(boot).sum()))
        rows.append(row); draws.append(boot)
    frame = pd.DataFrame(rows)
    frame['BootstrapValidFraction'] = frame.BootstrapValidDraws/B if B else np.nan
    return VulnerabilityResult(frame, np.column_stack(draws) if draws else np.empty((B, 0)))


def _weighted_draw_mean(values, counts):
    valid = ~((counts > 0) & ~np.isfinite(values)).any(axis=1)
    denominator = counts.sum(axis=1)
    with np.errstate(divide='ignore', invalid='ignore'):
        answer = np.sum(np.where(counts > 0, values, 0)*counts, axis=1)/denominator
    answer[~valid | (denominator == 0)] = np.nan
    return answer


def reference_group_inference(reference, vulnerability=None, seed=20261018):
    """Animal-bootstrap group contrasts including healthy-reference refitting.

    This reports uncertainty intervals, never a permutation P value that
    falsely treats estimated healthy residuals as fixed independent data.
    One target-animal draw is shared by DH/VH and all reserve endpoints.
    """
    B = reference.residual_draws.shape[0]
    rng = np.random.default_rng(seed)
    items = []
    primary = reference.residuals[reference.residuals.ProtocolID.eq('10Hz_30s')].copy()
    primary['Value'] = primary.ResilienceResidual
    items.append(('PrimaryResilienceResidual', primary,
                  reference.residual_draws[:, primary.ReferenceRowID.to_numpy(int)]))
    if vulnerability is not None:
        v = vulnerability.animals.copy()
        v['Value'] = v.VulnerabilitySlope
        items.append(('VulnerabilitySlope', v, vulnerability.draws))
    target_counts = {}
    allrows = reference.residuals
    for key, q in allrows.groupby(['Domain', 'ZT', 'Condition'], sort=True):
        ids = sorted(q.AnimalID.unique())
        if key[2] == 'Control':
            target_counts[key] = reference.control_bootstrap_counts[(key[0], key[1])]
        else:
            target_counts[key] = (ids, rng.multinomial(len(ids), np.full(len(ids), 1/len(ids)), size=B))
    rows = []
    for metric, values, draws in items:
        values = values.reset_index(drop=True)
        for (domain, zt), g in values.groupby(['Domain', 'ZT'], sort=True):
            cells = {}
            for (cond, region), q in g.groupby(['Condition', 'Region'], sort=True):
                q = q[np.isfinite(q.Value)]
                ids, counts = target_counts[(domain, zt, cond)]
                c = counts[:, [ids.index(a) for a in q.AnimalID]]
                bd = _weighted_draw_mean(draws[:, q.index], c)
                cells[(cond, region)] = (float(q.Value.mean()) if len(q) else np.nan, bd, len(q), q)
            def add(name, point, bootstrap, nc, ne, policy, npaired_c=0, npaired_e=0):
                lo, hi = _ci(bootstrap)
                counts = [n for n in [nc, ne] if n > 0]
                if not np.isfinite(point):
                    status = 'NOT_ESTIMABLE_EMPTY_CONTRAST_CELL'
                    population_lo, population_hi = np.nan, np.nan
                elif not counts or min(counts) < 2:
                    status = 'POINT_ESTIMATE_ONLY_N_LT_2_POPULATION_UNCERTAINTY_NOT_IDENTIFIABLE'
                    population_lo, population_hi = np.nan, np.nan
                else:
                    status = 'ESTIMATED_POINTWISE_ANIMAL_AND_REFERENCE_BOOTSTRAP'
                    population_lo, population_hi = lo, hi
                rows.append(dict(Domain=domain, ZT=zt, Metric=metric, Contrast=name, Difference=point,
                                 CI95Low=population_lo, CI95High=population_hi, N_Control=nc, N_Epileptic=ne,
                                 ConditionalEmpiricalBootstrapCI95Low=lo, ConditionalEmpiricalBootstrapCI95High=hi,
                                 ConditionalCIInterpretation='Observed-empirical target distribution and reference uncertainty; target population variance unidentified for n=1',
                                 InferenceStatus=status,
                                 NPairedControl=npaired_c, NPairedEpileptic=npaired_e,
                                 BootstrapValidDraws=int(np.isfinite(bootstrap).sum()),
                                 BootstrapRequestedDraws=B, UncertaintyType='SHARED_ANIMAL_TARGET_AND_REFERENCE_BOOTSTRAP',
                                 AnalysisUnit='animal', PairingPolicy=policy,
                                 PValue=np.nan, PValueStatus='NOT_CALCULATED; refitted-reference bootstrap CI only',
                                 DomainInterpretation=_qualified_domain(domain)))
            for region in ['DH', 'VH']:
                if ('Control', region) in cells and ('Epileptic', region) in cells:
                    c, cb, nc, _ = cells[('Control', region)]
                    e, eb, ne, _ = cells[('Epileptic', region)]
                    add('Epileptic-Control_' + region, e-c, eb-cb, nc, ne, 'independent cohorts')
            paired = {}
            for cond in ['Control', 'Epileptic']:
                if not all((cond, region) in cells for region in ['DH', 'VH']):
                    continue
                dh, vh = cells[(cond, 'DH')][3], cells[(cond, 'VH')][3]
                ids = sorted(set(dh.AnimalID) & set(vh.AnimalID))
                di = dh.set_index('AnimalID').loc[ids]
                vi = vh.set_index('AnimalID').loc[ids]
                point = float(np.mean(vi.Value.to_numpy()-di.Value.to_numpy())) if ids else np.nan
                global_ids, counts = target_counts[(domain, zt, cond)]
                weights = counts[:, [global_ids.index(a) for a in ids]]
                dd = draws[:, vi.index.map(lambda a: vh[vh.AnimalID.eq(a)].index[0]).to_numpy(int)] if ids else np.empty((B, 0))
                dd -= draws[:, di.index.map(lambda a: dh[dh.AnimalID.eq(a)].index[0]).to_numpy(int)] if ids else np.empty((B, 0))
                bd = _weighted_draw_mean(dd, weights)
                paired[cond] = (point, bd, len(ids))
                add('VH-DH_' + cond, point, bd, len(ids) if cond == 'Control' else 0,
                    len(ids) if cond == 'Epileptic' else 0, 'same identified animal only',
                    len(ids) if cond == 'Control' else 0, len(ids) if cond == 'Epileptic' else 0)
            if all(c in paired for c in ['Control', 'Epileptic']):
                c, cb, nc = paired['Control']; e, eb, ne = paired['Epileptic']
                add('(VH-DH)_Epileptic-Control', e-c, eb-cb, nc, ne,
                    'within-animal regional differences; independent cohorts', nc, ne)
    return pd.DataFrame(rows)


def matched_challenge_reference(challenge_long, B=20000, seed=20261017):
    """Empirical same-ZT/region Control challenge phenotype, no composite score.

    Accepts one animal-level challenge metric per row (Metric/Value/Eligible).
    Exports the target minus reference mean and an empirical Control percentile.
    A Control uses its own animal-out reference; disease uses the average of
    equally sized healthy animal-out references. Bootstrap propagates shared
    healthy-animal uncertainty only, conditional on target slope estimates.
    """
    keys = ['Domain', 'Condition', 'ZT', 'AnimalID', 'Region', 'Metric']
    needed = set(keys + ['Value', 'Eligible'])
    if needed-set(challenge_long):
        raise ValueError(f'Challenge reference missing columns: {sorted(needed-set(challenge_long))}')
    d = challenge_long.copy().reset_index(drop=True)
    if d[keys].isna().any().any():
        raise ValueError('Challenge reference identity fields may not be missing')
    d['AnimalID'] = d.AnimalID.astype(str)
    if not d.Condition.isin(['Control', 'Epileptic']).all():
        raise ValueError('Challenge reference Condition must be Control or Epileptic')
    if d.groupby('AnimalID')[['Condition', 'ZT']].nunique().gt(1).any().any():
        raise ValueError('Challenge reference animal has conflicting condition or ZT identity')
    if d.duplicated(keys).any():
        raise ValueError('Duplicate animal-level challenge metrics')
    d['Eligible'] = [strict_bool(v, field='Eligible') for v in d.Eligible]
    d['Value'] = pd.to_numeric(d.Value, errors='coerce').where(d.Eligible)
    if (d.Eligible & ~np.isfinite(d.Value)).any():
        raise ValueError('Eligible challenge metric must be finite')
    for domain in d.Domain.unique():
        _qualified_domain(domain)
    rng = np.random.default_rng(seed)
    counts_by_zt = {}
    for key, q in d[d.Condition.eq('Control')].groupby(['Domain', 'ZT'], sort=True):
        ids = sorted(q.AnimalID.unique())
        counts_by_zt[key] = (ids, rng.multinomial(len(ids), np.full(len(ids), 1/len(ids)), size=B))
    all_draws = np.full((B, len(d)), np.nan)
    for column in ['ControlMean', 'TargetMinusControlMean', 'ControlPercentile', 'ReferenceCI95Low', 'ReferenceCI95High']:
        d[column] = np.nan
    d['ReferenceStatus'] = 'NOT_ESTIMABLE_TARGET_METRIC_MISSING'
    d['NControlReferenceAnimals'] = 0
    d['NTrainingPerLOOFold'] = 0
    d['ReferenceAnimalIDsJSON'] = '[]'
    for key, q in d.groupby(['Domain', 'ZT', 'Region', 'Metric'], sort=True):
        ctrl = q[q.Condition.eq('Control') & np.isfinite(q.Value)]
        for idx, target in q.iterrows():
            if not np.isfinite(target.Value):
                continue
            needed_folds = [target.AnimalID] if target.Condition == 'Control' else ctrl.AnimalID.tolist()
            reference_ids = sorted(set(ctrl.AnimalID)-({target.AnimalID} if target.Condition == 'Control' else set()))
            d.loc[idx, 'NControlReferenceAnimals'] = len(ctrl)
            d.loc[idx, 'NTrainingPerLOOFold'] = len(ctrl)-1
            d.loc[idx, 'ReferenceAnimalIDsJSON'] = _json(reference_ids)
            if len(ctrl)-1 < 3:
                d.loc[idx, 'ReferenceStatus'] = 'NOT_ESTIMABLE_FEWER_THAN_3_TRAINING_ANIMALS'
                continue
            fold_means, percentiles, boot_means, fold_weights = [], [], [], []
            global_ids, counts = counts_by_zt[(key[0], key[1])]
            for omitted in needed_folds:
                train = ctrl[ctrl.AnimalID.ne(omitted)]
                vals = train.Value.to_numpy(float)
                fold_means.append(float(vals.mean()))
                percentiles.append(float(np.mean((vals < target.Value)+.5*(vals == target.Value))))
                weights = counts[:, [global_ids.index(a) for a in train.AnimalID]]
                means = _weighted_draw_mean(np.broadcast_to(vals, weights.shape), weights)
                means[(weights > 0).sum(axis=1) < 3] = np.nan
                boot_means.append(means)
                fold_weights.append(counts[:, global_ids.index(omitted)])
            mean = float(np.mean(fold_means))
            if target.Condition == 'Control':
                boot = boot_means[0]
            else:
                vals, weights = np.column_stack(boot_means), np.column_stack(fold_weights)
                boot = _weighted_draw_mean(vals, weights)
            difference = target.Value-boot
            all_draws[:, idx] = difference
            low, high = _ci(difference)
            d.loc[idx, ['ControlMean', 'TargetMinusControlMean', 'ControlPercentile',
                        'ReferenceCI95Low', 'ReferenceCI95High']] = [mean, target.Value-mean, float(np.mean(percentiles)), low, high]
            d.loc[idx, 'ReferenceStatus'] = 'ESTIMATED_CONDITIONAL_CHALLENGE_PHENOTYPE_REFERENCE'
    d['BootstrapValidDraws'] = np.isfinite(all_draws).sum(axis=0)
    d['BootstrapRequestedDraws'] = B
    d['BootstrapValidFraction'] = d.BootstrapValidDraws/B if B else np.nan
    d['ReferenceMethod'] = METHOD
    d['DomainInterpretation'] = d.Domain.map(_qualified_domain)
    d['UncertaintyType'] = 'SHARED_HEALTHY_ANIMAL_BOOTSTRAP_CONDITIONAL_ON_ESTIMATED_TARGET_SLOPE'
    return d, all_draws
