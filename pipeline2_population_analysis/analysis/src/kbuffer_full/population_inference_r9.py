"""R9 animal-level inference on previously admitted long-form measurements.

This module never reads recordings or chooses a calibration. It retains the
established log(EF), arithmetic-other, paired-regional-difference estimators.
Cross-ZT folders are independent animals unless identity evidence proves a
different design; repeated AnimalID values across Condition/ZT are rejected.

Bootstrap intervals are pointwise confidence intervals for animal population
effects. Prediction intervals below describe a new animal under an explicitly
labelled normal/log-normal model. Neither is a physical-calibration certificate.
"""
from __future__ import annotations

from functools import lru_cache
from itertools import combinations
import hashlib
import json
import math

import numpy as np
import pandas as pd
from scipy import stats

from .ingress import strict_bool

EF = 'EF_AccumulationOverClearance'
KEYS = ['Domain', 'Condition', 'ZT', 'AnimalID', 'Region', 'ProtocolID', 'Metric']
STRATA = ['Domain', 'Condition', 'ZT', 'Region', 'ProtocolID', 'Metric', 'Units']
SERIES = ['Domain', 'ProtocolID', 'Metric', 'Units']
CONDITIONS = ('Control', 'Epileptic')
REGIONS = ('DH', 'VH')
ZTS = (3, 8, 15)


def stable_seed(seed, *parts):
    payload = json.dumps([int(seed), *map(str, parts)], separators=(',', ':')).encode()
    return int.from_bytes(hashlib.sha256(payload).digest()[:8], 'little')


def _ci(values):
    values = np.asarray(values, float)
    finite = values[np.isfinite(values)]
    return tuple(np.quantile(finite, [.025, .975])) if len(finite) else (np.nan, np.nan)


def _scale(values, metric):
    values = np.asarray(values, float)
    return np.log(values) if metric == EF else values


def validate_animal_metrics(frame):
    required = set(KEYS + ['Units', 'Value', 'Eligible'])
    if required-set(frame):
        raise ValueError(f'Missing animal metric fields: {sorted(required-set(frame))}')
    d = frame.copy()
    if d[KEYS+['Units']].isna().any().any():
        raise ValueError('Missing animal metric identity or Units')
    if d.duplicated(KEYS).any():
        raise ValueError('Duplicate animal metric identity; aggregate technical trials first')
    if not set(d.Condition) <= set(CONDITIONS) or not set(d.Region) <= set(REGIONS):
        raise ValueError('Unexpected Condition/Region in population input')
    d['ZT'] = pd.to_numeric(d.ZT, errors='raise')
    if not d.ZT.isin(ZTS).all():
        raise ValueError('Population ZT must be 3, 8 or 15')
    identities = d[['AnimalID', 'Condition', 'ZT']].drop_duplicates()
    if identities.AnimalID.duplicated().any():
        raise ValueError('AnimalID belongs to multiple Condition/ZT cells; independent design unproven')
    if (d.groupby(['Domain', 'ProtocolID', 'Metric'], dropna=False).Units.nunique() != 1).any():
        raise ValueError('Mixed Units within domain/protocol/metric')
    d['Eligible'] = [strict_bool(v, field='Eligible') for v in d.Eligible]
    d['Value'] = pd.to_numeric(d.Value, errors='coerce')
    if (d.Eligible & ~np.isfinite(d.Value)).any():
        raise ValueError('Eligible animal metric must have a finite value')
    if (d.Eligible & d.Metric.eq(EF) & d.Value.le(0)).any():
        raise ValueError('Inference requires positive EF; zero/negative EF cannot be log transformed')
    if 'NTrials' not in d:
        d['NTrials'] = d.get('NEligibleTrials', pd.Series(0, index=d.index))
    d['NTrials'] = pd.to_numeric(d.NTrials, errors='raise')
    if d.NTrials.isna().any() or (d.NTrials < 0).any() or not np.equal(d.NTrials, np.floor(d.NTrials)).all():
        raise ValueError('NTrials must be nonnegative integer technical counts')
    if 'MissingReason' not in d:
        d['MissingReason'] = d.get('ExcludedReasons', pd.Series('', index=d.index))
    d['MissingReason'] = d.MissingReason.fillna('').astype(str)
    d.loc[~d.Eligible & d.MissingReason.eq(''), 'MissingReason'] = 'NOT_ELIGIBLE_REASON_NOT_SUPPLIED'
    d['InferenceScale'] = np.where(d.Metric.eq(EF), 'LOG_EF', 'RAW_METRIC')
    return d.sort_values(KEYS).reset_index(drop=True)


def bootstrap_linear_cells(cells, coefficients, *, draws=20000, seed=20261017, indices=None):
    """Vectorized resampling of independent animal cells, with fixed coefficients.

    A paired regional contrast must first be reduced to one difference per
    animal. For every draw each cell resamples its own animals independently.
    ``indices`` is an explicit draw matrix for estimator-equivalence tests.
    """
    cells = [np.asarray(c, float) for c in cells]
    if len(cells) != len(coefficients) or any(not len(c) for c in cells):
        return np.array([], dtype=float)
    if any(not np.isfinite(c).all() for c in cells):
        raise ValueError('Nonfinite bootstrap cell')
    sizes = np.array([len(c) for c in cells], dtype=int)
    high = np.repeat(sizes, sizes)
    offsets = np.r_[0, np.cumsum(sizes)]
    if indices is not None:
        indices = np.asarray(indices)
        if indices.shape != (draws, int(sizes.sum())) or (indices < 0).any() or (indices >= high).any():
            raise ValueError('Invalid explicit bootstrap indices')
    rng = np.random.default_rng(seed)
    out = np.zeros(draws, dtype=float)
    for start in range(0, draws, 2048):
        stop = min(start+2048, draws)
        idx = (indices[start:stop] if indices is not None else
               rng.integers(0, high, size=(stop-start, int(sizes.sum()))))
        for i, (cell, coefficient) in enumerate(zip(cells, coefficients)):
            out[start:stop] += coefficient*cell[idx[:, offsets[i]:offsets[i+1]]].mean(axis=1)
    return out


@lru_cache(maxsize=16)
def _allocations(n, k):
    return np.array(list(combinations(range(n), k)), dtype=np.int16)


def label_permutation(a, b, *, seed=20261017, exact_limit=100000, permutations=100000, statistic='mean'):
    """Two-sided independent-animal label test, exact when enumeration is small.

    Monte Carlo uses the plus-one correction. Labels exchange animals, never
    technical trials. A variance test is optional and is on the supplied scale.
    """
    a, b = np.asarray(a, float), np.asarray(b, float)
    if not len(a) or not len(b):
        return dict(PValue=np.nan, PermutationMode='NOT_ESTIMABLE_EMPTY_CELL', PermutationDraws=0)
    if not np.isfinite(a).all() or not np.isfinite(b).all():
        raise ValueError('Permutation cells must be finite')
    pooled = np.r_[a, b]; n, k = len(pooled), len(a)
    # Shared centering leaves mean differences and variances unchanged and
    # avoids cancellation in the subset sum-of-squares variance calculation.
    pooled = pooled-pooled.mean()
    if statistic == 'variance' and (len(a) < 2 or len(b) < 2):
        return dict(PValue=np.nan, PermutationMode='NOT_ESTIMABLE_VARIANCE_N_LT_2', PermutationDraws=0)
    if statistic not in ('mean', 'variance'):
        raise ValueError('Unknown permutation statistic')
    exact = math.comb(n, k) <= exact_limit
    count = math.comb(n, k) if exact else permutations
    rng = np.random.default_rng(seed); exceedances = 0
    all_idx = _allocations(n, k) if exact else None
    total, total_sq = pooled.sum(), np.dot(pooled, pooled)

    def subset_statistics(idx):
        selected = pooled[idx]; sa = selected.sum(axis=1); sb = total-sa
        if statistic == 'mean':
            return np.abs(sa/k-sb/(n-k))
        ss = (selected*selected).sum(axis=1)
        va = np.maximum(0., (ss-sa*sa/k)/(k-1))
        vb = np.maximum(0., (total_sq-ss-sb*sb/(n-k))/(n-k-1))
        eps = np.finfo(float).eps
        return np.abs(np.log((va+eps)/(vb+eps)))

    # The observed allocation must use precisely the same centered subset
    # arithmetic as the permutation distribution. Raw means can differ by a
    # few ulps and incorrectly exclude even the observed allocation itself.
    observed = float(subset_statistics(np.arange(k)[None, :])[0])
    eps = np.finfo(float).eps
    gamma_n = n*eps/(1-n*eps)
    mean_scale = max(float(np.max(np.abs(pooled))), abs(observed), np.finfo(float).tiny)
    for start in range(0, count, 4096):
        size = min(4096, count-start)
        idx = (all_idx[start:start+size] if exact else
               np.argpartition(rng.random((size, n)), k-1, axis=1)[:, :k])
        values = subset_statistics(idx)
        scale = mean_scale if statistic == 'mean' else max(1., abs(observed), float(np.max(np.abs(values))))
        tolerance = 8*gamma_n*scale
        exceedances += int((values >= observed-tolerance).sum())
    p = exceedances/count if exact else (exceedances+1)/(count+1)
    return dict(PValue=float(p), PermutationMode='EXACT_ALL_LABEL_ALLOCATIONS' if exact else 'MONTE_CARLO_PLUS_ONE',
                PermutationDraws=int(count))


def signflip(differences, *, seed=20261017, exact_limit=100000, permutations=100000):
    d = np.asarray(differences, float)
    if not len(d):
        return dict(PValue=np.nan, PermutationMode='NOT_ESTIMABLE_EMPTY_CELL', PermutationDraws=0)
    if not np.isfinite(d).all():
        raise ValueError('Signflip differences must be finite')
    exact = 2**len(d) <= exact_limit
    count = 2**len(d) if exact else permutations
    rng = np.random.default_rng(seed); exceedances = 0
    observed = abs(float((np.ones((1, len(d)))*d).mean(axis=1)[0]))
    eps = np.finfo(float).eps
    tolerance = 8*(len(d)*eps/(1-len(d)*eps))*max(float(np.max(np.abs(d))), np.finfo(float).tiny)
    for start in range(0, count, 4096):
        size = min(4096, count-start)
        if exact:
            integers = np.arange(start, start+size, dtype=np.uint64)
            signs = 2*((integers[:, None] >> np.arange(len(d), dtype=np.uint64)) & 1).astype(float)-1
        else:
            signs = rng.integers(0, 2, size=(size, len(d)))*2-1
        exceedances += int((np.abs((signs*d).mean(axis=1)) >= observed-tolerance).sum())
    return dict(PValue=float(exceedances/count if exact else (exceedances+1)/(count+1)),
                PermutationMode='EXACT_ALL_PAIRED_SIGNFLIPS' if exact else 'MONTE_CARLO_PLUS_ONE',
                PermutationDraws=int(count))


def _adjust(pvalues, method):
    p = np.asarray(pvalues, float); n = len(p)
    if not n:
        return p
    order = np.argsort(p, kind='stable'); sorted_p = p[order]
    if method == 'HOLM':
        adjusted = np.maximum.accumulate(sorted_p*(n-np.arange(n)))
    elif method == 'BH_FDR':
        adjusted = np.minimum.accumulate((sorted_p*n/(np.arange(n)+1))[::-1])[::-1]
    else:
        raise ValueError('Unknown multiplicity adjustment')
    out = np.empty(n); out[order] = np.minimum(adjusted, 1.)
    return out


def _paired(frame, condition, zt):
    q = frame[frame.Condition.eq(condition) & frame.ZT.eq(zt) & frame.Eligible]
    if q.empty:
        return np.array([], dtype=float), []
    wide = q.pivot(index='AnimalID', columns='Region', values='Value')
    if not set(REGIONS) <= set(wide):
        return np.array([], dtype=float), []
    wide = wide.dropna(subset=list(REGIONS)).sort_index()
    metric = frame.Metric.iloc[0]
    return _scale(wide.VH, metric)-_scale(wide.DH, metric), list(wide.index)


def _cell(frame, condition, zt, region):
    q = frame[frame.Condition.eq(condition) & frame.ZT.eq(zt) & frame.Region.eq(region) & frame.Eligible]
    return _scale(q.Value, frame.Metric.iloc[0]), q.AnimalID.tolist()


def _contrast(identity, contrast_type, cells, coefficients, names, ids, *, bootstrap, seed,
              permutations, exact_limit, paired=False, interaction=False, **context):
    counts = [len(c) for c in cells]
    metric = identity['Metric']; scale = 'LOG_EF' if metric == EF else 'RAW_METRIC'
    row = identity | context | dict(ContrastType=contrast_type, InferenceScale=scale,
        N_A=counts[0] if counts else 0, N_B=counts[1] if len(counts)>1 else 0,
        CellN_JSON=json.dumps(dict(zip(names, counts))),
        CellCoefficients_JSON=json.dumps(dict(zip(names, coefficients))),
        CellMeans_JSON=json.dumps({name: float(cell.mean()) if len(cell) else None for name, cell in zip(names, cells)}),
        CellValues_JSON=json.dumps({name: list(map(float, cell)) for name, cell in zip(names, cells)}),
        AnimalsByCell_JSON=json.dumps(dict(zip(names, ids))),
        NAnimalsContributing=len(set(a for cell_ids in ids for a in cell_ids)),
        BootstrapStrata=';'.join(names), BootstrapReplicates=bootstrap, Seed=int(seed),
        AnalysisUnit='paired VH-DH difference per animal' if paired else 'animal',
        Estimate=np.nan, CI95Low=np.nan, CI95High=np.nan, Ratio=np.nan,
        RatioCI95Low=np.nan, RatioCI95High=np.nan, PValue=np.nan,
        PermutationMode='NOT_ESTIMABLE_EMPTY_CELL', PermutationDraws=0,
        PMethod='', StandardizedEffect=np.nan, StandardizedEffectDefinition='',
        CliffsDelta=np.nan, Status='NOT_ESTIMABLE_EMPTY_CELL',
        CIConvention='POINTWISE_PERCENTILE_ANIMAL_BOOTSTRAP_NOT_MULTIPLICITY_ADJUSTED',
        ReferenceUncertainty='CONDITIONAL_ON_SUPPLIED_METRICS_REFERENCE_FIT_UNCERTAINTY_SEPARATE')
    if any(n == 0 for n in counts):
        return row
    estimate = float(sum(c*x.mean() for c, x in zip(coefficients, cells)))
    row['Estimate'] = estimate
    enough = min(counts) >= 2
    draws = bootstrap_linear_cells(cells, coefficients, draws=bootstrap, seed=seed) if enough else np.array([])
    row['CI95Low'], row['CI95High'] = _ci(draws)
    row['Status'] = 'ESTIMATED' if enough else 'ESTIMATED_N_LT_2_CI_UNAVAILABLE'
    if metric == EF:
        with np.errstate(over='ignore'):
            row['Ratio'], row['RatioCI95Low'], row['RatioCI95High'] = np.exp([estimate, row['CI95Low'], row['CI95High']])
    if interaction:
        row['PMethod'] = 'CENTERED_STRATIFIED_ANIMAL_BOOTSTRAP_INTERACTION_APPROXIMATE'
        row['PermutationMode'] = 'NOT_APPLICABLE_INTERACTION_NULL_IS_NOT_RAW_LABEL_EXCHANGEABILITY'
        if len(draws):
            row['PValue'] = float((1+np.sum(np.abs(draws-estimate) >= abs(estimate)-1e-15))/(len(draws)+1))
    elif len(cells) == 1:
        row.update(signflip(cells[0], seed=seed, permutations=permutations, exact_limit=exact_limit))
        row['PMethod'] = 'TWO_SIDED_PAIRED_ANIMAL_SIGNFLIP_SYMMETRY_NULL'
        sd = np.std(cells[0], ddof=1) if counts[0] > 1 else np.nan
        row['StandardizedEffect'] = estimate/sd if sd > 0 else np.nan
        row['StandardizedEffectDefinition'] = 'PAIRED_COHEN_DZ_MEAN_DIFFERENCE_OVER_SD_DIFFERENCES'
    else:
        row.update(label_permutation(cells[0], cells[1], seed=seed, permutations=permutations, exact_limit=exact_limit))
        row['PMethod'] = 'TWO_SIDED_INDEPENDENT_ANIMAL_LABEL_EXCHANGEABILITY_NULL'
        if enough:
            a, b = cells; df = len(a)+len(b)-2
            pooled_sd = np.sqrt(((len(a)-1)*a.var(ddof=1)+(len(b)-1)*b.var(ddof=1))/df)
            # Hedges small-sample approximation; sign follows exported estimate.
            row['StandardizedEffect'] = (1-3/(4*df-1))*estimate/pooled_sd if pooled_sd > 0 else np.nan
            row['StandardizedEffectDefinition'] = 'HEDGES_G_ON_INFERENCE_SCALE_APPROXIMATE_J'
        a, b = cells
        row['CliffsDelta'] = float(np.mean(np.sign(a[:, None]-b[None, :])))
    return row


def population_contrasts(frame, *, bootstrap=20000, seed=20261017, permutations=100000,
                         exact_limit=100000, family_kind='protocol'):
    """Declared contrasts with complete animals required only for regional terms.

    The triple interaction is the difference between condition effects on
    paired VH-DH differences at two independent ZTs. Its bootstrap resamples
    four animal cells separately; no inappropriate raw-label test is called.
    """
    rows = []
    config = dict(bootstrap=bootstrap, permutations=permutations, exact_limit=exact_limit)
    for key, g in frame.groupby(SERIES, sort=True, dropna=False):
        identity = dict(zip(SERIES, key))
        def add(kind, cells, coefs, names, ids, **context):
            s = stable_seed(seed, *key, kind, *[f'{k}={v}' for k, v in sorted(context.items())])
            rows.append(_contrast(identity, kind, cells, coefs, names, ids, seed=s, **config, **context))
        paired = {(condition, zt): _paired(g, condition, zt) for condition in CONDITIONS for zt in ZTS}
        cells = {(condition, zt, region): _cell(g, condition, zt, region)
                 for condition in CONDITIONS for zt in ZTS for region in REGIONS}
        for zt in ZTS:
            for region in REGIONS:
                e, ei = cells['Epileptic', zt, region]; c, ci = cells['Control', zt, region]
                add('CONDITION', [e, c], [1, -1], [f'Epileptic@ZT{zt}', f'Control@ZT{zt}'], [ei, ci],
                    ZT=zt, Region=region, Condition='Epileptic-Control', Contrast=f'Epileptic-Control within {region}')
            for condition in CONDITIONS:
                d, ids = paired[condition, zt]
                add('PAIRED_REGION', [d], [1], [f'{condition}@ZT{zt}'], [ids], paired=True,
                    ZT=zt, Region='VH-DH', Condition=condition, Contrast=f'VH-DH within {condition}')
            e, ei = paired['Epileptic', zt]; c, ci = paired['Control', zt]
            add('CONDITION_REGION', [e, c], [1, -1], [f'Epileptic@ZT{zt}', f'Control@ZT{zt}'], [ei, ci], paired=True,
                ZT=zt, Region='VH-DH', Condition='Epileptic-Control', Contrast='Condition x Region difference-in-differences')
        for za, zb in combinations(ZTS, 2):
            for condition in CONDITIONS:
                for region in REGIONS:
                    a, ai = cells[condition, za, region]; b, bi = cells[condition, zb, region]
                    add('ZT', [b, a], [1, -1], [f'{condition}@ZT{zb}', f'{condition}@ZT{za}'], [bi, ai],
                        ZT=np.nan, ZT_A=za, ZT_B=zb, Region=region, Condition=condition,
                        Contrast=f'ZT{zb}-ZT{za} within {condition} {region}')
                a, ai = paired[condition, za]; b, bi = paired[condition, zb]
                add('REGION_ZT', [b, a], [1, -1], [f'{condition}@ZT{zb}', f'{condition}@ZT{za}'], [bi, ai], paired=True,
                    ZT=np.nan, ZT_A=za, ZT_B=zb, Region='VH-DH', Condition=condition,
                    Contrast=f'Region x ZT{zb}-ZT{za} within {condition}')
            for region in REGIONS:
                ca, cai = cells['Control', za, region]; ea, eai = cells['Epileptic', za, region]
                cb, cbi = cells['Control', zb, region]; eb, ebi = cells['Epileptic', zb, region]
                add('CONDITION_ZT', [ca, ea, cb, eb], [1, -1, -1, 1],
                    [f'Control@ZT{za}', f'Epileptic@ZT{za}', f'Control@ZT{zb}', f'Epileptic@ZT{zb}'],
                    [cai, eai, cbi, ebi], interaction=True, ZT=np.nan, ZT_A=za, ZT_B=zb,
                    Region=region, Condition='Epileptic-Control', Contrast=f'Condition x ZT{zb}-ZT{za} within {region}')
            ca, cai = paired['Control', za]; ea, eai = paired['Epileptic', za]
            cb, cbi = paired['Control', zb]; eb, ebi = paired['Epileptic', zb]
            add('CONDITION_REGION_ZT', [ca, ea, cb, eb], [1, -1, -1, 1],
                [f'Control@ZT{za}', f'Epileptic@ZT{za}', f'Control@ZT{zb}', f'Epileptic@ZT{zb}'],
                [cai, eai, cbi, ebi], paired=True, interaction=True, ZT=np.nan, ZT_A=za, ZT_B=zb,
                Region='VH-DH', Condition='Epileptic-Control', Contrast=f'Condition x Region x ZT{zb}-ZT{za}')
    out = pd.DataFrame(rows)
    if out.empty:
        return out, pd.DataFrame()
    primary = ((out.Metric == EF) & out.ProtocolID.eq('10Hz_30s') &
               out.ContrastType.isin(['CONDITION', 'PAIRED_REGION', 'CONDITION_REGION'])) if family_kind == 'protocol' else pd.Series(False, index=out.index)
    secondary_name = {'protocol': 'SECONDARY_ALL_PROTOCOL_METRIC_AND_CROSS_ZT_CONTRASTS',
                      'challenge': 'CHALLENGE_SIGNED_ABSOLUTE_SCALING_COMPONENT_CONTRASTS',
                      'reference': 'MATCHED_REFERENCE_RESILIENCE_VULNERABILITY_CONTRASTS'}.get(family_kind)
    if secondary_name is None:
        raise ValueError('family_kind must be protocol, challenge or reference')
    out['MultiplicityFamily'] = np.where(primary, 'PRIMARY_10HZ30_EF_15_WITHIN_ZT_CONTRASTS', secondary_name)
    out['AdjustmentMethod'] = np.where(primary, 'HOLM', 'BH_FDR')
    out['AdjustedP'] = np.nan; families = []
    for (domain, family), idx in out.groupby(['Domain', 'MultiplicityFamily']).groups.items():
        ids = list(idx); valid = [i for i in ids if np.isfinite(out.loc[i, 'PValue'])]
        method = out.loc[ids[0], 'AdjustmentMethod']
        adjusted = _adjust(out.loc[ids, 'PValue'].fillna(1.), method)
        out.loc[valid, 'AdjustedP'] = pd.Series(adjusted, index=ids).loc[valid]
        out.loc[ids, 'FamilySizeDeclared'] = len(ids)
        out.loc[ids, 'FamilySizeEstimable'] = len(valid)
        families.append(dict(Domain=domain, MultiplicityFamily=family, AdjustmentMethod=method,
                             NDeclaredTests=len(ids), NEstimableTests=len(valid),
                             NUnavailableTests=len(ids)-len(valid),
                             AdjustmentScope='WITHIN_DOMAIN_ALL_DECLARED_TESTS_UNAVAILABLE_P_EQUALS_1_FOR_ADJUSTMENT_ONLY',
                             CIAdjustment='NONE_POINTWISE_95_PERCENT',
                             OtherDomainsAndFamilies='NOT_ONE_GLOBAL_EXPERIMENT_WIDE_ADJUSTMENT'))
    return out, pd.DataFrame(families)


def group_summaries(frame, *, bootstrap=20000, seed=20261017, bayes_draws=50000):
    summaries, bayesian = [], []
    for key, g in frame.groupby(STRATA, sort=True, dropna=False):
        identity = dict(zip(STRATA, key)); q = g[g.Eligible]; x = q.Value.to_numpy(float)
        n = len(x); metric = identity['Metric']; y = _scale(x, metric)
        row = identity | dict(NExpectedAnimalRows=len(g), NAnimals=n,
            NMissingAnimals=len(g)-n, NTechnicalTrials=int(q.NTrials.sum()),
            AnimalsUsed=';'.join(q.AnimalID),
            InferenceScale='LOG_EF' if metric == EF else 'RAW_METRIC',
            CenterEstimator='GEOMETRIC_MEAN' if metric == EF else 'ARITHMETIC_MEAN',
            Mean=np.nan, GeometricMean=np.nan, Center=np.nan, Median=np.nan, Q25=np.nan, Q75=np.nan,
            IQR=np.nan, Min=np.nan, Max=np.nan, SD=np.nan, InferenceScaleSD=np.nan,
            SD_CI95Low=np.nan, SD_CI95High=np.nan, MeanCI95Low=np.nan, MeanCI95High=np.nan,
            CenterCI95Low=np.nan, CenterCI95High=np.nan,
            PI95Low=np.nan, PI95High=np.nan, GSD=np.nan,
            CIConvention='POINTWISE_ANIMAL_BOOTSTRAP_FOR_POPULATION_CENTER_NOT_PREDICTION_INTERVAL',
            PredictionIntervalMeaning='95% model-based prediction interval for one new animal',
            PredictionIntervalModel='NORMAL_LOG_EF' if metric == EF else 'NORMAL_RAW_METRIC',
            PredictionIntervalCaveat='MODEL_ASSUMPTION_NOT_EMPIRICAL_GUARANTEED_COVERAGE_SMALL_N',
            BootstrapReplicates=bootstrap, Status='NOT_ESTIMABLE_NO_VALID_ANIMALS')
        if n:
            row.update(Mean=float(x.mean()), Median=float(np.median(x)),
                       Q25=float(np.quantile(x, .25)), Q75=float(np.quantile(x, .75)),
                       IQR=float(np.quantile(x, .75)-np.quantile(x, .25)),
                       Min=float(x.min()), Max=float(x.max()), Status='ESTIMATED_N_LT_2_UNCERTAINTY_UNAVAILABLE')
            if metric == EF:
                row['GeometricMean'] = float(np.exp(y.mean()))
            row['Center'] = row['GeometricMean'] if metric == EF else row['Mean']
        if n >= 2:
            s = stable_seed(seed, *key, 'GROUP_SUMMARY'); rng = np.random.default_rng(s)
            # All resampling units here are animal aggregates, not trials.
            draw_x = x[rng.integers(0, n, size=(bootstrap, n))]
            if metric == EF:
                centers = np.exp(np.log(draw_x).mean(axis=1))
            else:
                centers = draw_x.mean(axis=1)
            row['MeanCI95Low'], row['MeanCI95High'] = _ci(centers)
            row['CenterCI95Low'], row['CenterCI95High'] = row['MeanCI95Low'], row['MeanCI95High']
            row['SD_CI95Low'], row['SD_CI95High'] = _ci(draw_x.std(axis=1, ddof=1))
            row['SD'] = float(x.std(ddof=1)); row['InferenceScaleSD'] = float(y.std(ddof=1))
            row['Status'] = 'ESTIMATED'
            if metric == EF:
                row['GSD'] = float(np.exp(y.std(ddof=1)))
            # A continuous normal prediction model is inappropriate for the
            # bounded proportion of technical trials with an undershoot.
            if metric != 'UndershootPresence':
                halfwidth = stats.t.ppf(.975, n-1)*y.std(ddof=1)*np.sqrt(1+1/n)
                pi = np.array([y.mean()-halfwidth, y.mean()+halfwidth])
                row['PI95Low'], row['PI95High'] = np.exp(pi) if metric == EF else pi
            else:
                row['PredictionIntervalModel'] = 'NOT_ESTIMATED_BOUNDED_TRIAL_PRESENCE_PROPORTION'
            if metric == EF and bayes_draws and y.std(ddof=1) > 0:
                # Existing Pipeline 2 Jeffreys-prior normal model on log(EF).
                from .statistics import bayes_reference_posterior
                bayesian.append(identity | bayes_reference_posterior(x, draws=bayes_draws, seed=stable_seed(seed, *key, 'JEFFREYS_EF')) |
                                dict(Model='NORMAL_LOG_EF_JEFFREYS_PRIOR_SECONDARY',
                                     Draws=bayes_draws, Unit='dimensionless',
                                     PosteriorPredictiveMeaning='NEW_ANIMAL_DISTRIBUTION_NOT_MEAN_CREDIBLE_INTERVAL'))
        summaries.append(row)
    return pd.DataFrame(summaries), pd.DataFrame(bayesian)


def _repeat_anova(counts, means, sumsquares):
    """One-way random-effects ICC(1,1); unequal repeats use effective n0.

    Negative ICC values are retained. They are not silently clipped to make
    reliability appear positive. Biological variance is separately truncated at
    zero only for the explicitly labelled descriptive MoM SD.
    """
    counts, means, sumsquares = map(lambda a: np.asarray(a, float), (counts, means, sumsquares))
    k = counts.shape[-1]; n = counts.sum(axis=-1)
    grand = (counts*means).sum(axis=-1)/n
    msw = sumsquares.sum(axis=-1)/(n-k)
    msb = (counts*(means-grand[..., None])**2).sum(axis=-1)/(k-1)
    n0 = (n-(counts*counts).sum(axis=-1)/n)/(k-1)
    denominator = msb+(n0-1)*msw
    icc = np.divide(msb-msw, denominator, out=np.full_like(np.asarray(denominator), np.nan), where=denominator>0)
    return msw, msb, n0, icc


def technical_repeatability(trial_metrics, *, bootstrap=20000, seed=20261017):
    """Metric-specific repeatability stratified by ZT/condition/region/protocol.

    The ICC uses only animals with >=2 valid independent repeats. Every
    animal's full repeat block stays together in its bootstrap. No pooled
    Control/Epileptic, DH/VH or cross-ZT technical variance is substituted.
    """
    required = set(KEYS+['Repeat', 'Units', 'Value', 'Eligible'])
    if required-set(trial_metrics):
        raise ValueError(f'Missing technical metric fields: {sorted(required-set(trial_metrics))}')
    t = trial_metrics.copy()
    if t[KEYS+['Units', 'Repeat']].isna().any().any():
        raise ValueError('Missing technical metric identity or Units')
    if t.duplicated(KEYS+['Repeat']).any():
        raise ValueError('Duplicate technical metric identity')
    if (t.groupby(['Domain', 'ProtocolID', 'Metric'], dropna=False).Units.nunique() != 1).any():
        raise ValueError('Mixed technical Units within domain/protocol/metric')
    identity = t[['AnimalID', 'Condition', 'ZT']].drop_duplicates()
    if identity.AnimalID.duplicated().any():
        raise ValueError('Technical AnimalID belongs to multiple Condition/ZT cells')
    t['Eligible'] = [strict_bool(v, field='Eligible') for v in t.Eligible]
    t['Value'] = pd.to_numeric(t.Value, errors='coerce')
    if (t.Eligible & ~np.isfinite(t.Value)).any():
        raise ValueError('Eligible technical metric must have a finite value')
    if (t.Eligible & t.Metric.eq(EF) & t.Value.le(0)).any():
        raise ValueError('Technical repeatability requires positive EF')
    rows, pairs = [], []
    for key, all_g in t.groupby(STRATA, sort=True, dropna=False):
        identity = dict(zip(STRATA, key)); metric = identity['Metric']; g = all_g[all_g.Eligible]
        repeated = []
        for animal, a in g.groupby('AnimalID', sort=True):
            a = a.sort_values('Repeat'); y = _scale(a.Value, metric)
            if len(y) >= 2:
                repeated.append((animal, len(y), float(y.mean()), float(np.sum((y-y.mean())**2))))
                pairs.append(identity | dict(AnimalID=animal, NValidRepeats=len(y),
                    RepeatID1=a.Repeat.iloc[0], RepeatID2=a.Repeat.iloc[1],
                    Value1=float(y[0]), Value2=float(y[1]), Difference=float(y[1]-y[0]),
                    PairScale='LOG_EF' if metric == EF else 'RAW_METRIC',
                    PairSelection='FIRST_TWO_VALID_IDENTITY_DISTINCT_REPEATS_ADDITIONAL_REPEATS_IN_ANOVA'))
        row = identity | dict(NAllAnimalsWithValidMetric=int(g.AnimalID.nunique()),
            NRepeatAnimals=len(repeated), NValidTrials=int(len(g)), NTrialsInRepeatability=0,
            TechnicalScale='LOG_EF' if metric == EF else 'RAW_METRIC',
            WithinUnitSD=np.nan, WithinUnitVariance=np.nan, WithinDF=0,
            ICC=np.nan, ICC_CI95Low=np.nan, ICC_CI95High=np.nan,
            NFiniteICCBootstrapDraws=0,
            ICCDefinition='ONE_WAY_RANDOM_EFFECTS_ICC_1_1_UNBALANCED_EFFECTIVE_N0',
            ICCStatus='NOT_ESTIMABLE_FEWER_THAN_3_REPEATED_ANIMALS',
            TechnicalStatus='NOT_ESTIMABLE_NO_INDEPENDENT_REPEAT_PAIRS',
            MeanRepeatDifference=np.nan, DifferenceSD=np.nan, BA_LoA95Low=np.nan, BA_LoA95High=np.nan,
            RepeatabilityCoefficient95=np.nan, BootstrapReplicates=bootstrap,
            BootstrapUnit='ANIMAL_WITH_ALL_ITS_VALID_TECHNICAL_REPEATS',
            Assumptions='EXCHANGEABLE_TECHNICAL_REPEATS_CONSTANT_WITHIN_STRATUM_VARIANCE')
        if repeated:
            _, ni, mi, ss = zip(*repeated); ni, mi, ss = map(np.asarray, (ni, mi, ss))
            within_df = int(np.sum(ni-1)); msw = float(ss.sum()/within_df)
            row.update(NTrialsInRepeatability=int(ni.sum()), WithinDF=within_df,
                       WithinUnitVariance=msw, WithinUnitSD=np.sqrt(msw),
                       TechnicalStatus='ESTIMATED_WITHIN_ANIMAL_POOLED_RESIDUAL_VARIANCE',
                       RepeatabilityCoefficient95=float(1.96*np.sqrt(2*msw)))
            pp = pd.DataFrame(pairs[-len(repeated):]); differences = pp.Difference.to_numpy()
            row['MeanRepeatDifference'] = float(differences.mean())
            if len(repeated) >= 2:
                sd = float(differences.std(ddof=1)); row['DifferenceSD'] = sd
                row['BA_LoA95Low'], row['BA_LoA95High'] = differences.mean()+np.array([-1., 1.])*1.96*sd
            if len(repeated) >= 3:
                _, _, _, icc = _repeat_anova(ni, mi, ss)
                row['ICC'] = float(icc); row['ICCStatus'] = 'ESTIMATED_DESCRIPTIVE_SMALL_N'
                rng = np.random.default_rng(stable_seed(seed, *key, 'ICC_ANIMAL_BLOCK_BOOTSTRAP'))
                idx = rng.integers(0, len(ni), size=(bootstrap, len(ni)))
                _, _, _, boot_icc = _repeat_anova(ni[idx], mi[idx], ss[idx])
                row['ICC_CI95Low'], row['ICC_CI95High'] = _ci(boot_icc)
                row['NFiniteICCBootstrapDraws'] = int(np.isfinite(boot_icc).sum())
        rows.append(row)
    return pd.DataFrame(rows), pd.DataFrame(pairs)


def variance_decomposition(animal_metrics, technical_summary):
    """Descriptive per-stratum measurement correction to animal-mean variance.

    This retains the existing method-of-moments formula, but technical variance
    must now come from the same ZT/condition/region/protocol/metric. It is not a
    fitted random-effects estimate and uses no technical variance imputation.
    """
    technical = {tuple(row[k] for k in STRATA): row for row in technical_summary.to_dict('records')}
    rows = []
    for key, g in animal_metrics.groupby(STRATA, sort=True, dropna=False):
        q = g[g.Eligible]; n = len(q); y = _scale(q.Value, g.Metric.iloc[0])
        row = dict(zip(STRATA, key)) | dict(NAnimals=n, ObservedAnimalSD=np.std(y, ddof=1) if n>1 else np.nan,
            VarianceScale='LOG_EF' if g.Metric.iloc[0] == EF else 'RAW_METRIC',
            TechnicalTrialVariance=np.nan, EstimatedMeasurementVarianceOfAnimalMean=np.nan,
            BiologicalVarianceUntruncated=np.nan, MoM_BiologicalSD=np.nan,
            ObservedVarianceAboveTechnicalFraction=np.nan,
            Status='NOT_ESTIMABLE_NEEDS_TWO_ANIMALS_AND_MATCHED_TECHNICAL_VARIANCE',
            Caveat='DESCRIPTIVE_MOM_NOT_RANDOM_EFFECTS_MODEL_TECHNICAL_VARIANCE_ASSUMED_COMMON_WITHIN_STRATUM')
        tech = technical.get(key)
        if n >= 2 and tech and np.isfinite(tech['WithinUnitVariance']) and q.NTrials.gt(0).all():
            observed = float(y.var(ddof=1)); trial_variance = tech['WithinUnitVariance']
            measurement = float(trial_variance*np.mean(1/q.NTrials))
            biological = observed-measurement
            row.update(TechnicalTrialVariance=trial_variance, EstimatedMeasurementVarianceOfAnimalMean=measurement,
                       BiologicalVarianceUntruncated=biological, MoM_BiologicalSD=np.sqrt(max(0., biological)),
                       ObservedVarianceAboveTechnicalFraction=max(0., biological)/observed if observed>0 else np.nan,
                       Status='ESTIMATED_TRUNCATED_AT_ZERO_IF_NEGATIVE')
        rows.append(row)
    return pd.DataFrame(rows)


def variability_contrasts(frame, *, bootstrap=20000, seed=20261017,
                         permutations=100000, exact_limit=100000):
    """Condition SD ratios on each metric's established inference scale."""
    rows = []
    for key, g in frame.groupby(SERIES, sort=True, dropna=False):
        identity = dict(zip(SERIES, key))
        for zt in ZTS:
            for region in REGIONS:
                e, _ = _cell(g, 'Epileptic', zt, region); c, _ = _cell(g, 'Control', zt, region)
                row = identity | dict(ZT=zt, Region=region, N_Control=len(c), N_Epileptic=len(e),
                    InferenceScale='LOG_EF' if identity['Metric'] == EF else 'RAW_METRIC',
                    SD_Control=np.std(c, ddof=1) if len(c)>1 else np.nan,
                    SD_Epileptic=np.std(e, ddof=1) if len(e)>1 else np.nan,
                    SDRatio_EpilepticOverControl=np.nan, CI95Low=np.nan, CI95High=np.nan,
                    NormalModelF_CI95Low=np.nan, NormalModelF_CI95High=np.nan,
                    NFiniteBootstrapRatios=0, NUndefinedBootstrapRatios=0,
                    BootstrapCIConvention='CONDITIONAL_ON_NONZERO_RESAMPLED_CONTROL_SD_FINITE_RATIO_DRAWS',
                    NormalModelF_CIAssumption='INDEPENDENT_NORMAL_ANIMAL_VALUES_ON_INFERENCE_SCALE',
                    PValue=np.nan, PermutationDraws=0, PermutationMode='NOT_ESTIMABLE_N_LT_2',
                    PMethod='TWO_SIDED_LOG_VARIANCE_RATIO_ANIMAL_LABEL_TEST',
                    PermutationNull='FULL_DISTRIBUTION_LABEL_EXCHANGEABILITY_NOT_VARIANCE_ONLY_IF_GROUP_MEANS_DIFFER',
                    Status='NOT_ESTIMABLE_N_LT_2')
                if len(c)>=2 and len(e)>=2:
                    s = stable_seed(seed, *key, zt, region, 'VARIANCE_RATIO')
                    rng = np.random.default_rng(s)
                    eb = e[rng.integers(0, len(e), size=(bootstrap, len(e)))].std(axis=1, ddof=1)
                    cb = c[rng.integers(0, len(c), size=(bootstrap, len(c)))].std(axis=1, ddof=1)
                    # Zero denominators stay missing, never epsilon-filled ratios.
                    ratios = np.divide(eb, cb, out=np.full(bootstrap, np.nan), where=cb>0)
                    row['NFiniteBootstrapRatios'] = int(np.isfinite(ratios).sum())
                    row['NUndefinedBootstrapRatios'] = int(np.sum(~np.isfinite(ratios)))
                    row['CI95Low'], row['CI95High'] = _ci(ratios)
                    row['SDRatio_EpilepticOverControl'] = row['SD_Epileptic']/row['SD_Control'] if row['SD_Control']>0 else np.nan
                    if row['SD_Control']>0 and row['SD_Epileptic']>0 and identity['Metric']!='UndershootPresence':
                        variance_ratio = row['SDRatio_EpilepticOverControl']**2
                        row['NormalModelF_CI95Low'] = np.sqrt(variance_ratio/stats.f.ppf(.975, len(e)-1, len(c)-1))
                        row['NormalModelF_CI95High'] = np.sqrt(variance_ratio/stats.f.ppf(.025, len(e)-1, len(c)-1))
                    row.update(label_permutation(e, c, seed=s, permutations=permutations,
                                                 exact_limit=exact_limit, statistic='variance'))
                    row['Status'] = 'ESTIMATED' if row['SD_Control']>0 else 'RATIO_UNDEFINED_CONTROL_SD_ZERO'
                rows.append(row)
    out = pd.DataFrame(rows)
    if not out.empty:
        out['AdjustedP'] = np.nan
        out['MultiplicityFamily'] = 'ALL_METRIC_STRATIFIED_CONDITION_VARIANCE_COMPARISONS'
        out['AdjustmentMethod'] = 'BH_FDR'
        for _, idx in out.groupby('Domain').groups.items():
            ids = list(idx); valid = [i for i in ids if np.isfinite(out.loc[i, 'PValue'])]
            adjusted = _adjust(out.loc[ids, 'PValue'].fillna(1.), 'BH_FDR')
            out.loc[valid, 'AdjustedP'] = pd.Series(adjusted, index=ids).loc[valid]
            out.loc[ids, 'FamilySizeDeclared'] = len(ids)
            out.loc[ids, 'FamilySizeEstimable'] = len(valid)
    return out


def challenge_to_long(fits):
    rows = []
    for result in fits.to_dict('records'):
        fields = ['SignedSlope']
        if result['Model'] == 'Robustness':
            fields += ['RobustnessAbsSlope', 'LogEF_SD_AcrossProtocols']
        for field in fields:
            value = result.get(field, np.nan)
            eligible = result.get('FitStatus') == 'ESTIMATED' and np.isfinite(value)
            identity = {k: result[k] for k in ['Domain', 'Condition', 'ZT', 'AnimalID', 'Region']}
            rows.append(identity | dict(ProtocolID='MULTI_PROTOCOL', Metric=result['Model']+'_'+field,
                Value=value, Units='dimensionless', Eligible=eligible, NTrials=0,
                NProtocolPoints=result.get('NProtocolPoints', 0), RepeatIDsUsed='',
                MissingReason='' if eligible else result.get('FitStatus', 'FIT_STATUS_MISSING'),
                SourceModel=result['Model'], SourceField=field,
                UnitOfReplication='ONE_FIT_PER_ANIMAL_REGION_NOT_PROTOCOL_POINT'))
    return pd.DataFrame(rows)


def leave_one_animal_out(contrasts):
    """Analytic influence check for every declared contrast, without new testing.

    Omission removes an animal's complete contribution. Paired terms already
    contain its single VH-DH difference; marginal terms contain one regional
    observation. No confidence interval or p-value is recomputed here.
    """
    rows = []
    for result in contrasts.to_dict('records'):
        if not np.isfinite(result['Estimate']):
            continue
        values = json.loads(result['CellValues_JSON']); animals = json.loads(result['AnimalsByCell_JSON'])
        coefficients = json.loads(result['CellCoefficients_JSON'])
        identity = {k: result.get(k) for k in SERIES+['ZT', 'ZT_A', 'ZT_B', 'Condition', 'Region', 'ContrastType', 'Contrast']}
        ids = sorted({animal for members in animals.values() for animal in members})
        for animal in ids:
            means = []
            for cell, members in animals.items():
                remaining = [value for member, value in zip(members, values[cell]) if member != animal]
                means.append(coefficients[cell]*np.mean(remaining) if remaining else np.nan)
            estimate = float(np.sum(means))
            rows.append(identity | dict(OmittedAnimal=animal, FullEstimate=result['Estimate'],
                OmissionEstimate=estimate, Change=estimate-result['Estimate'],
                SignReversed=bool(estimate*result['Estimate']<0) if np.isfinite(estimate) else pd.NA,
                Status='ESTIMATED' if np.isfinite(estimate) else 'NOT_ESTIMABLE_EMPTY_CELL_AFTER_OMISSION',
                Scope='POINT_ESTIMATE_INFLUENCE_ONLY_NO_NEW_SIGNIFICANCE_TESTS'))
    return pd.DataFrame(rows)


def cross_zt_model_sensitivity(frame):
    """Existing paired-DV HC3 and animal-cluster marginal model as sensitivity.

    These are asymptotic small-sample-qualified model coefficients, separate
    from the animal bootstrap/exact contrasts. Rank-deficient fits are reported
    rather than accepting aliased coefficients as identified interactions.
    """
    import statsmodels.formula.api as smf

    rows = []
    for key, g in frame.groupby(SERIES, sort=True, dropna=False):
        identity = dict(zip(SERIES, key)); q = g[g.Eligible].copy()
        q['Y'] = _scale(q.Value, identity['Metric'])
        wide = q.pivot(index=['AnimalID', 'Condition', 'ZT'], columns='Region', values='Y').reset_index()
        if set(REGIONS) <= set(wide):
            paired = wide.dropna(subset=list(REGIONS)).copy(); paired['DV'] = paired.VH-paired.DH
        else:
            paired = pd.DataFrame()
        models = [('PAIRED_DV_HC3_SENSITIVITY', paired, 'DV ~ C(Condition)*C(ZT)', 'HC3'),
                  ('MARGINAL_ANIMAL_CLUSTER_SENSITIVITY', q, 'Y ~ C(Condition)*C(Region)*C(ZT)', 'cluster')]
        for name, data, formula, covariance in models:
            base = identity | dict(Model=name, Formula=formula, NRows=len(data),
                NAnimals=int(data.AnimalID.nunique()) if len(data) else 0,
                PMethod='ASYMPTOTIC_ROBUST_MODEL_COEFFICIENT_SENSITIVITY_NOT_EXACT',
                Caveat='SMALL_ANIMAL_N_ASYMPTOTIC_P_VALUES_QUALIFIED_PRIMARY_INFERENCE_IS_RESAMPLING')
            if data.empty or data.ZT.nunique()<2 or data.Condition.nunique()<2:
                rows.append(base | dict(Status='NOT_ESTIMABLE_NEEDS_CONDITIONS_AND_MULTIPLE_ZT'))
                continue
            model = smf.ols(formula, data=data)
            rank = np.linalg.matrix_rank(model.exog)
            if rank != model.exog.shape[1] or len(data)-rank < 3:
                rows.append(base | dict(Status='NOT_ESTIMABLE_DESIGN_RANK_OR_RESIDUAL_DF',
                                        DesignRank=rank, NParameters=model.exog.shape[1]))
                continue
            fit = model.fit(cov_type=covariance, **({'cov_kwds': {'groups': data.AnimalID}} if covariance=='cluster' else {}))
            # Perfect-fit synthetic/degenerate data can yield a tiny negative
            # robust covariance diagonal. Preserve that failure rather than
            # clipping it to zero and manufacturing finite certainty.
            variances = np.diag(fit.cov_params())
            reference = (stats.t(getattr(fit, 'df_resid_inference', fit.df_resid))
                         if fit.use_t else stats.norm)
            critical = reference.ppf(.975)
            for i, term in enumerate(fit.params.index):
                variance = variances[i]; se = np.sqrt(variance) if variance>0 else np.nan
                estimate = fit.params[term]
                p = float(2*reference.sf(abs(estimate/se))) if np.isfinite(se) else np.nan
                rows.append(base | dict(Term=term, Estimate=estimate, SE=se,
                    PValue=p, CI95Low=estimate-critical*se, CI95High=estimate+critical*se,
                    RobustVariance=variance, DesignRank=rank, NParameters=model.exog.shape[1],
                    Status='ESTIMATED_ASYMPTOTIC_SENSITIVITY' if np.isfinite(se)
                           else 'NOT_ESTIMABLE_ROBUST_VARIANCE_ZERO_NEGATIVE_OR_NONFINITE'))
    out = pd.DataFrame(rows)
    if not out.empty and 'PValue' in out:
        out['AdjustedP'] = np.nan; out['MultiplicityFamily'] = out.Model+'_ALL_COEFFICIENTS'
        for _, idx in out.groupby(['Domain', 'MultiplicityFamily']).groups.items():
            ids = list(idx); valid = [i for i in ids if np.isfinite(out.loc[i, 'PValue'])]
            adjusted = _adjust(out.loc[ids, 'PValue'].fillna(1.), 'BH_FDR')
            out.loc[valid, 'AdjustedP'] = pd.Series(adjusted, index=ids).loc[valid]
            out.loc[ids, 'FamilySizeDeclared'] = len(ids)
            out.loc[ids, 'AdjustmentMethod'] = 'BH_FDR'
    return out


def analyze_population(animal_long, trial_metrics=None, *, bootstrap=20000, seed=20261017,
                       permutations=100000, exact_limit=100000, family_kind='protocol',
                       bayes_draws=50000, variance_tests=True, model_sensitivity=True):
    """Return analysis tables without writing files or touching prior run assets.

    Caller provenance must establish the cohort, source and metric QC before
    this boundary. This function preserves ineligible rows and reasons. Healthy
    reference quantities are analyzed conditionally here; the independent
    reference module must separately propagate model/reference uncertainty.
    """
    if bootstrap < 2 or permutations < 1 or exact_limit < 1:
        raise ValueError('Invalid resampling configuration')
    d = validate_animal_metrics(animal_long)
    if trial_metrics is not None:
        paired_keys = trial_metrics[KEYS+['Units']].drop_duplicates().merge(
            d[KEYS+['Units']], on=KEYS, how='left', suffixes=('_Trial', '_Animal'),
            validate='one_to_one', indicator=True)
        if not paired_keys._merge.eq('both').all() or not paired_keys.Units_Trial.eq(paired_keys.Units_Animal).all():
            raise ValueError('Orphan or unit-mismatched technical metric relative to animal table')
    summaries, bayesian = group_summaries(d, bootstrap=bootstrap, seed=seed, bayes_draws=bayes_draws)
    contrasts, families = population_contrasts(d, bootstrap=bootstrap, seed=seed,
        permutations=permutations, exact_limit=exact_limit, family_kind=family_kind)
    missing = (d.assign(Missing=~d.Eligible).groupby(STRATA+['MissingReason'], dropna=False)
               .agg(NAnimalRows=('AnimalID', 'nunique'), NMissing=('Missing', 'sum')).reset_index())
    technical, pairs = (technical_repeatability(trial_metrics, bootstrap=bootstrap, seed=seed)
                        if trial_metrics is not None else (pd.DataFrame(), pd.DataFrame()))
    variability = (variability_contrasts(d, bootstrap=bootstrap, seed=seed,
                   permutations=permutations, exact_limit=exact_limit) if variance_tests else pd.DataFrame())
    return dict(animal_metrics=d, group_summaries=summaries, contrasts=contrasts,
                multiplicity_families=families, missingness=missing,
                technical_repeatability=technical, technical_repeat_pairs=pairs,
                biological_variance_decomposition=variance_decomposition(d, technical),
                variability_contrasts=variability, ef_bayesian_secondary=bayesian,
                leave_one_animal_out=leave_one_animal_out(contrasts),
                cross_zt_model_sensitivity=cross_zt_model_sensitivity(d) if model_sensitivity else pd.DataFrame())
