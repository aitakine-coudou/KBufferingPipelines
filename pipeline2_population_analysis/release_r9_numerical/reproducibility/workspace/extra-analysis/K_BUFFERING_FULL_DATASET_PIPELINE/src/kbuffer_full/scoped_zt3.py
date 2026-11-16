"""Explicit ZT3 scope and metric-specific aggregation; no waveform estimators."""
from __future__ import annotations

import numpy as np
import pandas as pd
from .ingress import admit_rows, authority, strict_bool

PRIMARY = {'2.5Hz_40s', '5Hz_20s', '10Hz_10s', '10Hz_30s'}
GROUP = ['Condition', 'ZT', 'DateCode', 'AnimalID', 'Region', 'ProtocolID', 'Domain']


def validate_scope(frame, *, kind='trace', require_all_animals=True):
    """Never silently drop an out-of-scope observation at the analysis boundary."""
    if frame.empty or not pd.to_numeric(frame.ZT, errors='raise').eq(3).all():
        raise ValueError('ZT3 analysis requires nonempty, already scoped ZT3 input')
    d = admit_rows(frame, kind=kind)
    policy = authority()
    policy = policy[policy.FinalPrimaryInclude & policy.ZT.eq(3)].set_index('AnimalID')
    if require_all_animals and set(d.AnimalID) != set(policy.index):
        raise ValueError('ZT3 scope must retain exactly the 13 authorized animal identities')
    for row in d.itertuples():
        if row.Region not in policy.loc[row.AnimalID, 'ExpectedRegions'].split(';'):
            raise ValueError('ZT3 region conflicts with authoritative animal identity')
    if not d.ProtocolID.isin(PRIMARY).all():
        raise ValueError('ZT3 primary scope permits only four non-100-Hz protocols')
    return d


def aggregate_metrics(eligibility):
    """Available-case technical aggregation within each metric and protocol.

    EF keeps its established geometric mean. Other scalar metrics keep the
    arithmetic mean. Not-detected magnitudes remain missing, not exact zeros.
    """
    required = set(GROUP + ['Repeat', 'Metric', 'Value', 'Eligible', 'Units', 'EligibilityStatus', 'Reason'])
    if required - set(eligibility):
        raise ValueError(f'Missing metric eligibility fields: {sorted(required - set(eligibility))}')
    d = eligibility.copy()
    d['Eligible'] = [strict_bool(x, field='Eligible') for x in d.Eligible]
    if d.duplicated(GROUP + ['Repeat', 'Metric']).any():
        raise ValueError('Duplicate metric/trial identity')
    rows = []
    for key, g in d.groupby(GROUP + ['Metric'], dropna=False):
        if g.Units.nunique(dropna=False) != 1:
            raise ValueError('Mixed units within a metric aggregate')
        values = pd.to_numeric(g.Value, errors='coerce')
        selected = g.Eligible
        if (selected & ~np.isfinite(values)).any():
            raise ValueError('Eligible metric must have a finite measured value')
        vals = values[selected].to_numpy(float)
        metric = key[-1]
        if metric == 'EF_AccumulationOverClearance' and (vals <= 0).any():
            raise ValueError('Eligible EF must be positive')
        value = (float(np.exp(np.mean(np.log(vals)))) if metric == 'EF_AccumulationOverClearance'
                 else float(vals.mean())) if len(vals) else np.nan
        rows.append(dict(zip(GROUP + ['Metric'], key)) | {
            'Value': value, 'Units': g.Units.iloc[0], 'NEligibleTrials': int(selected.sum()),
            'NAvailableTrials': len(g), 'RepeatIDsUsed': ';'.join(map(str, sorted(g.loc[selected, 'Repeat']))),
            'MetricStatus': 'ESTIMATED' if len(vals) else 'NOT_ESTIMABLE',
            'ExcludedReasons': ';'.join(sorted(set(g.loc[~selected, 'Reason'].dropna().astype(str)))),
            'Aggregation': 'GEOMETRIC_MEAN' if metric == 'EF_AccumulationOverClearance' else 'ARITHMETIC_MEAN',
        })
    return pd.DataFrame(rows)
