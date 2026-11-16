from __future__ import annotations

import hashlib
import json
import os
import tempfile
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

VERSION = '3.3.7-acceptance-profile-signature'
CURRENTS = (50, 75, 100, 125, 150, 175)
FEATURES = ('peak_depolarization_mV', 'rise_slope_mV_per_s', 'rise_tau_s',
            'plateau_slope_mV_per_s', 'decay_slope_mV_per_s', 'decay_tau_s',
            'undershoot_magnitude_mV')
SIGNATURES = ('peak_depolarization_mV', 'plateau_level_mV',
              'stim_end_depolarization_mV', 'rise_tau_s')
GROUPS = tuple((q, r) for q in ('CONTROL', 'MFA', 'BARIUM') for r in ('DH', 'VH'))
CONTRASTS = {'CONTROL_to_MFA': ('CONTROL', 'MFA'),
             'CONTROL_to_BARIUM': ('CONTROL', 'BARIUM'),
             'MFA_to_BARIUM': ('MFA', 'BARIUM')}
PARAMS = ('Pkgap_factor', 'alpha_s_factor', 'rho_alpha_factor',
          'gate_midpoint_shift_mM', 'gate_slope_factor', 'gki_factor')
DEFAULTS = dict(zip(PARAMS, (1., 1., 1., 0., 1., 1.)))


class ContractError(RuntimeError):
    """An input or inference contract is not met. Never silently guess it."""


def require(test: bool, message: str):
    if not test:
        raise ContractError(message)


def sha(path: Path) -> str:
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda: f.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def clean_json(x):
    if isinstance(x, dict): return {str(k): clean_json(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)): return [clean_json(v) for v in x]
    if isinstance(x, (np.integer,)): return int(x)
    if isinstance(x, (np.bool_,)): return bool(x)
    if isinstance(x, (float, np.floating)): return float(x) if np.isfinite(x) else None
    if isinstance(x, Path): return str(x)
    return x


def atomic_json(obj: Any, path: Path):
    path = Path(path); path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_name(path.name + '.tmp')
    temp.write_text(json.dumps(clean_json(obj), indent=2, sort_keys=True, allow_nan=False) + '\n')
    os.replace(temp, path)


def csv(df: pd.DataFrame, path: Path):
    path = Path(path); path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_name(path.name + '.tmp')
    df.to_csv(temp, index=False, compression='gzip' if path.name.endswith('.gz') else None)
    os.replace(temp, path)


def read(path: Path, **kwargs) -> pd.DataFrame:
    try: return pd.read_csv(path, low_memory=False, **kwargs)
    except pd.errors.EmptyDataError as e: raise ContractError(f'Empty table without schema: {path}') from e


def condition(x: Any) -> str:
    s = str(x).strip().upper().replace(' ', '').replace('²', '2')
    aliases = {'CONTROL': 'CONTROL', 'CTRL': 'CONTROL', 'MFA': 'MFA',
               'MFA_BA': 'BARIUM', 'MFA+BA': 'BARIUM', 'MFA+BA2+': 'BARIUM',
               'MFA_PLUS_BARIUM': 'BARIUM', 'BARIUM': 'BARIUM', 'MFA+BA2': 'BARIUM'}
    require(s in aliases, f'Unrecognized condition {x!r}; add an explicit adapter, do not infer.')
    return aliases[s]


def region(x: Any) -> str:
    s = str(x).strip().upper()
    require(s in ('DH', 'VH', 'POOLED'), f'Unrecognized regional label {x!r}')
    return s


def bools(values, *, missing=False) -> pd.Series:
    """Parse booleans safely; in particular the string 'False' is false."""
    v = pd.Series(values, copy=False)
    s = v.astype('string').str.strip().str.lower()
    mapping = {'true': True, 'false': False, '1': True, '0': False,
               '1.0': True, '0.0': False}
    unknown = v.notna() & ~s.isin(mapping)
    require(not unknown.any(), f'Invalid boolean values: {list(v[unknown].unique())[:8]}')
    return s.map(mapping).astype('boolean').fillna(missing).astype(bool)


def current_values(values) -> pd.Series:
    numeric = pd.to_numeric(values, errors='raise')
    require(np.isfinite(numeric).all(), 'Current values must be finite.')
    require(numeric.isin(CURRENTS).all(), 'Current values must exactly match 50,75,100,125,150,175 nA; no rounding/truncation.')
    return numeric.astype(int)


def resolve_columns(frame: pd.DataFrame, candidates: list[str], name: str, required=True):
    found = [x for x in candidates if x in frame]
    if not found:
        if required: raise ContractError(f'Missing {name}. Expected one of {candidates}; found {list(frame)[:80]}')
        return None
    # Column names alone are not evidence of conflicting data. Numeric metrics are
    # handled separately; metadata aliases must agree when both are populated.
    return found[0]


def feature(frame: pd.DataFrame, name: str, *, required=False, prefix='') -> pd.Series:
    names = [prefix + n for n in (f'V_{name}', name, f'feature__{name}', f'result_V_{name}', f'result_{name}')]
    available = [c for c in names if c in frame]
    if not available:
        if required: raise ContractError(f'Missing feature {name}; expected {names}')
        return pd.Series(np.nan, index=frame.index, dtype=float)
    result = pd.to_numeric(frame[available[0]], errors='coerce')
    for c in available[1:]:
        other = pd.to_numeric(frame[c], errors='coerce')
        mask = result.notna() & other.notna()
        require(np.allclose(result[mask], other[mask], rtol=1e-9, atol=1e-10),
                f'Conflicting aliases for feature {name}: {available}')
        result = result.fillna(other)
    return result


def load_config(path: str | Path):
    path = Path(path).resolve(strict=True)
    c = json.loads(path.read_text())
    require(c.get('version') == VERSION, 'Wrong sidecar version; use configure_stage33_profile_signature.py')
    require(tuple(c['currents_na']) == CURRENTS, 'This release is calibrated for the six declared currents only.')
    require(c['experimental_conditions_independent'] is True, 'Do not pair experimental CONTROL and drug cells.')
    require(c['primary_feature'] == SIGNATURES[0], 'Primary signature must remain peak_depolarization_mV.')
    require(0 < c['alpha'] < .5, 'alpha outside valid range')
    require(c['bootstrap_reps'] >= 100, 'At least 100 bootstrap draws required; 2000 is the study default.')
    require(c['pair_pool_per_region'] >= 2, 'Pair pool too small')
    require(0 <= c['direction_cosine_min'] <= 1, 'Invalid direction cosine')
    require(c['lanes'] == ['strict', 'predictive'], 'Report both acceptance lanes independently.')
    root = Path(c['output_dir']).resolve()
    old = Path(c['input_results']).resolve()
    require(root != old and root.parent == old, 'Output must be a new immediate child of the old result tree.')
    return c, path, root


def fileset(root: Path):
    return {str(p.relative_to(root)): sha(p) for p in sorted(root.rglob('*'))
            if p.is_file() and '__pycache__' not in p.parts and p.suffix != '.pyc'}


def package_digest() -> str:
    d = fileset(Path(__file__).parent)
    return hashlib.sha256(json.dumps(d, sort_keys=True).encode()).hexdigest()


def freeze_contract(c, path, root, inputs):
    rows = [{'role': role, 'path': str(Path(p).resolve()), 'sha256': sha(Path(p)),
             'size': Path(p).stat().st_size} for role, p in inputs]
    payload = {'version': VERSION, 'config_sha256': sha(path), 'implementation_digest': package_digest(),
               'inputs': rows, 'upstream_results_read_only': True,
               'interpretation': 'Retrospective predeclared extension; not new independent biological validation.'}
    p = root / 'contract.json'
    if p.exists():
        require(json.loads(p.read_text()) == payload,
                'Contract differs from existing run. Use a NEW run name, never overwrite a frozen contract.')
    else: atomic_json(payload, p)
    return payload


def verify_contract(c, path, root, *, raw_paths=None):
    p = root / 'contract.json'; require(p.exists(), 'Run preflight first.')
    d = json.loads(p.read_text())
    require(d['config_sha256'] == sha(path), 'Config changed after preflight. Create a new run.')
    require(d['implementation_digest'] == package_digest(), 'Implementation changed after preflight. Create a new run.')
    selected = set(str(Path(x).resolve()) for x in (raw_paths or []))
    for r in d['inputs']:
        if r['role'].startswith('predictions:') and r['path'] not in selected: continue
        p = Path(r['path']); require(p.is_file(), f'Frozen input missing: {p}')
        require(sha(p) == r['sha256'], f'Frozen input changed: {p}')
    return d


def normalized_experimental(frame: pd.DataFrame) -> pd.DataFrame:
    d = frame.copy()
    for target, names in [('cell', ['cell_id', 'file_id', 'file', 'cell_label']),
                          ('q', ['condition']), ('r', ['region']),
                          ('current', ['current_na'])]:
        col = resolve_columns(d, names, target)
        d[target] = d[col]
    d.q = d.q.map(condition); d.r = d.r.map(region)
    require(d.r.isin(['DH', 'VH']).all(), 'Experimental rows must have regional labels, not POOLED.')
    require(d.cell.notna().all(), 'Experimental cell identifiers must not be missing.')
    d['cell'] = d.cell.astype(str)
    d['current'] = current_values(d.current)
    require(d.current.isin(CURRENTS).all(), 'Unexpected experimental current.')
    d['sweep_index'] = d.current.map(dict(zip(CURRENTS, range(1, 7)))).astype(float)
    if 'sweep' in d:
        # Accept an explicitly consistent 0-based or 1-based sweep encoding only.
        supplied = pd.to_numeric(d.sweep, errors='raise')
        require(np.allclose(supplied, d.sweep_index) or np.allclose(supplied + 1, d.sweep_index),
                'Sweep/current mapping differs from the declared six-current experiment.')
    require(not d.duplicated(['q', 'r', 'cell', 'current']).any(),
            'Duplicate experimental cell/current rows. Resolve repeat-sweep handling before this analysis.')
    d['cluster'] = d.q + '|' + d.r + '|' + d.cell
    for f in set(FEATURES + SIGNATURES): d[f] = feature(frame, f)
    require(d[SIGNATURES[0]].notna().all(), 'Primary experimental peak feature is missing.')
    counts = d.groupby('cluster').current.nunique()
    require((counts == 6).all(), 'Experimental cell profiles must contain the six currents. Missing FEATURE values remain explicit.')
    require(set(zip(d.q, d.r)) == set(GROUPS), 'Expected all six region × condition groups.')
    return d


def seal(root: Path, label: str, paths):
    entries=[{'path':str(Path(p).relative_to(root)),'sha256':sha(Path(p))} for p in paths]
    atomic_json({'label':label,'outputs':entries},root/f'{label}_output_integrity.json')


def check_seal(root: Path, label: str):
    file=root/f'{label}_output_integrity.json'
    require(file.exists(),f'Missing {label} output manifest; run that stage first.')
    for x in json.loads(file.read_text())['outputs']:
        p=root/x['path'];require(p.exists(),f'Missing stage output {p}')
        require(sha(p)==x['sha256'],f'Modified/incomplete {label} output: {p}')
