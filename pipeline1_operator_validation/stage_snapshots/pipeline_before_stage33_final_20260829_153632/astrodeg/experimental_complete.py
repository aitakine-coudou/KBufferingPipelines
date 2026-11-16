from __future__ import annotations
from pathlib import Path
from copy import deepcopy
import csv, re, json, zipfile, tempfile, shutil, contextlib, io
from collections import OrderedDict, defaultdict
import numpy as np
import pandas as pd
from scipy.signal import savgol_filter
from sklearn.covariance import LedoitWolf
from scipy.stats import chi2

CURRENTS_NA=(50,75,100,125,150,175)
CORE_COVARIANCE_FEATURES=(
    "peak_depolarization_mV","rise_slope_mV_per_s","rise_tau_s",
    "plateau_slope_mV_per_s","decay_slope_mV_per_s","decay_tau_s",
    "undershoot_magnitude_mV",
)
AUXILIARY_FEATURES=("return_slope_mV_per_s",)
MANUAL_TRANSIENT_ARTIFACT_HINTS={
    "DH_6_MFA_Ba.atf": {5: {"windows_s": [(0.0, 10.0)], "ipatch_abs_thr_mV": 0.8}},
    "VH_5_MFA_Ba.atf": {2: {"windows_s": [(3.0, 8.0)], "ipatch_abs_thr_mV": 0.8}},
    "VH_6_MFA.atf": {1: {"windows_s": [(35.0, 40.0)], "ipatch_abs_thr_mV": 0.6}},
    "VH_6_MFA_Ba.atf": {3: {"windows_s": [(32.0, 35.0)], "ipatch_abs_thr_mV": 0.8}},
}
def make_unique(names):
    counts = {}
    out = []
    for name in names:
        if name not in counts:
            counts[name] = 0
            out.append(name)
        else:
            counts[name] += 1
            out.append(f'{name}__{counts[name]}')
    return out

def parse_atf(path: Path):
    with open(path, 'r', errors='replace', newline='') as f:
        version = f.readline().rstrip('\n\r')
        n_header_lines, declared_n_cols = map(int, f.readline().rstrip('\n\r').split('\t'))
        header_lines = [f.readline().rstrip('\n\r') for _ in range(n_header_lines)]
        columns_line = f.readline().rstrip('\n\r')
        columns = next(csv.reader([columns_line], delimiter='\t', quotechar='"'))
        unique_columns = make_unique(columns)
        data = pd.read_csv(f, sep='\t', header=None, names=unique_columns)
    meta = OrderedDict()
    for line in header_lines:
        row = next(csv.reader([line], delimiter='\t', quotechar='"'))
        if not row:
            continue
        if len(row) == 1:
            m = re.match('([^=]+)=(.*)', row[0])
            if m:
                meta[m.group(1)] = m.group(2)
            else:
                meta[row[0]] = None
        else:
            key = row[0]
            if key.endswith('='):
                key = key[:-1]
            meta[key] = row[1:]
    return {'path': path, 'version': version, 'n_header_lines': n_header_lines, 'declared_n_cols': declared_n_cols, 'meta': meta, 'columns': columns, 'unique_columns': unique_columns, 'data': data}

def get_sweep_map(parsed):
    data_cols = [c for c in parsed['unique_columns'] if c != 'Time (s)']
    signals = parsed['meta'].get('Signals', [])
    if isinstance(signals, str):
        signals = [s for s in signals.split(',') if s]
    sweep_map = defaultdict(dict)
    if len(signals) == len(data_cols):
        for col_name, signal_name in zip(data_cols, signals):
            m = re.search('Trace #(\\d+)', col_name)
            sweep_num = int(m.group(1)) if m else len(sweep_map) + 1
            sweep_map[sweep_num][signal_name] = col_name
    else:
        for i, col_name in enumerate(data_cols, start=1):
            m = re.search('Trace #(\\d+)', col_name)
            sweep_num = int(m.group(1)) if m else i
            sweep_map[sweep_num]['signal'] = col_name
    return {k: sweep_map[k] for k in sorted(sweep_map)}

def parse_experimental_factors(file_name: str):
    stem = Path(file_name).stem
    upper = stem.upper()
    if 'MFA_BA' in upper or 'MFA-BA' in upper:
        condition = 'MFA_BA'
    elif 'MFA' in upper:
        condition = 'MFA'
    else:
        condition = 'control'
    region = None
    if upper.startswith('VH_') or '_VH_' in upper or upper == 'VH':
        region = 'VH'
    elif upper.startswith('DH_') or '_DH_' in upper or upper == 'DH':
        region = 'DH'
    elif re.match('^T\\d', upper):
        region = 'DH'
    if region is None:
        region = 'unknown'
    cell_label = re.sub('(?i)_MFA_BA|_MFA-BA|_MFA', '', stem)
    cell_label = re.sub('__+', '_', cell_label).strip('_')
    return {'file': file_name, 'stem': stem, 'region': region, 'condition': condition, 'group_label': f'{region}_{condition}', 'cell_label': cell_label}

def moving_average(x, window_pts):
    x = np.asarray(x, dtype=float)
    n = max(3, int(window_pts))
    if n % 2 == 0:
        n += 1
    return np.convolve(x, np.ones(n) / n, mode='same')

def average_signal(data, sweep_map, signal_name):
    cols = [cols[signal_name] for cols in sweep_map.values() if signal_name in cols]
    if not cols:
        return None
    return data[cols].mean(axis=1).to_numpy()

def detect_step_edges(t, x, response_only=False):
    t = np.asarray(t, dtype=float)
    x = np.asarray(x, dtype=float)
    dt = float(np.median(np.diff(t)))
    x_smooth = moving_average(x, max(5, int(round(0.05 / dt))))
    dx = np.diff(x_smooth)
    duration = float(t[-1] - t[0])
    if response_only:
        onset_mask = (t[1:] >= t[0] + 0.1 * duration) & (t[1:] <= t[0] + 0.6 * duration)
    else:
        onset_mask = (t[1:] >= t[0] + 0.02 * duration) & (t[1:] <= t[0] + 0.7 * duration)
    onset_candidates = np.where(onset_mask)[0]
    onset_idx = onset_candidates[np.argmax(dx[onset_mask])] if len(onset_candidates) else int(np.argmax(dx))
    min_gap = max(2.0, 0.05 * duration)
    offset_mask = (t[1:] >= t[onset_idx + 1] + min_gap) & (t[1:] <= t[-1] - min_gap)
    offset_candidates = np.where(offset_mask)[0]
    if len(offset_candidates):
        offset_idx = offset_candidates[np.argmin(dx[offset_mask])]
    else:
        rel = int(np.argmin(dx[onset_idx + 1:]))
        offset_idx = onset_idx + 1 + rel
    return (float(t[onset_idx + 1]), float(t[offset_idx + 1]))

def pick_step_source(parsed, sweep_map):
    data = parsed['data']
    t = data['Time (s)'].to_numpy()
    for sig, response_only in [('IP_curr', False), ('IP_volt', False), ('Ipatch_R', True)]:
        x = average_signal(data, sweep_map, sig)
        if x is not None:
            onset_s, offset_s = detect_step_edges(t, x, response_only=response_only)
            return (sig, onset_s, offset_s)
    first_sweep = next(iter(sweep_map.values()))
    first_signal_name = next(iter(first_sweep.keys()))
    x = average_signal(data, sweep_map, first_signal_name)
    onset_s, offset_s = detect_step_edges(t, x, response_only=True)
    return (first_signal_name, onset_s, offset_s)

def merge_intervals(intervals, gap=0):
    if not intervals:
        return []
    intervals = sorted(intervals)
    merged = [list(intervals[0])]
    for a, b in intervals[1:]:
        if a <= merged[-1][1] + gap:
            merged[-1][1] = max(merged[-1][1], b)
        else:
            merged.append([a, b])
    return [(a, b) for a, b in merged]

def intervals_to_mask(n, intervals):
    mask = np.zeros(int(n), dtype=bool)
    for a, b in intervals:
        a = max(0, int(a))
        b = min(int(n) - 1, int(b))
        if a <= b:
            mask[a:b + 1] = True
    return mask

def time_intervals_to_index_intervals(t, intervals_s, pad_s=0.0):
    t = np.asarray(t, dtype=float)
    out = []
    for a_s, b_s in intervals_s:
        a_s = max(float(t[0]), float(a_s) - float(pad_s))
        b_s = min(float(t[-1]), float(b_s) + float(pad_s))
        a = max(0, int(np.searchsorted(t, a_s, side='left')))
        b = min(len(t) - 1, int(np.searchsorted(t, b_s, side='right')) - 1)
        if a <= b:
            out.append((a, b))
    return merge_intervals(out, gap=1)

def correct_brief_jump_artifacts(v, diff_nmad=12.0, abs_jump_mV=0.5, max_artifact_pts=8, pad_pts=1):
    v = np.asarray(v, dtype=float)
    dv = np.diff(v)
    robust_sigma = 1.4826 * np.median(np.abs(dv - np.median(dv)))
    jump_thr = max(abs_jump_mV, diff_nmad * robust_sigma)
    jump_idx = np.where(np.abs(dv) > jump_thr)[0]
    candidate_intervals = [(max(0, i - pad_pts), min(len(v) - 1, i + 1 + pad_pts)) for i in jump_idx]
    candidate_intervals = merge_intervals(candidate_intervals, gap=1)
    out = v.copy()
    corrected_mask = np.zeros(len(v), dtype=bool)
    corrected_segments = []
    for a, b in candidate_intervals:
        seg_len = b - a + 1
        if seg_len > max_artifact_pts or a == 0 or b >= len(v) - 1:
            continue
        left = a - 1
        right = b + 1
        interp = np.interp(np.arange(a, b + 1), [left, right], [out[left], out[right]])
        max_dev = float(np.max(np.abs(out[a:b + 1] - interp)))
        if max_dev >= abs_jump_mV:
            out[a:b + 1] = interp
            corrected_mask[a:b + 1] = True
            corrected_segments.append((a, b, max_dev))
    return (out, corrected_mask, jump_thr, corrected_segments)

def correct_isolated_outliers(v, abs_threshold_mV=1.5, nmad=12.0, max_run_pts=4):
    v = np.asarray(v, dtype=float)
    err = np.zeros_like(v)
    err[1:-1] = v[1:-1] - 0.5 * (v[:-2] + v[2:])
    robust_sigma = 1.4826 * np.median(np.abs(err[1:-1] - np.median(err[1:-1])))
    thr = max(abs_threshold_mV, nmad * robust_sigma)
    cand = np.zeros(len(v), dtype=bool)
    cand[1:-1] = np.abs(err[1:-1]) > thr
    out = v.copy()
    corrected_mask = np.zeros(len(v), dtype=bool)
    runs = merge_intervals([(i, i) for i in np.where(cand)[0]], gap=1)
    for a, b in runs:
        run_len = b - a + 1
        if run_len > max_run_pts or a == 0 or b >= len(v) - 1:
            continue
        interp = np.interp(np.arange(a, b + 1), [a - 1, b + 1], [out[a - 1], out[b + 1]])
        max_dev = float(np.max(np.abs(out[a:b + 1] - interp)))
        if max_dev >= abs_threshold_mV:
            out[a:b + 1] = interp
            corrected_mask[a:b + 1] = True
    return (out, corrected_mask, thr)

def auto_transient_artifact_intervals(t, v_ipatch, onset_s=None, offset_s=None, v_aux=None, short_s=0.015, ref_s=0.75, abs_thr_mV=0.8, nmad=8.0, aux_ref_s=0.4, aux_abs_thr=1.0, aux_nmad=8.0, exclude_boundary_s=0.5, onset_guard_s=1.5, edge_guard_s=0.5, offset_guard_s=0.7, merge_gap_s=0.05, expand_s=0.05, max_window_s=1.2, min_window_s=0.02):
    t = np.asarray(t, dtype=float)
    v = np.asarray(v_ipatch, dtype=float)
    dt = float(np.median(np.diff(t)))
    n = len(t)
    valid = np.ones(n, dtype=bool)
    valid &= (t >= t[0] + exclude_boundary_s) & (t <= t[-1] - exclude_boundary_s)
    if onset_s is not None:
        valid &= ~((t >= onset_s - edge_guard_s) & (t <= onset_s + onset_guard_s))
    if offset_s is not None:
        valid &= ~((t >= offset_s - edge_guard_s) & (t <= offset_s + offset_guard_s))
    x = moving_average(v, max(5, int(round(short_s / dt))))
    ref = moving_average(x, max(11, int(round(ref_s / dt))))
    resid = x - ref
    sigma = 1.4826 * np.median(np.abs(resid[valid] - np.median(resid[valid]))) if valid.any() else 0.0
    thr = max(abs_thr_mV, nmad * sigma)
    cand = valid & (np.abs(resid) >= thr)
    if v_aux is not None:
        xa = moving_average(np.asarray(v_aux, dtype=float), max(5, int(round(short_s / dt))))
        refa = moving_average(xa, max(11, int(round(aux_ref_s / dt))))
        resida = xa - refa
        sigmaa = 1.4826 * np.median(np.abs(resida[valid] - np.median(resida[valid]))) if valid.any() else 0.0
        thra = max(aux_abs_thr, aux_nmad * sigmaa)
        cand |= valid & (np.abs(resida) >= thra)
    gap_pts = max(1, int(round(merge_gap_s / dt)))
    expand_pts = int(round(expand_s / dt))
    max_pts = max(2, int(round(max_window_s / dt)))
    min_pts = max(1, int(round(min_window_s / dt)))
    runs = merge_intervals([(i, i) for i in np.where(cand)[0]], gap=gap_pts)
    refined = []
    for a, b in runs:
        a = max(0, a - expand_pts)
        b = min(n - 1, b + expand_pts)
        seg_len = b - a + 1
        if seg_len <= max_pts and seg_len >= min_pts:
            refined.append((a, b))
    return merge_intervals(refined, gap=gap_pts)

def interpolate_over_intervals(v, intervals, dt, anchor_window_s=0.03):
    v = np.asarray(v, dtype=float)
    out = v.copy()
    repaired_mask = np.zeros(len(v), dtype=bool)
    anchor_pts = max(3, int(round(anchor_window_s / dt)))
    for a, b in intervals:
        if a <= 0 or b >= len(v) - 1:
            continue
        left0 = max(0, a - anchor_pts)
        left1 = a
        right0 = b + 1
        right1 = min(len(v), b + 1 + anchor_pts)
        if left1 - left0 < 1 or right1 - right0 < 1:
            continue
        y_left = float(np.median(out[left0:left1]))
        y_right = float(np.median(out[right0:right1]))
        out[a:b + 1] = np.interp(np.arange(a, b + 1), [a - 1, b + 1], [y_left, y_right])
        repaired_mask[a:b + 1] = True
    return (out, repaired_mask)

def preprocess_ipatch_trace(v, t, dt, onset_s=None, offset_s=None, ipvolt=None, artifact_hint_config=None, apply_sg=False, sg_window_s=0.011, polyorder=2):
    v = np.asarray(v, dtype=float)
    artifact_hint_config = artifact_hint_config or {}
    jump_corrected, jump_mask, jump_thr, jump_segments = correct_brief_jump_artifacts(v, diff_nmad=12.0, abs_jump_mV=2.0, max_artifact_pts=max(3, int(round(0.008 / dt))), pad_pts=1)
    despiked, iso_mask, iso_thr = correct_isolated_outliers(jump_corrected, abs_threshold_mV=1.5, nmad=12.0, max_run_pts=max(1, int(round(0.002 / dt))))
    repaired = despiked.copy()
    auto_intervals_idx = auto_transient_artifact_intervals(t=t, v_ipatch=despiked, onset_s=onset_s, offset_s=offset_s, v_aux=ipvolt, short_s=artifact_hint_config.get('auto_short_s', 0.015), ref_s=artifact_hint_config.get('auto_ref_s', 0.75), abs_thr_mV=artifact_hint_config.get('auto_abs_thr_mV', 0.8), nmad=artifact_hint_config.get('auto_nmad', 8.0), aux_ref_s=artifact_hint_config.get('auto_aux_ref_s', 0.4), aux_abs_thr=artifact_hint_config.get('auto_aux_abs_thr', 1.0), aux_nmad=artifact_hint_config.get('auto_aux_nmad', 8.0), exclude_boundary_s=artifact_hint_config.get('auto_exclude_boundary_s', 0.5), onset_guard_s=artifact_hint_config.get('auto_onset_guard_s', 1.5), edge_guard_s=artifact_hint_config.get('auto_edge_guard_s', 0.5), offset_guard_s=artifact_hint_config.get('auto_offset_guard_s', 0.7), merge_gap_s=artifact_hint_config.get('auto_merge_gap_s', 0.05), expand_s=artifact_hint_config.get('auto_expand_s', 0.05), max_window_s=artifact_hint_config.get('auto_max_window_s', 5.0), min_window_s=artifact_hint_config.get('auto_min_window_s', 0.02))
    repaired, auto_mask = interpolate_over_intervals(repaired, auto_intervals_idx, dt, anchor_window_s=artifact_hint_config.get('anchor_window_s', 0.03))
    manual_intervals_s = artifact_hint_config.get('windows_s', [])
    manual_idx = time_intervals_to_index_intervals(t, manual_intervals_s, pad_s=artifact_hint_config.get('manual_pad_s', 0.0))
    if manual_idx:
        repaired, manual_mask = interpolate_over_intervals(repaired, manual_idx, dt, anchor_window_s=artifact_hint_config.get('anchor_window_s', 0.03))
    else:
        manual_mask = np.zeros(len(v), dtype=bool)
    corrected_mask = jump_mask | iso_mask | auto_mask | manual_mask
    if apply_sg:
        win = max(5, int(round(sg_window_s / dt)))
        if win % 2 == 0:
            win += 1
        if win <= polyorder:
            win = polyorder + 3 if (polyorder + 3) % 2 == 1 else polyorder + 4
        out = savgol_filter(repaired, window_length=win, polyorder=polyorder, mode='interp')
    else:
        out = repaired
        win = None
    qc = {'n_corrected_points': int(corrected_mask.sum()), 'fraction_corrected': float(corrected_mask.mean()), 'jump_threshold_mV': float(jump_thr), 'isolated_threshold_mV': float(iso_thr), 'apply_preprocess_sg': bool(apply_sg), 'sg_window_pts': int(win) if win is not None else np.nan, 'sg_window_ms': float(win * dt * 1000.0) if win is not None else np.nan, 'polyorder': int(polyorder) if apply_sg else np.nan, 'n_jump_segments': int(len(jump_segments)), 'n_auto_intervals': int(len(auto_intervals_idx)), 'n_auto_repaired_points': int(auto_mask.sum()), 'n_manual_intervals': int(len(manual_idx)), 'n_manual_repaired_points': int(manual_mask.sum())}
    all_intervals_idx = merge_intervals(auto_intervals_idx + manual_idx, gap=1)
    return (out, corrected_mask, qc, all_intervals_idx, {'jump': jump_mask, 'isolated': iso_mask, 'auto': auto_mask, 'manual': manual_mask})

def preprocess_parsed(parsed, artifact_hint_map=None, apply_sg=False):
    out = deepcopy(parsed)
    data = out['data'].copy(deep=True)
    t = data['Time (s)'].to_numpy(dtype=float)
    dt = float(np.median(np.diff(t)))
    sweep_map = get_sweep_map(out)
    _, onset_s, offset_s = pick_step_source(out, sweep_map)
    qc_rows = []
    artifact_masks_by_sweep = {}
    artifact_intervals_s_by_sweep = {}
    artifact_component_masks = {}
    artifact_hint_map = artifact_hint_map or {}
    file_hints = artifact_hint_map.get(out['path'].name, {})
    for sweep_num, cols in sweep_map.items():
        if 'Ipatch_R' not in cols:
            continue
        v_raw = data[cols['Ipatch_R']].to_numpy(dtype=float)
        ipvolt = data[cols['IP_volt']].to_numpy(dtype=float) if 'IP_volt' in cols else None
        hint_cfg = file_hints.get(int(sweep_num), {})
        v_clean, corrected_mask, qc, intervals_idx, comp_masks = preprocess_ipatch_trace(v_raw, t, dt, onset_s, offset_s, ipvolt, hint_cfg, apply_sg=apply_sg)
        data[cols['Ipatch_R']] = v_clean
        artifact_masks_by_sweep[int(sweep_num)] = corrected_mask
        artifact_component_masks[int(sweep_num)] = {k: v.astype(bool) for k, v in comp_masks.items()}
        artifact_intervals_s_by_sweep[int(sweep_num)] = [(float(t[a]), float(t[b])) for a, b in intervals_idx]
        qc_rows.append({'file': out['path'].name, 'sweep': int(sweep_num), 'step_onset_s': float(onset_s), 'step_offset_s': float(offset_s), **qc})
    out['data'] = data
    out['preprocess_qc'] = pd.DataFrame(qc_rows)
    out['artifact_masks_by_sweep'] = artifact_masks_by_sweep
    out['artifact_component_masks_by_sweep'] = artifact_component_masks
    out['artifact_intervals_s_by_sweep'] = artifact_intervals_s_by_sweep
    return out

def get_sweep_artifact_mask(parsed, sweep_num, n_points):
    masks = parsed.get('artifact_masks_by_sweep', {})
    mask = masks.get(int(sweep_num))
    if mask is None:
        return np.zeros(int(n_points), dtype=bool)
    mask = np.asarray(mask, dtype=bool)
    if len(mask) != int(n_points):
        return np.zeros(int(n_points), dtype=bool)
    return mask.copy()

def moving_average_nan(x, window_pts):
    x = np.asarray(x, dtype=float)
    n = max(3, int(window_pts))
    if n % 2 == 0:
        n += 1
    valid = np.isfinite(x).astype(float)
    x0 = np.nan_to_num(x, nan=0.0)
    num = np.convolve(x0, np.ones(n), mode='same')
    den = np.convolve(valid, np.ones(n), mode='same')
    out = num / np.where(den == 0, np.nan, den)
    return out

def robust_median(x, default=np.nan):
    x = np.asarray(x, dtype=float)
    x = x[np.isfinite(x)]
    if len(x) == 0:
        return default
    return float(np.median(x))

def line_slope(t, y):
    t = np.asarray(t, dtype=float)
    y = np.asarray(y, dtype=float)
    finite = np.isfinite(t) & np.isfinite(y)
    t = t[finite]
    y = y[finite]
    if len(t) < 2 or np.allclose(t, t[0]):
        return np.nan
    return float(np.polyfit(t, y, 1)[0])

def slope_over_window(t, y):
    return line_slope(t, y)

def first_crossing_time_interp(t, x, threshold, start_idx, end_idx=None, direction='up'):
    if end_idx is None:
        end_idx = len(x) - 1
    if end_idx <= start_idx:
        return np.nan
    xx = np.asarray(x[start_idx:end_idx + 1], dtype=float)
    tt = np.asarray(t[start_idx:end_idx + 1], dtype=float)
    m = np.isfinite(xx)
    xx = xx[m]
    tt = tt[m]
    if len(xx) < 2:
        return np.nan
    if direction == 'up':
        cross = np.where(xx >= threshold)[0]
    else:
        cross = np.where(xx <= threshold)[0]
    if len(cross) == 0:
        return np.nan
    k = cross[0]
    if k == 0:
        return float(tt[0])
    x0, x1 = (xx[k - 1], xx[k])
    t0, t1 = (tt[k - 1], tt[k])
    if x1 == x0:
        return float(t1)
    frac = (threshold - x0) / (x1 - x0)
    frac = np.clip(frac, 0, 1)
    return float(t0 + frac * (t1 - t0))

def detect_plateau_window(t, v_smooth, baseline, onset_s, offset_s, artifact_mask, edge_guard_s=0.05, late_window_s=3.0, frac_change_thr=0.02, peak_buffer_s=1.0):
    stim_duration = offset_s - onset_s
    late_window_s = min(late_window_s, max(1.0, 0.25 * stim_duration))
    late_mask = (t >= offset_s - late_window_s) & (t <= offset_s - edge_guard_s) & ~artifact_mask
    late_slope = slope_over_window(t[late_mask], v_smooth[late_mask]) if late_mask.sum() > 5 else np.nan
    stim_mask = (t >= onset_s + edge_guard_s) & (t <= offset_s - edge_guard_s) & ~artifact_mask
    if stim_mask.sum() < 10 or not np.isfinite(late_slope):
        return {'plateau_reached': False, 'late_slope': np.nan, 'plateau_level': np.nan, 'plateau_start': np.nan, 'plateau_end': np.nan}
    stim_v = v_smooth[stim_mask]
    stim_t = t[stim_mask]
    peak_idx = np.nanargmax(stim_v)
    peak_t = float(stim_t[peak_idx])
    end_level = robust_median(v_smooth[(t >= offset_s - 1.0) & (t <= offset_s - edge_guard_s) & ~artifact_mask])
    dep = max(1e-09, end_level - baseline)
    abs_change = abs(late_slope) * late_window_s
    plateau_reached = peak_t <= offset_s - peak_buffer_s and abs_change <= max(0.2, frac_change_thr * abs(dep))
    if plateau_reached:
        return {'plateau_reached': True, 'late_slope': late_slope, 'plateau_level': end_level, 'plateau_start': float(offset_s - late_window_s), 'plateau_end': float(offset_s - edge_guard_s)}
    else:
        return {'plateau_reached': False, 'late_slope': late_slope, 'plateau_level': np.nan, 'plateau_start': np.nan, 'plateau_end': np.nan}

def closest_sample_on_side(t, x, threshold, start_idx, end_idx=None, side='right'):
    """
    Fallback for discrete sampled traces when no interpolated crossing is found.

    side='right' -> choose the sampled point >= threshold with the smallest positive difference
    side='left'  -> choose the sampled point <= threshold with the smallest positive difference

    Returns
    -------
    chosen_t : float
    chosen_x : float
    chosen_idx : int
    """
    if end_idx is None:
        end_idx = len(x) - 1
    if end_idx <= start_idx:
        return (np.nan, np.nan, -1)
    idx = np.arange(start_idx, end_idx + 1)
    xx = np.asarray(x[start_idx:end_idx + 1], dtype=float)
    tt = np.asarray(t[start_idx:end_idx + 1], dtype=float)
    finite = np.isfinite(xx)
    if not finite.any():
        return (np.nan, np.nan, -1)
    idx = idx[finite]
    xx = xx[finite]
    tt = tt[finite]
    if side == 'right':
        cand = np.where(xx >= threshold)[0]
        if len(cand) == 0:
            return (np.nan, np.nan, -1)
        k = cand[np.argmin(xx[cand] - threshold)]
    else:
        cand = np.where(xx <= threshold)[0]
        if len(cand) == 0:
            return (np.nan, np.nan, -1)
        k = cand[np.argmin(threshold - xx[cand])]
    return (float(tt[k]), float(xx[k]), int(idx[k]))

def first_crossing_time_interp_with_fallback(t, x, threshold, start_idx, end_idx=None, direction='up'):
    """
    Use interpolated crossing if available.
    If not, fall back to the nearest sampled point on the requested side:
      - rise ('up')   -> closest point to the right of threshold
      - decay ('down')-> closest point to the left of threshold
    """
    tcross = first_crossing_time_interp(t, x, threshold, start_idx, end_idx, direction)
    if np.isfinite(tcross):
        return float(tcross)
    side = 'right' if direction == 'up' else 'left'
    tfallback, _, _ = closest_sample_on_side(t, x, threshold, start_idx, end_idx, side=side)
    return float(tfallback) if np.isfinite(tfallback) else np.nan

def extract_features(parsed, kinetics_smoothing_s=0.025, baseline_window_s=5.0, baseline_guard_s=1.0, edge_guard_s=0.0, stim_end_window_s=1.0, plateau_late_window_s=3.0, peak_buffer_s=1.0, plateau_frac_change_thr=0.02, post_search_guard_s=0.0, final_window_s=0.5):
    """
    Clean version:
    - uses stim_end_level for decay_start_level
    - ALWAYS computes decay when drop > 0
    - keeps plateau detection for plateau-related outputs
    - does not censor decay or return
    """
    data = parsed['data']
    t = data['Time (s)'].to_numpy(dtype=float)
    dt = float(np.median(np.diff(t)))
    sweep_map = get_sweep_map(parsed)
    exp = parse_experimental_factors(parsed['path'].name)
    step_source, onset_s, offset_s = pick_step_source(parsed, sweep_map)
    rows = []
    for sweep_num, cols in sweep_map.items():
        if 'Ipatch_R' in cols:
            v_clean = data[cols['Ipatch_R']].to_numpy(dtype=float)
        else:
            v_clean = data[next(iter(cols.values()))].to_numpy(dtype=float)
        artifact_mask = get_sweep_artifact_mask(parsed, sweep_num, len(t))
        v_kin = moving_average_nan(v_clean, max(5, int(round(kinetics_smoothing_s / dt))))
        base_mask = (t >= max(t[0], onset_s - baseline_window_s)) & (t < onset_s - baseline_guard_s) & ~artifact_mask
        baseline = robust_median(v_clean[base_mask])
        if not np.isfinite(baseline):
            continue
        baseline_window_start_s = float(np.nanmin(t[base_mask])) if base_mask.any() else np.nan
        baseline_window_end_s = float(np.nanmax(t[base_mask])) if base_mask.any() else np.nan
        stim_mask = (t >= onset_s + edge_guard_s) & (t <= offset_s - edge_guard_s) & ~artifact_mask
        if stim_mask.sum() < 10:
            continue
        stim_t = t[stim_mask]
        stim_v = v_kin[stim_mask]
        if not np.isfinite(np.nanmax(stim_v)):
            continue
        stim_end_mask = (t >= max(onset_s + edge_guard_s, offset_s - stim_end_window_s)) & (t <= offset_s) & ~artifact_mask
        stim_end_level = robust_median(v_clean[stim_end_mask])
        stim_end_dep = stim_end_level - baseline if np.isfinite(stim_end_level) else np.nan
        stim_end_window_start_s = float(np.nanmin(t[stim_end_mask])) if stim_end_mask.any() else np.nan
        stim_end_window_end_s = float(np.nanmax(t[stim_end_mask])) if stim_end_mask.any() else np.nan
        stim_end_window_center_s = float(np.nanmedian(t[stim_end_mask])) if stim_end_mask.any() else np.nan
        plateau_info = detect_plateau_window(t, v_kin, baseline, onset_s, offset_s, artifact_mask, edge_guard_s=edge_guard_s, late_window_s=plateau_late_window_s, peak_buffer_s=peak_buffer_s, frac_change_thr=plateau_frac_change_thr)
        late_slope = plateau_info['late_slope']
        plateau_reached = plateau_info['plateau_reached']
        plateau_level = plateau_info['plateau_level']
        plateau_window_start_s = float(plateau_info.get('plateau_start', np.nan)) if np.isfinite(plateau_info.get('plateau_start', np.nan)) else np.nan
        plateau_window_end_s = float(plateau_info.get('plateau_end', np.nan)) if np.isfinite(plateau_info.get('plateau_end', np.nan)) else np.nan
        plateau_window_center_s = float(0.5 * (plateau_window_start_s + plateau_window_end_s)) if np.isfinite(plateau_window_start_s) and np.isfinite(plateau_window_end_s) else np.nan
        peak_rel_idx = int(np.nanargmax(stim_v))
        peak_t = float(stim_t[peak_rel_idx])
        peak_v = float(stim_v[peak_rel_idx])
        peak_dep = float(peak_v - baseline)
        onset_idx = int(np.searchsorted(t, onset_s + edge_guard_s, side='left'))
        search_end_idx = int(np.searchsorted(t, offset_s - edge_guard_s, side='right')) - 1
        search_end_idx = max(onset_idx + 1, min(len(t) - 1, search_end_idx))
        thr20 = baseline + 0.2 * peak_dep
        thr63 = baseline + 0.632 * peak_dep
        thr80 = baseline + 0.8 * peak_dep
        t20 = t63 = t80 = np.nan
        rise_slope = np.nan
        rise_tau = np.nan
        if np.isfinite(peak_dep) and peak_dep > 0:
            t20 = first_crossing_time_interp_with_fallback(t, v_kin, thr20, onset_idx, search_end_idx, 'up')
            t63 = first_crossing_time_interp_with_fallback(t, v_kin, thr63, onset_idx, search_end_idx, 'up')
            t80 = first_crossing_time_interp_with_fallback(t, v_kin, thr80, onset_idx, search_end_idx, 'up')
            if np.isfinite(t20) and np.isfinite(t80) and (t80 > t20):
                rise_slope = 0.6 * peak_dep / (t80 - t20)
            if np.isfinite(t63):
                rise_tau = t63 - onset_s
        post_mask = (t >= offset_s + post_search_guard_s) & (t <= t[-1]) & ~artifact_mask
        if post_mask.sum() < 10:
            continue
        post_t = t[post_mask]
        post_v = v_kin[post_mask]
        min_rel_idx = int(np.nanargmin(post_v))
        min_t = float(post_t[min_rel_idx])
        min_v = float(post_v[min_rel_idx])
        undershoot_signed = float(min_v - baseline)
        has_undershoot = bool(undershoot_signed < 0)
        undershoot_mag = float(max(0.0, baseline - min_v))
        post_min_above_baseline_mV = float(max(0.0, min_v - baseline))
        decay_start_level = stim_end_level
        drop = decay_start_level - min_v if np.isfinite(decay_start_level) else np.nan
        decay_slope = np.nan
        decay_tau = np.nan
        td80 = td63 = td20 = np.nan
        thr80d = thr63d = thr20d = np.nan
        if np.isfinite(drop) and drop > 0:
            offset_idx = int(np.searchsorted(t, offset_s + post_search_guard_s, side='left'))
            min_idx = int(np.searchsorted(t, min_t, side='right')) - 1
            min_idx = max(offset_idx + 1, min(len(t) - 1, min_idx))
            thr80d = decay_start_level - 0.2 * drop
            thr63d = decay_start_level - 0.632 * drop
            thr20d = decay_start_level - 0.8 * drop
            td80 = first_crossing_time_interp_with_fallback(t, v_kin, thr80d, offset_idx, min_idx, 'down')
            td63 = first_crossing_time_interp_with_fallback(t, v_kin, thr63d, offset_idx, min_idx, 'down')
            td20 = first_crossing_time_interp_with_fallback(t, v_kin, thr20d, offset_idx, min_idx, 'down')
            if np.isfinite(td80) and np.isfinite(td20) and (td20 > td80):
                decay_slope = 0.6 * drop / (td20 - td80)
            if np.isfinite(td63):
                decay_tau = td63 - offset_s
        final_mask = (t >= t[-1] - final_window_s) & (t <= t[-1] - edge_guard_s) & ~artifact_mask
        final_v = robust_median(v_clean[final_mask])
        final_t = float(np.nanmedian(t[final_mask])) if final_mask.sum() else float(t[-1])
        final_window_start_s = float(np.nanmin(t[final_mask])) if final_mask.any() else np.nan
        final_window_end_s = float(np.nanmax(t[final_mask])) if final_mask.any() else np.nan
        return_slope = np.nan
        if undershoot_signed < 0 and final_v > min_v and np.isfinite(final_v) and np.isfinite(min_v) and np.isfinite(final_t) and (final_t > min_t):
            return_slope = (final_v - min_v) / (final_t - min_t)
            if final_t - min_t < 1:
                print('check return slope')
        else:
            print('no return slope')
        rows.append({'file': parsed['path'].name, 'region': exp['region'], 'condition': exp['condition'], 'group_label': exp['group_label'], 'cell_label': exp['cell_label'], 'sweep': sweep_num, 'step_source': step_source, 'stim_onset_s': onset_s, 'stim_offset_s': offset_s, 'baseline_mV': baseline, 'baseline_window_start_s': baseline_window_start_s, 'baseline_window_end_s': baseline_window_end_s, 'peak_t_s': peak_t, 'peak_mV': peak_v, 'peak_depolarization_mV': peak_dep, 'stim_end_level_mV': stim_end_level, 'stim_end_depolarization_mV': stim_end_dep, 'stim_end_window_start_s': stim_end_window_start_s, 'stim_end_window_end_s': stim_end_window_end_s, 'stim_end_window_center_s': stim_end_window_center_s, 'plateau_reached': plateau_reached, 'plateau_level_mV': plateau_level, 'plateau_slope_mV_per_s': late_slope, 'plateau_window_start_s': plateau_window_start_s, 'plateau_window_end_s': plateau_window_end_s, 'plateau_window_center_s': plateau_window_center_s, 'rise_t20_s': t20, 'rise_t63_s': t63, 'rise_t80_s': t80, 'rise_y20_mV': thr20 if np.isfinite(peak_dep) and peak_dep > 0 else np.nan, 'rise_y63_mV': thr63 if np.isfinite(peak_dep) and peak_dep > 0 else np.nan, 'rise_y80_mV': thr80 if np.isfinite(peak_dep) and peak_dep > 0 else np.nan, 'rise_slope_mV_per_s': rise_slope, 'rise_tau_s': rise_tau, 'undershoot_min_t_s': min_t, 'undershoot_min_mV': min_v, 'undershoot_signed_mV': undershoot_signed, 'has_undershoot': has_undershoot, 'undershoot_magnitude_mV': undershoot_mag, 'post_min_above_baseline_mV': post_min_above_baseline_mV, 'decay_start_level_mV': decay_start_level, 'decay_t80_s': td80, 'decay_t63_s': td63, 'decay_t20_s': td20, 'decay_y80_mV': thr80d, 'decay_y63_mV': thr63d, 'decay_y20_mV': thr20d, 'decay_slope_mV_per_s': decay_slope, 'decay_tau_s': decay_tau, 'final_t_s': final_t, 'final_mV': final_v, 'final_window_start_s': final_window_start_s, 'final_window_end_s': final_window_end_s, 'return_slope_mV_per_s': return_slope, 'n_artifact_points_total': int(artifact_mask.sum())})
    return pd.DataFrame(rows)
def condition_region_cell(path: Path):
    stem=path.stem
    u=stem.upper()
    condition="BARIUM" if ("MFA_BA" in u or "MFA-BA" in u) else ("MFA" if "MFA" in u else "CONTROL")
    region="VH" if "VH" in u else ("DH" if "DH" in u else "unknown")
    return condition,region,stem

def extract_complete_kpump_dataset(data_root, ignore_regex=r"(?i)old", manual_hints=None):
    data_root=Path(data_root)
    hints=MANUAL_TRANSIENT_ARTIFACT_HINTS if manual_hints is None else manual_hints
    feature_tables=[];qc_tables=[];trace_rows=[];ledger=[]
    for path in sorted(data_root.rglob("*.atf")):
        if ignore_regex and re.search(ignore_regex,path.name):
            ledger.append({"file":path.name,"status":"ignored","reason":f"matched {ignore_regex}"})
            continue
        condition,region,cell_id=condition_region_cell(path)
        try:
            raw=parse_atf(path)
            clean=preprocess_parsed(raw,artifact_hint_map=hints,apply_sg=False)
            f=extract_features(clean)
            f["condition"]=condition;f["region"]=region;f["cell_id"]=cell_id;f["cell_label"]=cell_id
            f["current_na"]=f["sweep"].astype(int).map({i+1:c for i,c in enumerate(CURRENTS_NA)})
            feature_tables.append(f)
            q=clean["preprocess_qc"].copy();q["condition"]=condition;q["region"]=region;q["cell_id"]=cell_id;qc_tables.append(q)
            # Store a 50-Hz trace table for QC and plotting without ballooning output size.
            sm=get_sweep_map(clean);t=clean["data"]["Time (s)"].to_numpy(float);stride=max(1,int(round(0.02/max(np.median(np.diff(t)),1e-12))))
            for sw,cols in sm.items():
                if int(sw)>6: continue
                col=cols.get("Ipatch_R",next(iter(cols.values())))
                vv=clean["data"][col].to_numpy(float)
                for ti,vi in zip(t[::stride],vv[::stride]):
                    trace_rows.append({"file":path.name,"cell_id":cell_id,"region":region,"condition":condition,"sweep":int(sw),"current_na":CURRENTS_NA[int(sw)-1],"t_s":float(ti),"Vm_mV":float(vi)})
            ledger.append({"file":path.name,"condition":condition,"region":region,"cell_id":cell_id,"status":"processed","n_sweeps":int(len(f)),"artifact_fraction_mean":float(q.fraction_corrected.mean())})
        except Exception as exc:
            ledger.append({"file":path.name,"condition":condition,"region":region,"cell_id":cell_id,"status":"failed","reason":str(exc)})
    if not feature_tables:
        raise RuntimeError("No complete K-pump ATF files were processed")
    return pd.concat(feature_tables,ignore_index=True),pd.concat(qc_tables,ignore_index=True),pd.DataFrame(trace_rows),pd.DataFrame(ledger)

def _impute_matrix(X):
    X=np.asarray(X,float)
    med=np.nanmedian(X,axis=0)
    med=np.where(np.isfinite(med),med,0.0)
    return np.where(np.isfinite(X),X,med),med

def mahalanobis_distance(x,center,cov):
    x=np.asarray(x,float);center=np.asarray(center,float);cov=np.asarray(cov,float)
    m=np.isfinite(x)&np.isfinite(center)&np.isfinite(np.diag(cov))
    if not m.any(): return np.nan,0
    d=x[m]-center[m];inv=np.linalg.pinv(cov[np.ix_(m,m)],rcond=1e-10)
    return float(np.sqrt(max(0.0,d@inv@d))),int(m.sum())

def fit_covariance_model(X, feature_names=CORE_COVARIANCE_FEATURES, alpha=0.95, bootstrap_reps=4000, seed=20260730):
    X,med=_impute_matrix(X)
    n,d=X.shape
    if n<3: raise ValueError(f"At least 3 independent cells are required; got {n}")
    fit=LedoitWolf().fit(X);center=X.mean(axis=0);cov=fit.covariance_
    # Cross-validated predictive distances. With 4-7 cells per regional group,
    # refitting thousands of bootstrap covariance models is both slow and noisy.
    # We fit n leave-one-out models, then bootstrap their empirical predictive
    # distance distribution to obtain a reproducible percentile threshold.
    cv=[]
    for held in range(n):
        train=np.delete(X,held,axis=0)
        lw=LedoitWolf().fit(train);dist,_=mahalanobis_distance(X[held],train.mean(axis=0),lw.covariance_)
        if np.isfinite(dist):cv.append(dist)
    rng=np.random.default_rng(seed)
    if len(cv):
        boot=np.asarray(cv,float)[rng.integers(0,len(cv),size=max(1000,int(bootstrap_reps)))]
        threshold=float(np.quantile(boot,alpha))
    else:
        boot=np.empty(0);threshold=float(np.sqrt(chi2.ppf(alpha,d)))
    chi=float(np.sqrt(chi2.ppf(alpha,d)))
    pv=[]
    for i in range(n):
        for j in range(i+1,n):
            dist,_=mahalanobis_distance(X[i],X[j],cov)
            if np.isfinite(dist):pv.append(dist)
    if len(pv):
        pb=np.asarray(pv,float)[rng.integers(0,len(pv),size=max(1000,int(bootstrap_reps)))]
        pair=float(np.quantile(pb,alpha))
    else:pair=threshold*np.sqrt(2.0)
    return {"feature_names":tuple(feature_names),"n_cells":int(n),"center":center,"cov":cov,"median_imputation":med,"acceptance_threshold_cv":threshold,"acceptance_threshold_chi":chi,"acceptance_threshold_primary":chi,"pairwise_threshold":pair,"bootstrap_cv_distances":boot}

def build_uncertainty_registry(features, alpha=0.95, bootstrap_reps=4000, seed=20260730, control_policy="pooled"):
    f=features.copy();registry={};rows=[];covrows=[]
    # Always create pooled and regional models; policy only selects the primary target.
    for condition in ("CONTROL","MFA","BARIUM"):
        for current in CURRENTS_NA:
            g=f[(f.condition==condition)&(f.current_na==current)]
            scopes=[("pooled",g)]+[(region,g[g.region==region]) for region in ("DH","VH")]
            for scope,sub in scopes:
                if sub.cell_id.nunique()<3: continue
                X=sub[list(CORE_COVARIANCE_FEATURES)].to_numpy(float)
                m=fit_covariance_model(X,CORE_COVARIANCE_FEATURES,alpha,bootstrap_reps,seed+current+(0 if condition=="CONTROL" else 1000 if condition=="MFA" else 2000)+(0 if scope=="pooled" else 100 if scope=="DH" else 200))
                key=(condition,current,scope);registry[key]=m
                primary=(condition=="CONTROL" and scope==control_policy) or (condition!="CONTROL" and scope in ("DH","VH"))
                r={"condition":condition,"current_na":current,"scope":scope,"primary_for_acceptance":primary,"n_cells":m["n_cells"],"active_features":"|".join(m["feature_names"]),"acceptance_threshold_cv":m["acceptance_threshold_cv"],"acceptance_threshold_chi":m["acceptance_threshold_chi"],"acceptance_threshold_primary":m["acceptance_threshold_primary"],"pairwise_threshold":m["pairwise_threshold"]}
                for i,name in enumerate(m["feature_names"]):r[f"center__{name}"]=m["center"][i]
                rows.append(r)
                for i,a in enumerate(m["feature_names"]):
                    for j,b in enumerate(m["feature_names"]):covrows.append({"condition":condition,"current_na":current,"scope":scope,"feature_i":a,"feature_j":b,"covariance":m["cov"][i,j]})
    return registry,pd.DataFrame(rows),pd.DataFrame(covrows)

def score_feature_vector(feature_dict, model):
    x=np.array([feature_dict.get(k,np.nan) for k in model["feature_names"]],float)
    x=np.where(np.isfinite(x),x,model["median_imputation"])
    d,n=mahalanobis_distance(x,model["center"],model["cov"])
    thr=float(model.get("acceptance_threshold_primary",model.get("acceptance_threshold_chi",model["acceptance_threshold_cv"])))
    return {"mahalanobis_distance":d,"normalized_distance":d/max(thr,1e-12),"accepted":bool(np.isfinite(d) and d<=thr),"n_features":n,"threshold":thr,"threshold_method":"LedoitWolf_covariance_chi_square_95"}

def extract_features_from_arrays(t_s, v_mV, onset_s, offset_s):
    """Apply the exact experimental feature implementation to a simulated trace."""
    t=np.asarray(t_s,float);v=np.asarray(v_mV,float)
    cmd=np.zeros_like(t);cmd[(t>=float(onset_s))&(t<=float(offset_s))]=1.0
    parsed={
        "path":Path("simulation.atf"),
        "version":"simulation",
        "meta":{"Signals":["Ipatch_R","IP_curr"]},
        "columns":["Time (s)","Trace #1","Trace #1__1"],
        "unique_columns":["Time (s)","Trace #1","Trace #1__1"],
        "data":pd.DataFrame({"Time (s)":t,"Trace #1":v,"Trace #1__1":cmd}),
        "artifact_masks_by_sweep":{1:np.zeros(len(t),dtype=bool)},
    }
    with contextlib.redirect_stdout(io.StringIO()):
        row=extract_features(parsed)
    if row.empty: raise RuntimeError("Feature extraction returned no row")
    return row.iloc[0].to_dict()
