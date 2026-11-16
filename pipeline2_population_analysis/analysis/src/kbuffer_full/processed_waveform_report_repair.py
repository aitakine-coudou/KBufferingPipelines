"""Export the actual frozen feature-processing state; no new scientific recipe.

Only accepted input hashes and original producer time coordinates are used.
The wrapper captures arrays discarded by pipeline.feature_row without changing
that function or analyze_k_trace. Historical smoothing is never replayed.
"""
from __future__ import annotations
from dataclasses import asdict
import hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from . import pipeline as p
from . import local_trace as lt
from .igor_pxp_reader import iter_pxp

STRICT_RTOL, STRICT_ATOL = 1e-10, 1e-12
EXISTING_RTOL, EXISTING_ATOL = 1e-9, 1e-11


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda: f.read(8*1024*1024), b''): h.update(block)
    return h.hexdigest()


def array_sha(y):
    return hashlib.sha256(np.ascontiguousarray(y, dtype=float).tobytes()).hexdigest()


def public_name(name, domain):
    return name.replace('_sensorVs', '_hKU_s').replace('_sensorV_per_s', '_hKU_per_s').replace('_sensorV', '_hKU') if domain == 'HistoricalAppliedK' else name


def compare_features(features, frozen, domain):
    rows = []
    for original, actual in features.items():
        name = public_name(original, domain)
        if name not in frozen: raise ValueError(f'Frozen producer feature missing: {name}')
        expected = frozen[name]
        missing_a, missing_e = bool(pd.isna(actual)), bool(pd.isna(expected))
        absolute = relative = np.nan
        if name == 'AutomatedQCFlags' and actual == '' and missing_e:
            # The original CSV writer serializes an empty optional text field
            # as an empty cell, and read_csv reads that cell as NaN. This does
            # not supply a Boolean, numerical measurement, or QC pass flag.
            strict = existing = True; kind = 'CSV_EMPTY_OPTIONAL_QC_TEXT'
        elif missing_a or missing_e:
            strict = existing = missing_a and missing_e; kind = 'EXACT_MISSINGNESS'
        elif isinstance(actual, (bool, np.bool_)):
            # A string/object unknown must not be admitted by bool(value).
            from .ingress import strict_bool
            strict = existing = strict_bool(expected, field=name) == bool(actual); kind = 'EXACT_BOOLEAN'
        elif isinstance(actual, (float, int, np.floating, np.integer)):
            a, e = float(actual), float(expected)
            absolute = abs(a-e); relative = absolute/max(abs(e), np.finfo(float).tiny)
            strict = bool(np.isclose(a, e, rtol=STRICT_RTOL, atol=STRICT_ATOL))
            existing = bool(np.isclose(a, e, rtol=EXISTING_RTOL, atol=EXISTING_ATOL)); kind = 'NUMERICAL'
        else:
            strict = existing = str(actual) == str(expected); kind = 'EXACT_TEXT'
        rows.append({'Feature': name, 'FrozenValue': expected, 'RecomputedValue': actual,
                     'ComparisonType': kind, 'AbsoluteError': absolute, 'RelativeError': relative,
                     'StrictAgreement': bool(strict), 'ExistingContractAgreement': bool(existing),
                     'StrictRTol': STRICT_RTOL, 'StrictATol': STRICT_ATOL,
                     'ExistingRTol': EXISTING_RTOL, 'ExistingATol': EXISTING_ATOL})
    return pd.DataFrame(rows)


def process_frozen_trial(t, y, row, output_dir, *, enforce=True, captured_arrays=None):
    """Capture unchanged producer arrays and compare every producer feature.

    Returns arrays, public features, regression rows and the exact config.
    No eligibility decisions are recomputed or changed.
    """
    row = dict(row); t = np.asarray(t, float); y = np.asarray(y, float)
    if array_sha(y) != row['SourceWaveSHA256']: raise ValueError('Accepted input SourceWaveSHA256 mismatch')
    if t.ndim != 1 or t.shape != y.shape or len(t) < 100 or not np.isfinite(t).all() or not np.isfinite(y).all() or not np.all(np.diff(t) > 0):
        raise ValueError('Accepted input/time coordinate invalid')
    if not np.isclose(t[0], float(row['TraceStart_s']), rtol=0, atol=1e-10) or not np.isclose(t[-1], float(row['TraceEnd_s']), rtol=0, atol=1e-8):
        raise ValueError('Accepted original time-coordinate extent mismatch')
    cfg = p.make_config(Path(row['PXPFile']).parents[3], Path(output_dir), float(row['StimOnset_s']), row['ProtocolID'])
    if cfg.stim_offset_s != float(row['StimOffset_s']): raise ValueError('Frozen stimulation duration mismatch')
    original = p.analyze_k_trace; original_hampel = lt.hampel_filter
    original_denoise = lt.denoise_signal; original_median = lt.ndimage.median_filter
    original_isotonic = lt.isotonic_pava; captured = {}
    cache = captured_arrays
    if cache is not None:
        for name, expected in [('time', t), ('accepted_input_signal', y)]:
            if not np.array_equal(cache[name], expected): raise ValueError('Memoized processing input mismatch: '+name)
    def hampel_capture(values, window, sigma):
        if cache is None: result = original_hampel(values, window, sigma)
        else:
            if not np.array_equal(values, y) or window != lt._odd_samples(cfg.hampel_window_s, 1/np.median(np.diff(t))) or sigma != cfg.hampel_sigma:
                raise ValueError('Memoized Hampel input/settings mismatch')
            value = np.asarray(cache['deglitched_input_signal'], float)
            result = value.copy(), int(np.count_nonzero(value != y))
        captured['hampel'] = result
        return result
    def denoise_reuse(values, fs, config, cutoff_hz=None):
        if not np.array_equal(values, cache['baseline_relative_before_analysis_filter']) or cutoff_hz != cfg.butter_lowpass_hz:
            raise ValueError('Memoized analysis-filter input/settings mismatch')
        return np.asarray(cache['processed_response'], float).copy()
    def coarse_reuse(values, size, mode):
        if not np.array_equal(values, cache['processed_response']) or size != lt._odd_samples(cfg.undershoot_coarse_window_s, 1/np.median(np.diff(t))) or mode != 'nearest':
            raise ValueError('Memoized coarse-filter input/settings mismatch')
        return np.asarray(cache['coarse_trace'], float).copy()
    def isotonic_reuse(values, increasing=True):
        prefix = 'rise' if increasing else 'decay'; times = cache[prefix+'_time']
        idx = np.searchsorted(t, times)
        if not np.array_equal(t[idx], times) or not np.array_equal(values, cache['processed_response'][idx]):
            raise ValueError('Memoized isotonic-envelope input mismatch')
        return np.asarray(cache[prefix+'_envelope'], float).copy()
    def capture(*args, **kwargs):
        result = original(*args, **kwargs); captured['arrays'] = result[1]; return result
    p.analyze_k_trace = capture; lt.hampel_filter = hampel_capture
    if cache is not None:
        lt.denoise_signal = denoise_reuse; lt.ndimage.median_filter = coarse_reuse; lt.isotonic_pava = isotonic_reuse
    try: features = p.feature_row(t, y, cfg)
    finally:
        p.analyze_k_trace = original; lt.hampel_filter = original_hampel
        lt.denoise_signal = original_denoise; lt.ndimage.median_filter = original_median; lt.isotonic_pava = original_isotonic
    arrays = captured['arrays']
    if not np.array_equal(arrays['time'], t): raise ValueError('Producer changed accepted time vector')
    # Obtain exactly the same deglitched input with the unchanged helper. The
    # removed baseline/drift is recovered algebraically from the captured state.
    deglitched, count = captured['hampel']
    if count != features['HampelPointsReplaced']: raise AssertionError('Hampel state disagrees with frozen producer')
    removed = deglitched - arrays['raw_baseline_corrected']
    exports = {'time': t, 'time_from_stimulus_onset': t-cfg.stim_onset_s,
               'accepted_input_signal': y, 'deglitched_input_signal': deglitched,
               'baseline_drift_estimate': removed,
               'baseline_relative_before_analysis_filter': arrays['raw_baseline_corrected'],
               'processed_response': arrays['analysis_trace']}
    for key in ['coarse_trace', 'rise_time', 'rise_envelope', 'decay_time', 'decay_envelope', 'tau_time', 'tau_value']:
        if arrays.get(key) is not None: exports[key] = np.asarray(arrays[key])
    regression = compare_features(features, row, row['Domain'])
    if enforce and not regression.StrictAgreement.all():
        raise AssertionError('Strict frozen feature regression failed: '+','.join(regression.loc[~regression.StrictAgreement, 'Feature']))
    config = asdict(cfg); config = {k: str(v) if isinstance(v, Path) else v for k, v in config.items()}
    config.update(FeatureEntryPoint='kbuffer_full.pipeline.feature_row', ArrayEntryPoint='kbuffer_full.local_trace.analyze_k_trace',
                  HistoricalSmoothingReapplications=0, SourceWaveSHA256=array_sha(y),
                  IntermediateStateReuse=cache is not None,
                  BaselineDriftEstimateDefinition='deglitched_input_signal - captured raw_baseline_corrected',
                  Landmarks=arrays['primary_landmarks'], PeakIndex=arrays['peak_index'],
                  ReturnIndex=arrays['return_index'], NadirIndex=arrays['nadir_index'])
    return exports, {public_name(k, row['Domain']): v for k, v in features.items()}, regression, config


class FrozenWaveformResolver:
    """Resolve frozen arrays, using exact read-only PXP states if needed."""
    def __init__(self, frozen, requested_rows):
        self.frozen = Path(frozen); self.requested = pd.DataFrame(requested_rows)
        self.opened = {}; self.originals = {}; self.inputs = {}

    def _original(self, row):
        path = Path(row['PXPFile'])
        if path not in self.originals:
            expected = row['PXPFileSHA256']; actual = sha(path)
            if actual != expected: raise ValueError('Frozen original PXP file SHA256 changed')
            needed = self.requested[self.requested.PXPFile.eq(str(path))]
            names = set(needed.PXPWave.dropna()) | set(needed.get('OriginalStoredWave', pd.Series(dtype=str)).dropna())
            found = {}; errors = []
            for record in iter_pxp(path):
                if record['type'] == 'wave':
                    w = record['wave']
                    if w.full_path in names:
                        if w.full_path in found: raise ValueError('Duplicate requested original wave identity')
                        found[w.full_path] = (np.asarray(w.data, float), w.x_values(), float(w.axis_delta[0]))
                elif record['type'] == 'wave_error': errors.append({k: v for k, v in record.items() if k != 'data'})
            self.originals[path] = found
            self.inputs[str(path)] = {'Path': str(path), 'SHA256': actual, 'Role': 'READ_ONLY_EXACT_ORIGINAL_PXP', 'ParseErrors': errors}
        return self.originals[path]

    def recover(self, row):
        row = dict(row); zt = int(row['ZT']); domain = row['Domain']
        leaf = str(row.get('OriginalStoredWave', ''))
        if not leaf or leaf == 'nan': leaf = row['PXPWave']
        if zt == 3 and domain == 'HistoricalAppliedK':
            candidates = [(self.frozen/'01_population_extraction/R7_sources/selected_and_original_waveforms.npz', f"{row['AnimalID']}__{leaf.split(':')[-1]}__selected")]
        else:
            key = f"{domain}__{row['Region']}__{row['ProtocolID']}__{int(row['Repeat'])}"
            candidates = [(self.frozen/stage/'animals'/row['AnimalID']/'selected_waveforms.npz', key) for stage in ['02_population_adjudicated', '01_population_extraction']]
        attempts = []
        for path, key in candidates:
            if not path.is_file(): attempts.append(str(path)+':CACHE_OR_EXPORT_MISSING'); continue
            if path not in self.opened:
                self.opened[path] = np.load(path, allow_pickle=False)
                self.inputs[str(path)] = {'Path': str(path), 'SHA256': sha(path), 'Role': 'FROZEN_ACCEPTED_ARRAY_CACHE'}
            z = self.opened[path]
            if key not in z: attempts.append(str(path)+':CACHE_KEY_MISSING'); continue
            y = np.asarray(z[key], float)
            if array_sha(y) != row['SourceWaveSHA256']: attempts.append(str(path)+':CACHE_SOURCE_SHA_MISMATCH'); continue
            if zt == 3:
                originals = self._original(row)
                if leaf not in originals: raise ValueError('Exact R7 original time-axis source missing')
                delta = originals[leaf][2]; t = np.arange(len(y))/(1/delta)
                coordinate = 'EXACT_R7_ARANGE_DIVIDED_BY_ORIGINAL_AXIS_FS'
            elif key+'__time' in z:
                t = np.asarray(z[key+'__time'], float); coordinate = 'FROZEN_EXACT_TIME_ARRAY'
            else: attempts.append(str(path)+':CACHE_TIME_MISSING'); continue
            return t, y, {'RecoveryStatus': 'EXACT_FROZEN_ACCEPTED_ARRAY', 'ArrayFile': str(path), 'ArrayKey': key,
                          'TimeCoordinate': coordinate, 'RecoveryAttempts': ';'.join(attempts)}
        originals = self._original(row)
        if row['PXPWave'] not in originals: raise ValueError('SOURCE_STATE_UNRESOLVED: exact accepted PXP wave absent; '+str(attempts))
        y, t, _ = originals[row['PXPWave']]
        if array_sha(y) != row['SourceWaveSHA256']: raise ValueError('SOURCE_STATE_UNRESOLVED: original PXP accepted-wave SHA mismatch')
        return t, y, {'RecoveryStatus': 'READ_ONLY_ORIGINAL_EXACT_HASH_RECOVERY', 'ArrayFile': row['PXPFile'],
                      'ArrayKey': row['PXPWave'], 'TimeCoordinate': 'ORIGINAL_PXP_X_VALUES', 'RecoveryAttempts': ';'.join(attempts)}

    def close(self):
        for z in self.opened.values(): z.close()
