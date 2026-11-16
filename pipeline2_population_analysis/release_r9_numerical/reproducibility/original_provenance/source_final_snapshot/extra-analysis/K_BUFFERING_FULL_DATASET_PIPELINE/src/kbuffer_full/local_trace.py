from __future__ import annotations

"""Local-folder extracellular K+ raw-trace analysis.

This module is the engine embedded in ``K_buffering_all_datasets.ipynb``.
It is designed for a directory tree containing one experimental folder per
animal/date, with a ``Notebook_*.docx`` and one dorsal and one ventral HEKA
PatchMaster ``.dat`` file.

Core rules implemented before any raw trace is opened
------------------------------------------------------
1. Read and parse the experimental Notebook first.
2. Flag barium/BaCl2 treatment at date and region level, but do not exclude
   or preferentially select target traces because of the barium flag.
3. Keep barium-tagged recordings in the primary analysis and also expose
   barium-specific descriptive/sensitivity tables.
4. Only accept DH/VH .dat files (case-insensitive extension).
5. Prefer a standard ``redo`` file, then a standard original file. If neither
   exists for a region, use a non-standard region-labelled .dat file (for
   example ``bis``/``old``/``extra``) as a flagged fallback rather than
   treating the region as missing. Files explicitly labelled ``bad``,
   ``discard``, ``wrong``, or ``corrupt`` remain ineligible.
6. Record spontaneous activity before, during, between, or after the target
   10-Hz/30-s protocol from notebook notes, and detect pre-stimulus and late
   post-recovery events objectively in the K trace.

Primary peak-referenced kinetics
--------------------------------
For the same baseline-corrected peak amplitude A:

    rise_time  = t(75% A, rising)  - t(25% A, rising)
    decay_time = t(25% A, falling) - t(75% A, falling)
    EF         = rise_time / decay_time
    LogEF      = log(EF)
    EBE        = (rise_time - decay_time) / (rise_time + decay_time)

EBE ranges from -1 to +1. Negative values indicate faster accumulation than
clearance; zero indicates matched central kinetics; positive values indicate
clearance faster than accumulation.
"""

# %% Imports
import csv
import gc
import itertools
import json
import math
import os
import re
import struct
import unicodedata
import warnings
from collections import defaultdict
from dataclasses import asdict, dataclass, field
from datetime import datetime
from pathlib import Path
from typing import Any, Callable, Iterable, Mapping, Sequence

import numpy as np
import pandas as pd
from docx import Document
from scipy import ndimage, signal, stats
from scipy.interpolate import PchipInterpolator
from scipy.optimize import least_squares

import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

try:
    import statsmodels.formula.api as smf
    from statsmodels.stats.multitest import multipletests
except Exception:  # pragma: no cover
    smf = None
    multipletests = None

EPS = np.finfo(float).eps
PIPELINE_VERSION = "2026-07-22-barium-included-dat-fallback-v1"


# %% Configuration
@dataclass
class PipelineConfig:
    root_dir: str | Path
    output_dir: str | Path | None = None
    overrides_csv: str | Path | None = None

    # Folder metadata inference.
    condition_aliases: dict[str, tuple[str, ...]] = field(default_factory=lambda: {
        "Control": ("control", "healthy", "cntr", "ctl", "wildtype", "wild-type", "wt"),
        "Epileptic": ("epileptic", "epilepsy", "pilo", "pilocarpine", "tle", "mtle"),
    })
    zt_regex: str = r"(?i)(?:^|[^A-Z0-9])ZT\s*[_-]?\s*(\d{1,2})(?:[^A-Z0-9]|$)"

    # File discovery and selection.
    notebook_regex: str = r"(?i)^Notebook.*\.docx$"
    redo_tag: str = "redo"
    # These labels are deprioritized, not permanently excluded. A file with
    # one of these labels is used only when no standard/redo file exists for
    # that region. The fallback choice is always exposed in the audit.
    fallback_file_tags: tuple[str, ...] = (
        "bis", "biss", "old", "backup", "copy", "test", "tmp", "temp",
        "continuous", "cont", "extra",
    )
    # Explicit invalidity labels remain ineligible even when no other file is
    # available; selecting a file literally marked bad/wrong would be unsafe.
    hard_excluded_file_tags: tuple[str, ...] = ("bad", "discard", "wrong", "corrupt")
    search_dat_recursively_within_date_folder: bool = True
    strict_preflight: bool = True

    # Barium rules. Barium is annotation/stratification metadata only: it
    # never excludes a slice and never changes target-series selection.
    flag_any_barium_mention: bool = True

    # Protocol selection.
    target_series_regex: str = r"(?i)(?:train\s*)?10\s*Hz\s*30\s*(?:s|sec)"
    expected_repeats: int = 2
    stim_onset_s: float = 30.0
    stim_offset_s: float = 60.0

    # Signal processing.
    baseline_start_s: float = 10.0
    baseline_end_s: float = 29.0
    fixed_auc_after_offset_s: float = 120.0
    peak_search_after_offset_s: float = 15.0
    hampel_window_s: float = 0.21
    hampel_sigma: float = 5.0
    median_prefilter_s: float = 0.11
    butter_lowpass_hz: float = 1.5
    butter_order: int = 4
    filter_sensitivity_hz: tuple[float, ...] = (1.0, 1.5, 2.0)
    detrend_if_baseline_drift_gt_noise: float = 2.0
    peak_window_s: float = 0.30
    sustained_crossing_s: float = 0.10
    threshold_pairs: tuple[tuple[float, float], ...] = (
        (0.25, 0.75), (0.20, 0.80), (0.10, 0.90),
    )
    zero_threshold_noise_multiple: float = 3.0
    zero_threshold_peak_fraction: float = 0.01
    tau_high_fraction: float = 0.90
    tau_low_fraction: float = 0.10

    # Undershoot / return / AUC quality.
    return_to_baseline_sigma: float = 2.0
    return_to_baseline_fraction: float = 0.05
    undershoot_sigma: float = 3.0
    undershoot_peak_fraction_min: float = 0.01
    undershoot_min_duration_s: float = 0.50
    undershoot_coarse_window_s: float = 1.01
    auc_end_drift_sigma: float = 3.0
    auc_end_slope_window_s: float = 10.0

    # Spontaneous-event detection.
    spontaneous_noise_multiple: float = 5.0
    spontaneous_peak_fraction: float = 0.05
    spontaneous_min_duration_s: float = 0.30
    spontaneous_pre_start_s: float = 2.0
    spontaneous_pre_end_before_stim_s: float = 1.0
    spontaneous_post_delay_s: float = 5.0

    # QC.
    min_raw_snr: float = 5.0
    min_tau_r2: float = 0.80
    filter_ebe_range_review: float = 0.15
    repeat_ebe_absolute_review: float = 0.20

    # Statistics / output.
    bootstrap_iterations: int = 5000
    permutation_iterations: int = 10000
    random_seed: int = 12345
    plot_dpi: int = 160
    save_trace_pdf: bool = False
    write_excel: bool = True

    def normalized(self) -> "PipelineConfig":
        self.root_dir = Path(self.root_dir).expanduser().resolve()
        if self.output_dir is None:
            self.output_dir = self.root_dir / "_K_buffering_results"
        else:
            self.output_dir = Path(self.output_dir).expanduser().resolve()
        if self.overrides_csv is not None:
            self.overrides_csv = Path(self.overrides_csv).expanduser().resolve()
        return self


# %% Small utilities
def ensure_dir(path: str | Path) -> Path:
    p = Path(path)
    p.mkdir(parents=True, exist_ok=True)
    return p


def numeric(value: Any) -> float | None:
    try:
        x = float(value)
    except (TypeError, ValueError):
        return None
    return x if np.isfinite(x) else None


def robust_mad(values: Sequence[float]) -> float:
    x = np.asarray(values, dtype=float)
    x = x[np.isfinite(x)]
    if x.size == 0:
        return float("nan")
    med = np.median(x)
    return float(1.4826 * np.median(np.abs(x - med)))


def safe_filename(text: Any) -> str:
    return re.sub(r"[^A-Za-z0-9._-]+", "_", str(text)).strip("_")


def normalize_text(text: str) -> str:
    text = unicodedata.normalize("NFKC", str(text))
    replacements = {
        "₂": "2", "²": "2", "⁺": "+", "＋": "+", "−": "-", "–": "-",
        "µ": "u", "μ": "u", "×": "x",
    }
    for old, new in replacements.items():
        text = text.replace(old, new)
    return re.sub(r"\s+", " ", text).strip()


def canonical_date(value: str | Path | None) -> tuple[str | None, str | None]:
    """Return ISO date and YYMMDD date code from a filename/path/text token."""
    if value is None:
        return None, None
    text = normalize_text(str(value))
    candidates: list[datetime] = []

    # Explicit month-name pattern, e.g. 25-Sep-2023.
    for match in re.finditer(r"(?i)(\d{1,2})[-_ ]([A-Za-z]{3,9})[-_ ](\d{4})", text):
        try:
            candidates.append(datetime.strptime("-".join(match.groups()), "%d-%b-%Y"))
        except ValueError:
            try:
                candidates.append(datetime.strptime("-".join(match.groups()), "%d-%B-%Y"))
            except ValueError:
                pass

    # ISO / European separated forms.
    for pattern, formats in [
        (r"(?<!\d)(20\d{2})[-_/](\d{1,2})[-_/](\d{1,2})(?!\d)", ("%Y-%m-%d",)),
        (r"(?<!\d)(\d{1,2})[-_/](\d{1,2})[-_/](20\d{2})(?!\d)", ("%d-%m-%Y", "%m-%d-%Y")),
    ]:
        for match in re.finditer(pattern, text):
            token = "-".join(match.groups())
            for fmt in formats:
                try:
                    candidates.append(datetime.strptime(token, fmt))
                    break
                except ValueError:
                    continue

    # Compact YYMMDD and DDMMYYYY/YYYMMDD.
    for match in re.finditer(r"(?<!\d)(\d{6})(?!\d)", text):
        token = match.group(1)
        for fmt in ("%y%m%d", "%d%m%y"):
            try:
                dt = datetime.strptime(token, fmt)
                if 2020 <= dt.year <= 2035:
                    candidates.append(dt)
                    break
            except ValueError:
                pass
    for match in re.finditer(r"(?<!\d)(\d{8})(?!\d)", text):
        token = match.group(1)
        for fmt in ("%Y%m%d", "%d%m%Y"):
            try:
                dt = datetime.strptime(token, fmt)
                if 2020 <= dt.year <= 2035:
                    candidates.append(dt)
                    break
            except ValueError:
                pass

    if not candidates:
        return None, None
    dt = candidates[0]
    return dt.strftime("%Y-%m-%d"), dt.strftime("%y%m%d")


def robust_line_fit(x: np.ndarray, y: np.ndarray, max_iter: int = 6) -> tuple[float, float]:
    mask = np.isfinite(x) & np.isfinite(y)
    x, y = x[mask], y[mask]
    if x.size < 3:
        return 0.0, float(np.nanmedian(y)) if y.size else 0.0
    keep = np.ones(x.size, dtype=bool)
    slope, intercept = 0.0, float(np.median(y))
    for _ in range(max_iter):
        design = np.column_stack([x[keep], np.ones(np.sum(keep))])
        slope, intercept = np.linalg.lstsq(design, y[keep], rcond=None)[0]
        resid = y - (slope * x + intercept)
        scale = robust_mad(resid[keep])
        if not np.isfinite(scale) or scale <= EPS:
            break
        new_keep = np.abs(resid) <= 3.5 * scale
        if np.array_equal(new_keep, keep) or np.sum(new_keep) < 3:
            break
        keep = new_keep
    return float(slope), float(intercept)


def contiguous_runs(condition: np.ndarray, start: int = 0, stop: int | None = None) -> list[tuple[int, int]]:
    stop = len(condition) if stop is None else min(int(stop), len(condition))
    start = max(0, int(start))
    x = np.asarray(condition[start:stop], dtype=bool)
    if x.size == 0:
        return []
    padded = np.r_[False, x, False].astype(int)
    changes = np.diff(padded)
    begins = np.flatnonzero(changes == 1) + start
    ends = np.flatnonzero(changes == -1) + start
    return [(int(a), int(b)) for a, b in zip(begins, ends)]


def first_sustained_index(condition: np.ndarray, start: int, stop: int, samples: int) -> int | None:
    runs = contiguous_runs(condition, start, stop)
    for a, b in runs:
        if b - a >= max(1, int(samples)):
            return a
    return None


def trapz(time: np.ndarray, values: np.ndarray) -> float:
    if len(time) < 2:
        return float("nan")
    return float(np.trapezoid(values, time))


def signed_efficiency(rise_time: Any, decay_time: Any) -> tuple[float | None, float | None, float | None]:
    rise, decay = numeric(rise_time), numeric(decay_time)
    if rise is None or decay is None or rise <= 0 or decay <= 0:
        return None, None, None
    ef = rise / decay
    return float(ef), float(math.log(ef)), float((rise - decay) / (rise + decay))


# %% Minimal HEKA PatchMaster DAT2 reader
# The reader supports the PulseTree record sizes used by the supplied recordings.
def _cstr(b: Any) -> Any:
    if isinstance(b, bytes):
        return b.split(b"\0", 1)[0].decode("utf-8", "ignore")
    return b


def _unpack_record(fh, endian: str, fields: list[tuple], size: int) -> dict[str, Any]:
    fmt = endian + "".join(entry[1] for entry in fields)
    calc = struct.calcsize(fmt)
    if calc != size:
        raise ValueError(f"Record format size {calc} != expected {size}")
    raw = fh.read(size)
    if len(raw) != size:
        raise EOFError(f"Needed {size} bytes, got {len(raw)}")
    vals = struct.unpack(fmt, raw)
    out: dict[str, Any] = {}
    i = 0
    for entry in fields:
        name, token = entry[0], entry[1]
        if token.endswith("s") or token.endswith("c"):
            n = 1
        else:
            prefix = token[:-1]
            n = int(prefix) if prefix.isdigit() else 1
        if n == 1:
            value = vals[i]
            i += 1
        else:
            value = vals[i:i + n]
            i += n
        if len(entry) > 2 and entry[2] is not None:
            value = entry[2](value)
        out[name] = value
    return out


ROOT_FIELDS = [
    ("RoVersion", "i"), ("RoMark", "i"), ("RoVersionName", "32s", _cstr),
    ("RoAuxFileName", "80s", _cstr), ("RoRootText", "400s", _cstr),
    ("RoStartTime", "d"), ("RoMaxSamples", "i"), ("RoCRC", "I"),
    ("RoFeatures", "h"), ("RoFiller1", "h"), ("RoFiller2", "i"),
    ("RoTcEnumerator", "32h"), ("RoTcKind", "32s", _cstr),
]
GROUP_FIELDS = [
    ("GrMark", "i"), ("GrLabel", "32s", _cstr), ("GrText", "80s", _cstr),
    ("GrExperimentNumber", "i"), ("GrGroupCount", "i"), ("GrCRC", "I"),
    ("GrMatrixWidth", "d"), ("GrMatrixHeight", "d"),
]
SERIES_FIELDS = [
    ("SeMark", "i"), ("SeLabel", "32s", _cstr), ("SeComment", "80s", _cstr),
    ("SeSeriesCount", "i"), ("SeNumberSweeps", "i"), ("SeAmplStateFlag", "i"),
    ("SeAmplStateRef", "i"), ("SeMethodTag", "i"), ("SeTime", "d"),
    ("SePageWidth", "d"), ("SeUserDescr1", "80s"), ("SeFiller1a", "80s"),
    ("SeMethodName", "32s", _cstr), ("SePhotoParams1", "4d"),
    ("SeOldLockInParams", "96s"), ("SeOldAmpState", "400s"),
    ("SeUsername", "80s", _cstr), ("SePhotoParams2", "160s"),
    ("SeFiller1b", "i"), ("SeCRC", "I"), ("SeSeUserParams2", "4d"),
    ("SeSeUserParamDescr2", "160s"), ("SeScanParams", "96s"),
    ("SeUserDescr2", "320s"),
]
SWEEP_FIELDS = [
    ("SwMark", "i"), ("SwLabel", "32s", _cstr), ("SwAuxDataFileOffset", "i"),
    ("SwStimCount", "i"), ("SwSweepCount", "i"), ("SwTime", "d"),
    ("SwTimer", "d"), ("SwSwUserParams", "2d"), ("SwPipPressure", "d"),
    ("SwRMSNoise", "d"), ("SwTemperature", "d"), ("SwOldIntSol", "i"),
    ("SwOldExtSol", "i"), ("SwDigitalIn", "h"), ("SwSweepKind", "h"),
    ("SwDigitalOut", "h"), ("SwFiller1", "h"), ("SwSwMarkers", "4d"),
    ("SwFiller2", "i"), ("SwCRC", "I"), ("SwSwHolding", "16d"),
    ("SwSwUserParamEx", "8d"),
]
TRACE_FIELDS = [
    ("TrMark", "i"), ("TrLabel", "32s", _cstr), ("TrTraceID", "i"),
    ("TrData", "i"), ("TrDataPoints", "i"), ("TrInternalSolution", "i"),
    ("TrAverageCount", "i"), ("TrLeakID", "i"), ("TrLeakTraces", "i"),
    ("TrDataKind", "h"), ("TrUseXStart", "?"), ("TrTcKind", "b"),
    ("TrRecordingMode", "b"), ("TrAmplIndex", "c"), ("TrDataFormat", "b"),
    ("TrDataAbscissa", "b"), ("TrDataScaler", "d"), ("TrTimeOffset", "d"),
    ("TrZeroData", "d"), ("TrYUnit", "8s", _cstr), ("TrXInterval", "d"),
    ("TrXStart", "d"), ("TrXUnit", "8s", _cstr), ("TrYRange", "d"),
    ("TrYOffset", "d"), ("TrBandwidth", "d"), ("TrPipetteResistance", "d"),
    ("TrCellPotential", "d"), ("TrSealResistance", "d"), ("TrCSlow", "d"),
    ("TrGSeries", "d"), ("TrRsValue", "d"), ("TrGLeak", "d"),
    ("TrMConductance", "d"), ("TrLinkDAChannel", "i"), ("TrValidYrange", "?"),
    ("TrAdcMode", "b"), ("TrAdcChannel", "h"), ("TrYmin", "d"),
    ("TrYmax", "d"), ("TrSourceChannel", "i"), ("TrExternalSolution", "i"),
    ("TrCM", "d"), ("TrGM", "d"), ("TrPhase", "d"), ("TrDataCRC", "I"),
    ("TrCRC", "I"), ("TrGS", "d"), ("TrSelfChannel", "i"),
    ("TrInterleaveSize", "i"), ("TrInterleaveSkip", "i"), ("TrImageIndex", "i"),
    ("TrTrMarkers", "10d"), ("TrSECM_X", "d"), ("TrSECM_Y", "d"),
    ("TrSECM_Z", "d"), ("TrTrHolding", "d"), ("TrTcEnumerator", "i"),
    ("TrXTrace", "i"), ("TrIntSolValue", "d"), ("TrExtSolValue", "d"),
    ("TrIntSolName", "32s", _cstr), ("TrExtSolName", "32s", _cstr),
    ("TrDataPedestal", "d"),
]


class HekaTrace:
    def __init__(self, file: "PatchMasterFile", header: dict[str, Any]):
        self.file = file
        self.hd = header
        self._data: np.ndarray | None = None
        self._time: np.ndarray | None = None

    def label(self) -> str:
        return str(self.hd["TrLabel"])

    def value_unit(self) -> str:
        return str(self.hd["TrYUnit"])

    def time_unit(self) -> str:
        return str(self.hd["TrXUnit"])

    def count_samples(self) -> int:
        return int(self.hd["TrDataPoints"])

    def times(self) -> np.ndarray:
        if self._time is None:
            n = self.count_samples()
            dt = float(self.hd["TrXInterval"])
            start = float(self.hd["TrXStart"]) + float(self.hd["TrTimeOffset"])
            self._time = start + np.arange(n, dtype=float) * dt
        return self._time

    def values(self) -> np.ndarray:
        if self._data is None:
            h = self.hd
            start = int(h["TrData"])
            n = int(h["TrDataPoints"])
            format_index = int(h["TrDataFormat"])
            specs = {0: ("h", 2, np.int16), 1: ("i", 4, np.int32), 2: ("f", 4, np.float32), 3: ("d", 8, np.float64)}
            _, size, dtype = specs[format_index]
            endian = "<" if (int(h["TrDataKind"]) & 1) else ">"
            interleave = int(h["TrInterleaveSize"])
            fh = self.file._fh
            if interleave:
                if interleave % size:
                    raise ValueError("Invalid HEKA interleave size")
                batch = interleave // size
                if n % batch:
                    raise ValueError("Invalid HEKA interleave batch count")
                data = np.empty(n, dtype=dtype)
                position = start
                np_dtype = np.dtype(endian + np.dtype(dtype).str[1:])
                for chunk in range(n // batch):
                    fh.seek(position)
                    raw = fh.read(size * batch)
                    data[chunk * batch:(chunk + 1) * batch] = np.frombuffer(raw, dtype=np_dtype, count=batch)
                    position += int(h["TrInterleaveSkip"])
            else:
                fh.seek(start)
                raw = fh.read(size * n)
                np_dtype = np.dtype(endian + np.dtype(dtype).str[1:])
                data = np.frombuffer(raw, dtype=np_dtype, count=n).copy()
            data = data.astype(np.float64)
            if dtype in (np.int16, np.int32):
                data *= float(h["TrDataScaler"])
            data -= float(h["TrZeroData"])
            self._data = data
        return self._data


class HekaSweep:
    def __init__(self, file: "PatchMasterFile", header: dict[str, Any], traces: list[HekaTrace]):
        self.file, self.hd, self.traces = file, header, traces
    def __iter__(self): return iter(self.traces)
    def __len__(self): return len(self.traces)
    def __getitem__(self, index): return self.traces[index]
    def label(self) -> str: return str(self.hd["SwLabel"])


class HekaSeries:
    def __init__(self, file: "PatchMasterFile", header: dict[str, Any], sweeps: list[HekaSweep]):
        self.file, self.hd, self.sweeps = file, header, sweeps
    def __iter__(self): return iter(self.sweeps)
    def __len__(self): return len(self.sweeps)
    def __getitem__(self, index): return self.sweeps[index]
    def label(self) -> str: return str(self.hd["SeLabel"])


class HekaGroup:
    def __init__(self, file: "PatchMasterFile", header: dict[str, Any], series: list[HekaSeries]):
        self.file, self.hd, self.series = file, header, series
    def __iter__(self): return iter(self.series)
    def __len__(self): return len(self.series)
    def __getitem__(self, index): return self.series[index]
    def label(self) -> str: return str(self.hd["GrLabel"])


class PatchMasterFile:
    def __init__(self, filepath: str | Path):
        self.path = Path(filepath)
        self._fh = open(self.path, "rb")
        self.groups: list[HekaGroup] = []
        self.version = ""
        self.endian = "<"
        self._read()

    def _read(self) -> None:
        f = self._fh
        f.seek(0)
        raw = f.read(256)
        signature = raw[:8].split(b"\0", 1)[0].decode("ascii", "ignore")
        if not signature.startswith("DAT2"):
            raise ValueError(f"Not a supported DAT2 PatchMaster file: {signature}")
        self.version = raw[8:40].split(b"\0", 1)[0].decode("ascii", "ignore")
        little = struct.unpack_from("?", raw, 52)[0]
        self.endian = "<" if little else ">"
        items: dict[str, tuple[int, int]] = {}
        for i in range(12):
            offset = 64 + i * 16
            start, length, extension = struct.unpack_from(self.endian + "ii8s", raw, offset)
            extension = _cstr(extension)
            if length:
                items[str(extension)] = (start, length)
        if ".pul" not in items:
            raise ValueError("PatchMaster file has no PulseTree (.pul)")
        start, _ = items[".pul"]
        f.seek(start)
        magic = f.read(4)
        if magic == b"eerT":
            tree_endian = "<"
        elif magic == b"Tree":
            tree_endian = ">"
        else:
            raise ValueError(f"Invalid HEKA tree magic: {magic}")
        levels = struct.unpack(tree_endian + "i", f.read(4))[0]
        sizes = struct.unpack(tree_endian + "i" * levels, f.read(4 * levels))
        expected = (640, 144, 1728, 352, 512)
        if tuple(sizes) != expected:
            raise ValueError(
                f"Unexpected PulseTree record sizes {tuple(sizes)}; expected {expected}. "
                "Use a compatible reader or add this file version to the notebook."
            )
        root = _unpack_record(f, tree_endian, ROOT_FIELDS, 640)
        number_groups = struct.unpack(tree_endian + "i", f.read(4))[0]
        groups: list[HekaGroup] = []
        for _ in range(number_groups):
            group_header = _unpack_record(f, tree_endian, GROUP_FIELDS, 144)
            number_series = struct.unpack(tree_endian + "i", f.read(4))[0]
            series_list: list[HekaSeries] = []
            for _ in range(number_series):
                series_header = _unpack_record(f, tree_endian, SERIES_FIELDS, 1728)
                number_sweeps = struct.unpack(tree_endian + "i", f.read(4))[0]
                sweeps: list[HekaSweep] = []
                for _ in range(number_sweeps):
                    sweep_header = _unpack_record(f, tree_endian, SWEEP_FIELDS, 352)
                    number_traces = struct.unpack(tree_endian + "i", f.read(4))[0]
                    traces: list[HekaTrace] = []
                    for _ in range(number_traces):
                        trace_header = _unpack_record(f, tree_endian, TRACE_FIELDS, 512)
                        children = struct.unpack(tree_endian + "i", f.read(4))[0]
                        if children != 0:
                            raise ValueError("Unexpected children below HEKA trace record")
                        traces.append(HekaTrace(self, trace_header))
                    sweeps.append(HekaSweep(self, sweep_header, traces))
                series_list.append(HekaSeries(self, series_header, sweeps))
            groups.append(HekaGroup(self, group_header, series_list))
        self.root = root
        self.groups = groups

    def __iter__(self): return iter(self.groups)
    def __len__(self): return len(self.groups)
    def __getitem__(self, index): return self.groups[index]

    def close(self) -> None:
        try:
            for group in self.groups:
                for series in group.series:
                    for sweep in series.sweeps:
                        for trace in sweep.traces:
                            trace._data = None
                            trace._time = None
                            trace.file = None  # type: ignore[assignment]
        except Exception:
            pass
        if self._fh is not None:
            self._fh.close()
            self._fh = None
        self.groups = []

    def __enter__(self): return self
    def __exit__(self, *args): self.close()
    def __del__(self):
        try: self.close()
        except Exception: pass


# %% Notebook parsing and folder preflight
REGION_HEADER_DH = re.compile(r"(?i)(?:slice\s*\d*\s*)?(?:dorsal|\bDH\b|\bDHC\b|\bDHPC\b)")
REGION_HEADER_VH = re.compile(r"(?i)(?:slice\s*\d*\s*)?(?:ventral|\bVH\b|\bVHC\b|\bVHPC\b)")
TARGET_PROTOCOL_RE = re.compile(r"(?i)(?:10\s*Hz.*?30\s*(?:s|sec)|30\s*(?:s|sec).*?10\s*Hz)")
BARIUM_RE = re.compile(r"(?i)(?:\bbarium\b|\bBaCl\s*2\b|\bBa\s*2\s*\+|\bBa\+\+|\bBa2\+)")
BARIUM_NEGATIVE_RE = re.compile(r"(?i)(?:\bno\b|\bwithout\b|\bnot\b)\s+(?:barium|BaCl\s*2|Ba2\+)")
BARIUM_TREATMENT_CONTEXT_RE = re.compile(
    r"(?i)(?:add(?:ed|ition)?|apply|application|treat(?:ed|ment)?|incubat(?:e|ed|ion)|perfus(?:e|ed|ion)|wash(?:ed)?\s*in|in\s+(?:BaCl\s*2|barium|Ba2\+))"
)
SPONTANEOUS_RE = re.compile(r"(?i)spontan")
OSCILLATION_RE = re.compile(r"(?i)oscillat")
LOW_OXYGEN_RE = re.compile(r"(?i)(?:low\s+oxygen|oxygen\s+was\s+low|empty\s+bottle)")
RESPONSE_DECREASE_RE = re.compile(r"(?i)(?:response.*(?:decreas|drop|declin)|(?:decreas|drop|declin).*response)")
INTERRUPTION_RE = re.compile(r"(?i)(?:interrupt|sensor.*(?:fail|stop|lost)|recording.*(?:stop|fail))")


def extract_docx_lines(path: str | Path) -> list[dict[str, Any]]:
    """Extract paragraph and table text while preserving manual line breaks.

    Experimental notebooks often store an entire protocol list in one Word
    paragraph with embedded line breaks. Preserving those breaks is essential
    because the leading PatchMaster series number (e.g. 008, 014) is used as a
    sanity check against ``SeSeriesCount``.
    """
    document = Document(str(path))
    lines: list[dict[str, Any]] = []
    line_no = 0
    for paragraph_index, paragraph in enumerate(document.paragraphs):
        pieces = re.split(r"[\r\n]+", paragraph.text)
        for piece_index, piece in enumerate(pieces):
            text = normalize_text(piece)
            if text:
                line_no += 1
                lines.append({
                    "Line": line_no, "Text": text,
                    "Source": f"paragraph{paragraph_index + 1}_line{piece_index + 1}",
                })
    for table_index, table in enumerate(document.tables):
        for row_index, row in enumerate(table.rows):
            cell_lines: list[str] = []
            for cell in row.cells:
                cell_lines.extend(normalize_text(piece) for piece in re.split(r"[\r\n]+", cell.text) if normalize_text(piece))
            if cell_lines:
                line_no += 1
                lines.append({
                    "Line": line_no, "Text": " | ".join(cell_lines),
                    "Source": f"table{table_index + 1}_row{row_index + 1}",
                })
    return lines


def _region_from_header_line(text: str) -> str | None:
    normalized = normalize_text(text)
    # Strongest: a line with Slice + Dorsal/Ventral or a short standalone heading.
    if re.search(r"(?i)slice\s*\d*\s*dorsal", normalized):
        return "DH"
    if re.search(r"(?i)slice\s*\d*\s*ventral", normalized):
        return "VH"
    if len(normalized) <= 30:
        dh = bool(REGION_HEADER_DH.search(normalized))
        vh = bool(REGION_HEADER_VH.search(normalized))
        if dh and not vh:
            return "DH"
        if vh and not dh:
            return "VH"
    return None


def _line_series_count(text: str) -> int | None:
    match = re.match(r"^\s*(\d{1,4})\b", text)
    return int(match.group(1)) if match else None


def _temporal_relation(line_index: int, target_indices: list[int]) -> str:
    if not target_indices:
        return "target_protocol_not_listed"
    target_indices = sorted(target_indices)
    if line_index < target_indices[0]:
        return "before_first_target"
    if line_index > target_indices[-1]:
        return "after_last_target"
    if line_index in target_indices:
        return "during_target_line"
    return "between_target_repetitions"


def parse_experiment_notebook(path: str | Path, config: PipelineConfig) -> dict[str, Any]:
    path = Path(path)
    lines = extract_docx_lines(path)
    iso_date, date_code = canonical_date(path.name)
    regions: dict[str, dict[str, Any]] = {
        "DH": {"target_lines": [], "events": [], "flags": []},
        "VH": {"target_lines": [], "events": [], "flags": []},
    }
    current_region: str | None = None
    unassigned_events: list[dict[str, Any]] = []

    # First pass: determine region sections and target protocol line positions.
    line_regions: dict[int, str | None] = {}
    for idx, line in enumerate(lines):
        header = _region_from_header_line(line["Text"])
        if header is not None:
            current_region = header
        line_regions[idx] = current_region
        if TARGET_PROTOCOL_RE.search(line["Text"]):
            event = {
                "LineIndex": idx,
                "Line": line["Line"],
                "Text": line["Text"],
                "SeriesCount": _line_series_count(line["Text"]),
            }
            if current_region is None:
                unassigned_events.append({"Type": "target_protocol", **event})
            else:
                regions[current_region]["target_lines"].append(event)

    # Second pass: barium, spontaneous activity, and other QC notes.
    for idx, line in enumerate(lines):
        text = line["Text"]
        region = line_regions.get(idx)
        event_types: list[str] = []
        if BARIUM_RE.search(text) and not BARIUM_NEGATIVE_RE.search(text):
            if config.flag_any_barium_mention or BARIUM_TREATMENT_CONTEXT_RE.search(text):
                event_types.append("barium")
        if SPONTANEOUS_RE.search(text):
            event_types.append("spontaneous")
        if OSCILLATION_RE.search(text):
            event_types.append("oscillation")
        if LOW_OXYGEN_RE.search(text):
            event_types.append("low_oxygen")
        if RESPONSE_DECREASE_RE.search(text):
            event_types.append("response_decrease")
        if INTERRUPTION_RE.search(text):
            event_types.append("interruption")
        for event_type in event_types:
            target_indices = [int(x["LineIndex"]) for x in regions.get(region or "", {}).get("target_lines", [])]
            event = {
                "Type": event_type,
                "LineIndex": idx,
                "Line": line["Line"],
                "Text": text,
                "Region": region,
                "SeriesCount": _line_series_count(text),
                "RelationToTarget": _temporal_relation(idx, target_indices),
                "TreatmentContext": bool(BARIUM_TREATMENT_CONTEXT_RE.search(text)) if event_type == "barium" else None,
            }
            if region is None:
                unassigned_events.append(event)
            else:
                regions[region]["events"].append(event)

    for region, info in regions.items():
        target_indices = [int(x["LineIndex"]) for x in info["target_lines"]]
        target_counts = [x["SeriesCount"] for x in info["target_lines"] if x["SeriesCount"] is not None]
        barium_events = [e for e in info["events"] if e["Type"] == "barium"]
        spontaneous_events = [e for e in info["events"] if e["Type"] == "spontaneous"]
        barium_line_indices = [int(e["LineIndex"]) for e in barium_events]
        target_after_barium = []
        target_before_barium = []
        if barium_line_indices:
            first_barium = min(barium_line_indices)
            target_after_barium = [x["SeriesCount"] for x in info["target_lines"] if x["SeriesCount"] is not None and int(x["LineIndex"]) > first_barium]
            target_before_barium = [x["SeriesCount"] for x in info["target_lines"] if x["SeriesCount"] is not None and int(x["LineIndex"]) < first_barium]
        info.update({
            "TargetSeriesCounts": target_counts,
            "TargetSeriesCountsBeforeBarium": target_before_barium,
            "TargetSeriesCountsAfterBarium": target_after_barium,
            "BariumFlag": bool(barium_events),
            "BariumEvidence": " || ".join(e["Text"] for e in barium_events),
            "BariumRelations": ";".join(sorted({e["RelationToTarget"] for e in barium_events})),
            "SpontaneousFlag": bool(spontaneous_events),
            "SpontaneousBeforeTarget": any(e["RelationToTarget"] == "before_first_target" for e in spontaneous_events),
            "SpontaneousDuringTarget": any(e["RelationToTarget"] == "during_target_line" for e in spontaneous_events),
            "SpontaneousBetweenTargets": any(e["RelationToTarget"] == "between_target_repetitions" for e in spontaneous_events),
            "SpontaneousAfterTarget": any(e["RelationToTarget"] == "after_last_target" for e in spontaneous_events),
            "SpontaneousEvidence": " || ".join(e["Text"] for e in spontaneous_events),
            "OscillationFlag": any(e["Type"] == "oscillation" for e in info["events"]),
            "LowOxygenFlag": any(e["Type"] == "low_oxygen" for e in info["events"]),
            "ResponseDecreaseFlag": any(e["Type"] == "response_decrease" for e in info["events"]),
            "InterruptionFlag": any(e["Type"] == "interruption" for e in info["events"]),
        })

    global_barium_events = [e for e in unassigned_events if e.get("Type") == "barium"]
    global_spontaneous_events = [e for e in unassigned_events if e.get("Type") == "spontaneous"]
    return {
        "NotebookFile": str(path),
        "NotebookName": path.name,
        "DateISO": iso_date,
        "DateCode": date_code,
        "Lines": lines,
        "FullText": "\n".join(line["Text"] for line in lines),
        "Regions": regions,
        "UnassignedEvents": unassigned_events,
        "GlobalBariumFlag": bool(global_barium_events),
        "GlobalBariumEvidence": " || ".join(e["Text"] for e in global_barium_events),
        "GlobalSpontaneousFlag": bool(global_spontaneous_events),
        "GlobalSpontaneousEvidence": " || ".join(e["Text"] for e in global_spontaneous_events),
    }


def infer_region_from_filename(path: str | Path) -> str | None:
    stem = normalize_text(Path(path).stem).upper()
    if re.search(r"(?:^|[^A-Z0-9])(?:DHPC|DHC|DH)(?:[^A-Z0-9]|$)", stem):
        return "DH"
    if re.search(r"(?:^|[^A-Z0-9])(?:VHPC|VHC|VH)(?:[^A-Z0-9]|$)", stem):
        return "VH"
    return None


def _filename_tokens(path: Path) -> set[str]:
    return {token.lower() for token in re.findall(r"[A-Za-z]+|\d+", normalize_text(path.stem))}


def classify_dat_candidate(path: Path, config: PipelineConfig) -> dict[str, Any]:
    """Classify a regional PatchMaster file without discarding labelled fallbacks.

    A preferred candidate is a DH/VH ``.dat`` file without a configured
    non-standard tag. A fallback candidate is still a valid regional ``.dat``
    file, but contains a tag such as ``bis`` or ``old``. Fallback candidates
    are selected only when the region has no preferred original or redo file.
    """
    region = infer_region_from_filename(path)
    tokens = _filename_tokens(path)
    fallback_hits = sorted(set(config.fallback_file_tags).intersection(tokens))
    hard_excluded_hits = sorted(set(config.hard_excluded_file_tags).intersection(tokens))
    redo = config.redo_tag.lower() in tokens
    hidden_sidecar = "__MACOSX" in path.parts or path.name.startswith("._")
    base_eligible = (
        path.suffix.lower() == ".dat" and region is not None
        and not hidden_sidecar and not hard_excluded_hits
    )
    preferred = bool(base_eligible and not fallback_hits)
    fallback_eligible = bool(base_eligible and fallback_hits)

    if hidden_sidecar:
        reason = "macos_metadata_sidecar"
    elif path.suffix.lower() != ".dat":
        reason = "not_dat"
    elif region is None:
        reason = "no_DH_VH_region_token"
    elif hard_excluded_hits:
        reason = "hard_excluded_tag:" + ",".join(hard_excluded_hits)
    elif fallback_hits:
        reason = "nonstandard_fallback_eligible:" + ",".join(fallback_hits)
    else:
        reason = "preferred_candidate"

    tier = "ineligible"
    if preferred:
        tier = "preferred_redo" if redo else "preferred_original"
    elif fallback_eligible:
        tier = "fallback_redo" if redo else "fallback_nonstandard"

    return {
        "Path": str(path), "FileName": path.name, "Region": region,
        "IsRedo": redo, "FallbackTags": ";".join(fallback_hits),
        "HardExcludedTags": ";".join(hard_excluded_hits),
        "BaseEligible": base_eligible, "PreferredCandidate": preferred,
        "FallbackEligible": fallback_eligible, "ValidCandidate": base_eligible,
        "SelectionTier": tier, "ClassificationReason": reason,
        "ModifiedTime": path.stat().st_mtime if path.exists() else np.nan,
    }


def _candidate_sort_key(record: Mapping[str, Any]) -> tuple[Any, ...]:
    tags = [x for x in str(record.get("FallbackTags", "")).split(";") if x]
    mtime = numeric(record.get("ModifiedTime"))
    return (
        len(tags),
        len(str(record.get("FileName", ""))),
        -(mtime if mtime is not None else 0.0),
        str(record.get("FileName", "")).lower(),
    )


def select_region_dat_file(paths: Sequence[Path], region: str, config: PipelineConfig) -> tuple[Path | None, list[dict[str, Any]], list[str]]:
    """Select a regional ``.dat`` file using a preferred-then-fallback hierarchy.

    Order of preference:
    1. preferred redo;
    2. preferred original;
    3. non-standard redo fallback;
    4. any other non-standard regional fallback.

    A unique fallback is accepted automatically and flagged. Multiple files at
    the selected tier are resolved deterministically for audit visibility but
    remain a strict-preflight ambiguity requiring user review/override.
    """
    records = [classify_dat_candidate(path, config) for path in paths]
    relevant = [r for r in records if r["Region"] == region and r["BaseEligible"]]
    flags: list[str] = []

    preferred = [r for r in relevant if r["PreferredCandidate"]]
    preferred_redos = [r for r in preferred if r["IsRedo"]]
    fallback = [r for r in relevant if r["FallbackEligible"]]
    fallback_redos = [r for r in fallback if r["IsRedo"]]

    selected_tier = ""
    if preferred_redos:
        pool = preferred_redos
        selected_tier = "preferred_redo"
        flags.append("REDO_SELECTED")
    elif preferred:
        pool = preferred
        selected_tier = "preferred_original"
    elif fallback_redos:
        pool = fallback_redos
        selected_tier = "fallback_redo"
        flags.extend(["REDO_FALLBACK_SELECTED", "NONSTANDARD_REGION_DAT_FALLBACK_SELECTED"])
    elif fallback:
        pool = fallback
        selected_tier = "fallback_nonstandard"
        flags.append("NONSTANDARD_REGION_DAT_FALLBACK_SELECTED")
    else:
        for record in records:
            record["Selected"] = False
        return None, records, ["MISSING_REGION_DAT"]

    pool = sorted(pool, key=_candidate_sort_key)
    selected_record = pool[0]
    selected = Path(selected_record["Path"])
    if len(pool) > 1:
        flags.append(
            "AMBIGUOUS_FALLBACK_REGION_DAT_CANDIDATES"
            if selected_tier.startswith("fallback")
            else "AMBIGUOUS_REGION_DAT_CANDIDATES"
        )

    fallback_tags = [x for x in str(selected_record.get("FallbackTags", "")).split(";") if x]
    if fallback_tags:
        flags.append("FALLBACK_FILE_TAGS:" + ",".join(fallback_tags))

    selected_resolved = str(selected.resolve())
    for record in records:
        record["Selected"] = str(Path(record["Path"]).resolve()) == selected_resolved
        if record["Selected"]:
            if selected_tier == "preferred_redo":
                record["ClassificationReason"] = "selected_preferred_redo"
            elif selected_tier == "preferred_original":
                record["ClassificationReason"] = "selected_preferred_original"
            else:
                suffix = ":" + str(record.get("FallbackTags", "")) if record.get("FallbackTags") else ""
                record["ClassificationReason"] = "selected_nonstandard_fallback" + suffix
            continue
        if record["Region"] != region or not record["BaseEligible"]:
            continue
        if selected_tier == "preferred_redo" and record["PreferredCandidate"] and not record["IsRedo"]:
            record["ClassificationReason"] = "superseded_by_redo"
        elif selected_tier.startswith("preferred") and record["FallbackEligible"]:
            record["ClassificationReason"] = "deprioritized_nonstandard_fallback:" + str(record.get("FallbackTags", ""))
        elif selected_tier == "fallback_redo" and record["FallbackEligible"] and not record["IsRedo"]:
            record["ClassificationReason"] = "superseded_by_redo_fallback"
        else:
            record["ClassificationReason"] = "unselected_duplicate"
    return selected, records, flags


def _load_overrides(config: PipelineConfig) -> pd.DataFrame:
    if config.overrides_csv is None or not Path(config.overrides_csv).exists():
        return pd.DataFrame(columns=["RelativeFolder", "Condition", "ZT", "Date", "Include"])
    table = pd.read_csv(config.overrides_csv)
    if "RelativeFolder" not in table.columns:
        raise ValueError("Overrides CSV must contain RelativeFolder")
    table["RelativeFolder"] = table["RelativeFolder"].astype(str).str.replace("\\", "/", regex=False).str.strip("/")
    return table


def _infer_condition_zt(folder: Path, config: PipelineConfig, overrides: pd.DataFrame) -> tuple[str | None, int | None, list[str]]:
    relative = folder.relative_to(Path(config.root_dir)).as_posix()
    match = overrides.loc[overrides["RelativeFolder"] == relative]
    if not match.empty:
        row = match.iloc[0]
        condition = str(row.get("Condition")) if pd.notna(row.get("Condition")) else None
        zt = int(row.get("ZT")) if pd.notna(row.get("ZT")) else None
        return condition, zt, ["METADATA_FROM_OVERRIDE"]

    path_text = " / ".join(part.lower() for part in folder.relative_to(Path(config.root_dir)).parts)
    condition_matches: list[str] = []
    for canonical, aliases in config.condition_aliases.items():
        for alias in aliases:
            if re.search(rf"(?<![a-z0-9]){re.escape(alias.lower())}(?![a-z0-9])", path_text):
                condition_matches.append(canonical)
                break
    condition_matches = sorted(set(condition_matches))
    zt_matches = [int(x) for x in re.findall(config.zt_regex, path_text)]
    zt_matches = sorted(set(zt_matches))
    flags: list[str] = []
    if len(condition_matches) != 1:
        flags.append("CONDITION_UNRESOLVED" if not condition_matches else "CONDITION_AMBIGUOUS")
    if len(zt_matches) != 1:
        flags.append("ZT_UNRESOLVED" if not zt_matches else "ZT_AMBIGUOUS")
    return (condition_matches[0] if len(condition_matches) == 1 else None,
            zt_matches[0] if len(zt_matches) == 1 else None,
            flags)


def discover_date_folders(config: PipelineConfig) -> tuple[list[Path], dict[Path, list[Path]]]:
    root = Path(config.root_dir)
    output = Path(config.output_dir)
    notebook_re = re.compile(config.notebook_regex)
    notebooks = [p for p in root.rglob("*.docx") if notebook_re.match(p.name) and output not in p.parents]
    notebook_parents = sorted(set(p.parent.resolve() for p in notebooks), key=lambda p: len(p.parts))

    dat_files = [
        p for p in root.rglob("*")
        if p.is_file() and p.suffix.lower() == ".dat" and output not in p.parents
        and "__MACOSX" not in p.parts and not p.name.startswith("._")
    ]
    assignments: dict[Path, list[Path]] = defaultdict(list)
    candidates = set(notebook_parents)
    for dat in dat_files:
        ancestors = [parent for parent in notebook_parents if parent == dat.parent.resolve() or parent in dat.resolve().parents]
        if ancestors:
            owner = max(ancestors, key=lambda p: len(p.parts))
        else:
            owner = dat.parent.resolve()
            candidates.add(owner)
        assignments[owner].append(dat.resolve())
    for parent in notebook_parents:
        assignments.setdefault(parent, [])
    return sorted(candidates, key=lambda p: p.as_posix().lower()), assignments


def build_preflight_audit(config: PipelineConfig) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, dict[str, Any]]]:
    config.normalized()
    root, output = Path(config.root_dir), Path(config.output_dir)
    if not root.exists():
        raise FileNotFoundError(root)
    ensure_dir(output)
    overrides = _load_overrides(config)
    folders, assignments = discover_date_folders(config)
    notebook_re = re.compile(config.notebook_regex)

    folder_rows: list[dict[str, Any]] = []
    file_rows: list[dict[str, Any]] = []
    notebook_info_by_folder: dict[str, dict[str, Any]] = {}

    for folder in folders:
        relative = folder.relative_to(root).as_posix()
        metadata_flags: list[str] = []
        condition, zt, infer_flags = _infer_condition_zt(folder, config, overrides)
        metadata_flags.extend(infer_flags)

        notebook_candidates = [p for p in folder.glob("*.docx") if notebook_re.match(p.name)]
        if not notebook_candidates:
            notebook_candidates = [p for p in folder.rglob("*.docx") if notebook_re.match(p.name) and p.parent == folder]
        notebook_candidates = sorted(set(notebook_candidates), key=lambda p: (len(p.name), p.name.lower()))
        notebook_path = notebook_candidates[0] if notebook_candidates else None
        if not notebook_candidates:
            metadata_flags.append("MISSING_NOTEBOOK")
            notebook_info = {
                "NotebookFile": "", "NotebookName": "", "DateISO": None, "DateCode": None,
                "Regions": {"DH": {}, "VH": {}}, "GlobalBariumFlag": False,
                "GlobalBariumEvidence": "", "GlobalSpontaneousFlag": False,
                "GlobalSpontaneousEvidence": "", "FullText": "",
            }
        else:
            if len(notebook_candidates) > 1:
                metadata_flags.append("MULTIPLE_NOTEBOOKS")
            notebook_info = parse_experiment_notebook(notebook_path, config)
        notebook_info_by_folder[str(folder)] = notebook_info

        date_iso = notebook_info.get("DateISO")
        date_code = notebook_info.get("DateCode")
        if date_iso is None:
            for token in [folder.name, relative]:
                date_iso, date_code = canonical_date(token)
                if date_iso:
                    break
        if date_iso is None:
            metadata_flags.append("DATE_UNRESOLVED")

        dat_paths = assignments.get(folder, [])
        selected: dict[str, Path | None] = {}
        region_selection_flags: dict[str, list[str]] = {}
        all_classification_records: dict[str, dict[str, Any]] = {}
        for region in ("DH", "VH"):
            chosen, records, flags = select_region_dat_file(dat_paths, region, config)
            selected[region] = chosen
            region_selection_flags[region] = flags
            for record in records:
                key = str(Path(record["Path"]).resolve())
                if key not in all_classification_records:
                    all_classification_records[key] = dict(record)
                else:
                    existing = all_classification_records[key]
                    existing["Selected"] = bool(existing.get("Selected")) or bool(record.get("Selected"))
                    if record.get("Selected"):
                        existing["ClassificationReason"] = record.get("ClassificationReason", existing.get("ClassificationReason"))
        for record in all_classification_records.values():
            record.update({"RelativeFolder": relative, "DateISO": date_iso, "Condition": condition, "ZT": zt})
            file_rows.append(record)

        global_barium = bool(notebook_info.get("GlobalBariumFlag"))
        regional_barium = {
            region: bool(notebook_info.get("Regions", {}).get(region, {}).get("BariumFlag", False))
            for region in ("DH", "VH")
        }
        any_barium = global_barium or any(regional_barium.values())
        if global_barium:
            metadata_flags.append("BARIUM_REGION_UNRESOLVED")

        # Barium is retained as metadata and never excludes either region.
        include_main: dict[str, bool] = {"DH": True, "VH": True}

        status_flags = metadata_flags + region_selection_flags["DH"] + region_selection_flags["VH"]
        if regional_barium["DH"]:
            status_flags.append("BARIUM_DH_INCLUDED_FLAGGED")
        if regional_barium["VH"]:
            status_flags.append("BARIUM_VH_INCLUDED_FLAGGED")
        if global_barium:
            status_flags.append("BARIUM_UNRESOLVED_REGION_INCLUDED_FLAGGED")
        critical_names = {
            "CONDITION_UNRESOLVED", "CONDITION_AMBIGUOUS", "ZT_UNRESOLVED", "ZT_AMBIGUOUS",
            "DATE_UNRESOLVED", "MISSING_NOTEBOOK", "AMBIGUOUS_REGION_DAT_CANDIDATES",
            "AMBIGUOUS_FALLBACK_REGION_DAT_CANDIDATES",
        }
        status = "CRITICAL" if any(flag in critical_names for flag in status_flags) else (
            "WARNING" if status_flags or any_barium else "PASS"
        )
        folder_rows.append({
            "Folder": str(folder), "RelativeFolder": relative, "Condition": condition,
            "ZT": zt, "DateISO": date_iso, "DateCode": date_code,
            "NotebookFile": str(notebook_path) if notebook_path else "",
            "NotebookName": notebook_path.name if notebook_path else "",
            "DH_SelectedDat": str(selected["DH"]) if selected["DH"] else "",
            "VH_SelectedDat": str(selected["VH"]) if selected["VH"] else "",
            "DH_SelectionFlags": ";".join(region_selection_flags["DH"]),
            "VH_SelectionFlags": ";".join(region_selection_flags["VH"]),
            "GlobalBariumFlag": global_barium,
            "DH_BariumFlag": regional_barium["DH"],
            "VH_BariumFlag": regional_barium["VH"],
            "AnyBariumFlag": any_barium,
            "DH_IncludeMainStats": include_main["DH"],
            "VH_IncludeMainStats": include_main["VH"],
            "DH_SpontaneousBefore": bool(notebook_info.get("Regions", {}).get("DH", {}).get("SpontaneousBeforeTarget", False)),
            "DH_SpontaneousDuring": bool(notebook_info.get("Regions", {}).get("DH", {}).get("SpontaneousDuringTarget", False)),
            "DH_SpontaneousBetween": bool(notebook_info.get("Regions", {}).get("DH", {}).get("SpontaneousBetweenTargets", False)),
            "DH_SpontaneousAfter": bool(notebook_info.get("Regions", {}).get("DH", {}).get("SpontaneousAfterTarget", False)),
            "VH_SpontaneousBefore": bool(notebook_info.get("Regions", {}).get("VH", {}).get("SpontaneousBeforeTarget", False)),
            "VH_SpontaneousDuring": bool(notebook_info.get("Regions", {}).get("VH", {}).get("SpontaneousDuringTarget", False)),
            "VH_SpontaneousBetween": bool(notebook_info.get("Regions", {}).get("VH", {}).get("SpontaneousBetweenTargets", False)),
            "VH_SpontaneousAfter": bool(notebook_info.get("Regions", {}).get("VH", {}).get("SpontaneousAfterTarget", False)),
            "AuditFlags": ";".join(sorted(set(status_flags))),
            "AuditStatus": status,
        })

    folder_df = pd.DataFrame(folder_rows)
    file_df = pd.DataFrame(file_rows)
    audit_dir = ensure_dir(output / "audit")
    folder_df.to_csv(audit_dir / "folder_audit.csv", index=False)
    file_df.to_csv(audit_dir / "file_selection_audit.csv", index=False)
    (audit_dir / "pipeline_config.json").write_text(json.dumps(asdict(config), indent=2, default=str), encoding="utf-8")

    if config.strict_preflight and not folder_df.empty and (folder_df["AuditStatus"] == "CRITICAL").any():
        bad = folder_df.loc[folder_df["AuditStatus"] == "CRITICAL", ["RelativeFolder", "AuditFlags"]]
        raise RuntimeError(
            "Preflight found critical folder ambiguities. Review audit/folder_audit.csv and either rename files, "
            "add dataset_overrides.csv, or set strict_preflight=False.\n" + bad.to_string(index=False)
        )
    return folder_df, file_df, notebook_info_by_folder


# %% Signal processing and feature extraction
def hampel_filter(values: np.ndarray, window_samples: int, sigma: float) -> tuple[np.ndarray, int]:
    if window_samples < 3:
        return values.copy(), 0
    if window_samples % 2 == 0:
        window_samples += 1
    median = ndimage.median_filter(values, size=window_samples, mode="nearest")
    residual = values - median
    scale = 1.4826 * ndimage.median_filter(np.abs(residual), size=window_samples, mode="nearest")
    outlier = np.abs(residual) > sigma * np.maximum(scale, EPS)
    filtered = values.copy()
    filtered[outlier] = median[outlier]
    return filtered, int(np.sum(outlier))


def _odd_samples(seconds: float, fs: float, minimum: int = 3) -> int:
    n = max(minimum, int(round(seconds * fs)))
    return n + 1 if n % 2 == 0 else n


def denoise_signal(values: np.ndarray, fs: float, config: PipelineConfig, cutoff_hz: float | None = None) -> np.ndarray:
    y = np.asarray(values, dtype=float).copy()
    median_n = _odd_samples(config.median_prefilter_s, fs)
    if median_n < len(y):
        y = ndimage.median_filter(y, size=median_n, mode="nearest")
    cutoff = float(config.butter_lowpass_hz if cutoff_hz is None else cutoff_hz)
    nyquist = fs / 2.0
    cutoff = min(max(cutoff, 0.02), 0.95 * nyquist)
    sos = signal.butter(config.butter_order, cutoff / nyquist, btype="low", output="sos")
    padlen = min(len(y) - 1, 3 * (2 * len(sos) + 1))
    return signal.sosfiltfilt(sos, y, padlen=padlen) if padlen >= 3 else y


def isotonic_pava(values: np.ndarray, increasing: bool = True) -> np.ndarray:
    y = np.asarray(values, dtype=float)
    if y.size <= 1:
        return y.copy()
    work = y if increasing else -y
    levels = np.empty(len(work), dtype=float)
    weights = np.empty(len(work), dtype=int)
    ends = np.empty(len(work), dtype=int)
    blocks = 0
    for i, value in enumerate(work):
        levels[blocks], weights[blocks], ends[blocks] = value, 1, i + 1
        blocks += 1
        while blocks >= 2 and levels[blocks - 2] > levels[blocks - 1]:
            total = weights[blocks - 2] + weights[blocks - 1]
            levels[blocks - 2] = (
                levels[blocks - 2] * weights[blocks - 2] + levels[blocks - 1] * weights[blocks - 1]
            ) / total
            weights[blocks - 2] = total
            ends[blocks - 2] = ends[blocks - 1]
            blocks -= 1
    fitted = np.empty(len(work), dtype=float)
    start = 0
    for block in range(blocks):
        end = int(ends[block])
        fitted[start:end] = levels[block]
        start = end
    return fitted if increasing else -fitted


def inverse_monotonic_crossing(time: np.ndarray, curve: np.ndarray, threshold: float, increasing: bool) -> tuple[float | None, int | None]:
    t, y = np.asarray(time, dtype=float), np.asarray(curve, dtype=float)
    finite = np.isfinite(t) & np.isfinite(y)
    t, y = t[finite], y[finite]
    if len(t) < 2:
        return None, None
    u = y if increasing else -y
    target = threshold if increasing else -threshold
    if target < u[0] - 1e-12 or target > u[-1] + 1e-12:
        return None, None
    unique_u, first = np.unique(u, return_index=True)
    unique_t = t[first]
    if len(unique_u) < 2:
        crossing = float(unique_t[0])
    elif np.any(np.isclose(unique_u, target, rtol=1e-10, atol=1e-12)):
        crossing = float(unique_t[int(np.argmin(np.abs(unique_u - target)))])
    else:
        try:
            crossing = float(PchipInterpolator(unique_u, unique_t, extrapolate=False)(target)) if len(unique_u) >= 3 else float(np.interp(target, unique_u, unique_t))
        except Exception:
            crossing = float(np.interp(target, unique_u, unique_t))
    return (crossing, int(np.argmin(np.abs(t - crossing)))) if np.isfinite(crossing) else (None, None)


def fit_monoexponential_decay(time: np.ndarray, values: np.ndarray, peak_index: int, amplitude: float, config: PipelineConfig) -> dict[str, Any]:
    if amplitude <= 0 or peak_index >= len(values) - 8:
        return {"TauDecay_s": None, "TauFit_R2": None, "TauFit_RMSE": None, "tau_time": None, "tau_value": None,
                "TauFitConverged": False, "TauFitNPoints": 0, "TauOptimizerStatus": "NOT_ATTEMPTED"}
    post = values[peak_index:]
    high, low = config.tau_high_fraction * amplitude, config.tau_low_fraction * amplitude
    high_rel = np.flatnonzero(post <= high)
    fit_start = peak_index + int(high_rel[0]) if high_rel.size else peak_index
    low_rel = np.flatnonzero(values[fit_start:] <= low)
    fit_end = fit_start + int(low_rel[0]) if low_rel.size else len(values) - 1
    if fit_end - fit_start < 8:
        baseline_rel = np.flatnonzero(values[fit_start:] <= 0)
        fit_end = fit_start + int(baseline_rel[0]) if baseline_rel.size else min(len(values) - 1, fit_start + 3000)
    x = time[fit_start:fit_end + 1] - time[fit_start]
    y = values[fit_start:fit_end + 1]
    mask = np.isfinite(x) & np.isfinite(y) & (y > -0.25 * amplitude)
    x, y = x[mask], y[mask]
    if len(x) < 8:
        return {"TauDecay_s": None, "TauFit_R2": None, "TauFit_RMSE": None, "tau_time": None, "tau_value": None,
                "TauFitConverged": False, "TauFitNPoints": len(x), "TauOptimizerStatus": "NOT_ATTEMPTED"}
    duration = max(float(x[-1] - x[0]), EPS)
    a0, tau0 = max(float(y[0]), 0.5 * amplitude), max(duration / 2.0, np.median(np.diff(x)))
    c0 = np.clip(float(y[-1]), -0.05 * amplitude, 0.05 * amplitude)

    def residual(params: np.ndarray) -> np.ndarray:
        a, tau, c = params
        return a * np.exp(-x / tau) + c - y

    result = least_squares(
        residual,
        x0=np.array([a0, tau0, c0]),
        bounds=([0.1 * amplitude, max(np.median(np.diff(x)) / 2.0, EPS), -0.3 * amplitude],
                [2.5 * amplitude, max(20.0 * duration, 1.0), 0.3 * amplitude]),
        loss="soft_l1", f_scale=max(robust_mad(y), 0.01 * amplitude, EPS), max_nfev=5000,
    )
    a, tau, c = result.x
    predicted = a * np.exp(-x / tau) + c
    ss_res = float(np.sum((y - predicted) ** 2))
    ss_tot = float(np.sum((y - np.mean(y)) ** 2))
    r2 = 1 - ss_res / ss_tot if ss_tot > EPS else None
    return {
        "TauDecay_s": float(tau), "TauFit_R2": float(r2) if r2 is not None else None,
        "TauFit_RMSE": math.sqrt(ss_res / len(y)),
        "TauFitStart_s": float(time[fit_start]), "TauFitEnd_s": float(time[fit_end]),
        "TauFitConverged": bool(result.success), "TauFitNPoints": len(x),
        "TauOptimizerStatus": int(result.status),
        "tau_time": time[fit_start:fit_end + 1], "tau_value": predicted,
    }


def _event_runs(time: np.ndarray, values: np.ndarray, threshold: float, start_s: float, end_s: float, min_duration_s: float) -> list[tuple[int, int]]:
    fs = 1.0 / float(np.median(np.diff(time)))
    minimum = max(2, int(round(min_duration_s * fs)))
    start = int(np.searchsorted(time, start_s, side="left"))
    stop = int(np.searchsorted(time, end_s, side="right"))
    return [(a, b) for a, b in contiguous_runs(values > threshold, start, stop) if b - a >= minimum]


def analyze_k_trace(time: Sequence[float], raw_values: Sequence[float], config: PipelineConfig, cutoff_hz: float | None = None) -> tuple[dict[str, Any], dict[str, Any]]:
    t, raw = np.asarray(time, dtype=float), np.asarray(raw_values, dtype=float)
    finite = np.isfinite(t) & np.isfinite(raw)
    t, raw = t[finite], raw[finite]
    order = np.argsort(t)
    t, raw = t[order], raw[order]
    if len(t) < 100:
        raise ValueError("Trace contains too few samples")
    dt = float(np.median(np.diff(t)))
    if dt <= 0:
        raise ValueError("Time vector is not increasing")
    fs = 1.0 / dt

    baseline_mask = (t >= config.baseline_start_s) & (t <= config.baseline_end_s)
    if np.sum(baseline_mask) < 20:
        raise ValueError("Baseline window contains too few samples")
    hampel_n = _odd_samples(config.hampel_window_s, fs)
    deglitched, hampel_count = hampel_filter(raw, hampel_n, config.hampel_sigma)
    slope, intercept = robust_line_fit(t[baseline_mask], deglitched[baseline_mask])
    baseline_residual = deglitched[baseline_mask] - (slope * t[baseline_mask] + intercept)
    baseline_noise_raw = robust_mad(baseline_residual)
    if not np.isfinite(baseline_noise_raw) or baseline_noise_raw <= EPS:
        baseline_noise_raw = float(np.std(baseline_residual, ddof=1))
    baseline_duration = max(config.baseline_end_s - config.baseline_start_s, dt)
    detrend = abs(slope) * baseline_duration > config.detrend_if_baseline_drift_gt_noise * max(baseline_noise_raw, EPS)
    working = deglitched - (slope * t + intercept) if detrend else deglitched.copy()
    baseline_value = float(np.median(working[baseline_mask]))
    baseline_corrected = working - baseline_value
    analysis = denoise_signal(baseline_corrected, fs, config, cutoff_hz=cutoff_hz)
    baseline_noise = robust_mad(analysis[baseline_mask])
    if not np.isfinite(baseline_noise) or baseline_noise <= EPS:
        baseline_noise = max(baseline_noise_raw, EPS)

    onset_index = int(np.searchsorted(t, config.stim_onset_s, side="left"))
    offset_index = int(np.searchsorted(t, config.stim_offset_s, side="left"))
    peak_end_s = min(float(t[-1]), config.stim_offset_s + config.peak_search_after_offset_s)
    peak_end_index = int(np.searchsorted(t, peak_end_s, side="right"))
    peak_end_index = max(peak_end_index, onset_index + 3)
    peak_index = onset_index + int(np.argmax(analysis[onset_index:peak_end_index]))
    peak_half = max(1, int(round(config.peak_window_s * fs / 2.0)))
    peak_slice = slice(max(onset_index, peak_index - peak_half), min(len(t), peak_index + peak_half + 1))
    peak_amplitude = float(np.median(analysis[peak_slice]))
    if peak_amplitude <= 0:
        peak_amplitude = float(analysis[peak_index])
    peak_time = float(t[peak_index])

    # Stop kinetic decay at the first sustained return toward baseline, or trace end.
    return_band = max(config.return_to_baseline_sigma * baseline_noise, config.return_to_baseline_fraction * max(peak_amplitude, EPS))
    sustain_samples = max(1, int(round(config.sustained_crossing_s * fs)))
    return_index = first_sustained_index(np.abs(analysis) <= return_band, peak_index, len(t), sustain_samples)
    decay_stop_index = return_index if return_index is not None and return_index > peak_index + 3 else len(t) - 1

    rise_time_vector = t[onset_index:peak_index + 1]
    rise_envelope = isotonic_pava(analysis[onset_index:peak_index + 1], increasing=True)
    decay_time_vector = t[peak_index:decay_stop_index + 1]
    decay_envelope = isotonic_pava(analysis[peak_index:decay_stop_index + 1], increasing=False)

    features: dict[str, Any] = {
        "SamplingHz": fs, "BaselineValue_sensorV": baseline_value,
        "BaselineNoiseRaw_MAD_sensorV": baseline_noise_raw,
        "BaselineNoiseFiltered_MAD_sensorV": baseline_noise,
        "BaselineSlope_sensorV_per_s": slope, "BaselineDriftCorrected": detrend,
        "HampelPointsReplaced": hampel_count, "PeakAmplitude_sensorV": peak_amplitude,
        "PeakTime_s": peak_time, "TimeToPeakFromStim_s": peak_time - config.stim_onset_s,
        "StimOnset_s": config.stim_onset_s, "StimOffset_s": config.stim_offset_s,
        "DecayReference": "same_peak_as_rise",
    }
    primary_landmarks: dict[str, int | None] = {}

    for low_fraction, high_fraction in config.threshold_pairs:
        low, high = low_fraction * peak_amplitude, high_fraction * peak_amplitude
        rise_low_t, rise_low_local = inverse_monotonic_crossing(rise_time_vector, rise_envelope, low, True)
        rise_high_t, rise_high_local = inverse_monotonic_crossing(rise_time_vector, rise_envelope, high, True)
        decay_high_t, decay_high_local = inverse_monotonic_crossing(decay_time_vector, decay_envelope, high, False)
        decay_low_t, decay_low_local = inverse_monotonic_crossing(decay_time_vector, decay_envelope, low, False)
        rise_duration = rise_high_t - rise_low_t if rise_low_t is not None and rise_high_t is not None and rise_high_t > rise_low_t else None
        decay_duration = decay_low_t - decay_high_t if decay_high_t is not None and decay_low_t is not None and decay_low_t > decay_high_t else None
        ef, logef, ebe = signed_efficiency(rise_duration, decay_duration)
        token = f"{int(round(low_fraction * 100))}_{int(round(high_fraction * 100))}"
        features.update({
            f"RiseLowTime_{token}_s": rise_low_t, f"RiseHighTime_{token}_s": rise_high_t,
            f"DecayHighTime_{token}_s": decay_high_t, f"DecayLowTime_{token}_s": decay_low_t,
            f"RiseTime_{token}_s": rise_duration, f"DecayTime_{high_fraction*100:.0f}_{low_fraction*100:.0f}_s": decay_duration,
            f"DecayTime_{token}_s": decay_duration,
            f"RiseSlope_{token}_sensorV_per_s": (high_fraction - low_fraction) * peak_amplitude / rise_duration if rise_duration else None,
            f"DecaySlope_{token}_sensorV_per_s": (high_fraction - low_fraction) * peak_amplitude / decay_duration if decay_duration else None,
            f"EF_{token}": ef, f"LogEF_{token}": logef, f"EBE_{token}": ebe,
        })
        if math.isclose(low_fraction, 0.25) and math.isclose(high_fraction, 0.75):
            features.update({
                "RiseTime_25_75_s": rise_duration, "DecayTime_75_25_s": decay_duration,
                "EF_RiseOverDecay": ef, "LogEF": logef, "EBE_Bounded": ebe,
                "RiseSlope_25_75_sensorV_per_s": features[f"RiseSlope_{token}_sensorV_per_s"],
                "DecaySlope_75_25_sensorV_per_s": features[f"DecaySlope_{token}_sensorV_per_s"],
            })
            primary_landmarks = {
                "rise_low": onset_index + rise_low_local if rise_low_local is not None else None,
                "rise_high": onset_index + rise_high_local if rise_high_local is not None else None,
                "decay_high": peak_index + decay_high_local if decay_high_local is not None else None,
                "decay_low": peak_index + decay_low_local if decay_low_local is not None else None,
            }

    # Operational 0* to 100% sensitivity.
    zero_threshold = max(config.zero_threshold_noise_multiple * baseline_noise, config.zero_threshold_peak_fraction * peak_amplitude)
    zero_rise_t, zero_rise_local = inverse_monotonic_crossing(rise_time_vector, rise_envelope, zero_threshold, True)
    zero_decay_t, zero_decay_local = inverse_monotonic_crossing(decay_time_vector, decay_envelope, zero_threshold, False)
    rise_0 = peak_time - zero_rise_t if zero_rise_t is not None and peak_time > zero_rise_t else None
    decay_0 = zero_decay_t - peak_time if zero_decay_t is not None and zero_decay_t > peak_time else None
    ef0, logef0, ebe0 = signed_efficiency(rise_0, decay_0)
    features.update({
        "OperationalZeroThreshold_sensorV": zero_threshold,
        "OperationalZeroThresholdFraction": zero_threshold / peak_amplitude if peak_amplitude > 0 else None,
        "RiseTime_0star_100_s": rise_0, "DecayTime_100_0star_s": decay_0,
        "EF_0star_100": ef0, "LogEF_0star_100": logef0, "EBE_0star_100": ebe0,
    })

    tau = fit_monoexponential_decay(t, analysis, peak_index, peak_amplitude, config)
    features.update({k: v for k, v in tau.items() if not k.startswith("tau_")})

    # Return to baseline and robust undershoot.
    return_time = float(t[return_index]) if return_index is not None else None
    coarse_n = _odd_samples(config.undershoot_coarse_window_s, fs)
    coarse = ndimage.median_filter(analysis, size=coarse_n, mode="nearest")
    undershoot_start = max(offset_index, return_index if return_index is not None else offset_index)
    undershoot_threshold = max(config.undershoot_sigma * baseline_noise, config.undershoot_peak_fraction_min * peak_amplitude)
    minimum_undershoot_samples = max(1, int(round(config.undershoot_min_duration_s * fs)))
    undershoot_runs = [(a, b) for a, b in contiguous_runs(coarse <= -undershoot_threshold, undershoot_start, len(t)) if b - a >= minimum_undershoot_samples]
    undershoot_present = bool(undershoot_runs)
    nadir_index = None
    if undershoot_present:
        search_end = undershoot_runs[-1][1]
        nadir_index = undershoot_start + int(np.argmin(coarse[undershoot_start:search_end]))
    features.update({
        "ReturnToBaseline_s": return_time,
        "UndershootPresent": undershoot_present,
        "UndershootThreshold_sensorV": undershoot_threshold,
        "UndershootAmplitude_sensorV": float(coarse[nadir_index]) if nadir_index is not None else None,
        "UndershootMagnitude_sensorV": float(-coarse[nadir_index]) if nadir_index is not None else None,
        "NadirTime_s": float(t[nadir_index]) if nadir_index is not None else None,
    })

    # Fixed positive / negative K-signal integrals.
    fixed_end_s = min(float(t[-1]), config.stim_offset_s + config.fixed_auc_after_offset_s)
    fixed_mask = (t >= config.stim_onset_s) & (t <= fixed_end_s)
    auc_t, auc_y = t[fixed_mask], analysis[fixed_mask]
    auc_positive = trapz(auc_t, np.maximum(auc_y, 0.0)) if len(auc_t) > 1 else None
    auc_negative_signed = trapz(auc_t, np.minimum(auc_y, 0.0)) if len(auc_t) > 1 else None
    auc_negative = abs(auc_negative_signed) if auc_negative_signed is not None else None
    auc_ratio = auc_negative / auc_positive if auc_positive is not None and auc_negative is not None and auc_positive > 0 else None
    features.update({
        "K_AUC_FixedStart_s": config.stim_onset_s, "K_AUC_FixedEnd_s": fixed_end_s,
        "K_AUC_Fixed_Positive_sensorVs": auc_positive,
        "K_AUC_Fixed_NegativeSigned_sensorVs": auc_negative_signed,
        "K_AUC_Fixed_NegativeMagnitude_sensorVs": auc_negative,
        "AUC_NegativePositive_Ratio_Fixed": auc_ratio,
        "AUC_PositiveNegative_Balance_Fixed": (auc_positive - auc_negative) / (auc_positive + auc_negative) if auc_positive is not None and auc_negative is not None and auc_positive + auc_negative > 0 else None,
        "K_AUC_Fixed_Positive_per_Peak_s": auc_positive / peak_amplitude if auc_positive is not None and peak_amplitude > 0 else None,
    })

    # AUC-specific late negative drift flag.
    end_window_start = max(config.stim_onset_s, fixed_end_s - config.auc_end_slope_window_s)
    end_mask = (t >= end_window_start) & (t <= fixed_end_s)
    end_slope, _ = robust_line_fit(t[end_mask], analysis[end_mask]) if np.sum(end_mask) >= 3 else (0.0, 0.0)
    end_median = float(np.median(analysis[end_mask])) if np.any(end_mask) else 0.0
    unresolved_negative_end = end_median < -config.auc_end_drift_sigma * baseline_noise and end_slope <= 0
    features.update({
        "AUC_EndMedian_sensorV": end_median, "AUC_EndSlope_sensorV_per_s": end_slope,
        "AUC_UnresolvedNegativeEndFlag": unresolved_negative_end,
    })

    # Objective spontaneous events before stimulation and after recovery/undershoot.
    spontaneous_threshold = max(config.spontaneous_noise_multiple * baseline_noise, config.spontaneous_peak_fraction * peak_amplitude)
    pre_runs = _event_runs(
        t, analysis, spontaneous_threshold,
        config.spontaneous_pre_start_s,
        config.stim_onset_s - config.spontaneous_pre_end_before_stim_s,
        config.spontaneous_min_duration_s,
    )
    post_anchor = max(
        return_index if return_index is not None else offset_index,
        nadir_index if nadir_index is not None else offset_index,
    )
    post_start_s = float(t[post_anchor]) + config.spontaneous_post_delay_s
    post_runs = _event_runs(t, analysis, spontaneous_threshold, post_start_s, float(t[-1]), config.spontaneous_min_duration_s) if post_start_s < t[-1] else []
    features.update({
        "SpontaneousDetectionThreshold_sensorV": spontaneous_threshold,
        "PreStimSpontaneousAutomated": bool(pre_runs), "PreStimSpontaneousEventCount": len(pre_runs),
        "PostRecoverySpontaneousAutomated": bool(post_runs), "PostRecoverySpontaneousEventCount": len(post_runs),
    })

    # Filter sensitivity of primary EBE.
    if cutoff_hz is None:
        filter_ebes: list[float] = []
        for cutoff in config.filter_sensitivity_hz:
            if math.isclose(cutoff, config.butter_lowpass_hz):
                value = numeric(features.get("EBE_Bounded"))
            else:
                try:
                    sensitivity_features, _ = analyze_k_trace(t, raw, config, cutoff_hz=cutoff)
                    value = numeric(sensitivity_features.get("EBE_Bounded"))
                except Exception:
                    value = None
            token = str(cutoff).replace(".", "p")
            features[f"EBE_Filter_{token}Hz"] = value
            if value is not None:
                filter_ebes.append(value)
        features["EBE_FilterMedian"] = float(np.median(filter_ebes)) if filter_ebes else None
        features["EBE_FilterRange"] = float(np.ptp(filter_ebes)) if len(filter_ebes) >= 2 else 0.0

    snr = peak_amplitude / baseline_noise if baseline_noise > 0 else float("inf")
    qc_flags: list[str] = []
    if snr < config.min_raw_snr:
        qc_flags.append("LOW_RAW_SNR")
    if features.get("RiseTime_25_75_s") is None or features.get("DecayTime_75_25_s") is None:
        qc_flags.append("PRIMARY_THRESHOLD_FAILURE")
    if features.get("TauDecay_s") is None:
        qc_flags.append("TAU_FIT_FAILED")
    elif numeric(features.get("TauFit_R2")) is not None and float(features["TauFit_R2"]) < config.min_tau_r2:
        qc_flags.append("TAU_POOR_FIT")
    if numeric(features.get("EBE_FilterRange")) is not None and float(features["EBE_FilterRange"]) > config.filter_ebe_range_review:
        qc_flags.append("EBE_FILTER_SENSITIVE")
    if unresolved_negative_end:
        qc_flags.append("AUC_UNRESOLVED_NEGATIVE_END")
    if return_index is None:
        qc_flags.append("NO_STABLE_BASELINE_RETURN")
    if detrend:
        qc_flags.append("BASELINE_DRIFT_CORRECTED")
    if not undershoot_present:
        qc_flags.append("NO_SIGNIFICANT_UNDERSHOOT")
    if pre_runs:
        qc_flags.append("PRESTIM_SPONTANEOUS_AUTOMATED")
    if post_runs:
        qc_flags.append("POSTRECOVERY_SPONTANEOUS_AUTOMATED")
    severe = any(flag in {"LOW_RAW_SNR", "PRIMARY_THRESHOLD_FAILURE"} for flag in qc_flags)
    review = any(flag not in {"BASELINE_DRIFT_CORRECTED", "NO_SIGNIFICANT_UNDERSHOOT"} for flag in qc_flags)
    features.update({
        "RawSNR": snr, "AutomatedQCFlags": ";".join(qc_flags),
        "QCStatusAutomated": "FAIL" if severe else ("REVIEW" if review else "PASS"),
        "PrimaryUsableAutomated": not severe,
    })

    arrays = {
        "time": t, "raw_baseline_corrected": baseline_corrected, "analysis_trace": analysis,
        "coarse_trace": coarse, "peak_index": peak_index, "return_index": return_index,
        "nadir_index": nadir_index, "fixed_auc_end_index": int(np.searchsorted(t, fixed_end_s, side="right") - 1),
        "rise_time": rise_time_vector, "rise_envelope": rise_envelope,
        "decay_time": decay_time_vector, "decay_envelope": decay_envelope,
        "primary_landmarks": primary_landmarks,
        "zero_rise_index": onset_index + zero_rise_local if zero_rise_local is not None else None,
        "zero_decay_index": peak_index + zero_decay_local if zero_decay_local is not None else None,
        "tau_time": tau.get("tau_time"), "tau_value": tau.get("tau_value"),
        "pre_spontaneous_runs": pre_runs, "post_spontaneous_runs": post_runs,
    }
    return features, arrays


# %% Protocol and channel selection
def select_channels(sweep: HekaSweep) -> tuple[int, int | None, list[dict[str, Any]]]:
    channels: list[dict[str, Any]] = []
    for index, trace in enumerate(sweep):
        time = trace.times()
        fs = 1.0 / float(np.median(np.diff(time))) if len(time) > 1 else np.nan
        channels.append({
            "ChannelIndex": index, "ChannelLabel": trace.label(), "ValueUnit": trace.value_unit(),
            "TimeUnit": trace.time_unit(), "SamplingHz": fs, "Samples": trace.count_samples(),
            "Duration_s": float(time[-1] - time[0]) if len(time) > 1 else 0.0,
        })
    if not channels:
        raise ValueError("Sweep contains no channels")
    voltage = [row for row in channels if "V" in str(row["ValueUnit"]).upper()]
    pool = voltage or channels
    label_k = [row for row in pool if re.search(r"(?i)(?:\bK\b|potassium|ion|K\+)", row["ChannelLabel"])]
    plausible_slow = [row for row in pool if numeric(row["SamplingHz"]) is not None and float(row["SamplingHz"]) <= 1000]
    k_row = sorted(label_k or plausible_slow or pool, key=lambda row: (float(row["SamplingHz"]), row["ChannelIndex"]))[0]
    remaining = [row for row in pool if row["ChannelIndex"] != k_row["ChannelIndex"]]
    label_lfp = [row for row in remaining if re.search(r"(?i)(lfp|field|adc-2)", row["ChannelLabel"])]
    lfp_row = sorted(label_lfp or remaining, key=lambda row: (-float(row["SamplingHz"]), row["ChannelIndex"]))[0] if remaining else None
    return int(k_row["ChannelIndex"]), int(lfp_row["ChannelIndex"]) if lfp_row else None, channels


def detect_stimulus_from_lfp(time: np.ndarray, values: np.ndarray, config: PipelineConfig) -> dict[str, Any]:
    """Sanity verification only; analysis remains locked to the expected 30-60 s epoch."""
    t, y = np.asarray(time, dtype=float), np.asarray(values, dtype=float)
    baseline = (t >= config.baseline_start_s) & (t <= config.baseline_end_s)
    expected = (t >= config.stim_onset_s) & (t <= config.stim_offset_s)
    if not np.any(baseline) or not np.any(expected):
        return {"LFPStimVerified": False, "LFPStimReason": "insufficient_window"}
    baseline_mad = robust_mad(y[baseline] - np.median(y[baseline]))
    train_rms = float(np.sqrt(np.mean((y[expected] - np.median(y[baseline])) ** 2)))
    verified = train_rms > max(5 * baseline_mad, EPS)
    return {
        "LFPStimVerified": bool(verified), "LFPStimReason": "rms_above_baseline" if verified else "low_lfp_train_rms",
        "LFPTrainRMS_V": train_rms, "LFPBaselineMAD_V": baseline_mad,
        "LFPTrainAbsoluteIntegral_Vs": trapz(t[expected], np.abs(y[expected] - np.median(y[baseline]))),
    }


def inventory_target_series(data_file: Path, notebook_region: Mapping[str, Any], config: PipelineConfig, barium: bool) -> tuple[list[dict[str, Any]], list[str]]:
    regex = re.compile(config.target_series_regex)
    inventory: list[dict[str, Any]] = []
    with PatchMasterFile(data_file) as patch:
        for group_index, group in enumerate(patch):
            for series_index, series in enumerate(group):
                if regex.search(series.label()):
                    inventory.append({
                        "GroupIndex": group_index, "SeriesIndex": series_index,
                        "SeriesCount": int(series.hd.get("SeSeriesCount", series_index + 1)),
                        "SeriesLabel": series.label(), "SweepCount": len(series),
                    })
    flags: list[str] = []
    if not inventory:
        return [], ["TARGET_PROTOCOL_NOT_FOUND"]

    available_by_count = {row["SeriesCount"]: row for row in inventory}
    # Barium does not alter target selection. Always follow the notebook-listed
    # 10-Hz/30-s series counts, then use the standard first-match fallback.
    desired_counts: list[int] = [
        int(x) for x in notebook_region.get("TargetSeriesCounts", []) if x is not None
    ]
    if barium:
        flags.append("BARIUM_FLAGGED_TARGET_SELECTION_UNCHANGED")
    chosen: list[dict[str, Any]] = []
    if desired_counts:
        for count in desired_counts:
            if count in available_by_count and available_by_count[count] not in chosen:
                chosen.append(available_by_count[count])
        if len(chosen) < min(config.expected_repeats, len(desired_counts)):
            flags.append("NOTEBOOK_TARGET_SERIES_MISMATCH")
    if len(chosen) < config.expected_repeats:
        for row in inventory:
            if row not in chosen:
                chosen.append(row)
            if len(chosen) >= config.expected_repeats:
                break
        flags.append("TARGET_SELECTION_FALLBACK_TO_FIRST_MATCHES")
    chosen = chosen[:config.expected_repeats]
    if len(chosen) < config.expected_repeats:
        flags.append("FEWER_THAN_EXPECTED_TARGET_REPEATS")
    selected_keys = {(row["GroupIndex"], row["SeriesIndex"]) for row in chosen}
    for row in inventory:
        row["Selected"] = (row["GroupIndex"], row["SeriesIndex"]) in selected_keys
    return inventory, flags


# %% Trace annotation plots
def plot_trace_annotation(row: Mapping[str, Any], arrays: Mapping[str, Any], path: str | Path, config: PipelineConfig) -> None:
    t = np.asarray(arrays["time"], dtype=float)
    raw = np.asarray(arrays["raw_baseline_corrected"], dtype=float)
    analysis = np.asarray(arrays["analysis_trace"], dtype=float)
    coarse = np.asarray(arrays["coarse_trace"], dtype=float)
    step = max(1, int(math.ceil(len(t) / 7000)))
    fig, ax = plt.subplots(figsize=(15, 8))
    ax.plot(t[::step], raw[::step], linewidth=0.35, alpha=0.22, label="baseline-corrected raw")
    ax.plot(t[::step], analysis[::step], linewidth=1.5, label="denoised trace")
    ax.plot(arrays["rise_time"], arrays["rise_envelope"], linestyle="--", linewidth=1.5, label="isotonic rise envelope")
    ax.plot(arrays["decay_time"], arrays["decay_envelope"], linestyle="--", linewidth=1.5, label="isotonic decay envelope")
    ax.plot(t[::step], coarse[::step], linestyle=":", linewidth=0.8, alpha=0.8, label="robust undershoot trajectory")
    ax.axhline(0, linewidth=0.8)
    ax.axvspan(config.stim_onset_s, config.stim_offset_s, alpha=0.13, label="10 Hz / 30 s")

    fixed_end = int(arrays["fixed_auc_end_index"])
    mask = (t >= config.stim_onset_s) & (t <= t[fixed_end])
    ax.fill_between(t, 0, analysis, where=mask & (analysis >= 0), alpha=0.15, interpolate=True, label="positive integral")
    ax.fill_between(t, 0, analysis, where=mask & (analysis < 0), alpha=0.16, interpolate=True, label="negative integral")

    peak_index = int(arrays["peak_index"])
    peak = float(row["PeakAmplitude_sensorV"])
    ax.scatter(t[peak_index], analysis[peak_index], s=65, zorder=10, label="trajectory peak (100%)")
    ax.hlines([0.25 * peak, 0.75 * peak], config.stim_onset_s,
              numeric(row.get("DecayLowTime_25_75_s")) or t[peak_index], linestyles=":", linewidth=1.0)
    labels = {
        "rise_low": "rise 25%", "rise_high": "rise 75%",
        "decay_high": "decay 75%", "decay_low": "decay 25%",
    }
    for key, index in arrays["primary_landmarks"].items():
        if index is not None:
            ax.scatter(t[int(index)], analysis[int(index)], s=55, zorder=11, label=labels[key])
    if arrays.get("zero_rise_index") is not None:
        index = int(arrays["zero_rise_index"])
        ax.scatter(t[index], analysis[index], marker=">", s=55, label="operational 0* rise")
    if arrays.get("zero_decay_index") is not None:
        index = int(arrays["zero_decay_index"])
        ax.scatter(t[index], analysis[index], marker="<", s=55, label="operational 0* decay")
    if arrays.get("return_index") is not None:
        index = int(arrays["return_index"])
        ax.scatter(t[index], analysis[index], marker="x", s=55, label="first stable baseline return")
    if arrays.get("nadir_index") is not None:
        index = int(arrays["nadir_index"])
        ax.scatter(t[index], coarse[index], marker="s", s=55, label="robust undershoot nadir")
    if arrays.get("tau_time") is not None:
        ax.plot(arrays["tau_time"], arrays["tau_value"], linestyle="-.", linewidth=1.3, label="90-10% exponential fit")

    for i, (a, b) in enumerate(arrays.get("pre_spontaneous_runs", [])):
        ax.axvspan(t[a], t[b - 1], alpha=0.18, label="automated pre-stim spontaneous" if i == 0 else None)
    for i, (a, b) in enumerate(arrays.get("post_spontaneous_runs", [])):
        ax.axvspan(t[a], t[b - 1], alpha=0.18, label="automated post-recovery spontaneous" if i == 0 else None)

    notebook_spont = []
    for label, field_name in [
        ("before", "NotebookSpontaneousBefore"), ("during", "NotebookSpontaneousDuring"),
        ("between", "NotebookSpontaneousBetween"), ("after", "NotebookSpontaneousAfter"),
    ]:
        if bool(row.get(field_name)):
            notebook_spont.append(label)
    title_flags = []
    if bool(row.get("BariumTreatmentFlag")):
        title_flags.append("BARIUM")
    if notebook_spont:
        title_flags.append("notebook spontaneous: " + ",".join(notebook_spont))
    ax.set_title(
        f"{row.get('Condition')} ZT{row.get('ZT')} | {row.get('DateISO')} | {row.get('Region')} | repeat {row.get('Repeat')}"
        + (" | " + " | ".join(title_flags) if title_flags else "")
    )
    ax.set_xlabel("Time (s)")
    ax.set_ylabel("Baseline-corrected K-sensor signal (V)")
    ax.set_xlim(float(t[0]), float(t[-1]))
    text = (
        f"EF = {numeric(row.get('EF_RiseOverDecay')) if numeric(row.get('EF_RiseOverDecay')) is not None else np.nan:.3f}\n"
        f"EBE = {numeric(row.get('EBE_Bounded')) if numeric(row.get('EBE_Bounded')) is not None else np.nan:.3f}\n"
        f"rise 25-75 = {numeric(row.get('RiseTime_25_75_s')) if numeric(row.get('RiseTime_25_75_s')) is not None else np.nan:.3f} s\n"
        f"decay 75-25 = {numeric(row.get('DecayTime_75_25_s')) if numeric(row.get('DecayTime_75_25_s')) is not None else np.nan:.3f} s\n"
        f"AUC+ = {numeric(row.get('K_AUC_Fixed_Positive_sensorVs')) if numeric(row.get('K_AUC_Fixed_Positive_sensorVs')) is not None else np.nan:.3f}\n"
        f"|AUC-| = {numeric(row.get('K_AUC_Fixed_NegativeMagnitude_sensorVs')) if numeric(row.get('K_AUC_Fixed_NegativeMagnitude_sensorVs')) is not None else np.nan:.3f}\n"
        f"|AUC-|/AUC+ = {numeric(row.get('AUC_NegativePositive_Ratio_Fixed')) if numeric(row.get('AUC_NegativePositive_Ratio_Fixed')) is not None else np.nan:.3f}\n"
        f"QC = {row.get('QCStatus')}"
    )
    ax.text(0.985, 0.03, text, transform=ax.transAxes, ha="right", va="bottom", fontsize=9,
            bbox={"boxstyle": "round,pad=0.4", "facecolor": "white", "alpha": 0.90})
    handles, labels_list = ax.get_legend_handles_labels()
    unique: dict[str, Any] = {}
    for handle, label in zip(handles, labels_list):
        if label and label not in unique:
            unique[label] = handle
    ax.legend(unique.values(), unique.keys(), fontsize=7, ncol=3, loc="upper right")
    fig.tight_layout()
    path = Path(path)
    ensure_dir(path.parent)
    fig.savefig(path, dpi=config.plot_dpi)
    plt.close(fig)


# %% Processing all folders
def _manual_qc_flags(notebook_region: Mapping[str, Any], series_count: int | None = None) -> list[str]:
    flags: list[str] = []
    if notebook_region.get("OscillationFlag"):
        flags.append("NOTE_OSCILLATION")
    if notebook_region.get("LowOxygenFlag"):
        flags.append("NOTE_LOW_OXYGEN")
    if notebook_region.get("ResponseDecreaseFlag"):
        flags.append("NOTE_RESPONSE_DECREASE")
    if notebook_region.get("InterruptionFlag"):
        flags.append("NOTE_INTERRUPTION")
    if notebook_region.get("SpontaneousBeforeTarget"):
        flags.append("NOTE_SPONTANEOUS_BEFORE_TARGET")
    spontaneous_events = [e for e in notebook_region.get("events", []) if e.get("Type") == "spontaneous"]
    during_current = any(
        e.get("RelationToTarget") == "during_target_line"
        and (e.get("SeriesCount") is None or series_count is None or int(e.get("SeriesCount")) == int(series_count))
        for e in spontaneous_events
    )
    if during_current:
        flags.append("NOTE_SPONTANEOUS_DURING_TARGET")
    if notebook_region.get("SpontaneousBetweenTargets"):
        flags.append("NOTE_SPONTANEOUS_BETWEEN_TARGETS")
    if notebook_region.get("SpontaneousAfterTarget"):
        flags.append("NOTE_SPONTANEOUS_AFTER_TARGET")
    if notebook_region.get("BariumFlag"):
        flags.append("NOTE_BARIUM_TREATMENT")
    return flags


def process_all_traces(config: PipelineConfig, folder_audit: pd.DataFrame, notebook_info_by_folder: Mapping[str, dict[str, Any]]) -> tuple[pd.DataFrame, pd.DataFrame, list[tuple[dict[str, Any], dict[str, Any]]]]:
    output = Path(config.output_dir)
    trace_plot_dir = ensure_dir(output / "plots" / "trace_annotations")
    trace_rows: list[dict[str, Any]] = []
    series_rows: list[dict[str, Any]] = []
    plot_store: list[tuple[dict[str, Any], dict[str, Any]]] = []

    for _, folder_row in folder_audit.iterrows():
        folder = Path(folder_row["Folder"])
        notebook_info = notebook_info_by_folder[str(folder)]
        for region in ("DH", "VH"):
            data_file_text = folder_row[f"{region}_SelectedDat"]
            if not data_file_text:
                continue
            data_file = Path(data_file_text)
            notebook_region = notebook_info.get("Regions", {}).get(region, {})
            barium = bool(folder_row[f"{region}_BariumFlag"] or folder_row["GlobalBariumFlag"])
            inventory, selection_flags = inventory_target_series(data_file, notebook_region, config, barium=barium)
            for item in inventory:
                series_rows.append({
                    "Condition": folder_row["Condition"], "ZT": folder_row["ZT"], "DateISO": folder_row["DateISO"],
                    "DateCode": folder_row["DateCode"], "Region": region, "DataFile": str(data_file),
                    **item, "SelectionFlags": ";".join(selection_flags),
                })
            selected = [item for item in inventory if item.get("Selected")]
            if not selected:
                continue

            patch = PatchMasterFile(data_file)
            try:
                repeat = 0
                for selected_item in selected:
                    group_index, series_index = int(selected_item["GroupIndex"]), int(selected_item["SeriesIndex"])
                    series = patch[group_index][series_index]
                    for sweep_index, sweep in enumerate(series):
                        repeat += 1
                        k_index, lfp_index, channels = select_channels(sweep)
                        traces = list(sweep)
                        k_trace = traces[k_index]
                        k_time, k_values = np.asarray(k_trace.times(), dtype=float), np.asarray(k_trace.values(), dtype=float)
                        features, arrays = analyze_k_trace(k_time, k_values, config)
                        lfp_metrics: dict[str, Any] = {"LFPStimVerified": False, "LFPStimReason": "no_lfp_channel"}
                        lfp_label = ""
                        if lfp_index is not None:
                            lfp_trace = traces[lfp_index]
                            lfp_label = lfp_trace.label()
                            lfp_metrics = detect_stimulus_from_lfp(
                                np.asarray(lfp_trace.times(), dtype=float), np.asarray(lfp_trace.values(), dtype=float), config
                            )

                        current_series_count = int(selected_item["SeriesCount"])
                        manual_flags = _manual_qc_flags(notebook_region, current_series_count)
                        all_flags = sorted(set(
                            [x for x in str(features.get("AutomatedQCFlags", "")).split(";") if x]
                            + manual_flags + selection_flags
                            + ([] if lfp_metrics.get("LFPStimVerified") else ["LFP_STIM_NOT_VERIFIED"])
                        ))
                        severe = any(flag in {"LOW_RAW_SNR", "PRIMARY_THRESHOLD_FAILURE"} for flag in all_flags)
                        kinetics_review_names = {
                            "TAU_FIT_FAILED", "TAU_POOR_FIT", "EBE_FILTER_SENSITIVE",
                            "LFP_STIM_NOT_VERIFIED", "NOTE_OSCILLATION", "NOTE_LOW_OXYGEN",
                            "NOTE_RESPONSE_DECREASE", "NOTE_INTERRUPTION",
                            "NOTE_SPONTANEOUS_DURING_TARGET",
                            "PRESTIM_SPONTANEOUS_AUTOMATED", "POSTRECOVERY_SPONTANEOUS_AUTOMATED",
                        }
                        kinetics_review = any(flag in kinetics_review_names for flag in all_flags)
                        auc_review = "AUC_UNRESOLVED_NEGATIVE_END" in all_flags
                        kinetics_qc_status = "FAIL" if severe else ("REVIEW" if kinetics_review else "PASS")
                        auc_qc_status = "FAIL" if severe else ("REVIEW" if auc_review else "PASS")
                        qc_status = "FAIL" if severe else ("REVIEW" if kinetics_review or auc_review else "PASS")
                        spontaneous_events = [e for e in notebook_region.get("events", []) if e.get("Type") == "spontaneous"]
                        notebook_during_current = any(
                            e.get("RelationToTarget") == "during_target_line"
                            and (e.get("SeriesCount") is None or int(e.get("SeriesCount")) == current_series_count)
                            for e in spontaneous_events
                        )
                        spontaneous_target = bool(
                            notebook_during_current
                            or features.get("PreStimSpontaneousAutomated")
                            or features.get("PostRecoverySpontaneousAutomated")
                        )
                        spontaneous_history = bool(notebook_region.get("SpontaneousFlag") or notebook_info.get("GlobalSpontaneousFlag"))
                        row: dict[str, Any] = {
                            "Condition": folder_row["Condition"], "ZT": int(folder_row["ZT"]),
                            "DateISO": folder_row["DateISO"], "DateCode": folder_row["DateCode"],
                            "AnimalID": f"{folder_row['Condition']}_ZT{int(folder_row['ZT'])}_{folder_row['DateCode']}",
                            "Folder": str(folder), "Region": region, "DataFile": str(data_file),
                            "NotebookFile": notebook_info.get("NotebookFile", ""),
                            "Repeat": repeat, "GroupIndex": group_index, "SeriesIndex": series_index,
                            "SeriesCount": selected_item["SeriesCount"], "SeriesLabel": series.label(),
                            "SweepIndex": sweep_index, "KChannelIndex": k_index,
                            "KChannelLabel": k_trace.label(), "KChannelUnit": k_trace.value_unit(),
                            "LFPChannelIndex": lfp_index, "LFPChannelLabel": lfp_label,
                            "BariumTreatmentFlag": barium,
                            "BariumEvidence": notebook_region.get("BariumEvidence", "") or notebook_info.get("GlobalBariumEvidence", ""),
                            "BariumTargetTiming": (
                                "not_applicable" if not barium else (
                                    "after_treatment" if selected_item["SeriesCount"] in notebook_region.get("TargetSeriesCountsAfterBarium", []) else (
                                        "before_treatment" if selected_item["SeriesCount"] in notebook_region.get("TargetSeriesCountsBeforeBarium", []) else "unresolved"
                                    )
                                )
                            ),
                            "IncludeMainStats": bool(folder_row[f"{region}_IncludeMainStats"]),
                            "NotebookSpontaneousBefore": bool(notebook_region.get("SpontaneousBeforeTarget")),
                            "NotebookSpontaneousDuring": bool(notebook_during_current),
                            "NotebookSpontaneousBetween": bool(notebook_region.get("SpontaneousBetweenTargets")),
                            "NotebookSpontaneousAfter": bool(notebook_region.get("SpontaneousAfterTarget")),
                            "NotebookSpontaneousEvidence": notebook_region.get("SpontaneousEvidence", ""),
                            "TargetTraceSpontaneousFlag": spontaneous_target,
                            "SliceSpontaneousHistoryFlag": spontaneous_history,
                            **lfp_metrics, **features,
                            "ManualQCFlags": ";".join(manual_flags), "AllQCFlags": ";".join(all_flags),
                            "KineticsQCStatus": kinetics_qc_status, "AUCQCStatus": auc_qc_status,
                            "QCStatus": qc_status, "PrimaryUsable": not severe,
                        }
                        row["TraceID"] = safe_filename(
                            f"{row['Condition']}_ZT{row['ZT']}_{row['DateCode']}_{region}_rep{repeat}_g{group_index}_s{series_index}_w{sweep_index}"
                        )
                        trace_rows.append(row)
                        plot_store.append((row, arrays))
                        plot_trace_annotation(row, arrays, trace_plot_dir / f"{row['TraceID']}.png", config)
                        del k_time, k_values, traces
                        gc.collect()
            finally:
                patch.close()
                del patch
                gc.collect()

    trace_df = pd.DataFrame(trace_rows)
    series_df = pd.DataFrame(series_rows)
    result_dir = ensure_dir(output / "tables")
    trace_df.to_csv(result_dir / "trace_features.csv", index=False)
    series_df.to_csv(result_dir / "target_series_inventory.csv", index=False)
    return trace_df, series_df, plot_store


# %% Technical-repeat aggregation and subsets
def aggregate_technical_repeats(trace_df: pd.DataFrame, config: PipelineConfig) -> pd.DataFrame:
    if trace_df.empty:
        return pd.DataFrame()
    group_columns = ["Condition", "ZT", "AnimalID", "DateISO", "DateCode", "Region", "Folder", "DataFile", "BariumTreatmentFlag", "IncludeMainStats"]
    numeric_columns = [column for column in trace_df.columns if pd.api.types.is_numeric_dtype(trace_df[column])]
    excluded_numeric = {
        "ZT", "Repeat", "GroupIndex", "SeriesIndex", "SeriesCount", "SweepIndex",
        "KChannelIndex", "LFPChannelIndex", *group_columns,
    }
    numeric_columns = [
        column for column in numeric_columns
        if column not in excluded_numeric and not pd.api.types.is_bool_dtype(trace_df[column])
    ]
    metadata_columns = [
        "NotebookFile", "BariumEvidence", "BariumTargetTiming",
        "KChannelLabel", "KChannelUnit", "LFPChannelLabel",
    ]
    rows: list[dict[str, Any]] = []
    for keys, group in trace_df.groupby(group_columns, dropna=False, sort=True):
        row = dict(zip(group_columns, keys))
        row["TechnicalRepeatCount"] = int(len(group))
        for column in metadata_columns:
            if column in group:
                values = [str(x) for x in group[column].dropna().unique() if str(x) and str(x).lower() != "nan"]
                row[column] = ";".join(values)
        row["TargetRecordedAfterBarium"] = bool((group.get("BariumTargetTiming", pd.Series(dtype=str)).astype(str) == "after_treatment").any())
        for column in numeric_columns:
            values = pd.to_numeric(group[column], errors="coerce")
            row[column] = float(values.mean()) if values.notna().any() else np.nan

        # Primary slice-level kinetics from mean times, not the mean of ratios.
        mean_rise = numeric(row.get("RiseTime_25_75_s"))
        mean_decay = numeric(row.get("DecayTime_75_25_s"))
        ef, logef, ebe = signed_efficiency(mean_rise, mean_decay)
        row["EF_RiseOverDecay_MeanOfTimes"] = ef
        row["LogEF_MeanOfTimes"] = logef
        row["EBE_MeanOfTimes"] = ebe
        row["EBE_MeanOfRepeatValues"] = float(pd.to_numeric(group["EBE_Bounded"], errors="coerce").mean())
        row["EF_RiseOverDecay"] = ef
        row["LogEF"] = logef
        row["EBE_Bounded"] = ebe

        # Primary integral ratio is ratio of aggregate areas, not mean of two ratios.
        pos = numeric(row.get("K_AUC_Fixed_Positive_sensorVs"))
        neg = numeric(row.get("K_AUC_Fixed_NegativeMagnitude_sensorVs"))
        row["AUC_NegativePositive_Ratio_Fixed_MeanAreas"] = neg / pos if pos is not None and neg is not None and pos > 0 else np.nan
        row["AUC_NegativePositive_Ratio_Fixed_MeanOfRatios"] = float(pd.to_numeric(group["AUC_NegativePositive_Ratio_Fixed"], errors="coerce").mean())
        row["AUC_NegativePositive_Ratio_Fixed"] = row["AUC_NegativePositive_Ratio_Fixed_MeanAreas"]

        for feature, prefix in [
            ("EBE_Bounded", "RepeatEBE"), ("EF_RiseOverDecay", "RepeatEF"),
            ("AUC_NegativePositive_Ratio_Fixed", "RepeatAUCRatio"),
        ]:
            values = pd.to_numeric(group[feature], errors="coerce").dropna().to_numpy()
            row[f"{prefix}_AbsoluteDifference"] = float(abs(values[1] - values[0])) if len(values) == 2 else np.nan

        row["TargetTraceSpontaneousFlag"] = bool(group["TargetTraceSpontaneousFlag"].fillna(False).any())
        row["SliceSpontaneousHistoryFlag"] = bool(group["SliceSpontaneousHistoryFlag"].fillna(False).any())
        row["NotebookSpontaneousBefore"] = bool(group["NotebookSpontaneousBefore"].fillna(False).any())
        row["NotebookSpontaneousDuring"] = bool(group["NotebookSpontaneousDuring"].fillna(False).any())
        row["NotebookSpontaneousBetween"] = bool(group["NotebookSpontaneousBetween"].fillna(False).any())
        row["NotebookSpontaneousAfter"] = bool(group["NotebookSpontaneousAfter"].fillna(False).any())
        row["PreStimSpontaneousAutomated"] = bool(group["PreStimSpontaneousAutomated"].fillna(False).any())
        row["PostRecoverySpontaneousAutomated"] = bool(group["PostRecoverySpontaneousAutomated"].fillna(False).any())
        row["AnySpontaneousFlag"] = bool(row["TargetTraceSpontaneousFlag"] or row["SliceSpontaneousHistoryFlag"])
        flags = sorted({flag for text in group["AllQCFlags"].fillna("") for flag in str(text).split(";") if flag})
        if numeric(row.get("RepeatEBE_AbsoluteDifference")) is not None and row["RepeatEBE_AbsoluteDifference"] > config.repeat_ebe_absolute_review:
            flags.append("REPEAT_EBE_DISCORDANCE")
        row["AllQCFlags"] = ";".join(sorted(set(flags)))
        statuses = set(group["QCStatus"].astype(str))
        kinetic_statuses = set(group.get("KineticsQCStatus", pd.Series("PASS", index=group.index)).astype(str))
        auc_statuses = set(group.get("AUCQCStatus", pd.Series("PASS", index=group.index)).astype(str))
        row["KineticsQCStatus"] = "FAIL" if "FAIL" in kinetic_statuses else ("REVIEW" if "REVIEW" in kinetic_statuses or "REPEAT_EBE_DISCORDANCE" in flags else "PASS")
        row["AUCQCStatus"] = "FAIL" if "FAIL" in auc_statuses else ("REVIEW" if "REVIEW" in auc_statuses else "PASS")
        row["QCStatus"] = "FAIL" if "FAIL" in statuses else ("REVIEW" if "REVIEW" in statuses or "REPEAT_EBE_DISCORDANCE" in flags else "PASS")
        row["PrimaryUsable"] = bool(group["PrimaryUsable"].fillna(False).all())
        rows.append(row)
    animal_df = pd.DataFrame(rows)
    result_dir = ensure_dir(Path(config.output_dir) / "tables")
    animal_df.to_csv(result_dir / "animal_region_features.csv", index=False)
    return animal_df


def analysis_subsets(animal_df: pd.DataFrame) -> dict[str, pd.DataFrame]:
    main = animal_df.loc[animal_df["IncludeMainStats"].fillna(False) & animal_df["PrimaryUsable"].fillna(False)].copy()
    target = main["TargetTraceSpontaneousFlag"].fillna(False)
    history = main["AnySpontaneousFlag"].fillna(False)
    return {
        "All_slices": main,
        "Excluding_target_trace_spontaneous": main.loc[~target].copy(),
        "Excluding_any_spontaneous_history": main.loc[~history].copy(),
    }


# %% Statistics
def bootstrap_ci(values: Sequence[float], statistic: Callable[[np.ndarray], float] = np.mean, iterations: int = 5000, seed: int = 123) -> tuple[float, float]:
    x = np.asarray(values, dtype=float)
    x = x[np.isfinite(x)]
    if len(x) == 0:
        return np.nan, np.nan
    if len(x) == 1:
        value = float(statistic(x))
        return value, value
    rng = np.random.default_rng(seed)
    samples = x[rng.integers(0, len(x), size=(iterations, len(x)))]
    draws = np.mean(samples, axis=1) if statistic is np.mean else np.median(samples, axis=1)
    return tuple(float(v) for v in np.quantile(draws, [0.025, 0.975]))


def variability_table(data: pd.DataFrame, features: Sequence[str], config: PipelineConfig, subset_name: str) -> pd.DataFrame:
    rows: list[dict[str, Any]] = []
    for keys, group in data.groupby(["Condition", "ZT", "Region"], dropna=False, sort=True):
        condition, zt, region = keys
        for feature in features:
            if feature not in group:
                continue
            x = pd.to_numeric(group[feature], errors="coerce").dropna().to_numpy(dtype=float)
            if len(x) == 0:
                continue
            mean_value, sd = float(np.mean(x)), float(np.std(x, ddof=1)) if len(x) > 1 else 0.0
            median = float(np.median(x))
            q1, q3 = np.quantile(x, [0.25, 0.75])
            mad = robust_mad(x)
            mean_ci = bootstrap_ci(x, np.mean, config.bootstrap_iterations, config.random_seed)
            median_ci = bootstrap_ci(x, np.median, config.bootstrap_iterations, config.random_seed + 1)
            rows.append({
                "Subset": subset_name, "Condition": condition, "ZT": zt, "Region": region,
                "Feature": feature, "n": len(x), "Mean": mean_value, "SD": sd,
                "SEM": sd / math.sqrt(len(x)) if len(x) else np.nan,
                "Median": median, "Q1": float(q1), "Q3": float(q3), "IQR": float(q3 - q1),
                "MAD": mad, "Min": float(np.min(x)), "Max": float(np.max(x)),
                "Range": float(np.ptp(x)), "CV_percent": 100 * sd / abs(mean_value) if abs(mean_value) > EPS else np.nan,
                "RobustCV_percent": 100 * mad / abs(median) if abs(median) > EPS else np.nan,
                "MeanCI_Low": mean_ci[0], "MeanCI_High": mean_ci[1],
                "MedianCI_Low": median_ci[0], "MedianCI_High": median_ci[1],
            })
    return pd.DataFrame(rows)


def exact_sign_flip_p(differences: np.ndarray) -> float:
    d = np.asarray(differences, dtype=float)
    d = d[np.isfinite(d)]
    if len(d) == 0:
        return np.nan
    observed = abs(float(np.mean(d)))
    if len(d) <= 18:
        values = []
        for signs in itertools.product([-1.0, 1.0], repeat=len(d)):
            values.append(abs(float(np.mean(d * np.asarray(signs)))))
        return float(np.mean(np.asarray(values) >= observed - 1e-15))
    rng = np.random.default_rng(123)
    signs = rng.choice([-1.0, 1.0], size=(100000, len(d)))
    return float(np.mean(np.abs(np.mean(signs * d, axis=1)) >= observed - 1e-15))


def label_permutation_p(x: np.ndarray, y: np.ndarray, iterations: int, seed: int) -> float:
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    x, y = x[np.isfinite(x)], y[np.isfinite(y)]
    if len(x) == 0 or len(y) == 0:
        return np.nan
    observed = abs(float(np.mean(x) - np.mean(y)))
    combined = np.r_[x, y]
    n_x = len(x)
    total_combinations = math.comb(len(combined), n_x)
    if total_combinations <= 100000:
        values = []
        for indices in itertools.combinations(range(len(combined)), n_x):
            mask = np.zeros(len(combined), dtype=bool)
            mask[list(indices)] = True
            values.append(abs(float(np.mean(combined[mask]) - np.mean(combined[~mask]))))
        return float(np.mean(np.asarray(values) >= observed - 1e-15))
    rng = np.random.default_rng(seed)
    count = 0
    for _ in range(iterations):
        shuffled = rng.permutation(combined)
        statistic = abs(float(np.mean(shuffled[:n_x]) - np.mean(shuffled[n_x:])))
        count += statistic >= observed - 1e-15
    return float((count + 1) / (iterations + 1))


def _paired_region_differences(data: pd.DataFrame, feature: str, condition: str, zt: int) -> np.ndarray:
    subset = data.loc[(data["Condition"] == condition) & (data["ZT"] == zt)]
    pivot = subset.pivot_table(index="AnimalID", columns="Region", values=feature, aggfunc="mean")
    if not {"DH", "VH"}.issubset(pivot.columns):
        return np.array([])
    return (pivot["VH"] - pivot["DH"]).dropna().to_numpy(dtype=float)


def exact_contrast_table(data: pd.DataFrame, features: Sequence[str], config: PipelineConfig, subset_name: str) -> pd.DataFrame:
    rows: list[dict[str, Any]] = []
    conditions = sorted(data["Condition"].dropna().unique())
    zts = sorted(int(x) for x in data["ZT"].dropna().unique())
    regions = sorted(data["Region"].dropna().unique())

    for feature in features:
        if feature not in data:
            continue
        for condition in conditions:
            for zt in zts:
                differences = _paired_region_differences(data, feature, condition, zt)
                if len(differences):
                    ci = bootstrap_ci(differences, np.mean, config.bootstrap_iterations, config.random_seed)
                    rows.append({
                        "Subset": subset_name, "Feature": feature, "ContrastType": "Paired_VH_minus_DH",
                        "Condition": condition, "ZT": zt, "Region": "VH-DH", "n1": len(differences), "n2": len(differences),
                        "Estimate": float(np.mean(differences)), "CI_Low": ci[0], "CI_High": ci[1],
                        "P_exact": exact_sign_flip_p(differences),
                        "InferenceStatus": "exact_inference" if len(differences) >= 2 else "descriptive_only_n_lt_2",
                    })
        for region in regions:
            for zt in zts:
                if len(conditions) < 2:
                    continue
                first, second = conditions[:2]
                x = pd.to_numeric(data.loc[(data["Condition"] == first) & (data["Region"] == region) & (data["ZT"] == zt), feature], errors="coerce").dropna().to_numpy()
                y = pd.to_numeric(data.loc[(data["Condition"] == second) & (data["Region"] == region) & (data["ZT"] == zt), feature], errors="coerce").dropna().to_numpy()
                if len(x) and len(y):
                    difference = float(np.mean(y) - np.mean(x))
                    rng = np.random.default_rng(config.random_seed)
                    draws = []
                    for _ in range(config.bootstrap_iterations):
                        draws.append(float(np.mean(rng.choice(y, len(y), replace=True)) - np.mean(rng.choice(x, len(x), replace=True))))
                    ci = np.quantile(draws, [0.025, 0.975])
                    rows.append({
                        "Subset": subset_name, "Feature": feature, "ContrastType": f"{second}_minus_{first}",
                        "Condition": f"{second}-{first}", "ZT": zt, "Region": region, "n1": len(x), "n2": len(y),
                        "Estimate": difference, "CI_Low": float(ci[0]), "CI_High": float(ci[1]),
                        "P_exact": label_permutation_p(y, x, config.permutation_iterations, config.random_seed),
                        "InferenceStatus": "exact_inference" if len(x) >= 2 and len(y) >= 2 else "descriptive_only_group_n_lt_2",
                    })
        # Independent-animal circadian contrasts within each condition and region.
        if len(zts) >= 2:
            for condition in conditions:
                for region in regions:
                    for zt_a, zt_b in itertools.combinations(zts, 2):
                        x = pd.to_numeric(
                            data.loc[(data["Condition"] == condition) & (data["Region"] == region) & (data["ZT"] == zt_a), feature],
                            errors="coerce",
                        ).dropna().to_numpy()
                        y = pd.to_numeric(
                            data.loc[(data["Condition"] == condition) & (data["Region"] == region) & (data["ZT"] == zt_b), feature],
                            errors="coerce",
                        ).dropna().to_numpy()
                        if len(x) and len(y):
                            rng = np.random.default_rng(config.random_seed)
                            draws = [
                                float(np.mean(rng.choice(y, len(y), replace=True)) - np.mean(rng.choice(x, len(x), replace=True)))
                                for _ in range(config.bootstrap_iterations)
                            ]
                            ci = np.quantile(draws, [0.025, 0.975])
                            rows.append({
                                "Subset": subset_name, "Feature": feature,
                                "ContrastType": f"ZT{zt_b}_minus_ZT{zt_a}",
                                "Condition": condition, "ZT": f"{zt_b}-{zt_a}", "Region": region,
                                "n1": len(x), "n2": len(y),
                                "Estimate": float(np.mean(y) - np.mean(x)),
                                "CI_Low": float(ci[0]), "CI_High": float(ci[1]),
                                "P_exact": label_permutation_p(y, x, config.permutation_iterations, config.random_seed),
                                "InferenceStatus": "exact_inference" if len(x) >= 2 and len(y) >= 2 else "descriptive_only_group_n_lt_2",
                            })

        if len(conditions) >= 2:
            first, second = conditions[:2]
            for zt in zts:
                d_first = _paired_region_differences(data, feature, first, zt)
                d_second = _paired_region_differences(data, feature, second, zt)
                if len(d_first) and len(d_second):
                    interaction = float(np.mean(d_second) - np.mean(d_first))
                    rows.append({
                        "Subset": subset_name, "Feature": feature, "ContrastType": "Condition_x_Region_difference_of_differences",
                        "Condition": f"{second}-{first}", "ZT": zt, "Region": "(VH-DH)",
                        "n1": len(d_first), "n2": len(d_second), "Estimate": interaction,
                        "CI_Low": np.nan, "CI_High": np.nan,
                        "P_exact": label_permutation_p(d_second, d_first, config.permutation_iterations, config.random_seed),
                        "InferenceStatus": "exact_inference" if len(d_first) >= 2 and len(d_second) >= 2 else "descriptive_only_group_n_lt_2",
                    })
    result = pd.DataFrame(rows)
    if not result.empty:
        if multipletests is not None:
            result["P_Holm"] = np.nan
            for _, indices in result.groupby(["Subset", "Feature", "ContrastType"], dropna=False).groups.items():
                p = result.loc[indices, "P_exact"].astype(float).to_numpy()
                valid = np.isfinite(p)
                adjusted = np.full(len(p), np.nan)
                if valid.any():
                    adjusted[valid] = multipletests(p[valid], method="holm")[1]
                result.loc[indices, "P_Holm"] = adjusted
        else:
            result["P_Holm"] = result["P_exact"]
    return result


def model_sensitivity_table(data: pd.DataFrame, features: Sequence[str]) -> pd.DataFrame:
    if smf is None or data.empty:
        return pd.DataFrame()
    rows: list[dict[str, Any]] = []
    for feature in features:
        if feature not in data:
            continue
        model_data = data[[feature, "Condition", "ZT", "Region", "AnimalID"]].dropna().copy()
        if len(model_data) < 8:
            continue
        transform = "identity"
        response = feature
        if feature in {"EF_RiseOverDecay", "TauDecay_s", "K_AUC_Fixed_Positive_per_Peak_s", "AUC_NegativePositive_Ratio_Fixed"}:
            minimum = pd.to_numeric(model_data[feature], errors="coerce").min()
            if minimum > 0:
                model_data["_response"] = np.log(pd.to_numeric(model_data[feature], errors="coerce"))
                response = "_response"
                transform = "log"
            else:
                model_data["_response"] = np.log1p(pd.to_numeric(model_data[feature], errors="coerce"))
                response = "_response"
                transform = "log1p"
        formula = f"{response} ~ C(Condition) * C(Region) * C(ZT)"
        try:
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                model = smf.mixedlm(formula, model_data, groups=model_data["AnimalID"]).fit(
                    reml=False, method="lbfgs", maxiter=2000, disp=False
                )
            warning_text = " | ".join(sorted({str(item.message) for item in caught}))
            for term, estimate in model.params.items():
                if term == "Group Var":
                    continue
                ci = model.conf_int().loc[term]
                rows.append({
                    "Feature": feature, "Model": "MixedLM_random_intercept_animal", "Transform": transform,
                    "Term": term, "Estimate": float(estimate), "SE": float(model.bse[term]),
                    "CI_Low": float(ci[0]), "CI_High": float(ci[1]), "P_value": float(model.pvalues[term]),
                    "N": len(model_data), "Converged": bool(model.converged), "AIC": float(model.aic),
                    "Warnings": warning_text,
                })
        except Exception as exc:
            rows.append({"Feature": feature, "Model": "MixedLM_random_intercept_animal", "Transform": transform, "Term": "MODEL_FAILED", "Estimate": np.nan, "SE": np.nan, "CI_Low": np.nan, "CI_High": np.nan, "P_value": np.nan, "N": len(model_data), "Converged": False, "AIC": np.nan, "Error": str(exc)})
        try:
            model = smf.ols(formula, model_data).fit(cov_type="cluster", cov_kwds={"groups": model_data["AnimalID"]})
            for term, estimate in model.params.items():
                ci = model.conf_int().loc[term]
                rows.append({
                    "Feature": feature, "Model": "OLS_cluster_robust_by_animal", "Transform": transform,
                    "Term": term, "Estimate": float(estimate), "SE": float(model.bse[term]),
                    "CI_Low": float(ci[0]), "CI_High": float(ci[1]), "P_value": float(model.pvalues[term]),
                    "N": len(model_data), "Converged": True, "AIC": float(model.aic),
                })
        except Exception as exc:
            rows.append({"Feature": feature, "Model": "OLS_cluster_robust_by_animal", "Transform": transform, "Term": "MODEL_FAILED", "Error": str(exc), "N": len(model_data)})
    return pd.DataFrame(rows)


def spontaneous_comparison_table(data: pd.DataFrame, features: Sequence[str], config: PipelineConfig) -> pd.DataFrame:
    rows: list[dict[str, Any]] = []
    for flag_name in ["TargetTraceSpontaneousFlag", "AnySpontaneousFlag", "NotebookSpontaneousBefore", "NotebookSpontaneousAfter"]:
        if flag_name not in data:
            continue
        for keys, group in data.groupby(["Condition", "ZT", "Region"], dropna=False):
            for feature in features:
                flagged = pd.to_numeric(group.loc[group[flag_name].fillna(False), feature], errors="coerce").dropna().to_numpy()
                unflagged = pd.to_numeric(group.loc[~group[flag_name].fillna(False), feature], errors="coerce").dropna().to_numpy()
                rows.append({
                    "Flag": flag_name, "Condition": keys[0], "ZT": keys[1], "Region": keys[2], "Feature": feature,
                    "n_flagged": len(flagged), "n_unflagged": len(unflagged),
                    "Mean_flagged": float(np.mean(flagged)) if len(flagged) else np.nan,
                    "Mean_unflagged": float(np.mean(unflagged)) if len(unflagged) else np.nan,
                    "Difference_flagged_minus_unflagged": float(np.mean(flagged) - np.mean(unflagged)) if len(flagged) and len(unflagged) else np.nan,
                    "P_permutation": label_permutation_p(flagged, unflagged, config.permutation_iterations, config.random_seed) if len(flagged) >= 2 and len(unflagged) >= 2 else np.nan,
                    "InferenceStatus": "inferential" if len(flagged) >= 2 and len(unflagged) >= 2 else "descriptive_only_insufficient_group_size",
                })
    return pd.DataFrame(rows)


def run_statistics(animal_df: pd.DataFrame, config: PipelineConfig) -> dict[str, pd.DataFrame]:
    features = [
        "EBE_Bounded", "LogEF", "EF_RiseOverDecay", "RiseTime_25_75_s", "DecayTime_75_25_s",
        "PeakAmplitude_sensorV", "TauDecay_s", "UndershootMagnitude_sensorV",
        "K_AUC_Fixed_Positive_sensorVs", "K_AUC_Fixed_NegativeMagnitude_sensorVs",
        "AUC_NegativePositive_Ratio_Fixed", "K_AUC_Fixed_Positive_per_Peak_s",
    ]
    subsets = analysis_subsets(animal_df)
    variability_parts, contrast_parts = [], []
    for name, subset in subsets.items():
        variability_parts.append(variability_table(subset, features, config, name))
        contrast_parts.append(exact_contrast_table(subset, features, config, name))
    variability = pd.concat(variability_parts, ignore_index=True) if variability_parts else pd.DataFrame()
    contrasts = pd.concat(contrast_parts, ignore_index=True) if contrast_parts else pd.DataFrame()
    main = subsets["All_slices"]
    models = model_sensitivity_table(main, features)
    spontaneous = spontaneous_comparison_table(main, ["EBE_Bounded", "LogEF", "AUC_NegativePositive_Ratio_Fixed"], config)

    # Barium-tagged DH sensitivity branch. These rows are also retained in the main analysis.
    barium_dh = animal_df.loc[
        animal_df["BariumTreatmentFlag"].fillna(False) & (animal_df["Region"] == "DH") & animal_df["PrimaryUsable"].fillna(False)
    ].copy()
    barium_after = barium_dh.loc[barium_dh.get("TargetRecordedAfterBarium", pd.Series(False, index=barium_dh.index)).fillna(False)].copy()
    barium_variability = variability_table(barium_dh, features, config, "Barium_DH_treatment_history") if not barium_dh.empty else pd.DataFrame()
    barium_exact = exact_contrast_table(barium_dh, features, config, "Barium_DH_treatment_history") if not barium_dh.empty else pd.DataFrame()
    barium_after_variability = variability_table(barium_after, features, config, "Barium_DH_target_recorded_after_treatment") if not barium_after.empty else pd.DataFrame()
    barium_models = pd.DataFrame()
    if not barium_dh.empty and smf is not None:
        barium_model_features = [feature for feature in features if feature in barium_dh]
        # Region is fixed DH, so use Condition*ZT only.
        rows: list[dict[str, Any]] = []
        for feature in barium_model_features:
            model_data = barium_dh[[feature, "Condition", "ZT", "AnimalID"]].dropna().copy()
            if len(model_data) < 6:
                continue
            try:
                model = smf.ols(f"{feature} ~ C(Condition) * C(ZT)", model_data).fit(cov_type="HC3")
                for term, estimate in model.params.items():
                    ci = model.conf_int().loc[term]
                    rows.append({"Feature": feature, "Model": "Barium_DH_OLS_HC3", "Term": term, "Estimate": estimate, "SE": model.bse[term], "CI_Low": ci[0], "CI_High": ci[1], "P_value": model.pvalues[term], "N": len(model_data)})
            except Exception as exc:
                rows.append({"Feature": feature, "Model": "Barium_DH_OLS_HC3", "Term": "MODEL_FAILED", "Error": str(exc), "N": len(model_data)})
        barium_models = pd.DataFrame(rows)

    tables = {
        "variability": variability, "exact_contrasts": contrasts, "model_sensitivity": models,
        "spontaneous_comparisons": spontaneous, "barium_DH_features": barium_dh,
        "barium_DH_after_treatment_features": barium_after,
        "barium_DH_variability": barium_variability, "barium_DH_exact_contrasts": barium_exact,
        "barium_DH_after_treatment_variability": barium_after_variability,
        "barium_DH_models": barium_models,
    }
    result_dir = ensure_dir(Path(config.output_dir) / "tables")
    for name, table in tables.items():
        table.to_csv(result_dir / f"{name}.csv", index=False)
    return tables


# %% Summary plots
def _jitter_positions(n: int, center: float, width: float, rng: np.random.Generator) -> np.ndarray:
    return center + rng.uniform(-width, width, size=n)


def plot_primary_summary(animal_df: pd.DataFrame, path: Path, config: PipelineConfig) -> None:
    main = animal_df.loc[animal_df["IncludeMainStats"].fillna(False) & animal_df["PrimaryUsable"].fillna(False)].copy()
    if main.empty:
        return
    conditions = sorted(main["Condition"].dropna().unique())
    zts = sorted(main["ZT"].dropna().unique())
    regions = [region for region in ("DH", "VH") if region in set(main["Region"])]
    fig, axes = plt.subplots(2, 1, figsize=(max(12, 3.4 * len(zts)), 12), sharex=True)
    rng = np.random.default_rng(config.random_seed)
    width = 0.18
    for axis, feature, ylabel, zero in [
        (axes[0], "EBE_Bounded", "EBE = (rise - decay)/(rise + decay)", 0.0),
        (axes[1], "AUC_NegativePositive_Ratio_Fixed", "|negative K integral| / positive K integral", 0.0),
    ]:
        x_positions, labels = [], []
        position = 0
        for condition in conditions:
            for zt in zts:
                center = position
                labels.append(f"{condition}\nZT{int(zt)}")
                x_positions.append(center)
                for r_index, region in enumerate(regions):
                    subset = main.loc[(main["Condition"] == condition) & (main["ZT"] == zt) & (main["Region"] == region)]
                    y = pd.to_numeric(subset[feature], errors="coerce").dropna().to_numpy()
                    x = _jitter_positions(len(y), center + (r_index - 0.5) * 0.34, width * 0.45, rng)
                    axis.scatter(x, y, alpha=0.8, label=region if position == 0 else None)
                    if len(y):
                        mean = np.mean(y)
                        ci = bootstrap_ci(y, np.mean, config.bootstrap_iterations, config.random_seed)
                        axis.errorbar(center + (r_index - 0.5) * 0.34, mean, yerr=[[mean - ci[0]], [ci[1] - mean]], fmt="o", capsize=4, linewidth=1.5)
                # paired lines within each condition/ZT.
                paired = main.loc[(main["Condition"] == condition) & (main["ZT"] == zt)].pivot_table(index="AnimalID", columns="Region", values=feature, aggfunc="mean")
                if {"DH", "VH"}.issubset(paired.columns):
                    for _, pair in paired.dropna().iterrows():
                        axis.plot([center - 0.17, center + 0.17], [pair["DH"], pair["VH"]], linewidth=0.7, alpha=0.35)
                position += 1
        axis.axhline(zero, linestyle="--", linewidth=0.9)
        axis.set_ylabel(ylabel)
        axis.set_xticks(x_positions)
        axis.set_xticklabels(labels)
        axis.legend()
    axes[0].set_title("Primary all-slice analysis: kinetic efficiency and integrated deficit ratio")
    fig.tight_layout()
    ensure_dir(path.parent)
    fig.savefig(path, dpi=config.plot_dpi)
    plt.close(fig)


def plot_threshold_sensitivity(animal_df: pd.DataFrame, path: Path, config: PipelineConfig) -> None:
    main = animal_df.loc[animal_df["IncludeMainStats"].fillna(False) & animal_df["PrimaryUsable"].fillna(False)].copy()
    columns = [
        ("EBE_0star_100", "0*-100%"), ("EBE_10_90", "10-90%"),
        ("EBE_20_80", "20-80%"), ("EBE_Bounded", "25-75%"),
    ]
    rows = []
    for _, row in main.iterrows():
        for column, label in columns:
            rows.append({"Condition": row["Condition"], "ZT": row["ZT"], "Region": row["Region"], "AnimalID": row["AnimalID"], "Threshold": label, "EBE": row.get(column)})
    long = pd.DataFrame(rows).dropna(subset=["EBE"])
    if long.empty:
        return
    fig, ax = plt.subplots(figsize=(13, 7))
    order = [label for _, label in columns]
    x = np.arange(len(order))
    for key, group in long.groupby(["Condition", "Region"]):
        means = [pd.to_numeric(group.loc[group["Threshold"] == label, "EBE"], errors="coerce").mean() for label in order]
        ax.plot(x, means, marker="o", label=f"{key[0]} {key[1]}")
    ax.axhline(0, linestyle="--", linewidth=0.9)
    ax.set_xticks(x)
    ax.set_xticklabels(order)
    ax.set_ylabel("EBE")
    ax.set_title("Threshold sensitivity including noise-aware operational 0%")
    ax.legend(ncol=2)
    fig.tight_layout()
    ensure_dir(path.parent)
    fig.savefig(path, dpi=config.plot_dpi)
    plt.close(fig)


def plot_barium_dh(animal_df: pd.DataFrame, path: Path, config: PipelineConfig) -> None:
    data = animal_df.loc[animal_df["BariumTreatmentFlag"].fillna(False) & (animal_df["Region"] == "DH")].copy()
    if data.empty:
        return
    fig, axes = plt.subplots(1, 2, figsize=(13, 6))
    for axis, feature, title in [
        (axes[0], "EBE_Bounded", "Barium-treated DH: EBE"),
        (axes[1], "AUC_NegativePositive_Ratio_Fixed", "Barium-treated DH: integrated deficit ratio"),
    ]:
        labels, positions = [], []
        position = 0
        for condition in sorted(data["Condition"].unique()):
            for zt in sorted(data["ZT"].unique()):
                subset = data.loc[(data["Condition"] == condition) & (data["ZT"] == zt)]
                values = pd.to_numeric(subset[feature], errors="coerce").dropna().to_numpy()
                axis.scatter(np.full(len(values), position), values)
                if len(values):
                    axis.errorbar(position, np.mean(values), yerr=np.std(values, ddof=1) / math.sqrt(len(values)) if len(values) > 1 else 0, fmt="o", capsize=4)
                labels.append(f"{condition}\nZT{int(zt)}")
                positions.append(position)
                position += 1
        axis.set_xticks(positions)
        axis.set_xticklabels(labels, rotation=30, ha="right")
        axis.set_title(title)
    fig.tight_layout()
    ensure_dir(path.parent)
    fig.savefig(path, dpi=config.plot_dpi)
    plt.close(fig)


def make_contact_sheets(trace_df: pd.DataFrame, config: PipelineConfig, columns: int = 3) -> list[Path]:
    trace_plot_dir = Path(config.output_dir) / "plots" / "trace_annotations"
    output_dir = ensure_dir(Path(config.output_dir) / "plots" / "contact_sheets")
    paths: list[Path] = []
    try:
        from PIL import Image, ImageDraw
    except Exception:
        return paths
    for keys, group in trace_df.groupby(["Condition", "ZT"], dropna=False):
        images = []
        for trace_id in group["TraceID"]:
            path = trace_plot_dir / f"{trace_id}.png"
            if path.exists():
                images.append(Image.open(path).convert("RGB"))
        if not images:
            continue
        target_width = 900
        resized = []
        for image in images:
            height = int(image.height * target_width / image.width)
            resized.append(image.resize((target_width, height)))
        rows = math.ceil(len(resized) / columns)
        cell_height = max(image.height for image in resized)
        sheet = Image.new("RGB", (columns * target_width, rows * cell_height), "white")
        for index, image in enumerate(resized):
            x, y = (index % columns) * target_width, (index // columns) * cell_height
            sheet.paste(image, (x, y))
        path = output_dir / f"{safe_filename(keys[0])}_ZT{int(keys[1])}_all_trace_annotations.png"
        sheet.save(path)
        paths.append(path)
        for image in images:
            image.close()
    return paths


# %% Excel workbook and end-to-end runner
def write_excel_workbook(config: PipelineConfig, folder_audit: pd.DataFrame, file_audit: pd.DataFrame, trace_df: pd.DataFrame, animal_df: pd.DataFrame, statistics: Mapping[str, pd.DataFrame]) -> Path | None:
    if not config.write_excel:
        return None
    path = Path(config.output_dir) / "K_buffering_all_datasets_results.xlsx"
    with pd.ExcelWriter(path, engine="openpyxl") as writer:
        folder_audit.to_excel(writer, sheet_name="Folder_Audit", index=False)
        file_audit.to_excel(writer, sheet_name="File_Audit", index=False)
        trace_df.to_excel(writer, sheet_name="Trace_Features", index=False)
        animal_df.to_excel(writer, sheet_name="Animal_Region", index=False)
        for name, table in statistics.items():
            if isinstance(table, pd.DataFrame):
                table.to_excel(writer, sheet_name=safe_filename(name)[:31], index=False)
        config_df = pd.DataFrame([{"Parameter": key, "Value": json.dumps(value, default=str) if isinstance(value, (dict, list, tuple)) else str(value)} for key, value in asdict(config).items()])
        config_df.to_excel(writer, sheet_name="Configuration", index=False)
    return path


def run_full_pipeline(config: PipelineConfig) -> dict[str, Any]:
    config.normalized()
    output = ensure_dir(config.output_dir)
    folder_audit, file_audit, notebooks = build_preflight_audit(config)
    trace_df, series_df, _ = process_all_traces(config, folder_audit, notebooks)
    animal_df = aggregate_technical_repeats(trace_df, config)
    statistics = run_statistics(animal_df, config)

    summary_dir = ensure_dir(output / "plots" / "summary")
    plot_primary_summary(animal_df, summary_dir / "01_EBE_and_AUC_ratio_all_conditions_ZT.png", config)
    plot_threshold_sensitivity(animal_df, summary_dir / "02_threshold_sensitivity_including_0star.png", config)
    plot_barium_dh(animal_df, summary_dir / "03_barium_DH_separate_analysis.png", config)
    contact_sheets = make_contact_sheets(trace_df, config)
    workbook = write_excel_workbook(config, folder_audit, file_audit, trace_df, animal_df, statistics)

    summary = {
        "PipelineVersion": PIPELINE_VERSION,
        "RootDir": str(config.root_dir), "OutputDir": str(config.output_dir),
        "Folders": int(len(folder_audit)), "Traces": int(len(trace_df)),
        "AnimalRegionUnits": int(len(animal_df)),
        "MainAnalysisUnits": int((animal_df.get("IncludeMainStats", pd.Series(dtype=bool)).fillna(False) & animal_df.get("PrimaryUsable", pd.Series(dtype=bool)).fillna(False)).sum()) if not animal_df.empty else 0,
        "BariumFlaggedUnits": int(animal_df.get("BariumTreatmentFlag", pd.Series(dtype=bool)).fillna(False).sum()) if not animal_df.empty else 0,
        "BariumDHUnits": int((animal_df.get("BariumTreatmentFlag", pd.Series(dtype=bool)).fillna(False) & (animal_df.get("Region", pd.Series(dtype=str)) == "DH")).sum()) if not animal_df.empty else 0,
        "TraceQC": trace_df["QCStatus"].value_counts(dropna=False).to_dict() if not trace_df.empty else {},
        "ContactSheets": [str(path) for path in contact_sheets],
        "Workbook": str(workbook) if workbook else None,
    }
    (output / "run_summary.json").write_text(json.dumps(summary, indent=2, default=str), encoding="utf-8")
    return {
        "folder_audit": folder_audit, "file_audit": file_audit, "trace_features": trace_df,
        "series_inventory": series_df, "animal_region_features": animal_df,
        "statistics": statistics, "summary": summary, "workbook": workbook,
    }


# %% Sanity checks for selection logic
def run_selection_sanity_checks() -> pd.DataFrame:
    """Pure filename tests; no data files are opened."""
    config = PipelineConfig(root_dir=".", strict_preflight=False)
    scenarios = {
        "preferred_redo_over_original_and_bis": [
            Path("slice1_DHC.dat"), Path("slice1_DHC_redo.Dat"), Path("slice1_DHC_bis.dat"),
            Path("slice2_VHC.dat"), Path("slice2_VHC_old.dat"), Path("random.dat"),
        ],
        "fallback_when_only_nonstandard_exists": [
            Path("animal_DHC_bis.Dat"), Path("animal_VHC_extra.dat"), Path("unrelated.dat"),
        ],
    }
    rows: list[dict[str, Any]] = []
    for scenario, fake in scenarios.items():
        for region in ("DH", "VH"):
            selected, records, flags = select_region_dat_file(fake, region, config)
            rows.append({
                "Scenario": scenario, "Region": region,
                "Selected": selected.name if selected else None,
                "Flags": ";".join(flags),
            })
    result = pd.DataFrame(rows)
    lookup = result.set_index(["Scenario", "Region"])
    assert lookup.loc[("preferred_redo_over_original_and_bis", "DH"), "Selected"] == "slice1_DHC_redo.Dat"
    assert lookup.loc[("preferred_redo_over_original_and_bis", "VH"), "Selected"] == "slice2_VHC.dat"
    assert lookup.loc[("fallback_when_only_nonstandard_exists", "DH"), "Selected"] == "animal_DHC_bis.Dat"
    assert lookup.loc[("fallback_when_only_nonstandard_exists", "VH"), "Selected"] == "animal_VHC_extra.dat"
    assert "NONSTANDARD_REGION_DAT_FALLBACK_SELECTED" in lookup.loc[("fallback_when_only_nonstandard_exists", "DH"), "Flags"]
    return result

