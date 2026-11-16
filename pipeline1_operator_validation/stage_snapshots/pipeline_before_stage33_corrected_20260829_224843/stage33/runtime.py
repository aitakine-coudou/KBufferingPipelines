from __future__ import annotations

from copy import deepcopy
from pathlib import Path
from typing import Any
import inspect
import math

import numpy as np
import pandas as pd

from astrodeg.model import ModelOptions, simulate
from astrodeg.metrics import trajectory_metrics, mahal

from .constants import FEATURE_NAMES, RAW_INTRINSIC_ALIASES, STIM_METRIC_ALIASES


def first_existing(mapping: dict | pd.Series, aliases, default=np.nan):
    for key in aliases:
        if key in mapping:
            value = mapping[key]
            if value is not None:
                return value
    return default


def set_first_existing(mapping: dict, aliases, value, create: str | None = None):
    for key in aliases:
        if key in mapping:
            mapping[key] = value
            return key
    key = create or aliases[0]
    mapping[key] = value
    return key


def finite_float(value, default=np.nan) -> float:
    try:
        value = float(value)
    except Exception:
        return float(default)
    return value if np.isfinite(value) else float(default)


def effective_coordinates(row: dict | pd.Series) -> dict[str, float]:
    p = dict(row)
    gki = finite_float(first_existing(p, RAW_INTRINSIC_ALIASES["gki"]))
    pk = finite_float(first_existing(p, RAW_INTRINSIC_ALIASES["pk"]))
    d = finite_float(first_existing(p, RAW_INTRINSIC_ALIASES["d"]))
    gs = finite_float(first_existing(p, RAW_INTRINSIC_ALIASES["gs"]))
    gt = finite_float(first_existing(p, RAW_INTRINSIC_ALIASES["gt"]))
    zth = finite_float(first_existing(p, RAW_INTRINSIC_ALIASES["zth"]))
    zs = finite_float(first_existing(p, RAW_INTRINSIC_ALIASES["zs"]))
    pkgap = pk * d if np.isfinite(pk) and np.isfinite(d) else np.nan
    rho = gs / gt if np.isfinite(gs) and np.isfinite(gt) and gt != 0 else np.nan
    return {
        "effective_gki": gki,
        "effective_Pkgap": pkgap,
        "effective_alpha_s_proxy": gs,
        "effective_rho_alpha": rho,
        "effective_gate_midpoint": zth,
        "effective_gate_slope": zs,
    }


def apply_effective_operator(row: dict | pd.Series, point: dict) -> dict:
    out = deepcopy(dict(row))
    pk = finite_float(first_existing(out, RAW_INTRINSIC_ALIASES["pk"]))
    gs = finite_float(first_existing(out, RAW_INTRINSIC_ALIASES["gs"]))
    zth = finite_float(first_existing(out, RAW_INTRINSIC_ALIASES["zth"]))
    zs = finite_float(first_existing(out, RAW_INTRINSIC_ALIASES["zs"]))
    gki = finite_float(first_existing(out, RAW_INTRINSIC_ALIASES["gki"]))

    if np.isfinite(pk):
        set_first_existing(out, RAW_INTRINSIC_ALIASES["pk"], pk * float(point.get("Pkgap_factor", 1.0)))
    alpha_factor = float(point.get("alpha_s_factor", 1.0))
    rho_factor = float(point.get("rho_alpha_factor", 1.0))
    if np.isfinite(gs):
        set_first_existing(out, RAW_INTRINSIC_ALIASES["gs"], gs * alpha_factor * rho_factor)
    if np.isfinite(zth):
        set_first_existing(out, RAW_INTRINSIC_ALIASES["zth"], zth + float(point.get("gate_midpoint_shift_mM", 0.0)))
    if np.isfinite(zs):
        set_first_existing(out, RAW_INTRINSIC_ALIASES["zs"], zs * float(point.get("gate_slope_factor", 1.0)))
    if np.isfinite(gki):
        set_first_existing(out, RAW_INTRINSIC_ALIASES["gki"], gki * float(point.get("gki_factor", 1.0)))
    return out


def set_stimulation(row: dict | pd.Series, kbath_middle_mM: float, epsilon_effective: float) -> dict:
    out = deepcopy(dict(row))
    set_first_existing(out, RAW_INTRINSIC_ALIASES["kbath"], float(kbath_middle_mM), create="K_bath_value_middle")
    eps = finite_float(first_existing(out, RAW_INTRINSIC_ALIASES["eps"]))
    if not np.isfinite(eps) or eps <= 0:
        eps = max(float(epsilon_effective), 1e-12)
        set_first_existing(out, RAW_INTRINSIC_ALIASES["eps"], eps, create="eps")
        middle = 1.0
    else:
        middle = max(float(epsilon_effective) / eps, 1e-12)
    set_first_existing(out, RAW_INTRINSIC_ALIASES["eps_middle"], middle, create="eps_middle")
    out["epsilon_effective_stim"] = float(epsilon_effective)
    out["Kbath_middle_mM"] = float(kbath_middle_mM)
    return out


def _call_simulate(params: dict, experiment: str, current_na: int, dt_ms: float):
    options = ModelOptions(use_nominal_kbath=True)
    attempts = [
        lambda: simulate(params, options, experiment=experiment, current_na=int(current_na), dt_ms=float(dt_ms)),
        lambda: simulate(params, options, experiment, int(current_na), float(dt_ms)),
        lambda: simulate(params, options, dt_ms=float(dt_ms)),
        lambda: simulate(params, options),
    ]
    last = None
    for attempt in attempts:
        try:
            return attempt()
        except TypeError as exc:
            last = exc
    raise last or RuntimeError("simulate call failed")


def simulate_metrics(params: dict | pd.Series, experiment: str, current_na: int, dt_ms: float) -> tuple[Any, dict]:
    details = _call_simulate(dict(params), experiment, current_na, dt_ms)
    metrics = trajectory_metrics(details, experiment, int(current_na))
    if isinstance(metrics, pd.Series):
        metrics = metrics.to_dict()
    return details, dict(metrics)


def feature_vector(metrics: dict, feature_names=FEATURE_NAMES) -> np.ndarray:
    values = []
    for name in feature_names:
        values.append(finite_float(metrics.get(f"V_{name}", metrics.get(name, np.nan))))
    return np.asarray(values, dtype=float)


def registry_entry(registry: dict, condition: str, current_na: int, scope: str = "POOLED") -> dict:
    condition = str(condition).upper()
    scope = str(scope).upper()
    candidates = [
        (condition, int(current_na), scope),
        (condition, int(current_na)),
        f"{condition}|{int(current_na)}|{scope}",
        f"{condition}_{int(current_na)}_{scope}",
    ]
    for key in candidates:
        if key in registry:
            return registry[key]
    for key, value in registry.items():
        text = str(key).upper()
        if condition in text and str(int(current_na)) in text and (scope in text or scope == "POOLED"):
            return value
    raise KeyError(f"No uncertainty registry entry for {condition}/{current_na}/{scope}")


def uncertainty_arrays(entry: dict):
    center = entry.get("center", entry.get("target", entry.get("mean")))
    cov = entry.get("cov", entry.get("covariance"))
    threshold = entry.get("acceptance_threshold_primary", entry.get("threshold", entry.get("acceptance_threshold_chi")))
    if center is None or cov is None or threshold is None:
        raise KeyError(f"Incomplete registry entry fields: {sorted(entry)}")
    return np.asarray(center, dtype=float), np.asarray(cov, dtype=float), float(threshold)


def score_metrics(metrics: dict, entry: dict, feature_names=FEATURE_NAMES) -> dict:
    center, cov, threshold = uncertainty_arrays(entry)
    vector = feature_vector(metrics, feature_names)
    distance, n_features = mahal(vector, center, cov)
    normalized = float(distance / threshold) if np.isfinite(distance) and threshold > 0 else np.nan
    physical = bool(metrics.get("physical_sanity_pass", metrics.get("simulation_ok", True)))
    accepted = bool(physical and np.isfinite(normalized) and normalized <= 1.0)
    return {
        "mahalanobis_distance": float(distance) if np.isfinite(distance) else np.nan,
        "distance_threshold": threshold,
        "normalized_distance": normalized,
        "n_features": int(n_features),
        "accepted": accepted,
        "physical_sanity_pass": physical,
    }


def metric(metrics: dict | pd.Series, name: str, default=np.nan) -> float:
    return finite_float(first_existing(dict(metrics), STIM_METRIC_ALIASES[name], default))
