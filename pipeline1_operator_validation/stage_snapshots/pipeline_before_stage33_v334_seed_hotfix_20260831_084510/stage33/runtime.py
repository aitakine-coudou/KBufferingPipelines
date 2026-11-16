from __future__ import annotations

from copy import deepcopy
from pathlib import Path
from typing import Any
import inspect
import math

import numpy as np
import pandas as pd

from astrodeg.model import ModelOptions, simulate
from stage3.coordinates import coordinate_value, set_coordinate, gate_family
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
    return {
        "effective_gki": coordinate_value(p, "gki"),
        "effective_Pkgap": coordinate_value(p, "Pkgap"),
        "effective_alpha_s": coordinate_value(p, "alpha_s"),
        "effective_rho_alpha": coordinate_value(p, "rho_alpha"),
        "effective_gate_midpoint": coordinate_value(p, "gate_midpoint_mM"),
        "effective_gate_slope": coordinate_value(p, "gate_midpoint_slope_per_mM"),
    }


def apply_effective_operator(row: dict | pd.Series, point: dict) -> dict:
    out = deepcopy(dict(row))
    # Apply independent effective coordinates with the validated Stage-3 back-transformations.
    if not math.isclose(float(point.get("Pkgap_factor", 1.0)), 1.0):
        out = set_coordinate(out, "Pkgap", max(coordinate_value(out, "Pkgap") * float(point["Pkgap_factor"]), 1e-15))
    if not math.isclose(float(point.get("alpha_s_factor", 1.0)), 1.0):
        out = set_coordinate(out, "alpha_s", max(coordinate_value(out, "alpha_s") * float(point["alpha_s_factor"]), 1e-15))
    if not math.isclose(float(point.get("rho_alpha_factor", 1.0)), 1.0):
        out = set_coordinate(out, "rho_alpha", max(coordinate_value(out, "rho_alpha") * float(point["rho_alpha_factor"]), 1e-15))
    shift = float(point.get("gate_midpoint_shift_mM", 0.0))
    if not math.isclose(shift, 0.0):
        out = set_coordinate(out, "gate_midpoint_mM", coordinate_value(out, "gate_midpoint_mM") + shift)
    slope_factor = float(point.get("gate_slope_factor", 1.0))
    if not math.isclose(slope_factor, 1.0):
        out = set_coordinate(out, "gate_midpoint_slope_per_mM", max(coordinate_value(out, "gate_midpoint_slope_per_mM") * slope_factor, 1e-15))
    gki_factor = float(point.get("gki_factor", 1.0))
    if not math.isclose(gki_factor, 1.0):
        out = set_coordinate(out, "gki", max(coordinate_value(out, "gki") * gki_factor, 0.0))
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
    # Stage 3.3 stimulation scans must explicitly propagate both Kbath and epsilon_eff.
    # Ordinary simulations leave the overrides unset and therefore use the row values.
    kb_override = finite_float(params.get("Kbath_middle_mM", params.get("K_bath_value_middle", np.nan)))
    eps_override = finite_float(params.get("epsilon_effective_stim", np.nan))
    options = ModelOptions(
        use_nominal_kbath=False,
        kbath_middle_override=(kb_override if np.isfinite(kb_override) else None),
        epsilon_stim_override=(eps_override if np.isfinite(eps_override) else None),
    )
    return simulate(
        params, options, experiment=str(experiment), current_na=int(current_na), dt_ms=float(dt_ms)
    )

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
