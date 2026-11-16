from __future__ import annotations

from dataclasses import dataclass
from typing import Mapping
import math

import numpy as np
import pandas as pd

from astrodeg.model import F, SIGMA, KO0

EPS = 1e-12


@dataclass(frozen=True)
class CoordinateSpec:
    name: str
    basis: str
    transform: str
    units: str
    independent: bool
    description: str


FULL11 = (
    "gki", "Pkgap", "gs", "gt", "eps", "K_bath_value_middle",
    "gl_a", "Va_s", "Va_l", "zth", "zs",
)

INTRINSIC_RAW7 = ("gki", "d", "pk", "gs", "gt", "zth", "zs")

INTRINSIC_EFFECTIVE6 = (
    "gki", "Pkgap", "alpha_s", "rho_alpha",
    "gate_midpoint_mM", "gate_midpoint_slope_per_mM",
)

EFFECTIVE_CANDIDATE11 = (
    "gki", "Pkgap", "alpha_s", "rho_alpha", "eps",
    "K_bath_value_middle", "gl_a", "Va_s", "Va_l",
    "gate_midpoint_mM", "gate_midpoint_slope_per_mM",
)

EFFECTIVE_DISTANCE_COORDS = (
    "gki", "Pkgap", "alpha_t", "alpha_s", "beta_wa_over_wo",
    "ca", "gl_a", "Va_s", "Va_l", "epsilon_baseline",
    "epsilon_stim", "delta_Kbath_mM", "gate_midpoint_mM",
    "gate_midpoint_slope_per_mM",
)

ROBUST_MECHANISM_COORDS = (
    "stim_log10_Q_Kir", "stim_log10_Q_gap_electrical",
    "stim_current_log10_kir_over_gap", "stim_mean_Va_minus_EK",
    "stim_voltage_coupling_fraction", "stim_kir_current_fraction",
)

KO_DISTANCE_COORDS = (
    "Ko_pred_peak_depolarization_mV", "Ko_pred_decay_tau_s",
    "Ko_pred_undershoot_magnitude_mV", "Ko_pred_final_mV",
)


def _float(row: Mapping, key: str, default: float = np.nan) -> float:
    try:
        value = float(row.get(key, default))
    except Exception:
        return default
    return value if np.isfinite(value) else default


def gate_family(row: Mapping) -> str:
    return str(row.get("switching_function", "sigmoid")).strip().lower()


def gate_midpoint(row: Mapping) -> float:
    family = gate_family(row)
    if family == "hill":
        return _float(row, "K_d", 1.0)
    return _float(row, "zth", 0.2)


def gate_midpoint_slope(row: Mapping) -> float:
    family = gate_family(row)
    if family == "sigmoid":
        return _float(row, "zs", 0.05) / 4.0
    if family == "tanh":
        return _float(row, "zs", 0.05) / 2.0
    if family == "hill":
        kd = max(_float(row, "K_d", 1.0), EPS)
        n = max(_float(row, "hill_coefficient", 2.0), EPS)
        return n / (4.0 * kd)
    return np.nan


def add_effective_coordinates(frame: pd.DataFrame) -> pd.DataFrame:
    out = frame.copy()
    for col in ("gki", "d", "pk", "gs", "gt", "w_a", "wo", "ca", "gl_a", "eps", "eps_middle", "K_bath_value_middle"):
        if col in out:
            out[col] = pd.to_numeric(out[col], errors="coerce")
    out["Pkgap"] = out.get("Pkgap", out["d"] * out["pk"])
    out["alpha_t"] = out.get("alpha_t", out["gt"] * SIGMA / (out["w_a"] * F))
    out["alpha_s"] = out.get("alpha_s", out["gs"] * SIGMA / (out["w_a"] * F))
    out["rho_alpha"] = out["alpha_s"] / out["alpha_t"].replace(0, np.nan)
    out["beta_wa_over_wo"] = out["w_a"] / out["wo"].replace(0, np.nan)
    out["epsilon_baseline"] = out["eps"]
    out["epsilon_stim"] = out["eps"] * out.get("eps_middle", 1.0)
    out["delta_Kbath_mM"] = out["K_bath_value_middle"] - KO0
    out["gate_family"] = out.apply(gate_family, axis=1)
    out["gate_midpoint_mM"] = out.apply(gate_midpoint, axis=1)
    out["gate_midpoint_slope_per_mM"] = out.apply(gate_midpoint_slope, axis=1)
    return out


def coordinate_value(row: Mapping, name: str) -> float:
    if name == "Pkgap":
        return _float(row, "Pkgap", _float(row, "d", 1.0) * _float(row, "pk", np.nan))
    if name == "alpha_t":
        return _float(row, "gt") * SIGMA / (_float(row, "w_a", 2000.0) * F)
    if name == "alpha_s":
        return _float(row, "gs") * SIGMA / (_float(row, "w_a", 2000.0) * F)
    if name == "rho_alpha":
        return coordinate_value(row, "alpha_s") / max(coordinate_value(row, "alpha_t"), EPS)
    if name == "beta_wa_over_wo":
        return _float(row, "w_a", 2000.0) / max(_float(row, "wo", 1500.0), EPS)
    if name == "epsilon_baseline":
        return _float(row, "eps", 1e-3)
    if name == "epsilon_stim":
        return _float(row, "eps", 1e-3) * _float(row, "eps_middle", 1.0)
    if name == "delta_Kbath_mM":
        return _float(row, "K_bath_value_middle", KO0) - KO0
    if name == "gate_midpoint_mM":
        return gate_midpoint(row)
    if name == "gate_midpoint_slope_per_mM":
        return gate_midpoint_slope(row)
    return _float(row, name)


def set_coordinate(row: Mapping, name: str, value: float) -> dict:
    out = dict(row)
    value = float(value)
    if name == "Pkgap":
        out["pk"] = value / max(_float(out, "d", 1.0), EPS)
    elif name == "alpha_t":
        out["gt"] = value * _float(out, "w_a", 2000.0) * F / SIGMA
    elif name == "alpha_s":
        out["gs"] = value * _float(out, "w_a", 2000.0) * F / SIGMA
    elif name == "rho_alpha":
        # Hold the geometric mean of gs and gt fixed, matching the existing ratio operator.
        gs = max(_float(out, "gs", 6.5), EPS)
        gt = max(_float(out, "gt", 6.0), EPS)
        gm = math.sqrt(gs * gt)
        out["gs"] = gm * math.sqrt(max(value, EPS))
        out["gt"] = gm / math.sqrt(max(value, EPS))
    elif name == "beta_wa_over_wo":
        out["wo"] = _float(out, "w_a", 2000.0) / max(value, EPS)
    elif name == "epsilon_baseline":
        out["eps"] = value
    elif name == "epsilon_stim":
        out["eps_middle"] = value / max(_float(out, "eps", 1e-3), EPS)
    elif name == "delta_Kbath_mM":
        out["K_bath_value_middle"] = KO0 + value
    elif name == "gate_midpoint_mM":
        family = gate_family(out)
        if family == "hill":
            out["K_d"] = max(value, EPS)
        else:
            out["zth"] = value
    elif name == "gate_midpoint_slope_per_mM":
        family = gate_family(out)
        if family == "sigmoid":
            out["zs"] = max(4.0 * value, EPS)
        elif family == "tanh":
            out["zs"] = max(2.0 * value, EPS)
        elif family == "hill":
            out["hill_coefficient"] = max(4.0 * max(_float(out, "K_d", 1.0), EPS) * value, EPS)
        else:
            raise ValueError(f"Unsupported gate family: {family}")
    else:
        out[name] = value
    return out


def coordinate_transform(name: str) -> str:
    if name in {"Va_s", "Va_l", "K_bath_value_middle", "gate_midpoint_mM"}:
        return "linear_robust_scale"
    return "log_positive"


def perturb_coordinate(row: Mapping, name: str, direction: int, relative_step: float, linear_scale: float) -> tuple[dict, float, float]:
    base = coordinate_value(row, name)
    transform = coordinate_transform(name)
    if not np.isfinite(base):
        raise ValueError(f"Non-finite coordinate {name}: {base}")
    if transform == "log_positive":
        if base <= 0:
            raise ValueError(f"Coordinate {name} must be positive for log perturbation: {base}")
        value = base * math.exp(float(direction) * relative_step)
        denominator = 2.0 * relative_step
    else:
        scale = linear_scale if np.isfinite(linear_scale) and linear_scale > EPS else max(abs(base), 1.0)
        value = base + float(direction) * relative_step * scale
        denominator = 2.0 * relative_step
    return set_coordinate(row, name, value), value, denominator


def coordinate_registry() -> pd.DataFrame:
    rows = []
    bases = {
        "full11": FULL11,
        "intrinsic_raw7": INTRINSIC_RAW7,
        "intrinsic_effective6": INTRINSIC_EFFECTIVE6,
        "effective_candidate11": EFFECTIVE_CANDIDATE11,
        "effective_parameter_distance": EFFECTIVE_DISTANCE_COORDS,
    }
    descriptions = {
        "Pkgap": "Effective gap-junction permeability d*pk.",
        "alpha_t": "Transmembrane current-to-concentration conversion gt*Sigma/(wa*F).",
        "alpha_s": "Spatial current-to-concentration conversion gs*Sigma/(wa*F).",
        "rho_alpha": "Relative spatial-to-transmembrane conversion alpha_s/alpha_t = gs/gt.",
        "gate_midpoint_mM": "Function-family-aware recruitment midpoint (zth or K_d).",
        "gate_midpoint_slope_per_mM": "Recruitment-gate derivative at half activation.",
        "epsilon_stim": "Effective stimulation exchange eps*eps_middle.",
        "delta_Kbath_mM": "Kbath_middle - Ko0.",
    }
    for basis, names in bases.items():
        for name in names:
            rows.append({
                "basis": basis,
                "coordinate": name,
                "transform": coordinate_transform(name),
                "independent_in_basis": True,
                "description": descriptions.get(name, "Raw or directly model-used coordinate."),
            })
    return pd.DataFrame(rows).drop_duplicates(["basis", "coordinate"])
