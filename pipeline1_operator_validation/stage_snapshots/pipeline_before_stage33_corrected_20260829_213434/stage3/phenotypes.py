from __future__ import annotations

from pathlib import Path
from typing import Mapping

import numpy as np
import pandas as pd

from .coordinates import coordinate_value


EXTERNAL_DIRECTION_RULES = {
    "gki": ("high", "low", "Kir conductance is expected to be higher in DH-like and lower in VH-like phenotypes."),
    "Pkgap": ("low", "high", "Gap-junction permeability/coupling is expected to be lower in DH-like and higher in VH-like phenotypes."),
    "Ko_pred_peak_depolarization_mV": ("low", "high", "The VH-like phenotype is expected to show the larger hidden extracellular-K peak."),
    "Ko_pred_rise_slope_mV_per_s": ("low", "high", "The VH-like phenotype is expected to show faster hidden extracellular-K accumulation."),
}


MODEL_HYPOTHESIS_DIRECTION_RULES = {
    "alpha_s": ("low", "high", "Available spatial current-to-concentration capacity is hypothesized to be larger in VH-like sources."),
    "stim_dKs_activation_score": ("low", "high", "Current-weighted spatial ionic recruitment is hypothesized to be stronger in VH-like sources."),
    "stim_gate_end": ("low", "high", "End-of-stimulation recruitment is hypothesized to be more open in VH-like sources."),
    "stim_lag_dKs_vs_Igap_s": ("high", "low", "VH-like sources are hypothesized to recruit ionic redistribution with a shorter delay after electrical coupling."),
    "stim_log10_Q_gap_electrical": ("low", "high", "Integrated gap-junction electrical contribution is hypothesized to be larger in VH-like sources."),
    "stim_log10_Q_Kir": ("high", "low", "Integrated Kir contribution is hypothesized to be larger in DH-like sources."),
    "stim_voltage_coupling_fraction": ("low", "high", "The fraction of electrical support supplied through gap coupling is hypothesized to be larger in VH-like sources."),
    "stim_kir_current_fraction": ("high", "low", "The Kir fraction of the total current budget is hypothesized to be larger in DH-like sources."),
}


def build_phenotype_direction_registry(
    ensemble: pd.DataFrame,
    kiani_threshold_path: Path,
) -> pd.DataFrame:
    """Create an auditable registry for the operator's DH/VH phenotype score.

    The Kiani-inspired entries retain the existing qualitative threshold table.
    Additional recruitment entries are explicitly labelled as model hypotheses and
    use current-specific q33/q67 values from the robust CONTROL ensemble.
    """
    rows: list[dict] = []

    kiani = pd.read_csv(kiani_threshold_path)
    for _, row in kiani.iterrows():
        measure = str(row["measure"])
        if measure not in EXTERNAL_DIRECTION_RULES:
            continue
        dh_direction, vh_direction, rationale = EXTERNAL_DIRECTION_RULES[measure]
        rows.append({
            "current_na": int(row["current_na"]),
            "measure": measure,
            "q33": float(row["q33"]),
            "q67": float(row["q67"]),
            "DH_direction": dh_direction,
            "VH_direction": vh_direction,
            "evidence_tier": "qualitative_kiani_inspired_direction",
            "threshold_source": str(kiani_threshold_path),
            "rationale": rationale,
        })

    control = ensemble[ensemble["experiment"].astype(str).str.upper().eq("CONTROL")].copy()
    for current_na, group in control.groupby("current_na", sort=True):
        for measure, (dh_direction, vh_direction, rationale) in MODEL_HYPOTHESIS_DIRECTION_RULES.items():
            if measure == "alpha_s":
                values = pd.to_numeric(group["alpha_s"], errors="coerce")
            elif measure in group.columns:
                values = pd.to_numeric(group[measure], errors="coerce")
            else:
                continue
            values = values.replace([np.inf, -np.inf], np.nan).dropna()
            if values.empty:
                continue
            rows.append({
                "current_na": int(current_na),
                "measure": measure,
                "q33": float(values.quantile(1.0 / 3.0)),
                "q67": float(values.quantile(2.0 / 3.0)),
                "DH_direction": dh_direction,
                "VH_direction": vh_direction,
                "evidence_tier": "model_internal_recruitment_hypothesis",
                "threshold_source": "robust_CONTROL_stage3_ensemble_current_specific_quantiles",
                "rationale": rationale,
            })

    registry = pd.DataFrame(rows).sort_values(
        ["current_na", "evidence_tier", "measure"]
    ).reset_index(drop=True)
    if registry.duplicated(["current_na", "measure"]).any():
        raise RuntimeError("Phenotype-direction registry contains duplicate current/measure rows.")
    return registry


def load_phenotype_registry(path: Path) -> dict[tuple[int, str], dict]:
    table = pd.read_csv(path)
    required = {
        "current_na", "measure", "q33", "q67", "DH_direction",
        "VH_direction", "evidence_tier",
    }
    missing = required - set(table.columns)
    if missing:
        raise RuntimeError(f"Phenotype registry is missing columns: {sorted(missing)}")
    return {
        (int(row.current_na), str(row.measure)): row.to_dict()
        for _, row in table.iterrows()
    }


def _measure_value(measure: str, transformed: Mapping, metrics: Mapping) -> float:
    if measure == "Pkgap":
        return coordinate_value(transformed, "Pkgap")
    if measure == "alpha_s":
        return coordinate_value(transformed, "alpha_s")
    if measure in transformed:
        try:
            return float(transformed[measure])
        except Exception:
            return np.nan
    try:
        return float(metrics.get(measure, np.nan))
    except Exception:
        return np.nan


def _passes(value: float, q33: float, q67: float, direction: str) -> bool:
    if not np.isfinite(value):
        return False
    if direction == "high":
        return bool(value >= q67)
    if direction == "low":
        return bool(value <= q33)
    raise ValueError(f"Unknown phenotype direction: {direction}")


def phenotype_scores(
    current_na: int,
    transformed: Mapping,
    metrics: Mapping,
    registry: dict[tuple[int, str], dict],
) -> dict:
    checks: dict[str, dict[str, list[bool]]] = {
        "DH": {"external": [], "recruitment": [], "all": []},
        "VH": {"external": [], "recruitment": [], "all": []},
    }
    values: dict[str, float] = {}

    for (current, measure), rule in registry.items():
        if int(current) != int(current_na):
            continue
        value = _measure_value(measure, transformed, metrics)
        values[measure] = value
        if not np.isfinite(value):
            continue
        q33 = float(rule["q33"])
        q67 = float(rule["q67"])
        tier = str(rule["evidence_tier"])
        bucket = "external" if tier.startswith("qualitative_kiani") else "recruitment"
        for region in ("DH", "VH"):
            passed = _passes(value, q33, q67, str(rule[f"{region}_direction"]))
            checks[region][bucket].append(passed)
            checks[region]["all"].append(passed)

    output: dict[str, float | int] = {}
    for region in ("DH", "VH"):
        external = checks[region]["external"]
        recruitment = checks[region]["recruitment"]
        combined = checks[region]["all"]
        output[f"{region}_external_phenotype_fraction"] = float(np.mean(external)) if external else np.nan
        output[f"{region}_recruitment_hypothesis_fraction"] = float(np.mean(recruitment)) if recruitment else np.nan
        output[f"{region}_mechanistic_phenotype_fraction"] = float(np.mean(combined)) if combined else np.nan
        output[f"{region}_n_external_direction_checks"] = len(external)
        output[f"{region}_n_recruitment_hypothesis_checks"] = len(recruitment)
        output[f"{region}_n_total_phenotype_checks"] = len(combined)

    for measure, value in values.items():
        output[f"phenotype_value__{measure}"] = value
    return output
