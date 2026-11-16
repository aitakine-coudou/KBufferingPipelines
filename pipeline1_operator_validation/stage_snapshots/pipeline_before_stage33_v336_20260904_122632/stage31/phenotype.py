from __future__ import annotations

from pathlib import Path
from typing import Mapping
import math

import numpy as np
import pandas as pd

from stage3.coordinates import add_effective_coordinates, coordinate_value
from stage3.phenotypes import load_phenotype_registry


DOMINANCE_MARGIN = 1.20
DOMINANCE_THRESHOLD = math.log10(DOMINANCE_MARGIN)

SPATIAL_READINESS_MEASURES: dict[str, str] = {
    "stim_log10_local_uptake_over_spatial_export": "low",
    "stim_current_log10_kir_over_gap": "low",
    "stim_dKs_activation_score": "high",
    "stim_gate_end": "high",
    "stim_lag_dKs_vs_Igap_s": "low",
    "stim_voltage_coupling_fraction": "high",
    "stim_kir_current_fraction": "low",
    "alpha_s": "high",
    "Pkgap": "high",
    "gki": "low",
}


def mechanistic_mode(row: Mapping, margin: float = DOMINANCE_MARGIN) -> str:
    threshold = math.log10(float(margin))
    try:
        d_flux = float(row.get("stim_log10_local_uptake_over_spatial_export", np.nan))
        d_current = float(row.get("stim_current_log10_kir_over_gap", np.nan))
    except Exception:
        return "UNDEFINED"
    if not np.isfinite(d_flux) or not np.isfinite(d_current):
        return "UNDEFINED"
    if d_flux > threshold and d_current > threshold:
        return "STRICTLY_LOCAL"
    if d_flux < -threshold and d_current < -threshold:
        return "STRICTLY_SPATIAL"
    if d_flux > threshold and d_current < -threshold:
        return "MIXED_LOCAL_FLUX_GAP_ELECTRICAL"
    if d_flux < -threshold and d_current > threshold:
        return "MIXED_SPATIAL_FLUX_KIR_ELECTRICAL"
    return "BALANCED_OR_WEAK"


def _value(measure: str, row: Mapping) -> float:
    if measure in {"Pkgap", "alpha_s"}:
        return float(coordinate_value(row, measure))
    try:
        value = float(row.get(measure, np.nan))
    except Exception:
        return np.nan
    return value if np.isfinite(value) else np.nan


def _passes(value: float, q33: float, q67: float, direction: str) -> bool:
    if not np.isfinite(value):
        return False
    if direction == "high":
        return bool(value >= q67)
    if direction == "low":
        return bool(value <= q33)
    raise ValueError(direction)


def baseline_direction_scores(
    row: Mapping,
    registry: dict[tuple[int, str], dict],
) -> dict:
    current = int(row["current_na"])
    checks = {
        "DH": {"external": [], "recruitment": [], "all": []},
        "VH": {"external": [], "recruitment": [], "all": []},
    }
    output: dict[str, float | int | bool] = {}
    for (registry_current, measure), rule in registry.items():
        if int(registry_current) != current:
            continue
        value = _value(measure, row)
        output[f"baseline_value__{measure}"] = value
        q33 = float(rule["q33"])
        q67 = float(rule["q67"])
        tier = str(rule["evidence_tier"])
        bucket = "external" if tier.startswith("qualitative_kiani") else "recruitment"
        for region in ("DH", "VH"):
            passed = _passes(value, q33, q67, str(rule[f"{region}_direction"]))
            checks[region][bucket].append(passed)
            checks[region]["all"].append(passed)
            output[f"baseline_check__{region}__{measure}"] = passed
    for region in ("DH", "VH"):
        external = checks[region]["external"]
        recruitment = checks[region]["recruitment"]
        all_checks = checks[region]["all"]
        output[f"baseline_{region}_external_fraction"] = float(np.mean(external)) if external else np.nan
        output[f"baseline_{region}_recruitment_fraction"] = float(np.mean(recruitment)) if recruitment else np.nan
        output[f"baseline_{region}_directional_fraction"] = float(np.mean(all_checks)) if all_checks else np.nan
        output[f"baseline_{region}_n_checks"] = int(len(all_checks))
    return output


def _percentile_rank(series: pd.Series) -> pd.Series:
    values = pd.to_numeric(series, errors="coerce")
    return values.rank(method="average", pct=True)


def add_source_phenotype_scores(
    frame: pd.DataFrame,
    phenotype_registry_path: str | Path,
    vh_fraction_threshold: float = 2.0 / 3.0,
    dh_fraction_threshold: float = 2.0 / 3.0,
    spatial_readiness_threshold: float = 0.67,
    vh_proximal_threshold: float = 0.55,
    recruitment_quantile: float = 2.0 / 3.0,
) -> pd.DataFrame:
    if frame.empty:
        return frame.copy()
    out = add_effective_coordinates(frame)
    # Recalculate source-phenotype fields from the current row. Synthesized rows
    # may inherit parent audit columns through ``dict(parent)``; keeping those
    # columns would create duplicate names and, more importantly, would confuse
    # parent phenotype with the phenotype of the newly simulated candidate.
    stale = [
        column
        for column in out.columns
        if column.startswith("baseline_check__")
        or column.startswith("baseline_value__")
        or column.startswith("spatial_component__")
        or column in {
            "baseline_DH_external_fraction",
            "baseline_DH_recruitment_fraction",
            "baseline_DH_directional_fraction",
            "baseline_DH_n_checks",
            "baseline_VH_external_fraction",
            "baseline_VH_recruitment_fraction",
            "baseline_VH_directional_fraction",
            "baseline_VH_n_checks",
            "baseline_mechanistic_mode",
            "baseline_spatial_readiness_score",
            "baseline_local_readiness_score",
            "baseline_region_preference_score",
            "baseline_recruitment_active",
            "baseline_source_phenotype",
            "baseline_expected_region",
        }
    ]
    out = out.drop(columns=stale, errors="ignore")
    registry = load_phenotype_registry(Path(phenotype_registry_path))
    score_rows = [baseline_direction_scores(row.to_dict(), registry) for _, row in out.iterrows()]
    out = pd.concat([out.reset_index(drop=True), pd.DataFrame(score_rows)], axis=1)
    out["baseline_mechanistic_mode"] = [mechanistic_mode(row) for _, row in out.iterrows()]

    spatial_components: list[str] = []
    for current, index in out.groupby("current_na", sort=False).groups.items():
        group = out.loc[index]
        for measure, direction in SPATIAL_READINESS_MEASURES.items():
            if measure not in group.columns:
                continue
            rank = _percentile_rank(group[measure])
            score = rank if direction == "high" else 1.0 - rank
            column = f"spatial_component__{measure}"
            out.loc[index, column] = score.to_numpy(float)
            if column not in spatial_components:
                spatial_components.append(column)

    out["baseline_spatial_readiness_score"] = out[spatial_components].mean(axis=1, skipna=True)
    out["baseline_local_readiness_score"] = 1.0 - out["baseline_spatial_readiness_score"]
    out["baseline_region_preference_score"] = (
        pd.to_numeric(out["baseline_VH_directional_fraction"], errors="coerce")
        - pd.to_numeric(out["baseline_DH_directional_fraction"], errors="coerce")
    )

    # Recruitment activity is judged current-specifically so that an almost-closed
    # low-current ensemble is not silently labelled strongly recruited.
    recruitment_active = pd.Series(False, index=out.index)
    for _, index in out.groupby("current_na", sort=False).groups.items():
        group = out.loc[index]
        gate = pd.to_numeric(group.get("stim_gate_end", np.nan), errors="coerce")
        activation = pd.to_numeric(group.get("stim_dKs_activation_score", np.nan), errors="coerce")
        gate_threshold = float(gate.quantile(recruitment_quantile)) if gate.notna().any() else np.nan
        activation_threshold = float(activation.quantile(recruitment_quantile)) if activation.notna().any() else np.nan
        active = (gate >= gate_threshold) | (activation >= activation_threshold)
        active &= (gate > 1e-6) | (activation > 1e-6)
        recruitment_active.loc[index] = active.fillna(False).to_numpy(bool)
    out["baseline_recruitment_active"] = recruitment_active

    def classify(row: pd.Series) -> str:
        mode = str(row.get("baseline_mechanistic_mode", "UNDEFINED"))
        vh_fraction = float(row.get("baseline_VH_directional_fraction", np.nan))
        dh_fraction = float(row.get("baseline_DH_directional_fraction", np.nan))
        spatial_score = float(row.get("baseline_spatial_readiness_score", np.nan))
        active = bool(row.get("baseline_recruitment_active", False))
        if mode == "STRICTLY_SPATIAL" and active:
            return "VH_LIKE_STRICT_SPATIAL"
        if (
            np.isfinite(vh_fraction)
            and vh_fraction >= vh_fraction_threshold
            and np.isfinite(spatial_score)
            and spatial_score >= spatial_readiness_threshold
            and active
        ):
            return "VH_LIKE_RECRUITED"
        if np.isfinite(spatial_score) and spatial_score >= vh_proximal_threshold and active:
            return "VH_PROXIMAL"
        if (
            np.isfinite(dh_fraction)
            and dh_fraction >= dh_fraction_threshold
            and mode in {"STRICTLY_LOCAL", "MIXED_LOCAL_FLUX_GAP_ELECTRICAL", "BALANCED_OR_WEAK"}
        ):
            return "DH_LIKE"
        return "AMBIGUOUS"

    out["baseline_source_phenotype"] = out.apply(classify, axis=1)
    out["baseline_expected_region"] = np.where(
        out["baseline_source_phenotype"].str.startswith("VH"),
        "VH",
        np.where(out["baseline_source_phenotype"].eq("DH_LIKE"), "DH", "AMBIGUOUS"),
    )
    return out


def regional_specificity(
    dh_accepted: bool,
    vh_accepted: bool,
    dh_distance: float,
    vh_distance: float,
    expected_region: str,
    margin: float = 0.05,
) -> dict:
    expected = str(expected_region).upper()
    if expected not in {"DH", "VH"}:
        return {
            "expected_region_accepted": False,
            "other_region_accepted": False,
            "regional_specificity_class": "undefined_expected_region",
            "expected_region_normalized_distance": np.nan,
            "other_region_normalized_distance": np.nan,
            "expected_region_closer": False,
            "regional_closeness_margin": np.nan,
        }
    expected_acc = bool(dh_accepted if expected == "DH" else vh_accepted)
    other_acc = bool(vh_accepted if expected == "DH" else dh_accepted)
    expected_distance = float(dh_distance if expected == "DH" else vh_distance)
    other_distance = float(vh_distance if expected == "DH" else dh_distance)
    closeness = other_distance - expected_distance if np.isfinite(expected_distance) and np.isfinite(other_distance) else np.nan
    expected_closer = bool(np.isfinite(closeness) and closeness >= float(margin))
    if expected_acc and not other_acc:
        category = "expected_region_specific"
    elif expected_acc and other_acc and expected_closer:
        category = "joint_accepted_expected_region_closer"
    elif expected_acc and other_acc:
        category = "joint_accepted_overlap"
    elif (not expected_acc) and other_acc:
        category = "wrong_region_only"
    else:
        category = "neither"
    return {
        "expected_region_accepted": expected_acc,
        "other_region_accepted": other_acc,
        "regional_specificity_class": category,
        "expected_region_normalized_distance": expected_distance,
        "other_region_normalized_distance": other_distance,
        "expected_region_closer": expected_closer,
        "regional_closeness_margin": closeness,
    }


def post_operator_direction_scores(
    base: Mapping,
    transformed: Mapping,
    base_metrics: Mapping,
    transformed_metrics: Mapping,
    target_condition: str,
) -> dict:
    """Score blocker-direction changes without reassigning regional identity.

    This score is causal/directional: it asks whether the transformed trajectory
    moved in the expected blocker direction relative to its own source. The
    baseline source phenotype remains defined exclusively from the unperturbed row.
    """

    target = str(target_condition).upper()
    checks: list[bool] = []
    output: dict[str, float | bool | int] = {}

    def delta(name: str, before: float, after: float) -> float:
        value = float(after) - float(before) if np.isfinite(before) and np.isfinite(after) else np.nan
        output[f"delta__{name}"] = value
        return value

    base_pkgap = coordinate_value(base, "Pkgap")
    result_pkgap = coordinate_value(transformed, "Pkgap")
    base_alpha = coordinate_value(base, "alpha_s")
    result_alpha = coordinate_value(transformed, "alpha_s")
    checks.append(delta("Pkgap", base_pkgap, result_pkgap) <= 0)
    checks.append(delta("alpha_s", base_alpha, result_alpha) <= 0)

    for name in (
        "stim_log10_Q_gap_electrical",
        "stim_voltage_coupling_fraction",
        "stim_dKs_activation_score",
        "stim_gate_end",
    ):
        before = float(base_metrics.get(name, np.nan))
        after = float(transformed_metrics.get(name, np.nan))
        value = delta(name, before, after)
        if np.isfinite(value):
            checks.append(value <= 0)

    lag_before = float(base_metrics.get("stim_lag_dKs_vs_Igap_s", np.nan))
    lag_after = float(transformed_metrics.get("stim_lag_dKs_vs_Igap_s", np.nan))
    lag_delta = delta("stim_lag_dKs_vs_Igap_s", lag_before, lag_after)
    if np.isfinite(lag_delta):
        checks.append(lag_delta >= 0)

    if target == "BARIUM":
        for name in ("stim_log10_Q_Kir", "stim_kir_current_fraction"):
            before = float(base_metrics.get(name, np.nan))
            after = float(transformed_metrics.get(name, np.nan))
            value = delta(name, before, after)
            if np.isfinite(value):
                checks.append(value <= 0)

    finite_checks = [bool(value) for value in checks]
    output["post_operator_direction_fraction"] = float(np.mean(finite_checks)) if finite_checks else np.nan
    output["post_operator_n_direction_checks"] = int(len(finite_checks))
    return output
