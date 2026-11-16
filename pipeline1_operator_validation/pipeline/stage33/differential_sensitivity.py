from __future__ import annotations

"""Stage 3.3.6 differential-sensitivity and whole-profile audit.

This module is deliberately additive.  It does not redefine Stage-2/3/3.1/3.2
products, source eligibility, or the existing Stage-3.3.5 convergence run.  It
re-scores saved prediction tables and performs two small, explicitly approved
simulation audits:

1. the exact preferred Stage-3.2 MFA point and a one-dimensional sensitivity ray;
2. an exact-zero/near-zero Kir sweep for leading BARIUM families.
"""

from dataclasses import dataclass
from pathlib import Path
from typing import Any, Iterable
import hashlib
import json
import math
import pickle
import re

import numpy as np
import pandas as pd
from sklearn.covariance import LedoitWolf

from .classifier import _loglike
from .config import Stage33Config
from .io import atomic_to_csv, atomic_write_json, find_file, read_csv
from .loaders import load_stage2_registry
from .operators import (
    FAMILIES,
    MFA_FAMILIES,
    BARIUM_FAMILIES,
    OperatorFamily,
    _bounds,
    _post_operator_direction,
    operator_point_distance,
)
from .runtime import (
    apply_effective_operator,
    feature_vector,
    registry_entry,
    set_stimulation,
    simulate_metrics,
    uncertainty_arrays,
)


DS_VERSION = "3.3.6-differential-sensitivity-profile-audit"
COORDINATES = [
    "Pkgap_factor",
    "alpha_s_factor",
    "rho_alpha_factor",
    "gate_midpoint_shift_mM",
    "gate_slope_factor",
    "gki_factor",
]
DEFAULT_OLD_MFA = {
    "operator_family": "rhoAlpha_x_Pkgap_x_kappa",
    "Pkgap_factor": 0.1126,
    "alpha_s_factor": 1.0,
    "rho_alpha_factor": 0.3007,
    "gate_midpoint_shift_mM": 0.0,
    "gate_slope_factor": 0.2920,
    "gki_factor": 1.0,
}
DEFAULT_MFA_LAMBDAS = tuple(float(x) for x in np.linspace(0.0, 1.0, 21))
DEFAULT_GKI_GRID = (0.0, 1e-6, 1e-5, 1e-4, 1e-3, 3.162277660168379e-3, 1e-2)


@dataclass(frozen=True)
class CheckpointInfo:
    path: Path
    operator_family: str
    target_condition: str
    scramble: int
    n_rows: int | None = None


def _sha256_file(path: Path, chunk_size: int = 1024 * 1024) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while True:
            block = handle.read(chunk_size)
            if not block:
                break
            digest.update(block)
    return digest.hexdigest()


def _targeted_design_signature(cfg: Stage33Config, stage: str, design: dict[str, Any]) -> str:
    """Hash code version, config, frozen sources/profiles and a targeted design."""
    paths = cfg.ensure_dirs()
    source_files = [
        paths["tables"] / "stage33_realized_core_source_manifest.csv",
        paths["tables"] / "stage33_frozen_source_current_profiles.csv",
    ]
    payload = {
        "version": DS_VERSION,
        "stage": stage,
        "config_digest": cfg.digest(),
        "design": design,
        "source_files": {str(path): _sha256_file(path) for path in source_files if path.exists()},
    }
    return hashlib.sha256(json.dumps(payload, sort_keys=True, default=str).encode()).hexdigest()


def _targeted_checkpoint_root(cfg: Stage33Config, stage: str, design: dict[str, Any]) -> tuple[Path, str]:
    signature = _targeted_design_signature(cfg, stage, design)
    root = cfg.ensure_dirs()["checkpoints"] / "differential_sensitivity_v336" / f"{stage}_{signature[:16]}"
    root.mkdir(parents=True, exist_ok=True)
    return root, signature




def _attach_design_columns(
    frame: pd.DataFrame,
    design: pd.DataFrame,
    columns: Iterable[str],
) -> pd.DataFrame:
    """Attach point-level design metadata without creating ``_x``/``_y`` duplicates.

    Aggregation functions deliberately propagate recognised design columns.  Targeted
    stages may therefore receive frames that already contain some or all metadata.
    This helper fills only missing values from the one-row-per-point design table.
    """
    out = frame.copy()
    if out.empty or design.empty:
        return out
    if "operator_point_id" not in out or "operator_point_id" not in design:
        raise RuntimeError("Design metadata attachment requires operator_point_id")
    requested = [str(c) for c in columns]
    available = [c for c in requested if c in design.columns]
    if not available:
        return out
    reference = (
        design[["operator_point_id", *available]]
        .drop_duplicates("operator_point_id", keep="last")
        .set_index("operator_point_id")
    )
    point_ids = out["operator_point_id"].astype(str)
    reference.index = reference.index.astype(str)
    for column in available:
        mapped = point_ids.map(reference[column])
        if column not in out.columns:
            out[column] = mapped.to_numpy()
        else:
            out[column] = out[column].where(out[column].notna(), mapped.to_numpy())
    return out

def _normalize_condition(value: Any) -> str:
    text = str(value).strip().upper().replace("MFA+BA", "BARIUM").replace("MFA_BA", "BARIUM")
    return text


def _bool_series(frame: pd.DataFrame, column: str, default: bool = True) -> pd.Series:
    if column not in frame:
        return pd.Series(default, index=frame.index, dtype=bool)
    series = frame[column]
    if series.dtype == bool:
        return series.fillna(default)
    return series.astype(str).str.strip().str.lower().isin(["true", "1", "1.0", "yes"])


def _threshold(entry: dict, kind: str, *, allow_cv_fallback: bool = False) -> float:
    aliases = {
        "primary": ("acceptance_threshold_primary", "acceptance_threshold_chi", "threshold"),
        "chi": ("acceptance_threshold_chi", "acceptance_threshold_primary", "threshold"),
        "cv": (
            "acceptance_threshold_cv",
            "acceptance_threshold_loo_cv",
            "loo_cv_acceptance_threshold",
            "predictive_acceptance_threshold",
        ),
    }[kind]
    for key in aliases:
        if key in entry:
            try:
                value = float(entry[key])
            except Exception:
                continue
            if np.isfinite(value) and value > 0:
                return value
    if kind == "cv" and allow_cv_fallback:
        return _threshold(entry, "primary")
    raise KeyError(f"No usable {kind} threshold in registry entry: {sorted(entry)}")


def _feature_columns(frame: pd.DataFrame, feature_names: list[str]) -> list[str]:
    columns = []
    missing = []
    for feature in feature_names:
        candidates = [f"V_{feature}", feature]
        selected = next((c for c in candidates if c in frame.columns), None)
        if selected is None:
            missing.append(feature)
        else:
            columns.append(selected)
    if missing:
        raise RuntimeError(f"Prediction table lacks required kinetic features: {missing}")
    return columns


def _matrix_score(x: np.ndarray, entry: dict) -> tuple[np.ndarray, np.ndarray]:
    center, cov, _ = uncertainty_arrays(entry)
    center = np.asarray(center, dtype=float)
    cov = np.asarray(cov, dtype=float)
    median = np.asarray(entry.get("median_imputation", center), dtype=float)
    median = np.where(np.isfinite(median), median, center)
    x = np.asarray(x, dtype=float)
    x = np.where(np.isfinite(x), x, median[None, :])
    inv = np.linalg.pinv(cov, rcond=1e-10)
    delta = x - center[None, :]
    d2 = np.einsum("ni,ij,nj->n", delta, inv, delta)
    d2 = np.maximum(d2, 0.0)
    sign, logdet = np.linalg.slogdet(cov)
    if sign <= 0 or not np.isfinite(logdet):
        jitter = max(float(np.nanmedian(np.diag(cov))), 1.0) * 1e-9
        sign, logdet = np.linalg.slogdet(cov + np.eye(cov.shape[0]) * jitter)
    ll = -0.5 * (d2 + float(logdet) + cov.shape[0] * math.log(2.0 * math.pi))
    return np.sqrt(d2), ll


def acceptance_radius_table(cfg: Stage33Config) -> pd.DataFrame:
    registry = load_stage2_registry(cfg)
    rows: list[dict[str, Any]] = []
    for condition in ["CONTROL", "MFA", "BARIUM"]:
        scopes = ["POOLED"] if condition == "CONTROL" else ["DH", "VH"]
        for current in cfg.currents_na:
            for scope in scopes:
                try:
                    entry = registry_entry(registry, condition, int(current), scope)
                except KeyError:
                    continue
                rows.append({
                    "condition": condition,
                    "current_na": int(current),
                    "scope": scope,
                    "n_cells": int(entry.get("n_cells", 0) or 0),
                    "acceptance_threshold_primary": _threshold(entry, "primary"),
                    "acceptance_threshold_chi": _threshold(entry, "chi"),
                    "acceptance_threshold_cv": _threshold(entry, "cv"),
                    "cv_to_primary_ratio": _threshold(entry, "cv") / _threshold(entry, "primary"),
                })
    out = pd.DataFrame(rows)
    if out.empty:
        raise RuntimeError("No uncertainty-radius entries could be read")
    out["inverse_cv_radius_squared"] = 1.0 / np.square(out["acceptance_threshold_cv"].clip(lower=1e-12))
    out["profile_reliability_weight"] = np.nan
    for (condition, scope), idx in out.groupby(["condition", "scope"]).groups.items():
        values = out.loc[idx, "inverse_cv_radius_squared"].to_numpy(dtype=float)
        denom = float(values.sum())
        out.loc[idx, "profile_reliability_weight"] = values / denom if denom > 0 else 1.0 / len(values)
    return out.sort_values(["condition", "scope", "current_na"]).reset_index(drop=True)


def _profile_weight_lookup(radius: pd.DataFrame) -> dict[tuple[str, int, str], float]:
    return {
        (_normalize_condition(r.condition), int(r.current_na), str(r.scope).upper()): float(r.profile_reliability_weight)
        for r in radius.itertuples(index=False)
    }



def rescore_prediction_frame(
    frame: pd.DataFrame,
    registry: dict,
    radius: pd.DataFrame,
    feature_names: list[str],
) -> pd.DataFrame:
    """Re-score saved predictions under strict and predictive uncertainty layers.

    The fixed seven-dimensional chi-square radius remains the strict benchmark.
    The empirical leave-one-cell-out radius is a separate predictive-compatibility
    diagnostic.  Failed or physically invalid simulations never contribute a
    finite regional likelihood margin.
    """
    if frame.empty:
        return frame.copy()
    out = frame.copy().reset_index(drop=True)
    for required in ["target_condition", "target_current_na", "expected_phenotype"]:
        if required not in out:
            raise RuntimeError(f"Prediction table lacks required field {required}")
    out["target_condition"] = out["target_condition"].map(_normalize_condition)
    out["target_current_na"] = pd.to_numeric(out["target_current_na"], errors="raise").astype(int)
    out["expected_phenotype"] = out["expected_phenotype"].astype(str).str.upper()
    columns = _feature_columns(out, feature_names)
    n = len(out)
    numeric_fields = [
        "strict_expected_distance", "strict_other_distance",
        "strict_expected_normalized_distance", "strict_other_normalized_distance",
        "predictive_expected_normalized_distance", "predictive_other_normalized_distance",
        "expected_registry_loglike", "other_registry_loglike", "registry_loglike_margin",
        "primary_expected_radius", "primary_other_radius", "cv_expected_radius", "cv_other_radius",
        "profile_reliability_weight",
    ]
    values = {name: np.full(n, np.nan, dtype=float) for name in numeric_fields}
    booleans = {name: np.zeros(n, dtype=bool) for name in [
        "strict_expected_accepted", "strict_other_accepted", "strict_expected_specific",
        "strict_wrong_region_only", "strict_joint_accepted",
        "predictive_expected_accepted", "predictive_other_accepted", "predictive_expected_specific",
        "predictive_wrong_region_only", "predictive_joint_accepted",
    ]}
    physical = _bool_series(out, "simulation_ok", True) & _bool_series(out, "physical_sanity_pass", True)
    weight_lookup = _profile_weight_lookup(radius)
    groups = out.groupby(["target_condition", "target_current_na", "expected_phenotype"], sort=False).groups
    for (condition, current, expected), idx in groups.items():
        pos = np.asarray(list(idx), dtype=int)
        other = "VH" if expected == "DH" else "DH"
        expected_entry = registry_entry(registry, condition, int(current), expected)
        other_entry = registry_entry(registry, condition, int(current), other)
        x = out.loc[pos, columns].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)
        d_expected, ll_expected = _matrix_score(x, expected_entry)
        d_other, ll_other = _matrix_score(x, other_entry)
        r_ep = _threshold(expected_entry, "primary")
        r_op = _threshold(other_entry, "primary")
        r_ecv = _threshold(expected_entry, "cv")
        r_ocv = _threshold(other_entry, "cv")
        phys = physical.loc[pos].to_numpy(dtype=bool)
        strict_e = phys & np.isfinite(d_expected) & (d_expected <= r_ep)
        strict_o = phys & np.isfinite(d_other) & (d_other <= r_op)
        pred_e = phys & np.isfinite(d_expected) & (d_expected <= r_ecv)
        pred_o = phys & np.isfinite(d_other) & (d_other <= r_ocv)

        # Invalid trajectories are explicit failures, not imputed evidence.
        d_expected = np.where(phys, d_expected, np.nan)
        d_other = np.where(phys, d_other, np.nan)
        ll_expected = np.where(phys, ll_expected, np.nan)
        ll_other = np.where(phys, ll_other, np.nan)
        assign = {
            "strict_expected_distance": d_expected,
            "strict_other_distance": d_other,
            "strict_expected_normalized_distance": d_expected / r_ep,
            "strict_other_normalized_distance": d_other / r_op,
            "predictive_expected_normalized_distance": d_expected / r_ecv,
            "predictive_other_normalized_distance": d_other / r_ocv,
            "expected_registry_loglike": ll_expected,
            "other_registry_loglike": ll_other,
            "registry_loglike_margin": ll_expected - ll_other,
            "primary_expected_radius": np.full(len(pos), r_ep),
            "primary_other_radius": np.full(len(pos), r_op),
            "cv_expected_radius": np.full(len(pos), r_ecv),
            "cv_other_radius": np.full(len(pos), r_ocv),
            "profile_reliability_weight": np.full(
                len(pos), weight_lookup[(condition, int(current), expected)]
            ),
        }
        for field, arr in assign.items():
            values[field][pos] = arr
        bool_assign = {
            "strict_expected_accepted": strict_e,
            "strict_other_accepted": strict_o,
            "strict_expected_specific": strict_e & ~strict_o,
            "strict_wrong_region_only": strict_o & ~strict_e,
            "strict_joint_accepted": strict_e & strict_o,
            "predictive_expected_accepted": pred_e,
            "predictive_other_accepted": pred_o,
            "predictive_expected_specific": pred_e & ~pred_o,
            "predictive_wrong_region_only": pred_o & ~pred_e,
            "predictive_joint_accepted": pred_e & pred_o,
        }
        for field, arr in bool_assign.items():
            booleans[field][pos] = arr
    for field, arr in values.items():
        out[field] = arr
    for field, arr in booleans.items():
        out[field] = arr
    out["valid_for_profile_score"] = physical.to_numpy(dtype=bool)
    out["physical_for_rescore"] = physical.to_numpy(dtype=bool)  # backward-readable alias
    return out

def _tier(count: int, n: int) -> str:
    if n <= 0:
        return "NO_CURRENTS"
    if count == n:
        return f"{n}_OF_{n}"
    if count >= max(1, n - 2):
        return f"{count}_OF_{n}_BROAD"
    if count > 0:
        return f"{count}_OF_{n}_PARTIAL"
    return f"0_OF_{n}"



def aggregate_source_profiles(rescored: pd.DataFrame, expected_n_currents: int = 6) -> pd.DataFrame:
    """Collapse six current-wise predictions to one source/profile record.

    No 42-dimensional covariance is fitted.  The profile score is a transparent
    composite of the six current-specific regional discriminant margins.
    """
    keys = [
        "operator_family", "operator_point_id", "target_condition", "scramble",
        "source_configuration_id", "expected_phenotype",
    ]
    optional = ["parent_configuration_id", "source_origin", "operator_point_type"]
    keys += [c for c in optional if c in rescored]
    rows: list[dict[str, Any]] = []
    for key_values, group in rescored.groupby(keys, dropna=False, sort=False):
        record = dict(zip(keys, key_values if isinstance(key_values, tuple) else (key_values,)))
        group = group.sort_values("target_current_na").drop_duplicates("target_current_na", keep="first")
        n = int(group.target_current_na.nunique())
        valid = _bool_series(group, "valid_for_profile_score", False).to_numpy(dtype=bool)
        success_count = int(valid.sum())
        complete = bool(n == int(expected_n_currents) and success_count == int(expected_n_currents))
        weights = pd.to_numeric(group["profile_reliability_weight"], errors="coerce").to_numpy(dtype=float)
        weights = np.where(np.isfinite(weights) & valid, weights, 0.0)
        weights = weights / weights.sum() if weights.sum() > 0 else np.full(len(group), np.nan)
        margin = pd.to_numeric(group["registry_loglike_margin"], errors="coerce").to_numpy(dtype=float)
        expected_ll = pd.to_numeric(group["expected_registry_loglike"], errors="coerce").to_numpy(dtype=float)
        other_ll = pd.to_numeric(group["other_registry_loglike"], errors="coerce").to_numpy(dtype=float)
        strict_count = int(group["strict_expected_accepted"].sum())
        predictive_count = int(group["predictive_expected_accepted"].sum())
        equal_margin = float(np.mean(margin)) if complete and np.isfinite(margin).all() else np.nan
        reliability_margin = float(np.sum(weights * margin)) if complete and np.isfinite(weights).all() and np.isfinite(margin).all() else np.nan
        record.update({
            "n_currents": n,
            "simulation_success_count": success_count,
            "simulation_failure_count": int(n - success_count),
            "profile_complete_expected_currents": complete,
            "profile_complete_six_currents": bool(expected_n_currents == 6 and complete),
            "strict_expected_pass_count": strict_count,
            "predictive_expected_pass_count": predictive_count,
            "strict_expected_specific_count": int(group["strict_expected_specific"].sum()),
            "predictive_expected_specific_count": int(group["predictive_expected_specific"].sum()),
            "strict_wrong_region_only_count": int(group["strict_wrong_region_only"].sum()),
            "predictive_wrong_region_only_count": int(group["predictive_wrong_region_only"].sum()),
            "strict_joint_count": int(group["strict_joint_accepted"].sum()),
            "predictive_joint_count": int(group["predictive_joint_accepted"].sum()),
            "equal_current_profile_margin": equal_margin,
            "reliability_weighted_profile_margin": reliability_margin,
            "information_weighted_profile_margin": reliability_margin,  # legacy-readable alias
            "equal_current_expected_loglike": float(np.mean(expected_ll)) if complete and np.isfinite(expected_ll).all() else np.nan,
            "equal_current_other_loglike": float(np.mean(other_ll)) if complete and np.isfinite(other_ll).all() else np.nan,
            "strict_profile_tier": _tier(strict_count, n),
            "predictive_profile_tier": _tier(predictive_count, n),
            "equal_profile_expected_closer": bool(complete and np.isfinite(equal_margin) and equal_margin > 0),
            "reliability_profile_expected_closer": bool(complete and np.isfinite(reliability_margin) and reliability_margin > 0),
            "information_profile_expected_closer": bool(complete and np.isfinite(reliability_margin) and reliability_margin > 0),
            "median_strict_expected_normalized_distance": float(pd.to_numeric(group["strict_expected_normalized_distance"], errors="coerce").median()),
            "median_predictive_expected_normalized_distance": float(pd.to_numeric(group["predictive_expected_normalized_distance"], errors="coerce").median()),
        })
        for current, cg in group.groupby("target_current_na"):
            row = cg.iloc[0]
            prefix = f"c{int(current)}"
            record[f"{prefix}_strict_expected"] = bool(row.strict_expected_accepted)
            record[f"{prefix}_predictive_expected"] = bool(row.predictive_expected_accepted)
            record[f"{prefix}_margin"] = float(row.registry_loglike_margin) if pd.notna(row.registry_loglike_margin) else np.nan
        for coordinate in COORDINATES:
            if coordinate in group:
                record[coordinate] = group[coordinate].iloc[0]
        if "sensitivity_lambda" in group:
            record["sensitivity_lambda"] = group["sensitivity_lambda"].iloc[0]
        if "gki_sweep_value" in group:
            record["gki_sweep_value"] = group["gki_sweep_value"].iloc[0]
        rows.append(record)
    return pd.DataFrame(rows)

def aggregate_current_phenotype(rescored: pd.DataFrame) -> pd.DataFrame:
    keys = ["operator_family", "operator_point_id", "target_condition", "scramble", "expected_phenotype", "target_current_na"]
    rows = []
    for key_values, group in rescored.groupby(keys, sort=False):
        record = dict(zip(keys, key_values))
        record.update({
            "n_sources": int(group.source_configuration_id.nunique()),
            "strict_expected_pass_fraction": float(group.strict_expected_accepted.mean()),
            "predictive_expected_pass_fraction": float(group.predictive_expected_accepted.mean()),
            "strict_expected_specific_fraction": float(group.strict_expected_specific.mean()),
            "predictive_expected_specific_fraction": float(group.predictive_expected_specific.mean()),
            "strict_wrong_region_only_fraction": float(group.strict_wrong_region_only.mean()),
            "predictive_wrong_region_only_fraction": float(group.predictive_wrong_region_only.mean()),
            "registry_loglike_margin_mean": float(pd.to_numeric(group.registry_loglike_margin, errors="coerce").mean()),
            "registry_loglike_margin_q20": float(pd.to_numeric(group.registry_loglike_margin, errors="coerce").quantile(0.20)),
            "median_strict_expected_normalized_distance": float(pd.to_numeric(group.strict_expected_normalized_distance, errors="coerce").median()),
            "median_predictive_expected_normalized_distance": float(pd.to_numeric(group.predictive_expected_normalized_distance, errors="coerce").median()),
        })
        rows.append(record)
    return pd.DataFrame(rows)



def aggregate_phenotype_point_scores(source_profiles: pd.DataFrame) -> pd.DataFrame:
    keys = ["operator_family", "operator_point_id", "target_condition", "scramble", "expected_phenotype"]
    rows: list[dict[str, Any]] = []
    for key_values, group in source_profiles.groupby(keys, sort=False):
        record = dict(zip(keys, key_values))
        complete = _bool_series(group, "profile_complete_expected_currents", False)
        equal_raw = pd.to_numeric(group.equal_current_profile_margin, errors="coerce")
        reliability_raw = pd.to_numeric(
            group.get("reliability_weighted_profile_margin", group.get("information_weighted_profile_margin")),
            errors="coerce",
        )
        finite = pd.concat([equal_raw, reliability_raw], ignore_index=True).replace([np.inf, -np.inf], np.nan).dropna()
        floor = float(finite.min() - max(1.0, finite.std(ddof=0) if len(finite) > 1 else 1.0)) if len(finite) else -1e6
        equal = equal_raw.where(complete, floor).fillna(floor)
        reliability = reliability_raw.where(complete, floor).fillna(floor)
        ncurr = pd.to_numeric(group.n_currents, errors="coerce").replace(0, np.nan)
        strict_frac = pd.to_numeric(group.strict_expected_pass_count, errors="coerce").fillna(0) / ncurr
        predictive_frac = pd.to_numeric(group.predictive_expected_pass_count, errors="coerce").fillna(0) / ncurr
        record.update({
            "n_sources": int(group.source_configuration_id.nunique()),
            "n_complete_sources": int(complete.sum()),
            "profile_complete_source_fraction": float(complete.mean()),
            "equal_profile_positive_source_fraction": float(((equal_raw > 0) & complete).mean()),
            "reliability_profile_positive_source_fraction": float(((reliability_raw > 0) & complete).mean()),
            "information_profile_positive_source_fraction": float(((reliability_raw > 0) & complete).mean()),
            "equal_profile_margin_mean": float(equal.mean()),
            "equal_profile_margin_q20": float(equal.quantile(0.20)),
            "reliability_profile_margin_mean": float(reliability.mean()),
            "reliability_profile_margin_q20": float(reliability.quantile(0.20)),
            "information_profile_margin_mean": float(reliability.mean()),
            "information_profile_margin_q20": float(reliability.quantile(0.20)),
            "strict_mean_current_pass_fraction": float(strict_frac.fillna(0).mean()),
            "predictive_mean_current_pass_fraction": float(predictive_frac.fillna(0).mean()),
            "strict_6of6_source_fraction": float(((group.strict_expected_pass_count == group.n_currents) & complete).mean()),
            "predictive_6of6_source_fraction": float(((group.predictive_expected_pass_count == group.n_currents) & complete).mean()),
            "strict_ge4_source_fraction": float(((group.strict_expected_pass_count >= np.minimum(group.n_currents, 4)) & complete).mean()),
            "predictive_ge4_source_fraction": float(((group.predictive_expected_pass_count >= np.minimum(group.n_currents, 4)) & complete).mean()),
            "strict_wrong_region_only_mean_count": float(pd.to_numeric(group.strict_wrong_region_only_count, errors="coerce").fillna(0).mean()),
            "predictive_wrong_region_only_mean_count": float(pd.to_numeric(group.predictive_wrong_region_only_count, errors="coerce").fillna(0).mean()),
            "median_strict_expected_normalized_distance": float(pd.to_numeric(group.median_strict_expected_normalized_distance, errors="coerce").median()),
            "median_predictive_expected_normalized_distance": float(pd.to_numeric(group.median_predictive_expected_normalized_distance, errors="coerce").median()),
        })
        for coordinate in COORDINATES:
            if coordinate in group:
                record[coordinate] = group[coordinate].iloc[0]
        for extra in ["sensitivity_lambda", "gki_sweep_value", "base_role", "base_operator_point_id"]:
            if extra in group:
                record[extra] = group[extra].iloc[0]
        rows.append(record)
    return pd.DataFrame(rows)

def rank_phenotype_scores(frame: pd.DataFrame) -> pd.DataFrame:
    if frame.empty:
        return frame.copy()
    return frame.sort_values(
        [
            "profile_complete_source_fraction",
            "equal_profile_positive_source_fraction",
            "equal_profile_margin_q20",
            "equal_profile_margin_mean",
            "information_profile_positive_source_fraction",
            "information_profile_margin_q20",
            "predictive_ge4_source_fraction",
            "strict_ge4_source_fraction",
            "predictive_wrong_region_only_mean_count",
            "median_predictive_expected_normalized_distance",
        ],
        ascending=[False, False, False, False, False, False, False, False, True, True],
        kind="stable",
    )


def _shared_score_table(phenotype_scores: pd.DataFrame) -> pd.DataFrame:
    identity = ["operator_family", "operator_point_id", "target_condition", "scramble"]
    metrics = [
        "profile_complete_source_fraction",
        "equal_profile_positive_source_fraction", "equal_profile_margin_q20", "equal_profile_margin_mean",
        "information_profile_positive_source_fraction", "information_profile_margin_q20", "information_profile_margin_mean",
        "predictive_ge4_source_fraction", "strict_ge4_source_fraction",
        "predictive_mean_current_pass_fraction", "strict_mean_current_pass_fraction",
        "predictive_wrong_region_only_mean_count", "median_predictive_expected_normalized_distance",
    ]
    left = phenotype_scores.loc[phenotype_scores.expected_phenotype.eq("DH"), identity + metrics + [c for c in COORDINATES if c in phenotype_scores]].copy()
    right = phenotype_scores.loc[phenotype_scores.expected_phenotype.eq("VH"), identity + metrics].copy()
    left = left.rename(columns={c: f"DH_{c}" for c in metrics})
    right = right.rename(columns={c: f"VH_{c}" for c in metrics})
    merged = left.merge(right, on=identity, how="inner")
    if merged.empty:
        return merged
    for metric in metrics:
        merged[f"balanced_{metric}"] = np.minimum(merged[f"DH_{metric}"], merged[f"VH_{metric}"])
    return merged


def rank_shared_scores(frame: pd.DataFrame) -> pd.DataFrame:
    if frame.empty:
        return frame.copy()
    return frame.sort_values(
        [
            "balanced_profile_complete_source_fraction",
            "balanced_equal_profile_positive_source_fraction",
            "balanced_equal_profile_margin_q20",
            "balanced_equal_profile_margin_mean",
            "balanced_information_profile_positive_source_fraction",
            "balanced_information_profile_margin_q20",
            "balanced_predictive_ge4_source_fraction",
            "balanced_strict_ge4_source_fraction",
            "balanced_predictive_mean_current_pass_fraction",
            "DH_predictive_wrong_region_only_mean_count",
            "VH_predictive_wrong_region_only_mean_count",
        ],
        ascending=[False, False, False, False, False, False, False, False, False, True, True],
        kind="stable",
    )


def _family_lookup() -> dict[str, OperatorFamily]:
    return {family.name: family for family in FAMILIES}


def _operator_vector(cfg: Stage33Config, family: OperatorFamily, row: pd.Series | dict) -> tuple[np.ndarray, float]:
    record = dict(row)
    vector = []
    for coordinate in family.active:
        lo, hi = _bounds(cfg, coordinate)
        value = float(record.get(coordinate, 0.0 if coordinate == "gate_midpoint_shift_mM" else 1.0))
        if coordinate == "gate_midpoint_shift_mM":
            denom = max(abs(hi), abs(lo), 1e-12)
            z = value / denom
        else:
            if lo < 1.0 <= hi + 1e-12:
                z = -math.log(max(value, 1e-15)) / max(-math.log(max(lo, 1e-15)), 1e-12)
            else:
                z = (value - 1.0) / max(abs(hi - lo), 1e-12)
        vector.append(float(z))
    arr = np.asarray(vector, dtype=float)
    magnitude = float(np.linalg.norm(arr))
    return arr, magnitude


def _ray_similarity(cfg: Stage33Config, family: OperatorFamily, a: pd.Series | dict, b: pd.Series | dict) -> tuple[float, float, float, float]:
    va, ma = _operator_vector(cfg, family, a)
    vb, mb = _operator_vector(cfg, family, b)
    if ma <= 1e-12 or mb <= 1e-12:
        return np.nan, ma, mb, np.nan
    cosine = float(np.clip(np.dot(va, vb) / (ma * mb), -1.0, 1.0))
    return cosine, ma, mb, float(mb / ma)


def _pair_rank_columns() -> tuple[list[str], list[bool]]:
    return (
        [
            "balanced_profile_complete_source_fraction",
            "balanced_equal_profile_positive_source_fraction",
            "balanced_equal_profile_margin_q20",
            "balanced_equal_profile_margin_mean",
            "balanced_information_profile_margin_q20",
            "balanced_predictive_ge4_source_fraction",
            "balanced_strict_ge4_source_fraction",
            "ray_cosine",
            "operator_point_distance",
        ],
        [False, False, False, False, False, False, False, False, True],
    )


def _best_pair(pool: pd.DataFrame, status_ok: str, status_empty: str) -> dict[str, Any] | None:
    if pool.empty:
        return None
    columns, ascending = _pair_rank_columns()
    best = pool.sort_values(columns, ascending=ascending, kind="stable").iloc[0].to_dict()
    best["H1_status"] = status_ok if bool(best.get("ray_consistent", False)) else status_empty
    return best


def build_hypothesis_tables(
    cfg: Stage33Config,
    phenotype_scores: pd.DataFrame,
    ray_candidate_pool: int = 128,
    ray_cosine_threshold: float = 0.98,
) -> dict[str, pd.DataFrame]:
    """Construct the H0-H3 exploratory comparison from saved Sobol points.

    H0: one identical point for DH and VH.
    H1: one family and approximately one direction, with phenotype-specific
        magnitudes.  Both an unconstrained version and the prespecified
        biological-order sensitivity (magnitude_VH <= magnitude_DH) are saved.
    H2: one family, independently selected DH/VH points.
    H3: independently selected family and point for each phenotype.

    This is an exploratory reanalysis of the 4+4 convergence subset; the exact
    Stage-3.2 ray analysis on all 20 strict Core sources is the stronger H1 test.
    """
    family_lookup = _family_lookup()
    shared = _shared_score_table(phenotype_scores)
    h0_family = (
        rank_shared_scores(shared)
        .groupby(["target_condition", "operator_family"], group_keys=False)
        .head(1)
    )
    h0_preferred = (
        rank_shared_scores(h0_family)
        .groupby("target_condition", group_keys=False)
        .head(1)
    )

    h2_rows: list[dict[str, Any]] = []
    h1_rows: list[dict[str, Any]] = []
    h1_ordered_rows: list[dict[str, Any]] = []
    for (target, family_name), group in phenotype_scores.groupby(["target_condition", "operator_family"]):
        family = family_lookup[family_name]
        dh = rank_phenotype_scores(group.loc[group.expected_phenotype.eq("DH")])
        vh = rank_phenotype_scores(group.loc[group.expected_phenotype.eq("VH")])
        if dh.empty or vh.empty:
            continue
        best_dh, best_vh = dh.iloc[0], vh.iloc[0]
        cosine, mdh, mvh, ratio = _ray_similarity(cfg, family, best_dh, best_vh)
        h2_rows.append({
            "target_condition": target,
            "operator_family": family_name,
            "DH_operator_point_id": best_dh.operator_point_id,
            "VH_operator_point_id": best_vh.operator_point_id,
            "DH_scramble": int(best_dh.scramble),
            "VH_scramble": int(best_vh.scramble),
            "operator_point_distance": operator_point_distance(cfg, family, best_dh, best_vh),
            "ray_cosine": cosine,
            "DH_ray_magnitude": mdh,
            "VH_ray_magnitude": mvh,
            "VH_over_DH_magnitude": ratio,
            "biological_order_consistent": bool(np.isfinite(ratio) and ratio <= 1.0 + 1e-12),
            **{f"DH_{c}": best_dh.get(c, np.nan) for c in [
                "profile_complete_source_fraction", "equal_profile_positive_source_fraction",
                "equal_profile_margin_q20", "equal_profile_margin_mean",
                "information_profile_positive_source_fraction", "information_profile_margin_q20",
                "predictive_ge4_source_fraction", "strict_ge4_source_fraction", *COORDINATES,
            ]},
            **{f"VH_{c}": best_vh.get(c, np.nan) for c in [
                "profile_complete_source_fraction", "equal_profile_positive_source_fraction",
                "equal_profile_margin_q20", "equal_profile_margin_mean",
                "information_profile_positive_source_fraction", "information_profile_margin_q20",
                "predictive_ge4_source_fraction", "strict_ge4_source_fraction", *COORDINATES,
            ]},
        })

        pair_candidates: list[dict[str, Any]] = []
        for _, drow in dh.head(ray_candidate_pool).iterrows():
            for _, vrow in vh.head(ray_candidate_pool).iterrows():
                cos, dm, vm, vr = _ray_similarity(cfg, family, drow, vrow)
                if not np.isfinite(cos):
                    continue
                pair_candidates.append({
                    "target_condition": target,
                    "operator_family": family_name,
                    "DH_operator_point_id": drow.operator_point_id,
                    "VH_operator_point_id": vrow.operator_point_id,
                    "DH_scramble": int(drow.scramble),
                    "VH_scramble": int(vrow.scramble),
                    "ray_cosine": cos,
                    "ray_consistent": bool(cos >= ray_cosine_threshold),
                    "DH_ray_magnitude": dm,
                    "VH_ray_magnitude": vm,
                    "VH_over_DH_magnitude": vr,
                    "biological_order_consistent": bool(np.isfinite(vr) and vr <= 1.0 + 1e-12),
                    "operator_point_distance": operator_point_distance(cfg, family, drow, vrow),
                    "balanced_profile_complete_source_fraction": min(float(drow.profile_complete_source_fraction), float(vrow.profile_complete_source_fraction)),
                    "balanced_equal_profile_positive_source_fraction": min(float(drow.equal_profile_positive_source_fraction), float(vrow.equal_profile_positive_source_fraction)),
                    "balanced_equal_profile_margin_q20": min(float(drow.equal_profile_margin_q20), float(vrow.equal_profile_margin_q20)),
                    "balanced_equal_profile_margin_mean": min(float(drow.equal_profile_margin_mean), float(vrow.equal_profile_margin_mean)),
                    "balanced_information_profile_margin_q20": min(float(drow.information_profile_margin_q20), float(vrow.information_profile_margin_q20)),
                    "balanced_predictive_ge4_source_fraction": min(float(drow.predictive_ge4_source_fraction), float(vrow.predictive_ge4_source_fraction)),
                    "balanced_strict_ge4_source_fraction": min(float(drow.strict_ge4_source_fraction), float(vrow.strict_ge4_source_fraction)),
                    **{f"DH_{c}": drow.get(c, np.nan) for c in COORDINATES},
                    **{f"VH_{c}": vrow.get(c, np.nan) for c in COORDINATES},
                })
        if not pair_candidates:
            continue
        pairs = pd.DataFrame(pair_candidates)
        ray_pool = pairs.loc[pairs.ray_consistent].copy()
        unconstrained = _best_pair(
            ray_pool if len(ray_pool) else pairs,
            "RAY_CONSISTENT_SAMPLED_PAIR",
            "NO_PAIR_REACHED_COSINE_THRESHOLD",
        )
        if unconstrained is not None:
            unconstrained["H1_variant"] = "UNCONSTRAINED_MAGNITUDES"
            h1_rows.append(unconstrained)
        ordered_pool = pairs.loc[pairs.ray_consistent & pairs.biological_order_consistent].copy()
        ordered = _best_pair(
            ordered_pool,
            "RAY_CONSISTENT_AND_VH_MAGNITUDE_LE_DH",
            "NO_ORDERED_RAY_PAIR",
        )
        if ordered is not None:
            ordered["H1_variant"] = "VH_MAGNITUDE_LE_DH"
            h1_ordered_rows.append(ordered)

    h2 = pd.DataFrame(h2_rows)
    if len(h2):
        for metric in [
            "profile_complete_source_fraction", "equal_profile_positive_source_fraction",
            "equal_profile_margin_q20", "equal_profile_margin_mean",
            "information_profile_margin_q20", "predictive_ge4_source_fraction",
            "strict_ge4_source_fraction",
        ]:
            h2[f"balanced_{metric}"] = np.minimum(
                pd.to_numeric(h2[f"DH_{metric}"], errors="coerce"),
                pd.to_numeric(h2[f"VH_{metric}"], errors="coerce"),
            )
        h2 = h2.sort_values(
            [
                "target_condition", "balanced_profile_complete_source_fraction",
                "balanced_equal_profile_positive_source_fraction",
                "balanced_equal_profile_margin_q20", "balanced_equal_profile_margin_mean",
            ],
            ascending=[True, False, False, False, False],
            kind="stable",
        )
    h2_preferred = h2.groupby("target_condition", group_keys=False).head(1) if len(h2) else h2

    h1 = pd.DataFrame(h1_rows)
    h1_ordered = pd.DataFrame(h1_ordered_rows)
    pair_columns, pair_ascending = _pair_rank_columns()
    if len(h1):
        h1 = h1.sort_values(["target_condition", *pair_columns], ascending=[True, *pair_ascending], kind="stable")
    if len(h1_ordered):
        h1_ordered = h1_ordered.sort_values(["target_condition", *pair_columns], ascending=[True, *pair_ascending], kind="stable")
    h1_preferred = h1.groupby("target_condition", group_keys=False).head(1) if len(h1) else h1
    h1_ordered_preferred = h1_ordered.groupby("target_condition", group_keys=False).head(1) if len(h1_ordered) else h1_ordered

    h3_rows: list[dict[str, Any]] = []
    for (target, phenotype), group in phenotype_scores.groupby(["target_condition", "expected_phenotype"]):
        best = rank_phenotype_scores(group).iloc[0].to_dict()
        best["target_condition"] = target
        best["expected_phenotype"] = phenotype
        h3_rows.append(best)
    h3 = pd.DataFrame(h3_rows)

    comparison_rows: list[dict[str, Any]] = []
    for target in sorted(phenotype_scores.target_condition.unique()):
        row0 = h0_preferred.loc[h0_preferred.target_condition.eq(target)]
        if len(row0):
            r = row0.iloc[0]
            comparison_rows.append({
                "target_condition": target, "hypothesis": "H0_IDENTICAL_SHARED_POINT",
                "DH_family": r.operator_family, "VH_family": r.operator_family,
                "DH_point": r.operator_point_id, "VH_point": r.operator_point_id,
                "balanced_complete_profile_fraction": r.balanced_profile_complete_source_fraction,
                "balanced_positive_profile_fraction": r.balanced_equal_profile_positive_source_fraction,
                "balanced_profile_margin_q20": r.balanced_equal_profile_margin_q20,
                "balanced_profile_margin_mean": r.balanced_equal_profile_margin_mean,
            })
        for table, label in [
            (h1_preferred, "H1_SHARED_FAMILY_DIRECTION_SEPARATE_MAGNITUDE"),
            (h1_ordered_preferred, "H1_ORDERED_VH_MAGNITUDE_LE_DH"),
        ]:
            row = table.loc[table.target_condition.eq(target)] if len(table) else pd.DataFrame()
            if len(row):
                r = row.iloc[0]
                comparison_rows.append({
                    "target_condition": target, "hypothesis": label,
                    "DH_family": r.operator_family, "VH_family": r.operator_family,
                    "DH_point": r.DH_operator_point_id, "VH_point": r.VH_operator_point_id,
                    "balanced_complete_profile_fraction": r.balanced_profile_complete_source_fraction,
                    "balanced_positive_profile_fraction": r.balanced_equal_profile_positive_source_fraction,
                    "balanced_profile_margin_q20": r.balanced_equal_profile_margin_q20,
                    "balanced_profile_margin_mean": r.balanced_equal_profile_margin_mean,
                    "ray_cosine": r.ray_cosine,
                    "VH_over_DH_magnitude": r.VH_over_DH_magnitude,
                    "status": r.H1_status,
                })
        row2 = h2_preferred.loc[h2_preferred.target_condition.eq(target)] if len(h2_preferred) else pd.DataFrame()
        if len(row2):
            r = row2.iloc[0]
            comparison_rows.append({
                "target_condition": target, "hypothesis": "H2_SHARED_FAMILY_INDEPENDENT_POINTS",
                "DH_family": r.operator_family, "VH_family": r.operator_family,
                "DH_point": r.DH_operator_point_id, "VH_point": r.VH_operator_point_id,
                "balanced_complete_profile_fraction": r.balanced_profile_complete_source_fraction,
                "balanced_positive_profile_fraction": r.balanced_equal_profile_positive_source_fraction,
                "balanced_profile_margin_q20": r.balanced_equal_profile_margin_q20,
                "balanced_profile_margin_mean": r.balanced_equal_profile_margin_mean,
                "ray_cosine": r.ray_cosine,
                "VH_over_DH_magnitude": r.VH_over_DH_magnitude,
            })
        hd = h3.loc[h3.target_condition.eq(target) & h3.expected_phenotype.eq("DH")]
        hv = h3.loc[h3.target_condition.eq(target) & h3.expected_phenotype.eq("VH")]
        if len(hd) and len(hv):
            d, v = hd.iloc[0], hv.iloc[0]
            comparison_rows.append({
                "target_condition": target, "hypothesis": "H3_INDEPENDENT_FAMILY_AND_POINT",
                "DH_family": d.operator_family, "VH_family": v.operator_family,
                "DH_point": d.operator_point_id, "VH_point": v.operator_point_id,
                "balanced_complete_profile_fraction": min(d.profile_complete_source_fraction, v.profile_complete_source_fraction),
                "balanced_positive_profile_fraction": min(d.equal_profile_positive_source_fraction, v.equal_profile_positive_source_fraction),
                "balanced_profile_margin_q20": min(d.equal_profile_margin_q20, v.equal_profile_margin_q20),
                "balanced_profile_margin_mean": min(d.equal_profile_margin_mean, v.equal_profile_margin_mean),
            })
    comparison = pd.DataFrame(comparison_rows)

    candidate_rows: list[dict[str, Any]] = []
    for _, r in h0_family.iterrows():
        candidate_rows.append({"hypothesis": "H0", "candidate_role": "SHARED", "target_condition": r.target_condition, "operator_family": r.operator_family, "operator_point_id": r.operator_point_id})
    for table, hypothesis in [(h1, "H1"), (h1_ordered, "H1_ORDERED"), (h2, "H2")]:
        for _, r in table.iterrows():
            candidate_rows.extend([
                {"hypothesis": hypothesis, "candidate_role": "DH", "target_condition": r.target_condition, "operator_family": r.operator_family, "operator_point_id": r.DH_operator_point_id},
                {"hypothesis": hypothesis, "candidate_role": "VH", "target_condition": r.target_condition, "operator_family": r.operator_family, "operator_point_id": r.VH_operator_point_id},
            ])
    for _, r in h3.iterrows():
        candidate_rows.append({"hypothesis": "H3", "candidate_role": r.expected_phenotype, "target_condition": r.target_condition, "operator_family": r.operator_family, "operator_point_id": r.operator_point_id})
    candidates = pd.DataFrame(candidate_rows).drop_duplicates() if candidate_rows else pd.DataFrame()
    return {
        "H0_by_family": h0_family,
        "H0_preferred": h0_preferred,
        "H1_by_family": h1,
        "H1_preferred": h1_preferred,
        "H1_ordered_by_family": h1_ordered,
        "H1_ordered_preferred": h1_ordered_preferred,
        "H2_by_family": h2,
        "H2_preferred": h2_preferred,
        "H3_best": h3,
        "comparison": comparison,
        "candidates": candidates,
    }


def _checkpoint_namespace(cfg: Stage33Config) -> Path:
    summary_path = cfg.out / "stage33_sobol_convergence_run_summary.json"
    if summary_path.exists():
        payload = json.loads(summary_path.read_text())
        raw = payload.get("checkpoint_namespace")
        if raw:
            path = Path(raw)
            if path.exists():
                return path
    candidates = sorted((cfg.out / "checkpoints").glob("sobol_convergence_*"), key=lambda p: p.stat().st_mtime if p.exists() else 0, reverse=True)
    if not candidates:
        raise FileNotFoundError(f"No Sobol convergence checkpoint namespace under {cfg.out / 'checkpoints'}")
    return candidates[0]


def discover_convergence_checkpoints(cfg: Stage33Config) -> list[CheckpointInfo]:
    root = _checkpoint_namespace(cfg)
    infos: list[CheckpointInfo] = []
    family_names = {f.name for f in FAMILIES}
    for path in sorted(root.glob("job_*.csv.gz")):
        head = pd.read_csv(path, nrows=8, low_memory=False)
        if head.empty:
            continue
        family = str(head.operator_family.iloc[0]) if "operator_family" in head else ""
        target = _normalize_condition(head.target_condition.iloc[0]) if "target_condition" in head else ""
        point_id = str(head.operator_point_id.iloc[0]) if "operator_point_id" in head else ""
        match = re.search(r":scr(\d+):", point_id)
        if family not in family_names or match is None:
            continue
        infos.append(CheckpointInfo(path, family, target, int(match.group(1))))
    return infos


def preflight_differential_sensitivity(cfg: Stage33Config) -> dict:
    """Verify that Stage 3.3.5 products are complete without modifying them."""
    paths = cfg.ensure_dirs()
    required = {
        "primary_sources": paths["tables"] / "stage33_realized_core_source_manifest.csv",
        "primary_profiles": paths["tables"] / "stage33_frozen_source_current_profiles.csv",
        "classifier_loo": paths["tables"] / "stage33_experimental_classifier_LOO.csv",
        "classifier_bootstrap": paths["tables"] / "stage33_experimental_classifier_bootstrap.pkl",
        "convergence_summary": paths["tables"] / "stage33_sobol_convergence_summary.csv",
        "convergence_winners": paths["tables"] / "stage33_sobol_convergence_winners.csv",
    }
    missing = [str(path) for path in required.values() if not path.exists()]
    if missing:
        raise FileNotFoundError(f"Stage 3.3.6 prerequisites are missing: {missing}")

    sources = read_csv(required["primary_sources"]).drop_duplicates("source_configuration_id")
    profiles = read_csv(required["primary_profiles"])
    for column in ["source_configuration_id", "expected_phenotype"]:
        if column not in sources:
            raise RuntimeError(f"Primary source manifest lacks {column}")
    for column in ["source_configuration_id", "target_current_na", "Kbath_middle_mM", "epsilon_effective_stim"]:
        if column not in profiles:
            raise RuntimeError(f"Frozen source-current profile table lacks {column}")
    profile_counts = profiles.groupby("source_configuration_id")["target_current_na"].nunique()
    missing_source_profiles = sorted(set(sources.source_configuration_id.astype(str)) - set(profiles.source_configuration_id.astype(str)))
    if missing_source_profiles:
        raise RuntimeError(f"Strict Core sources lack frozen stimulation profiles: {missing_source_profiles[:10]}")
    bad_counts = profile_counts.loc[~profile_counts.eq(len(cfg.currents_na))]
    if len(bad_counts):
        raise RuntimeError(f"Every source must have {len(cfg.currents_na)} frozen currents; bad counts: {bad_counts.to_dict()}")

    checkpoints = discover_convergence_checkpoints(cfg)
    inventory = pd.DataFrame([{
        "path": str(info.path),
        "operator_family": info.operator_family,
        "target_condition": info.target_condition,
        "scramble": info.scramble,
        "size_bytes": info.path.stat().st_size,
    } for info in checkpoints])
    atomic_to_csv(inventory, paths["tables"] / "stage33_ds_convergence_checkpoint_inventory.csv")
    expected_pairs = {(family.name, scramble) for family in FAMILIES for scramble in range(int(cfg.operator_sobol_scrambles))}
    actual_pairs = {(info.operator_family, info.scramble) for info in checkpoints}
    missing_pairs = sorted(expected_pairs - actual_pairs)
    duplicated_pairs = inventory.groupby(["operator_family", "scramble"]).size()
    duplicated_pairs = duplicated_pairs.loc[duplicated_pairs.ne(1)]
    if missing_pairs or len(duplicated_pairs):
        raise RuntimeError(
            "Convergence checkpoints are not one-complete-file-per-family/scramble; "
            f"missing={missing_pairs}, duplicate_counts={duplicated_pairs.to_dict()}"
        )

    radius = acceptance_radius_table(cfg)
    perturbation_radius = radius.loc[radius.condition.isin(["MFA", "BARIUM"])]
    expected_radius_rows = 2 * 2 * len(cfg.currents_na)
    if len(perturbation_radius) != expected_radius_rows:
        raise RuntimeError(
            f"Expected {expected_radius_rows} MFA/BARIUM regional uncertainty entries; got {len(perturbation_radius)}"
        )
    if perturbation_radius.acceptance_threshold_cv.isna().any():
        raise RuntimeError("Empirical LOO-CV acceptance radii are missing")
    atomic_to_csv(radius, paths["tables"] / "stage33_ds_acceptance_radius_registry.csv")

    with open(required["classifier_bootstrap"], "rb") as handle:
        bootstrap_payload = pickle.load(handle)
    bootstrap_reps = []
    for classifier in ["LDA", "QDA"]:
        for draws in bootstrap_payload.get(classifier, {}).values():
            bootstrap_reps.append(len(draws))
    summary = {
        "stage": "differential_sensitivity_preflight",
        "version": DS_VERSION,
        "status": "PASS",
        "n_primary_sources": int(sources.source_configuration_id.nunique()),
        "n_DH_sources": int(sources.expected_phenotype.astype(str).str.upper().eq("DH").sum()),
        "n_VH_sources": int(sources.expected_phenotype.astype(str).str.upper().eq("VH").sum()),
        "n_source_current_profiles": int(len(profiles)),
        "currents_per_source": sorted(profile_counts.unique().astype(int).tolist()),
        "n_checkpoint_files": int(len(checkpoints)),
        "n_families": int(inventory.operator_family.nunique()),
        "n_scrambles": int(inventory.scramble.nunique()),
        "checkpoint_namespace": str(_checkpoint_namespace(cfg)),
        "classifier_bootstrap_reps_min": int(min(bootstrap_reps)) if bootstrap_reps else 0,
        "classifier_bootstrap_reps_max": int(max(bootstrap_reps)) if bootstrap_reps else 0,
        "primary_acceptance_policy": "fixed_7D_chi_square_radius",
        "predictive_diagnostic_policy": "current_region_specific_empirical_leave_one_cell_out_radius",
        "whole_profile_policy": "aggregate current-specific discriminant evidence; no 42D covariance",
        "new_ODE_simulations": 0,
    }
    atomic_write_json(summary, cfg.out / "stage33_ds_preflight_summary.json")
    return summary


def calibrate_experimental_profile_classifier(cfg: Stage33Config, radius: pd.DataFrame | None = None) -> dict:
    """Calibrate whole-profile margins from held-out experimental cells.

    Each cell remains the inferential unit and carries its six current responses.
    Current-specific LOO classifier margins are combined transparently; no unstable
    42-dimensional covariance is fitted.
    """
    paths = cfg.ensure_dirs()
    radius = radius if radius is not None else acceptance_radius_table(cfg)
    loo = read_csv(paths["tables"] / "stage33_experimental_classifier_LOO.csv")
    loo["condition"] = loo.condition.map(_normalize_condition)
    loo["expected_region"] = loo.expected_region.astype(str).str.upper()
    weight_lookup = _profile_weight_lookup(radius)
    loo["profile_reliability_weight"] = [
        weight_lookup.get((c, int(i), r), 1.0 / len(cfg.currents_na))
        for c, i, r in zip(loo.condition, loo.current_na, loo.expected_region)
    ]
    rows: list[dict[str, Any]] = []
    for keys, group in loo.groupby(["condition", "classifier", "cell_id", "expected_region"], sort=False):
        condition, classifier, cell_id, expected = keys
        group = group.sort_values("current_na").drop_duplicates("current_na", keep="first")
        margin = pd.to_numeric(group.expected_margin, errors="coerce").to_numpy(dtype=float)
        w = pd.to_numeric(group.profile_reliability_weight, errors="coerce").to_numpy(dtype=float)
        w = w / w.sum() if w.sum() > 0 else np.full(len(w), 1.0 / len(w))
        equal = float(np.nanmean(margin))
        reliability = float(np.nansum(w * margin))
        rows.append({
            "condition": condition,
            "classifier": classifier,
            "cell_id": cell_id,
            "expected_region": expected,
            "n_currents": int(group.current_na.nunique()),
            "equal_current_profile_expected_margin": equal,
            "cv_radius_reliability_profile_expected_margin": reliability,
            "information_weighted_profile_expected_margin": reliability,  # compatibility alias
            "equal_current_profile_correct": bool(equal > 0),
            "cv_radius_reliability_profile_correct": bool(reliability > 0),
            "information_weighted_profile_correct": bool(reliability > 0),
        })
    profiles = pd.DataFrame(rows)
    threshold_rows: list[dict[str, Any]] = []
    quantile = float(cfg.classifier_abstain_quantile)
    for (condition, classifier), group in profiles.groupby(["condition", "classifier"]):
        definitions = [
            ("equal_current", "equal_current_profile_expected_margin", "equal_current_profile_correct"),
            ("expected_region_cv_radius_reliability", "cv_radius_reliability_profile_expected_margin", "cv_radius_reliability_profile_correct"),
        ]
        for weighting, margin_col, correct_col in definitions:
            correct = group.loc[group[correct_col], margin_col].abs()
            threshold_rows.append({
                "condition": condition,
                "classifier": classifier,
                "profile_weighting": weighting,
                "abstain_absolute_margin_threshold": float(correct.quantile(quantile)) if len(correct) else np.inf,
                "profile_accuracy": float(group[correct_col].mean()),
                "n_cells": int(len(group)),
                "n_complete_six_current_cells": int(group.n_currents.eq(6).sum()),
                "abstain_quantile": quantile,
            })
    thresholds = pd.DataFrame(threshold_rows)
    atomic_to_csv(profiles, paths["tables"] / "stage33_ds_experimental_profile_LOO.csv")
    atomic_to_csv(thresholds, paths["tables"] / "stage33_ds_experimental_profile_thresholds.csv")
    summary = {
        "stage": "experimental_whole_profile_classifier_calibration",
        "status": "PASS",
        "n_profile_rows": int(len(profiles)),
        "conditions": sorted(profiles.condition.unique().tolist()),
        "classifiers": sorted(profiles.classifier.unique().tolist()),
        "method": "current-specific leave-one-cell-out discriminant margins aggregated over each held-out cell; no 42D covariance",
        "primary_profile_weighting": "equal_current",
        "sensitivity_profile_weighting": "inverse empirical LOO-CV radius squared within condition/region",
    }
    atomic_write_json(summary, cfg.out / "stage33_ds_experimental_profile_classifier_summary.json")
    return summary


def rescore_convergence_predictions(
    cfg: Stage33Config,
    ray_candidate_pool: int = 64,
    ray_cosine_threshold: float = 0.98,
) -> dict:
    paths = cfg.ensure_dirs()
    preflight_differential_sensitivity(cfg)
    registry = load_stage2_registry(cfg)
    radius = acceptance_radius_table(cfg)
    atomic_to_csv(radius, paths["tables"] / "stage33_ds_acceptance_radius_registry.csv")
    calibrate_experimental_profile_classifier(cfg, radius)
    checkpoint_infos = discover_convergence_checkpoints(cfg)
    source_profile_frames = []
    current_frames = []
    manifests = []
    for number, info in enumerate(checkpoint_infos, start=1):
        frame = pd.read_csv(info.path, low_memory=False)
        frame["scramble"] = info.scramble
        rescored = rescore_prediction_frame(frame, registry, radius, list(cfg.feature_names))
        source_profile_frames.append(aggregate_source_profiles(rescored))
        current_frames.append(aggregate_current_phenotype(rescored))
        manifests.append({
            "checkpoint": str(info.path), "operator_family": info.operator_family,
            "target_condition": info.target_condition, "scramble": info.scramble,
            "n_prediction_rows": int(len(frame)),
            "n_points": int(frame.operator_point_id.nunique()),
            "n_sources": int(frame.source_configuration_id.nunique()),
            "n_currents": int(frame.target_current_na.nunique()),
            "n_simulation_failures": int((~_bool_series(frame, "simulation_ok", True)).sum()),
        })
    source_profiles = pd.concat(source_profile_frames, ignore_index=True)
    current = pd.concat(current_frames, ignore_index=True)
    phenotype = aggregate_phenotype_point_scores(source_profiles)
    hypotheses = build_hypothesis_tables(cfg, phenotype, ray_candidate_pool, ray_cosine_threshold)

    source_profiles.to_csv(paths["tables"] / "stage33_ds_point_source_profiles.csv.gz", index=False, compression="gzip")
    current.to_csv(paths["tables"] / "stage33_ds_point_current_phenotype.csv.gz", index=False, compression="gzip")
    phenotype.to_csv(paths["tables"] / "stage33_ds_point_phenotype_profiles.csv.gz", index=False, compression="gzip")
    atomic_to_csv(pd.DataFrame(manifests), paths["tables"] / "stage33_ds_rescore_checkpoint_manifest.csv")
    name_map = {
        "H0_by_family": "stage33_ds_H0_shared_point_by_family.csv",
        "H0_preferred": "stage33_ds_H0_preferred_shared_point.csv",
        "H1_by_family": "stage33_ds_H1_sampled_shared_direction_by_family.csv",
        "H1_preferred": "stage33_ds_H1_preferred_sampled_direction.csv",
        "H1_ordered_by_family": "stage33_ds_H1_ordered_sampled_direction_by_family.csv",
        "H1_ordered_preferred": "stage33_ds_H1_ordered_preferred_sampled_direction.csv",
        "H2_by_family": "stage33_ds_H2_same_family_separate_points.csv",
        "H2_preferred": "stage33_ds_H2_preferred_same_family.csv",
        "H3_best": "stage33_ds_H3_phenotype_specific_best.csv",
        "comparison": "stage33_ds_hypothesis_comparison.csv",
        "candidates": "stage33_ds_candidate_registry.csv",
    }
    for key, filename in name_map.items():
        atomic_to_csv(hypotheses[key], paths["tables"] / filename)

    candidate_registry = hypotheses["candidates"]
    windows = pd.DataFrame()
    if len(candidate_registry):
        windows = candidate_registry.merge(
            current,
            on=["target_condition", "operator_family", "operator_point_id"],
            how="left",
        )
    atomic_to_csv(windows, paths["tables"] / "stage33_ds_candidate_current_windows.csv")
    summary = {
        "stage": "differential_sensitivity_no_new_ODE_rescore",
        "version": DS_VERSION,
        "status": "PASS",
        "n_checkpoint_files": int(len(checkpoint_infos)),
        "n_saved_prediction_rows_rescored": int(sum(x["n_prediction_rows"] for x in manifests)),
        "n_point_source_profiles": int(len(source_profiles)),
        "n_point_phenotype_profiles": int(len(phenotype)),
        "n_unique_operator_points": int(phenotype.operator_point_id.nunique()),
        "n_new_ODE_simulations": 0,
        "primary_profile_score": "equal-current mean regional Gaussian log-likelihood margin",
        "uncertainty_sensitivity_score": "inverse empirical LOO-CV radius-squared weighted margin",
        "H1_sampled_pair_cosine_threshold": float(ray_cosine_threshold),
    }
    atomic_write_json(summary, cfg.out / "stage33_ds_rescore_summary.json")
    return summary


def _experimental_feature_table(cfg: Stage33Config) -> pd.DataFrame:
    path = find_file(cfg.stage2, ["complete_kpump_features_by_cell_sweep.csv"])
    frame = read_csv(path)
    frame["condition"] = frame["condition"].map(_normalize_condition)
    frame["region"] = frame["region"].astype(str).str.upper()
    frame["current_na"] = pd.to_numeric(frame["current_na"], errors="raise").astype(int)
    cell_column = next((c for c in ["cell_id", "file", "cell_label"] if c in frame), None)
    if cell_column is None:
        raise RuntimeError("Experimental feature table has no stable cell identifier")
    frame["profile_cell_id"] = frame[cell_column].astype(str)
    missing = [feature for feature in cfg.feature_names if feature not in frame]
    if missing:
        raise RuntimeError(f"Experimental feature table lacks Stage-3.3 kinetic features: {missing}")
    return frame


def _impute_matrix(matrix: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    matrix = np.asarray(matrix, dtype=float)
    med = np.nanmedian(matrix, axis=0)
    med = np.where(np.isfinite(med), med, 0.0)
    return np.where(np.isfinite(matrix), matrix, med[None, :]), med


def build_joint_profile_bootstrap_registry(
    cfg: Stage33Config,
    reps: int | None = None,
    conditions: Iterable[str] = ("MFA", "BARIUM"),
) -> dict:
    """Build a current-specific classifier bootstrap synchronized by whole cell.

    The same resampled cell-profile identities are used at every current within a
    bootstrap replicate.  The covariance models remain current-specific, avoiding
    an unstable 42-dimensional covariance while preserving cross-current cell
    resampling in the uncertainty calculation.
    """
    paths = cfg.ensure_dirs()
    reps = int(reps or cfg.classifier_bootstrap_reps)
    if reps <= 0:
        raise ValueError("Bootstrap repetitions must be positive")
    features = _experimental_feature_table(cfg)
    requested = {_normalize_condition(c) for c in conditions}
    features = features.loc[features.condition.isin(requested) & features.region.isin(["DH", "VH"])].copy()
    complete_cells: dict[tuple[str, str], list[str]] = {}
    expected_currents = set(int(x) for x in cfg.currents_na)
    for (condition, region, cell), group in features.groupby(["condition", "region", "profile_cell_id"]):
        if set(group.current_na.astype(int)) == expected_currents:
            complete_cells.setdefault((condition, region), []).append(str(cell))
    for condition in sorted(requested):
        for region in ["DH", "VH"]:
            if len(complete_cells.get((condition, region), [])) < 2:
                raise RuntimeError(f"Need at least two complete experimental cell profiles for {condition}/{region}")

    rng = np.random.default_rng(int(cfg.random_seed) + 336006)
    payload: dict[str, Any] = {
        "version": DS_VERSION,
        "feature_names": list(cfg.feature_names),
        "bootstrap_reps": reps,
        "sampling_unit": "whole experimental cell profile; stratified by condition and region",
        "LDA": {},
        "QDA": {},
    }
    summary_rows: list[dict[str, Any]] = []

    for condition in sorted(requested):
        cells_by_region = {region: sorted(complete_cells[(condition, region)]) for region in ["DH", "VH"]}
        # Preallocate synchronized lists. Replicate r at every current derives from
        # the same sampled cell IDs.
        for current in cfg.currents_na:
            payload["LDA"][(condition, int(current), "LDA")] = []
            payload["QDA"][(condition, int(current), "QDA")] = []

        for rep in range(reps):
            sampled_ids = {
                region: rng.choice(cells, size=len(cells), replace=True).astype(str).tolist()
                for region, cells in cells_by_region.items()
            }
            for current in cfg.currents_na:
                current_parts = []
                labels: list[str] = []
                for region in ["DH", "VH"]:
                    region_frame = features.loc[
                        features.condition.eq(condition)
                        & features.region.eq(region)
                        & features.current_na.eq(int(current))
                    ].set_index("profile_cell_id")
                    sampled_rows = region_frame.loc[sampled_ids[region]].copy()
                    current_parts.append(sampled_rows)
                    labels.extend([region] * len(sampled_rows))
                sample = pd.concat(current_parts, axis=0)
                x, med = _impute_matrix(
                    sample[list(cfg.feature_names)].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)
                )
                y = np.asarray(labels, dtype=str)
                means = {region: x[y == region].mean(axis=0) for region in ["DH", "VH"]}
                shared_cov = LedoitWolf().fit(x).covariance_
                lda_draw = {
                    "means": means,
                    "covs": {"DH": shared_cov, "VH": shared_cov},
                    "median": med,
                    "replicate": rep,
                }
                qda_covs = {}
                for region in ["DH", "VH"]:
                    xr = x[y == region]
                    qda_covs[region] = LedoitWolf().fit(xr).covariance_ if len(xr) >= 2 else shared_cov
                qda_draw = {"means": means, "covs": qda_covs, "median": med, "replicate": rep}
                payload["LDA"][(condition, int(current), "LDA")].append(lda_draw)
                payload["QDA"][(condition, int(current), "QDA")].append(qda_draw)

        for classifier in ["LDA", "QDA"]:
            for current in cfg.currents_na:
                summary_rows.append({
                    "condition": condition,
                    "current_na": int(current),
                    "classifier": classifier,
                    "bootstrap_reps": reps,
                    "n_DH_complete_cells": len(cells_by_region["DH"]),
                    "n_VH_complete_cells": len(cells_by_region["VH"]),
                    "synchronized_profile_resampling": True,
                })

    registry_path = paths["tables"] / "stage33_ds_joint_profile_bootstrap.pkl"
    with registry_path.open("wb") as handle:
        pickle.dump(payload, handle, protocol=pickle.HIGHEST_PROTOCOL)
    summary_frame = pd.DataFrame(summary_rows)
    atomic_to_csv(summary_frame, paths["tables"] / "stage33_ds_joint_profile_bootstrap_summary.csv")
    summary = {
        "stage": "joint_whole_cell_profile_bootstrap",
        "status": "PASS",
        "bootstrap_reps": reps,
        "conditions": sorted(requested),
        "sampling_unit": payload["sampling_unit"],
        "classifier_models": ["shrinkage_LDA", "shrinkage_QDA"],
        "n_registry_scopes": int(len(summary_frame)),
        "n_new_ODE_simulations": 0,
        "registry": str(registry_path),
    }
    atomic_write_json(summary, cfg.out / "stage33_ds_joint_profile_bootstrap_run_summary.json")
    return summary


def _load_profile_bootstrap_payload(cfg: Stage33Config) -> tuple[dict, str]:
    paths = cfg.ensure_dirs()
    joint = paths["tables"] / "stage33_ds_joint_profile_bootstrap.pkl"
    if joint.exists():
        with joint.open("rb") as handle:
            return pickle.load(handle), "joint_whole_cell_profile_bootstrap"
    legacy = paths["tables"] / "stage33_experimental_classifier_bootstrap.pkl"
    if not legacy.exists():
        raise FileNotFoundError("No classifier bootstrap registry is available")
    with legacy.open("rb") as handle:
        return pickle.load(handle), "legacy_current_specific_independent_bootstrap"

def _prepare_bootstrap_draws(payload: dict, condition: str, current: int, classifier: str) -> dict[str, np.ndarray] | None:
    classifier = classifier.upper()
    draws = payload.get(classifier, {}).get((_normalize_condition(condition), int(current), classifier), [])
    if not draws:
        return None
    means_dh = np.asarray([d["means"]["DH"] for d in draws], dtype=float)
    means_vh = np.asarray([d["means"]["VH"] for d in draws], dtype=float)
    cov_dh = np.asarray([d["covs"]["DH"] for d in draws], dtype=float)
    cov_vh = np.asarray([d["covs"]["VH"] for d in draws], dtype=float)
    medians = np.asarray([d["median"] for d in draws], dtype=float)
    inv_dh = np.asarray([np.linalg.pinv(c, rcond=1e-10) for c in cov_dh])
    inv_vh = np.asarray([np.linalg.pinv(c, rcond=1e-10) for c in cov_vh])

    def stable_logdet(covs: np.ndarray) -> np.ndarray:
        values = []
        for cov in covs:
            sign, logdet = np.linalg.slogdet(cov)
            if sign <= 0 or not np.isfinite(logdet):
                jitter = max(float(np.nanmedian(np.diag(cov))), 1.0) * 1e-9
                sign, logdet = np.linalg.slogdet(cov + np.eye(cov.shape[0]) * jitter)
            values.append(float(logdet))
        return np.asarray(values, dtype=float)

    return {
        "means_DH": means_dh,
        "means_VH": means_vh,
        "inv_DH": inv_dh,
        "inv_VH": inv_vh,
        "logdet_DH": stable_logdet(cov_dh),
        "logdet_VH": stable_logdet(cov_vh),
        "medians": medians,
    }


def _bootstrap_margin_matrix(x: np.ndarray, prepared: dict[str, np.ndarray], expected: str, chunk: int = 128) -> np.ndarray:
    expected = str(expected).upper()
    other = "VH" if expected == "DH" else "DH"
    results = []
    n_draws = prepared["medians"].shape[0]
    constant = x.shape[1] * math.log(2.0 * math.pi)
    for start in range(0, len(x), chunk):
        xx = np.asarray(x[start:start + chunk], dtype=float)
        expanded = np.broadcast_to(xx[:, None, :], (len(xx), n_draws, xx.shape[1])).copy()
        expanded = np.where(np.isfinite(expanded), expanded, prepared["medians"][None, :, :])
        delta_e = expanded - prepared[f"means_{expected}"][None, :, :]
        delta_o = expanded - prepared[f"means_{other}"][None, :, :]
        q_e = np.einsum("nbi,bij,nbj->nb", delta_e, prepared[f"inv_{expected}"], delta_e)
        q_o = np.einsum("nbi,bij,nbj->nb", delta_o, prepared[f"inv_{other}"], delta_o)
        ll_e = -0.5 * (q_e + prepared[f"logdet_{expected}"][None, :] + constant)
        ll_o = -0.5 * (q_o + prepared[f"logdet_{other}"][None, :] + constant)
        results.append(ll_e - ll_o)
    return np.vstack(results) if results else np.empty((0, n_draws))


def _bootstrap_profile_score_predictions(
    cfg: Stage33Config,
    selected: pd.DataFrame,
    output_prefix: str,
) -> dict:
    """Score selected prediction rows against cell-level bootstrap classifiers.

    This is CPU-only.  It uses the existing 1,000-draw LDA/QDA registries and
    aggregates their current-wise discriminant margins at the source-profile level.
    """
    paths = cfg.ensure_dirs()
    if selected.empty:
        raise RuntimeError(f"No prediction rows supplied for {output_prefix}")
    selected = selected.copy().reset_index(drop=True)
    selected["target_condition"] = selected.target_condition.map(_normalize_condition)
    selected["expected_phenotype"] = selected.expected_phenotype.astype(str).str.upper()
    payload, bootstrap_sampling = _load_profile_bootstrap_payload(cfg)
    radius = read_csv(paths["tables"] / "stage33_ds_acceptance_radius_registry.csv")
    weight_lookup = _profile_weight_lookup(radius)
    feature_names = list(payload.get("feature_names", cfg.feature_names))
    columns = _feature_columns(selected, feature_names)
    valid = _bool_series(selected, "simulation_ok", True) & _bool_series(selected, "physical_sanity_pass", True)

    profile_rows: list[dict[str, Any]] = []
    cache: dict[tuple[str, int, str], dict[str, np.ndarray] | None] = {}
    group_keys = ["operator_family", "operator_point_id", "target_condition", "source_configuration_id", "expected_phenotype"]
    optional = ["sensitivity_lambda", "gki_sweep_value", "base_role", "base_operator_point_id"]
    for keys, group in selected.groupby(group_keys, sort=False):
        family, point_id, condition, source_id, expected = keys
        group = group.sort_values("target_current_na").drop_duplicates("target_current_na", keep="first")
        for classifier in ["LDA", "QDA"]:
            margins_by_current: list[np.ndarray] = []
            weights: list[float] = []
            n_valid = 0
            for idx, row in group.iterrows():
                if not bool(valid.loc[idx]):
                    continue
                current = int(row.target_current_na)
                key = (_normalize_condition(condition), current, classifier)
                if key not in cache:
                    cache[key] = _prepare_bootstrap_draws(payload, condition, current, classifier)
                prepared = cache[key]
                if prepared is None:
                    continue
                x = np.asarray([[float(row.get(col, np.nan)) for col in columns]], dtype=float)
                margins_by_current.append(_bootstrap_margin_matrix(x, prepared, str(expected))[0])
                weights.append(weight_lookup.get((_normalize_condition(condition), current, str(expected).upper()), 1.0 / len(cfg.currents_na)))
                n_valid += 1
            if not margins_by_current:
                continue
            matrix = np.vstack(margins_by_current)
            w = np.asarray(weights, dtype=float)
            w = w / w.sum() if w.sum() > 0 else np.full(len(w), 1.0 / len(w))
            equal = np.nanmean(matrix, axis=0)
            reliability = np.nansum(w[:, None] * matrix, axis=0)
            base = {
                "operator_family": family,
                "operator_point_id": point_id,
                "target_condition": _normalize_condition(condition),
                "source_configuration_id": source_id,
                "expected_phenotype": str(expected).upper(),
                "n_currents_used": int(n_valid),
                "profile_complete_six_currents": bool(n_valid == 6),
                "classifier": classifier,
            }
            for extra in optional:
                if extra in group:
                    base[extra] = group[extra].iloc[0]
            for weighting, margins in [
                ("equal_current", equal),
                ("expected_region_cv_radius_reliability", reliability),
            ]:
                profile_rows.append({
                    **base,
                    "profile_weighting": weighting,
                    "bootstrap_draws": int(len(margins)),
                    "bootstrap_expected_region_probability": float(np.mean(margins > 0)),
                    "bootstrap_profile_margin_median": float(np.median(margins)),
                    "bootstrap_profile_margin_q05": float(np.quantile(margins, 0.05)),
                    "bootstrap_profile_margin_q95": float(np.quantile(margins, 0.95)),
                })
    profiles = pd.DataFrame(profile_rows)
    if profiles.empty:
        raise RuntimeError(f"Bootstrap scoring produced no source-profile rows for {output_prefix}")

    thresholds = read_csv(paths["tables"] / "stage33_ds_experimental_profile_thresholds.csv")
    thresholds["classifier_key"] = thresholds.classifier.astype(str).str.extract(r"(LDA|QDA)", expand=False).str.upper()
    thresholds["profile_weighting_key"] = thresholds.profile_weighting.replace({
        "expected_region_information_weighted": "expected_region_cv_radius_reliability",
    })
    profiles = profiles.merge(
        thresholds[["condition", "classifier_key", "profile_weighting_key", "abstain_absolute_margin_threshold"]],
        left_on=["target_condition", "classifier", "profile_weighting"],
        right_on=["condition", "classifier_key", "profile_weighting_key"],
        how="left",
    )
    profiles["bootstrap_expected_region_majority"] = profiles.bootstrap_expected_region_probability > 0.5
    profiles["bootstrap_expected_region_95pct_robust"] = profiles.bootstrap_profile_margin_q05 > 0
    profiles["bootstrap_profile_abstain"] = profiles.bootstrap_profile_margin_median.abs() < profiles.abstain_absolute_margin_threshold

    summary_rows: list[dict[str, Any]] = []
    summary_keys = ["operator_family", "operator_point_id", "target_condition", "expected_phenotype", "classifier", "profile_weighting"]
    for keys, group in profiles.groupby(summary_keys, sort=False):
        summary_rows.append({
            **dict(zip(summary_keys, keys)),
            "n_sources": int(group.source_configuration_id.nunique()),
            "complete_source_fraction": float(group.profile_complete_six_currents.mean()),
            "mean_expected_region_probability": float(group.bootstrap_expected_region_probability.mean()),
            "source_fraction_probability_gt_0_5": float((group.bootstrap_expected_region_probability > 0.5).mean()),
            "source_fraction_q05_positive": float((group.bootstrap_profile_margin_q05 > 0).mean()),
            "source_fraction_nonabstain_expected": float(((~group.bootstrap_profile_abstain) & group.bootstrap_expected_region_majority).mean()),
        })
    summary_df = pd.DataFrame(summary_rows)
    atomic_to_csv(profiles, paths["tables"] / f"{output_prefix}_bootstrap_source_profiles.csv")
    atomic_to_csv(summary_df, paths["tables"] / f"{output_prefix}_bootstrap_phenotype_scores.csv")
    return {
        "output_prefix": output_prefix,
        "n_unique_candidate_points": int(selected.operator_point_id.nunique()),
        "n_source_profile_rows": int(len(profiles)),
        "classifiers": ["LDA", "QDA"],
        "bootstrap_sampling": bootstrap_sampling,
        "n_new_ODE_simulations": 0,
    }


def bootstrap_candidate_profiles(cfg: Stage33Config) -> dict:
    paths = cfg.ensure_dirs()
    candidate_path = paths["tables"] / "stage33_ds_candidate_registry.csv"
    if not candidate_path.exists():
        raise FileNotFoundError("Run the no-new-ODE rescore phase before bootstrap candidate scoring")
    candidates = read_csv(candidate_path)
    wanted = set(candidates.operator_point_id.astype(str))
    if not wanted:
        raise RuntimeError("Candidate registry is empty")
    frames = []
    for info in discover_convergence_checkpoints(cfg):
        frame = pd.read_csv(info.path, low_memory=False)
        frame = frame.loc[frame.operator_point_id.astype(str).isin(wanted)].copy()
        if frame.empty:
            continue
        frame["scramble"] = info.scramble
        frames.append(frame)
    selected = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
    result = _bootstrap_profile_score_predictions(cfg, selected, "stage33_ds_bootstrap_candidate")
    result.update({"stage": "bootstrap_candidate_profile_scoring", "status": "PASS"})
    atomic_write_json(result, cfg.out / "stage33_ds_bootstrap_summary.json")
    return result


def bootstrap_targeted_outputs(cfg: Stage33Config) -> dict:
    """Bootstrap-score targeted audits already present on disk; no new ODE calls."""
    paths = cfg.ensure_dirs()
    targets = [
        ("stage33_ds_exact_old_MFA", paths["tables"] / "stage33_ds_exact_old_MFA_predictions.csv.gz"),
        ("stage33_ds_MFA_sensitivity_ray", paths["tables"] / "stage33_ds_MFA_sensitivity_ray_predictions.csv.gz"),
        ("stage33_ds_BARIUM_zero_sweep", paths["tables"] / "stage33_ds_BARIUM_zero_sweep_predictions.csv.gz"),
    ]
    completed = []
    for prefix, path in targets:
        if not path.exists():
            continue
        completed.append(_bootstrap_profile_score_predictions(cfg, pd.read_csv(path, low_memory=False), prefix))
    if not completed:
        raise FileNotFoundError("No targeted prediction file exists; run old-mfa and/or mfa-ray first")
    summary = {
        "stage": "bootstrap_targeted_profile_scoring",
        "status": "PASS",
        "completed": completed,
        "n_new_ODE_simulations": 0,
    }
    atomic_write_json(summary, cfg.out / "stage33_ds_targeted_bootstrap_summary.json")
    return summary


def _find_old_mfa_point(cfg: Stage33Config, allow_approximate_fallback: bool = False) -> dict[str, Any]:
    """Resolve the exact saved Stage-3.2 preferred MFA point when possible.

    The three active coordinates must be recovered from saved Stage-3.2 products.
    Documented approximate factors are never substituted without an explicit flag.
    """
    preferred_names = [
        "stage32_preferred_shared_operator_full_final.csv",
        "stage32_preferred_shared_operator_full_final_reconstructed.csv",
        "stage32_preferred_shared_operator_by_hypothesis_full_final.csv",
        "stage32_preferred_shared_operator_by_hypothesis_full_final_reconstructed.csv",
    ]
    score_names = [
        "stage32_shared_operator_scores_full_final.csv",
        "stage32_shared_operator_scores_full_final_reconstructed.csv",
        "stage32_best_shared_point_per_family_full_final.csv",
        "stage32_best_shared_point_per_family_full_final_reconstructed.csv",
    ]
    desired_family = "rhoAlpha_x_Pkgap_x_kappa"
    active = set(_family_by_name(desired_family).active)
    diagnostics: list[str] = []

    for name in preferred_names:
        path = find_file(cfg.stage31_32, [name], required=False)
        if path is None:
            continue
        frame = read_csv(path)
        condition_col = next((c for c in ["target_condition", "condition", "experiment"] if c in frame), None)
        subset = frame.copy()
        if condition_col:
            subset = subset.loc[subset[condition_col].map(_normalize_condition).eq("MFA")]
        if "operator_family" in subset:
            exact_family = subset.loc[subset.operator_family.astype(str).eq(desired_family)]
            if len(exact_family):
                subset = exact_family
        if subset.empty:
            diagnostics.append(f"{path}: no MFA/{desired_family} row")
            continue

        row = subset.iloc[0]
        point_id = str(row.get("operator_point_id", ""))
        values: dict[str, float] = {}
        for coordinate in COORDINATES:
            if coordinate in row and pd.notna(row[coordinate]):
                values[coordinate] = float(row[coordinate])

        score_source = ""
        if not active.issubset(values):
            for score_name in score_names:
                score_path = find_file(cfg.stage31_32, [score_name], required=False)
                if score_path is None:
                    continue
                scores = read_csv(score_path)
                hit = pd.DataFrame()
                if point_id and "operator_point_id" in scores:
                    hit = scores.loc[scores.operator_point_id.astype(str).eq(point_id)]
                if hit.empty and "operator_family" in scores:
                    candidates = scores.loc[scores.operator_family.astype(str).eq(desired_family)].copy()
                    cond = next((c for c in ["target_condition", "condition", "experiment"] if c in candidates), None)
                    if cond:
                        candidates = candidates.loc[candidates[cond].map(_normalize_condition).eq("MFA")]
                    if len(candidates) == 1:
                        hit = candidates
                if hit.empty:
                    continue
                score_row = hit.iloc[0]
                for coordinate in COORDINATES:
                    if coordinate in score_row and pd.notna(score_row[coordinate]):
                        values[coordinate] = float(score_row[coordinate])
                score_source = str(score_path)
                if active.issubset(values):
                    break

        if not active.issubset(values):
            diagnostics.append(
                f"{path}: active coordinates missing after score-table recovery: {sorted(active - set(values))}"
            )
            continue

        point = {c: 0.0 if c == "gate_midpoint_shift_mM" else 1.0 for c in COORDINATES}
        point.update(values)
        point.update({
            "operator_family": desired_family,
            "source_table": str(path),
            "coordinate_score_table": score_source,
            "coordinate_source": "exact_stage32_saved_preferred_operator",
            "stage32_operator_point_id": point_id,
        })
        return point

    if not allow_approximate_fallback:
        detail = "; ".join(diagnostics[-4:]) if diagnostics else "no recognized preferred table was found"
        raise FileNotFoundError(
            "The exact saved Stage-3.2 preferred MFA operator could not be resolved. "
            "Do not substitute approximate factors silently. Diagnostic: " + detail
        )
    point = DEFAULT_OLD_MFA.copy()
    point.update({
        "source_table": "",
        "coordinate_score_table": "",
        "coordinate_source": "documented_approximate_fallback_explicitly_approved",
        "stage32_operator_point_id": "",
    })
    return point

def _load_primary_sources_profiles(cfg: Stage33Config) -> tuple[pd.DataFrame, pd.DataFrame]:
    paths = cfg.ensure_dirs()
    sources = read_csv(paths["tables"] / "stage33_realized_core_source_manifest.csv")
    profiles = read_csv(paths["tables"] / "stage33_frozen_source_current_profiles.csv")
    sources = sources.drop_duplicates("source_configuration_id")
    profiles = profiles.loc[profiles.source_configuration_id.isin(set(sources.source_configuration_id))].copy()
    return sources, profiles


def _baseline_metrics_lookup(cfg: Stage33Config) -> dict[tuple[str, int], dict]:
    path = cfg.out / "tables" / "stage33_realized_core_CONTROL_metrics.csv"
    if not path.exists():
        return {}
    frame = read_csv(path)
    return {(str(r.source_configuration_id), int(r.target_current_na)): r.to_dict() for _, r in frame.iterrows()}


def _family_by_name(name: str) -> OperatorFamily:
    lookup = _family_lookup()
    if name not in lookup:
        raise KeyError(f"Unknown Stage-3.3 family: {name}")
    return lookup[name]


def _simulate_targeted_point(
    cfg: Stage33Config,
    family: OperatorFamily,
    point: dict[str, Any],
    sources: pd.DataFrame,
    profiles: pd.DataFrame,
    point_id: str,
    point_type: str,
) -> pd.DataFrame:
    source_lookup = {str(r.source_configuration_id): r.to_dict() for _, r in sources.iterrows()}
    baseline_lookup = _baseline_metrics_lookup(cfg)
    rows = []
    for sid, pg in profiles.groupby("source_configuration_id"):
        sid = str(sid)
        if sid not in source_lookup:
            continue
        source = source_lookup[sid]
        for _, stim in pg.iterrows():
            current = int(stim.target_current_na)
            params = set_stimulation(source, float(stim.Kbath_middle_mM), float(stim.epsilon_effective_stim))
            transformed = apply_effective_operator(params, point)
            base = {
                "source_configuration_id": sid,
                "parent_configuration_id": source.get("parent_configuration_id", sid),
                "source_origin": source.get("source_origin", ""),
                "expected_phenotype": str(source.get("expected_phenotype", "")).upper(),
                "analysis_panel": source.get("analysis_panel", "primary"),
                "target_current_na": current,
                "operator_family": family.name,
                "target_condition": family.target_condition,
                "operator_point_id": point_id,
                "operator_point_type": point_type,
                **{c: point.get(c, 0.0 if c == "gate_midpoint_shift_mM" else 1.0) for c in COORDINATES},
            }
            try:
                _, metrics = simulate_metrics(transformed, family.target_condition, current, cfg.simulation_dt_ms)
                baseline = baseline_lookup.get((sid, current), {})
                rows.append({
                    **base, **metrics, "simulation_ok": True,
                    "post_operator_direction_fraction": _post_operator_direction(baseline, metrics, family) if baseline else np.nan,
                    "error": "",
                })
            except Exception as exc:
                rows.append({**base, "simulation_ok": False, "error": f"{type(exc).__name__}: {exc}"})
    return pd.DataFrame(rows)


def _write_targeted_outputs(cfg: Stage33Config, prefix: str, raw: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    paths = cfg.ensure_dirs()
    registry = load_stage2_registry(cfg)
    radius = acceptance_radius_table(cfg)
    raw = raw.copy()
    raw["scramble"] = -1
    rescored = rescore_prediction_frame(raw, registry, radius, list(cfg.feature_names))
    source_profiles = aggregate_source_profiles(rescored)
    current = aggregate_current_phenotype(rescored)
    phenotype = aggregate_phenotype_point_scores(source_profiles)
    rescored.to_csv(paths["tables"] / f"{prefix}_predictions.csv.gz", index=False, compression="gzip")
    atomic_to_csv(source_profiles, paths["tables"] / f"{prefix}_source_profiles.csv")
    atomic_to_csv(current, paths["tables"] / f"{prefix}_current_phenotype.csv")
    atomic_to_csv(phenotype, paths["tables"] / f"{prefix}_phenotype_scores.csv")
    return rescored, source_profiles, phenotype


def run_exact_old_mfa_audit(cfg: Stage33Config, resume: bool = False, allow_approximate_fallback: bool = False) -> dict:
    paths = cfg.ensure_dirs()
    point = _find_old_mfa_point(cfg, allow_approximate_fallback=allow_approximate_fallback)
    family = _family_by_name(point["operator_family"])
    if family.target_condition != "MFA":
        raise RuntimeError(f"Saved Stage-3.2 point did not resolve to an MFA family: {family}")
    sources, profiles = _load_primary_sources_profiles(cfg)
    design = {
        "operator_family": family.name,
        "coordinates": {c: point.get(c) for c in COORDINATES},
        "coordinate_source": point.get("coordinate_source", ""),
    }
    checkpoint_root, design_signature = _targeted_checkpoint_root(cfg, "exact_old_MFA", design)
    checkpoint = checkpoint_root / "predictions.csv.gz"
    if resume and checkpoint.exists():
        raw = pd.read_csv(checkpoint, low_memory=False)
    else:
        raw = _simulate_targeted_point(cfg, family, point, sources, profiles, "stage32_exact_preferred_MFA", "stage32_exact_reference")
        raw.to_csv(checkpoint, index=False, compression="gzip")
    rescored, source_profiles, phenotype = _write_targeted_outputs(cfg, "stage33_ds_exact_old_MFA", raw)
    shared = rank_shared_scores(_shared_score_table(phenotype))
    atomic_to_csv(shared, paths["tables"] / "stage33_ds_exact_old_MFA_shared_profile_score.csv")
    point_record = {k: v for k, v in point.items() if k != "source_table"}
    point_record["source_table"] = point.get("source_table", "")
    atomic_write_json(point_record, cfg.out / "stage33_ds_exact_old_MFA_point.json")
    summary = {
        "stage": "exact_old_stage32_MFA_point_on_realized_core",
        "status": "PASS",
        "n_sources": int(sources.source_configuration_id.nunique()),
        "n_predictions": int(len(rescored)),
        "n_failures": int((~_bool_series(rescored, "simulation_ok", False)).sum()),
        "operator_family": family.name,
        "coordinate_source": point["coordinate_source"],
        "design_signature": design_signature,
        "checkpoint_namespace": str(checkpoint_root),
        "new_ODE_simulations": int(len(rescored)),
    }
    atomic_write_json(summary, cfg.out / "stage33_ds_exact_old_MFA_summary.json")
    return summary


def _ray_point(endpoint: dict[str, Any], family: OperatorFamily, lam: float) -> dict[str, float]:
    point = {c: 0.0 if c == "gate_midpoint_shift_mM" else 1.0 for c in COORDINATES}
    for coordinate in family.active:
        endpoint_value = float(endpoint[coordinate])
        if coordinate == "gate_midpoint_shift_mM":
            point[coordinate] = float(lam * endpoint_value)
        else:
            point[coordinate] = float(math.exp(lam * math.log(max(endpoint_value, 1e-15))))
    return point


def _rank_targeted_phenotype(frame: pd.DataFrame) -> pd.DataFrame:
    return rank_phenotype_scores(frame)


def _ray_selection_tables(phenotype_scores: pd.DataFrame) -> dict[str, pd.DataFrame]:
    """Select H0, H1 and ordered-H1 points on one fixed operator ray."""
    if phenotype_scores.empty:
        return {"H0": pd.DataFrame(), "H1": pd.DataFrame(), "H1_ordered": pd.DataFrame()}
    shared = rank_shared_scores(_shared_score_table(phenotype_scores))
    h0 = shared.head(1).copy()
    dh = rank_phenotype_scores(phenotype_scores.loc[phenotype_scores.expected_phenotype.eq("DH")]).head(1)
    vh = rank_phenotype_scores(phenotype_scores.loc[phenotype_scores.expected_phenotype.eq("VH")]).head(1)
    h1 = pd.DataFrame()
    if len(dh) and len(vh):
        d, v = dh.iloc[0], vh.iloc[0]
        h1 = pd.DataFrame([{
            "DH_operator_point_id": d.operator_point_id,
            "VH_operator_point_id": v.operator_point_id,
            "lambda_DH": float(d.sensitivity_lambda),
            "lambda_VH": float(v.sensitivity_lambda),
            "biological_order_consistent": bool(float(v.sensitivity_lambda) <= float(d.sensitivity_lambda) + 1e-12),
            "balanced_profile_complete_source_fraction": min(float(d.profile_complete_source_fraction), float(v.profile_complete_source_fraction)),
            "balanced_equal_profile_positive_source_fraction": min(float(d.equal_profile_positive_source_fraction), float(v.equal_profile_positive_source_fraction)),
            "balanced_equal_profile_margin_q20": min(float(d.equal_profile_margin_q20), float(v.equal_profile_margin_q20)),
            "balanced_equal_profile_margin_mean": min(float(d.equal_profile_margin_mean), float(v.equal_profile_margin_mean)),
            "balanced_information_profile_margin_q20": min(float(d.information_profile_margin_q20), float(v.information_profile_margin_q20)),
            "balanced_predictive_ge4_source_fraction": min(float(d.predictive_ge4_source_fraction), float(v.predictive_ge4_source_fraction)),
            "balanced_strict_ge4_source_fraction": min(float(d.strict_ge4_source_fraction), float(v.strict_ge4_source_fraction)),
            "DH_equal_profile_positive_source_fraction": float(d.equal_profile_positive_source_fraction),
            "VH_equal_profile_positive_source_fraction": float(v.equal_profile_positive_source_fraction),
            "DH_equal_profile_margin_q20": float(d.equal_profile_margin_q20),
            "VH_equal_profile_margin_q20": float(v.equal_profile_margin_q20),
            "DH_predictive_ge4_source_fraction": float(d.predictive_ge4_source_fraction),
            "VH_predictive_ge4_source_fraction": float(v.predictive_ge4_source_fraction),
        }])

    dh_all = phenotype_scores.loc[phenotype_scores.expected_phenotype.eq("DH")].copy()
    vh_all = phenotype_scores.loc[phenotype_scores.expected_phenotype.eq("VH")].copy()
    ordered_rows: list[dict[str, Any]] = []
    for _, d in dh_all.iterrows():
        for _, v in vh_all.iterrows():
            ld = float(d.sensitivity_lambda)
            lv = float(v.sensitivity_lambda)
            if lv > ld + 1e-12:
                continue
            ordered_rows.append({
                "DH_operator_point_id": d.operator_point_id,
                "VH_operator_point_id": v.operator_point_id,
                "lambda_DH": ld,
                "lambda_VH": lv,
                "biological_order_consistent": True,
                "balanced_profile_complete_source_fraction": min(float(d.profile_complete_source_fraction), float(v.profile_complete_source_fraction)),
                "balanced_equal_profile_positive_source_fraction": min(float(d.equal_profile_positive_source_fraction), float(v.equal_profile_positive_source_fraction)),
                "balanced_equal_profile_margin_q20": min(float(d.equal_profile_margin_q20), float(v.equal_profile_margin_q20)),
                "balanced_equal_profile_margin_mean": min(float(d.equal_profile_margin_mean), float(v.equal_profile_margin_mean)),
                "balanced_information_profile_margin_q20": min(float(d.information_profile_margin_q20), float(v.information_profile_margin_q20)),
                "balanced_predictive_ge4_source_fraction": min(float(d.predictive_ge4_source_fraction), float(v.predictive_ge4_source_fraction)),
                "balanced_strict_ge4_source_fraction": min(float(d.strict_ge4_source_fraction), float(v.strict_ge4_source_fraction)),
                "DH_equal_profile_positive_source_fraction": float(d.equal_profile_positive_source_fraction),
                "VH_equal_profile_positive_source_fraction": float(v.equal_profile_positive_source_fraction),
                "DH_equal_profile_margin_q20": float(d.equal_profile_margin_q20),
                "VH_equal_profile_margin_q20": float(v.equal_profile_margin_q20),
                "DH_predictive_ge4_source_fraction": float(d.predictive_ge4_source_fraction),
                "VH_predictive_ge4_source_fraction": float(v.predictive_ge4_source_fraction),
            })
    ordered = pd.DataFrame(ordered_rows)
    if len(ordered):
        ordered = ordered.sort_values(
            [
                "balanced_profile_complete_source_fraction",
                "balanced_equal_profile_positive_source_fraction",
                "balanced_equal_profile_margin_q20",
                "balanced_equal_profile_margin_mean",
                "balanced_information_profile_margin_q20",
                "balanced_predictive_ge4_source_fraction",
                "balanced_strict_ge4_source_fraction",
                "lambda_DH",
                "lambda_VH",
            ],
            ascending=[False, False, False, False, False, False, False, True, True],
            kind="stable",
        ).head(1)
    return {"H0": h0, "H1": h1, "H1_ordered": ordered}


def _loso_ray(source_profiles: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    rows: list[dict[str, Any]] = []
    for held_source, held in source_profiles.groupby("source_configuration_id"):
        phenotype = str(held.expected_phenotype.iloc[0]).upper()
        train = source_profiles.loc[source_profiles.source_configuration_id.astype(str).ne(str(held_source))].copy()
        train_ph = aggregate_phenotype_point_scores(train)
        selections = _ray_selection_tables(train_ph)
        chosen: list[tuple[str, str, float]] = []
        if len(selections["H0"]):
            r = selections["H0"].iloc[0]
            chosen.append(("H0_IDENTICAL_MAGNITUDE", str(r.operator_point_id), float(r.get("sensitivity_lambda", np.nan))))
        if len(selections["H1"]):
            r = selections["H1"].iloc[0]
            pid = str(r.DH_operator_point_id if phenotype == "DH" else r.VH_operator_point_id)
            lam = float(r.lambda_DH if phenotype == "DH" else r.lambda_VH)
            chosen.append(("H1_PHENOTYPE_SPECIFIC_MAGNITUDE", pid, lam))
        if len(selections["H1_ordered"]):
            r = selections["H1_ordered"].iloc[0]
            pid = str(r.DH_operator_point_id if phenotype == "DH" else r.VH_operator_point_id)
            lam = float(r.lambda_DH if phenotype == "DH" else r.lambda_VH)
            chosen.append(("H1_ORDERED_VH_MAGNITUDE_LE_DH", pid, lam))
        for hypothesis, selected, selected_lambda in chosen:
            test = held.loc[held.operator_point_id.astype(str).eq(selected)]
            if test.empty:
                continue
            row = test.iloc[0]
            rows.append({
                "held_out_source": held_source,
                "expected_phenotype": phenotype,
                "cv_hypothesis": hypothesis,
                "selected_operator_point_id": selected,
                "selected_lambda": selected_lambda,
                "held_profile_complete": bool(row.profile_complete_expected_currents),
                "held_equal_profile_margin": float(row.equal_current_profile_margin),
                "held_reliability_profile_margin": float(row.reliability_weighted_profile_margin),
                "held_expected_closer": bool(row.equal_current_profile_margin > 0),
                "held_strict_pass_count": int(row.strict_expected_pass_count),
                "held_predictive_pass_count": int(row.predictive_expected_pass_count),
                "held_strict_ge4": bool(row.strict_expected_pass_count >= 4),
                "held_predictive_ge4": bool(row.predictive_expected_pass_count >= 4),
            })
    detail = pd.DataFrame(rows)
    summary_rows: list[dict[str, Any]] = []
    if len(detail):
        for keys, group in detail.groupby(["cv_hypothesis", "expected_phenotype"]):
            summary_rows.append({
                "cv_hypothesis": keys[0],
                "expected_phenotype": keys[1],
                "n_held_out_sources": int(len(group)),
                "complete_fraction": float(group.held_profile_complete.mean()),
                "expected_closer_fraction": float(group.held_expected_closer.mean()),
                "mean_equal_profile_margin": float(group.held_equal_profile_margin.mean()),
                "q20_equal_profile_margin": float(group.held_equal_profile_margin.quantile(0.20)),
                "strict_ge4_fraction": float(group.held_strict_ge4.mean()),
                "predictive_ge4_fraction": float(group.held_predictive_ge4.mean()),
            })
    return detail, pd.DataFrame(summary_rows)


def _loco_ray(rescored: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Leave one current out while selecting H0/H1 magnitudes on the other five."""
    rows: list[dict[str, Any]] = []
    currents = sorted(pd.to_numeric(rescored.target_current_na, errors="raise").astype(int).unique())
    for held_current in currents:
        train_rows = rescored.loc[rescored.target_current_na.ne(held_current)].copy()
        train_profiles = aggregate_source_profiles(train_rows, expected_n_currents=len(currents) - 1)
        train_ph = aggregate_phenotype_point_scores(train_profiles)
        selections = _ray_selection_tables(train_ph)
        test = rescored.loc[rescored.target_current_na.eq(held_current)].copy()
        selection_specs: list[tuple[str, dict[str, str]]] = []
        if len(selections["H0"]):
            r = selections["H0"].iloc[0]
            selection_specs.append(("H0_IDENTICAL_MAGNITUDE", {"DH": str(r.operator_point_id), "VH": str(r.operator_point_id)}))
        if len(selections["H1"]):
            r = selections["H1"].iloc[0]
            selection_specs.append(("H1_PHENOTYPE_SPECIFIC_MAGNITUDE", {"DH": str(r.DH_operator_point_id), "VH": str(r.VH_operator_point_id)}))
        if len(selections["H1_ordered"]):
            r = selections["H1_ordered"].iloc[0]
            selection_specs.append(("H1_ORDERED_VH_MAGNITUDE_LE_DH", {"DH": str(r.DH_operator_point_id), "VH": str(r.VH_operator_point_id)}))
        for hypothesis, point_by_ph in selection_specs:
            for phenotype in ["DH", "VH"]:
                pid = point_by_ph[phenotype]
                group = test.loc[test.expected_phenotype.eq(phenotype) & test.operator_point_id.astype(str).eq(pid)]
                if group.empty:
                    continue
                rows.append({
                    "held_out_current_na": int(held_current),
                    "cv_hypothesis": hypothesis,
                    "expected_phenotype": phenotype,
                    "selected_operator_point_id": pid,
                    "selected_lambda": float(group.sensitivity_lambda.iloc[0]) if "sensitivity_lambda" in group else np.nan,
                    "n_sources": int(group.source_configuration_id.nunique()),
                    "simulation_success_fraction": float(_bool_series(group, "valid_for_profile_score", False).mean()),
                    "expected_closer_fraction": float((pd.to_numeric(group.registry_loglike_margin, errors="coerce") > 0).mean()),
                    "mean_registry_margin": float(pd.to_numeric(group.registry_loglike_margin, errors="coerce").mean()),
                    "strict_expected_pass_fraction": float(group.strict_expected_accepted.mean()),
                    "predictive_expected_pass_fraction": float(group.predictive_expected_accepted.mean()),
                    "strict_expected_specific_fraction": float(group.strict_expected_specific.mean()),
                    "predictive_expected_specific_fraction": float(group.predictive_expected_specific.mean()),
                    "predictive_wrong_region_only_fraction": float(group.predictive_wrong_region_only.mean()),
                })
    detail = pd.DataFrame(rows)
    summary_rows: list[dict[str, Any]] = []
    if len(detail):
        for keys, group in detail.groupby(["cv_hypothesis", "expected_phenotype"]):
            summary_rows.append({
                "cv_hypothesis": keys[0],
                "expected_phenotype": keys[1],
                "n_held_out_currents": int(group.held_out_current_na.nunique()),
                "mean_expected_closer_fraction": float(group.expected_closer_fraction.mean()),
                "mean_registry_margin": float(group.mean_registry_margin.mean()),
                "mean_strict_expected_pass_fraction": float(group.strict_expected_pass_fraction.mean()),
                "mean_predictive_expected_pass_fraction": float(group.predictive_expected_pass_fraction.mean()),
            })
    return detail, pd.DataFrame(summary_rows)


def run_mfa_sensitivity_ray(
    cfg: Stage33Config,
    lambdas: Iterable[float] = DEFAULT_MFA_LAMBDAS,
    resume: bool = False,
    allow_approximate_fallback: bool = False,
) -> dict:
    paths = cfg.ensure_dirs()
    endpoint = _find_old_mfa_point(cfg, allow_approximate_fallback=allow_approximate_fallback)
    family = _family_by_name(endpoint["operator_family"])
    sources, profiles = _load_primary_sources_profiles(cfg)
    frames = []
    lambda_rows = []
    lambda_values = sorted(set(float(x) for x in lambdas))
    ray_design = {
        "operator_family": family.name,
        "endpoint": {c: endpoint.get(c) for c in COORDINATES},
        "coordinate_source": endpoint.get("coordinate_source", ""),
        "lambdas": lambda_values,
    }
    checkpoint_root, design_signature = _targeted_checkpoint_root(cfg, "mfa_sensitivity_ray", ray_design)
    for lam in lambda_values:
        if lam < 0 or lam > 1:
            raise ValueError("MFA sensitivity-ray lambda must lie in [0,1]; this stage interpolates identity to the saved Stage-3.2 endpoint")
        point = _ray_point(endpoint, family, lam)
        point_id = f"stage32_MFA_ray_lambda_{lam:.6f}"
        checkpoint = checkpoint_root / f"lambda_{lam:.6f}.csv.gz"
        if resume and checkpoint.exists():
            frame = pd.read_csv(checkpoint, low_memory=False)
        else:
            frame = _simulate_targeted_point(cfg, family, point, sources, profiles, point_id, "stage32_MFA_sensitivity_ray")
            frame["sensitivity_lambda"] = lam
            frame.to_csv(checkpoint, index=False, compression="gzip")
        if "sensitivity_lambda" not in frame:
            frame["sensitivity_lambda"] = lam
        frames.append(frame)
        lambda_rows.append({"operator_point_id": point_id, "sensitivity_lambda": lam, **point})
    raw = pd.concat(frames, ignore_index=True)
    rescored, source_profiles, phenotype = _write_targeted_outputs(cfg, "stage33_ds_MFA_sensitivity_ray", raw)
    lambda_table = pd.DataFrame(lambda_rows)
    atomic_to_csv(lambda_table, paths["tables"] / "stage33_ds_MFA_sensitivity_ray_points.csv")
    phenotype = _attach_design_columns(phenotype, lambda_table, ["sensitivity_lambda"])
    phenotype["sensitivity_lambda"] = pd.to_numeric(phenotype["sensitivity_lambda"], errors="coerce")
    atomic_to_csv(phenotype, paths["tables"] / "stage33_ds_MFA_sensitivity_ray_phenotype_scores.csv")

    selections = _ray_selection_tables(phenotype)
    shared = _attach_design_columns(
        rank_shared_scores(_shared_score_table(phenotype)),
        lambda_table,
        ["sensitivity_lambda"],
    )
    atomic_to_csv(shared, paths["tables"] / "stage33_ds_MFA_sensitivity_ray_H0_scores.csv")

    summary_rows: list[dict[str, Any]] = []
    if len(selections["H0"]):
        r = selections["H0"].iloc[0]
        lam = float(lambda_table.loc[lambda_table.operator_point_id.eq(r.operator_point_id), "sensitivity_lambda"].iloc[0])
        summary_rows.append({
            "hypothesis": "H0_SAME_DIRECTION_IDENTICAL_MAGNITUDE",
            "operator_family": family.name,
            "lambda_DH": lam,
            "lambda_VH": lam,
            "biological_order_consistent": True,
            "balanced_positive_profile_fraction": float(r.balanced_equal_profile_positive_source_fraction),
            "balanced_profile_margin_q20": float(r.balanced_equal_profile_margin_q20),
            "balanced_profile_margin_mean": float(r.balanced_equal_profile_margin_mean),
            "DH_predictive_ge4_source_fraction": float(r.DH_predictive_ge4_source_fraction),
            "VH_predictive_ge4_source_fraction": float(r.VH_predictive_ge4_source_fraction),
        })
    for key, label in [
        ("H1", "H1_SAME_DIRECTION_DIFFERENT_MAGNITUDE"),
        ("H1_ordered", "H1_ORDERED_VH_MAGNITUDE_LE_DH"),
    ]:
        if len(selections[key]):
            r = selections[key].iloc[0]
            summary_rows.append({
                "hypothesis": label,
                "operator_family": family.name,
                "lambda_DH": float(r.lambda_DH),
                "lambda_VH": float(r.lambda_VH),
                "lambda_VH_over_DH": float(r.lambda_VH / r.lambda_DH) if float(r.lambda_DH) > 0 else np.nan,
                "biological_order_consistent": bool(r.biological_order_consistent),
                "balanced_positive_profile_fraction": float(r.balanced_equal_profile_positive_source_fraction),
                "balanced_profile_margin_q20": float(r.balanced_equal_profile_margin_q20),
                "balanced_profile_margin_mean": float(r.balanced_equal_profile_margin_mean),
                "DH_predictive_ge4_source_fraction": float(r.DH_predictive_ge4_source_fraction),
                "VH_predictive_ge4_source_fraction": float(r.VH_predictive_ge4_source_fraction),
            })
    h0h1 = pd.DataFrame(summary_rows)
    atomic_to_csv(h0h1, paths["tables"] / "stage33_ds_MFA_sensitivity_ray_H0_H1_summary.csv")

    source_profiles = _attach_design_columns(source_profiles, lambda_table, ["sensitivity_lambda"])
    source_profiles["sensitivity_lambda"] = pd.to_numeric(source_profiles["sensitivity_lambda"], errors="coerce")
    loso, loso_summary = _loso_ray(source_profiles)
    atomic_to_csv(loso, paths["tables"] / "stage33_ds_MFA_sensitivity_ray_LOSO.csv")
    atomic_to_csv(loso_summary, paths["tables"] / "stage33_ds_MFA_sensitivity_ray_LOSO_summary.csv")
    rescored = _attach_design_columns(rescored, lambda_table, ["sensitivity_lambda"])
    rescored["sensitivity_lambda"] = pd.to_numeric(rescored["sensitivity_lambda"], errors="coerce")
    loco, loco_summary = _loco_ray(rescored)
    atomic_to_csv(loco, paths["tables"] / "stage33_ds_MFA_sensitivity_ray_LOCO.csv")
    atomic_to_csv(loco_summary, paths["tables"] / "stage33_ds_MFA_sensitivity_ray_LOCO_summary.csv")

    summary = {
        "stage": "MFA_fixed_direction_differential_sensitivity_ray",
        "status": "PASS",
        "operator_family": family.name,
        "coordinate_source": endpoint["coordinate_source"],
        "n_lambdas": int(lambda_table.sensitivity_lambda.nunique()),
        "lambda_min": float(lambda_table.sensitivity_lambda.min()),
        "lambda_max": float(lambda_table.sensitivity_lambda.max()),
        "n_sources": int(sources.source_configuration_id.nunique()),
        "n_predictions": int(len(rescored)),
        "n_failures": int((~_bool_series(rescored, "simulation_ok", False)).sum()),
        "design_signature": design_signature,
        "checkpoint_namespace": str(checkpoint_root),
        "new_ODE_simulations": int(len(rescored)),
        "nested_source_crossvalidation": "leave-one-source-out; operator magnitude selected inside each fold",
        "nested_current_crossvalidation": "leave-one-current-out; operator magnitude selected on the other five currents",
        "interpretation": "lambda=0 is identity; lambda=1 is the saved Stage-3.2 MFA endpoint; no per-source or per-current tuning",
    }
    atomic_write_json(summary, cfg.out / "stage33_ds_MFA_sensitivity_ray_summary.json")
    return summary


def _point_lookup_from_phenotype_scores(cfg: Stage33Config) -> pd.DataFrame:
    path = cfg.out / "tables" / "stage33_ds_point_phenotype_profiles.csv.gz"
    frame = pd.read_csv(path, low_memory=False)
    cols = ["operator_family", "operator_point_id", "target_condition", "scramble", *[c for c in COORDINATES if c in frame]]
    return frame[cols].drop_duplicates("operator_point_id")


def _select_barium_base_points(cfg: Stage33Config, top_families: int = 2) -> pd.DataFrame:
    paths = cfg.ensure_dirs()
    h0 = read_csv(paths["tables"] / "stage33_ds_H0_shared_point_by_family.csv")
    h0 = h0.loc[h0.target_condition.map(_normalize_condition).eq("BARIUM")].copy()
    h0 = rank_shared_scores(h0).head(top_families)
    h2 = read_csv(paths["tables"] / "stage33_ds_H2_same_family_separate_points.csv")
    lookup = _point_lookup_from_phenotype_scores(cfg).set_index("operator_point_id")
    rows = []
    for _, r in h0.iterrows():
        family = str(r.operator_family)
        point_ids = [("H0_SHARED", str(r.operator_point_id))]
        h2row = h2.loc[h2.operator_family.eq(family) & h2.target_condition.map(_normalize_condition).eq("BARIUM")]
        if len(h2row):
            h = h2row.iloc[0]
            point_ids.extend([("H2_DH", str(h.DH_operator_point_id)), ("H2_VH", str(h.VH_operator_point_id))])
        for role, pid in point_ids:
            if pid not in lookup.index:
                continue
            point = lookup.loc[pid]
            if isinstance(point, pd.DataFrame):
                point = point.iloc[0]
            rows.append({
                "base_role": role, "base_operator_point_id": pid,
                "operator_family": family,
                **{c: float(point.get(c, 0.0 if c == "gate_midpoint_shift_mM" else 1.0)) for c in COORDINATES},
            })
    return pd.DataFrame(rows).drop_duplicates(["operator_family", *COORDINATES])


def run_barium_exact_zero_sweep(
    cfg: Stage33Config,
    gki_grid: Iterable[float] = DEFAULT_GKI_GRID,
    top_families: int = 2,
    resume: bool = False,
) -> dict:
    paths = cfg.ensure_dirs()
    bases = _select_barium_base_points(cfg, top_families)
    if bases.empty:
        raise RuntimeError("No leading BARIUM base points were available; run rescore first")
    sources, profiles = _load_primary_sources_profiles(cfg)
    gki_values = sorted(set(float(x) for x in gki_grid))
    barium_design = {
        "top_families": int(top_families),
        "base_points": bases.to_dict(orient="records"),
        "gki_grid": gki_values,
    }
    checkpoint_root, design_signature = _targeted_checkpoint_root(cfg, "barium_zero_sweep", barium_design)
    frames = []
    design_rows = []
    for bidx, base in bases.reset_index(drop=True).iterrows():
        family = _family_by_name(str(base.operator_family))
        for gki in gki_values:
            if gki < 0:
                raise ValueError("gki_factor cannot be negative")
            point = {c: float(base.get(c, 0.0 if c == "gate_midpoint_shift_mM" else 1.0)) for c in COORDINATES}
            point["gki_factor"] = gki
            point_id = f"{family.name}:zero_sweep:b{bidx}:gki_{gki:.9g}"
            checkpoint = checkpoint_root / f"base_{bidx:02d}_gki_{gki:.9g}.csv.gz"
            if resume and checkpoint.exists():
                frame = pd.read_csv(checkpoint, low_memory=False)
            else:
                frame = _simulate_targeted_point(cfg, family, point, sources, profiles, point_id, "BARIUM_exact_zero_near_zero_sweep")
                frame["gki_sweep_value"] = gki
                frame["base_role"] = base.base_role
                frame["base_operator_point_id"] = base.base_operator_point_id
                frame.to_csv(checkpoint, index=False, compression="gzip")
            for column, value in [("gki_sweep_value", gki), ("base_role", base.base_role), ("base_operator_point_id", base.base_operator_point_id)]:
                if column not in frame:
                    frame[column] = value
            frames.append(frame)
            design_rows.append({"operator_point_id": point_id, "gki_sweep_value": gki, "base_role": base.base_role, "base_operator_point_id": base.base_operator_point_id, "operator_family": family.name, **point})
    raw = pd.concat(frames, ignore_index=True)
    rescored, source_profiles, phenotype = _write_targeted_outputs(cfg, "stage33_ds_BARIUM_zero_sweep", raw)
    design = pd.DataFrame(design_rows)
    atomic_to_csv(design, paths["tables"] / "stage33_ds_BARIUM_zero_sweep_points.csv")
    phenotype = _attach_design_columns(
        phenotype,
        design,
        ["gki_sweep_value", "base_role", "base_operator_point_id"],
    )
    phenotype["gki_sweep_value"] = pd.to_numeric(phenotype["gki_sweep_value"], errors="coerce")
    atomic_to_csv(phenotype, paths["tables"] / "stage33_ds_BARIUM_zero_sweep_phenotype_scores.csv")
    saturation_rows = []
    for keys, group in phenotype.groupby(["operator_family", "base_role", "base_operator_point_id", "expected_phenotype"]):
        family, role, base_id, phenotype_name = keys
        zero = group.loc[np.isclose(group.gki_sweep_value, 0.0)]
        near = group.loc[np.isclose(group.gki_sweep_value, 1e-3)]
        if zero.empty or near.empty:
            continue
        z, n = zero.iloc[0], near.iloc[0]
        saturation_rows.append({
            "operator_family": family, "base_role": role, "base_operator_point_id": base_id,
            "expected_phenotype": phenotype_name,
            "zero_equal_profile_margin_mean": float(z.equal_profile_margin_mean),
            "gki_1e3_equal_profile_margin_mean": float(n.equal_profile_margin_mean),
            "zero_minus_1e3_margin": float(z.equal_profile_margin_mean - n.equal_profile_margin_mean),
            "zero_predictive_ge4_source_fraction": float(z.predictive_ge4_source_fraction),
            "gki_1e3_predictive_ge4_source_fraction": float(n.predictive_ge4_source_fraction),
            "zero_minus_1e3_predictive_ge4": float(z.predictive_ge4_source_fraction - n.predictive_ge4_source_fraction),
        })
    saturation = pd.DataFrame(saturation_rows)
    atomic_to_csv(saturation, paths["tables"] / "stage33_ds_BARIUM_zero_saturation_summary.csv")
    summary = {
        "stage": "BARIUM_exact_zero_near_zero_Kir_sweep",
        "status": "PASS",
        "n_base_points": int(len(bases)),
        "n_gki_values": int(len(gki_values)),
        "n_sources": int(sources.source_configuration_id.nunique()),
        "n_predictions": int(len(rescored)),
        "n_failures": int((~_bool_series(rescored, "simulation_ok", False)).sum()),
        "design_signature": design_signature,
        "checkpoint_namespace": str(checkpoint_root),
        "new_ODE_simulations": int(len(rescored)),
        "caveat": "This is a direct CONTROL-to-BARIUM diagnostic. The final causal combined-perturbation analysis remains sequential after MFA is frozen.",
    }
    atomic_write_json(summary, cfg.out / "stage33_ds_BARIUM_zero_sweep_summary.json")
    return summary


def _read_records_if_exists(path: Path) -> list[dict[str, Any]]:
    if not path.exists():
        return []
    return read_csv(path).replace({np.nan: None}).to_dict(orient="records")


def _markdown_table(frame: pd.DataFrame, columns: list[str], max_rows: int = 12) -> str:
    if frame.empty:
        return "_Not yet available._\n"
    cols = [c for c in columns if c in frame]
    if not cols:
        return "_Table exists but requested summary columns are absent._\n"
    view = frame[cols].head(max_rows).copy()
    def fmt(value: Any) -> str:
        if pd.isna(value):
            return ""
        if isinstance(value, (float, np.floating)):
            return f"{float(value):.5g}"
        return str(value).replace("|", "\\|")
    lines = ["| " + " | ".join(cols) + " |", "|" + "|".join(["---"] * len(cols)) + "|"]
    for _, row in view.iterrows():
        lines.append("| " + " | ".join(fmt(row[c]) for c in cols) + " |")
    return "\n".join(lines) + "\n"


def build_review_packet(cfg: Stage33Config) -> dict:
    """Assemble a review packet without changing any model or search decision."""
    paths = cfg.ensure_dirs()
    tables = paths["tables"]
    files = {
        "H0_preferred": tables / "stage33_ds_H0_preferred_shared_point.csv",
        "H1_preferred_sampled": tables / "stage33_ds_H1_preferred_sampled_direction.csv",
        "H1_ordered_preferred_sampled": tables / "stage33_ds_H1_ordered_preferred_sampled_direction.csv",
        "H2_preferred": tables / "stage33_ds_H2_preferred_same_family.csv",
        "H3_best": tables / "stage33_ds_H3_phenotype_specific_best.csv",
        "hypothesis_comparison": tables / "stage33_ds_hypothesis_comparison.csv",
        "bootstrap_candidates": tables / "stage33_ds_bootstrap_candidate_bootstrap_phenotype_scores.csv",
        "exact_old_MFA_shared": tables / "stage33_ds_exact_old_MFA_shared_profile_score.csv",
        "exact_old_MFA_phenotype": tables / "stage33_ds_exact_old_MFA_phenotype_scores.csv",
        "MFA_ray_H0_H1": tables / "stage33_ds_MFA_sensitivity_ray_H0_H1_summary.csv",
        "MFA_ray_LOSO": tables / "stage33_ds_MFA_sensitivity_ray_LOSO_summary.csv",
        "MFA_ray_LOCO": tables / "stage33_ds_MFA_sensitivity_ray_LOCO_summary.csv",
        "MFA_ray_bootstrap": tables / "stage33_ds_MFA_sensitivity_ray_bootstrap_phenotype_scores.csv",
        "BARIUM_zero_scores": tables / "stage33_ds_BARIUM_zero_sweep_phenotype_scores.csv",
        "BARIUM_zero_saturation": tables / "stage33_ds_BARIUM_zero_saturation_summary.csv",
        "BARIUM_zero_bootstrap": tables / "stage33_ds_BARIUM_zero_sweep_bootstrap_phenotype_scores.csv",
    }
    missing_core = [str(files[name]) for name in [
        "H0_preferred", "H1_preferred_sampled", "H1_ordered_preferred_sampled",
        "H2_preferred", "H3_best", "hypothesis_comparison",
    ] if not files[name].exists()]
    if missing_core:
        raise FileNotFoundError(
            "The no-new-ODE hypothesis rescore is incomplete. Missing: " + ", ".join(missing_core)
        )
    packet = {
        "version": DS_VERSION,
        "purpose": (
            "Freeze the final heavy-search architecture only after comparing H0-H3 under "
            "strict chi-square, empirical predictive-radius, whole-profile, bootstrap, LOSO and LOCO criteria."
        ),
        "available_sections": {name: path.exists() for name, path in files.items()},
        "tables": {name: _read_records_if_exists(path) for name, path in files.items()},
        "nonnegotiable_constraints": [
            "one intrinsic source across six currents",
            "frozen source-specific stimulation profile",
            "no per-source or per-current operator tuning",
            "fixed chi-square criterion retained as strict benchmark",
            "empirical LOO-CV radius retained as predictive compatibility, not a silent replacement",
            "source-equal primary weighting; lineage remains sensitivity metadata",
            "H1 permits phenotype-level magnitude only; no source-specific susceptibility",
            "BARIUM zero sweep is diagnostic; final combined perturbation remains sequential after MFA freeze",
        ],
        "heavy_search_status": "REVIEW_REQUIRED_NOT_AUTOMATICALLY_APPROVED",
    }
    json_path = cfg.out / "stage33_ds_review_packet.json"
    atomic_write_json(packet, json_path)

    comparison = read_csv(files["hypothesis_comparison"])
    md = [
        "# Stage 3.3.6 differential-sensitivity review packet",
        "",
        "This document is generated from saved Stage-3.3.5 convergence predictions and the explicitly approved targeted audits. It does not approve a final heavy search automatically.",
        "",
        "## Sampled convergence-space H0-H3 comparison",
        "",
        _markdown_table(
            comparison,
            ["target_condition", "hypothesis", "DH_family", "VH_family", "balanced_positive_profile_fraction", "balanced_profile_margin_q20", "balanced_profile_margin_mean", "ray_cosine", "VH_over_DH_magnitude", "status"],
            max_rows=20,
        ),
    ]
    if files["MFA_ray_H0_H1"].exists():
        md += ["", "## Exact Stage-3.2 MFA direction: H0/H1 magnitude comparison", "", _markdown_table(
            read_csv(files["MFA_ray_H0_H1"]),
            ["hypothesis", "operator_family", "lambda_DH", "lambda_VH", "lambda_VH_over_DH", "biological_order_consistent", "balanced_positive_profile_fraction", "balanced_profile_margin_q20", "balanced_profile_margin_mean", "DH_predictive_ge4_source_fraction", "VH_predictive_ge4_source_fraction"],
            max_rows=10,
        )]
    if files["MFA_ray_LOSO"].exists():
        md += ["", "## MFA ray leave-one-source-out", "", _markdown_table(
            read_csv(files["MFA_ray_LOSO"]),
            ["cv_hypothesis", "expected_phenotype", "n_held_out_sources", "expected_closer_fraction", "q20_equal_profile_margin", "strict_ge4_fraction", "predictive_ge4_fraction"],
            max_rows=20,
        )]
    if files["MFA_ray_LOCO"].exists():
        md += ["", "## MFA ray leave-one-current-out", "", _markdown_table(
            read_csv(files["MFA_ray_LOCO"]),
            ["cv_hypothesis", "expected_phenotype", "n_held_out_currents", "mean_expected_closer_fraction", "mean_registry_margin", "mean_strict_expected_pass_fraction", "mean_predictive_expected_pass_fraction"],
            max_rows=20,
        )]
    if files["BARIUM_zero_saturation"].exists():
        md += ["", "## BARIUM exact-zero versus 10^-3 Kir saturation", "", _markdown_table(
            read_csv(files["BARIUM_zero_saturation"]),
            ["operator_family", "base_role", "expected_phenotype", "zero_minus_1e3_margin", "zero_minus_1e3_predictive_ge4"],
            max_rows=30,
        )]
    md += [
        "",
        "## Decision boundary",
        "",
        "Do not launch the final heavy search until the H0-H3 comparison, exact old-MFA audit, ordered H1 ray, LOSO/LOCO results and bootstrap profile classification have been reviewed together. The heavy search should then freeze one of the prespecified architectures rather than selecting flexibility after seeing its result.",
        "",
    ]
    md_path = cfg.out / "stage33_ds_review_summary.md"
    md_path.write_text("\n".join(md))
    return {
        "stage": "differential_sensitivity_review_packet",
        "status": "PASS",
        "json": str(json_path),
        "markdown": str(md_path),
        "heavy_search_status": packet["heavy_search_status"],
    }

