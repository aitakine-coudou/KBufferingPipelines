#!/usr/bin/env python3
"""Rerun legacy downstream analyses on the corrected complete-data ensemble.

This script deliberately avoids the invalid Stage-1 acceptance/evaluation tables.
It uses:
  * Stage-2 structurally robust, resolved accepted configurations;
  * Stage-1 raw model-derived trajectories/metrics and decoded parameters;
  * the complete regional uncertainty registry.

Stages are run independently so expensive identifiability work can be piloted and resumed.
"""
from __future__ import annotations

import argparse
import json
import math
import pickle
import time
import traceback
from pathlib import Path
from typing import Any, Iterable

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.spatial.distance import pdist

from astrodeg.config import (
    CURRENTS_NA,
    ROBUST_MECHANISM_NAMES,
    STATE_SENSITIVE_MECHANISM_NAMES,
    PipelineConfig,
)
from astrodeg.external import add_kiani_tags
from astrodeg.identifiability import db_profile, fim, prediction_profile, setp
from astrodeg.metrics import mahal, robust_standardize, trajectory_metrics
from astrodeg.model import ModelOptions, simulate
from astrodeg import plots


BOOL_TRUE = {"true", "1", "1.0", "yes"}
HIDDEN_KO_COLUMNS = [
    "Ko_pred_peak_depolarization_mV",
    "Ko_pred_decay_tau_s",
    "Ko_pred_undershoot_magnitude_mV",
    "Ko_pred_final_mV",
]


def as_bool_value(value: Any) -> bool:
    return str(value).strip().lower() in BOOL_TRUE


def as_bool(series: pd.Series) -> pd.Series:
    return series.astype(str).str.strip().str.lower().isin(BOOL_TRUE)


def ensure_dirs(root: Path) -> tuple[Path, Path, Path]:
    tables = root / "tables"
    figures = root / "figures"
    logs = root / "logs"
    for path in (root, tables, figures, logs):
        path.mkdir(parents=True, exist_ok=True)
    return tables, figures, logs


def load_registry(path: Path) -> dict:
    with path.open("rb") as handle:
        registry = pickle.load(handle)
    if not isinstance(registry, dict):
        raise RuntimeError(f"Registry is not a dictionary: {type(registry)}")
    return registry


def registry_entry(registry: dict, condition: str, current_na: int, scope: str) -> dict:
    condition = str(condition).upper()
    scope_key = "pooled" if str(scope).upper() == "POOLED" else str(scope).upper()
    key = (condition, int(current_na), scope_key)
    if key not in registry:
        raise KeyError(f"Missing uncertainty registry entry: {key!r}")
    value = registry[key]
    required = {"feature_names", "cov", "pairwise_threshold", "acceptance_threshold_primary"}
    missing = required - set(value)
    if missing:
        raise RuntimeError(f"Registry entry {key!r} missing: {sorted(missing)}")
    feature_names = [str(x) for x in value["feature_names"]]
    covariance = np.asarray(value["cov"], dtype=float)
    if covariance.shape != (len(feature_names), len(feature_names)):
        raise RuntimeError(
            f"Registry feature/covariance mismatch for {key!r}: "
            f"{len(feature_names)} names vs {covariance.shape}"
        )
    return {
        "key": key,
        "feature_names": feature_names,
        "cov": covariance,
        "pairwise_threshold": float(value["pairwise_threshold"]),
        "acceptance_threshold": float(value["acceptance_threshold_primary"]),
    }


def merge_missing_columns(left: pd.DataFrame, right: pd.DataFrame, keys: list[str]) -> pd.DataFrame:
    if left.duplicated(keys).any():
        raise RuntimeError(f"Left table contains duplicate keys: {keys}")
    if right.duplicated(keys).any():
        raise RuntimeError(f"Right table contains duplicate keys: {keys}")
    missing = [column for column in right.columns if column not in left.columns]
    before = len(left)
    out = left.merge(right[keys + missing], on=keys, how="left", validate="one_to_one")
    if len(out) != before:
        raise RuntimeError("Merge changed the row count.")
    return out


def build_scope_manifest(ensemble: pd.DataFrame) -> pd.DataFrame:
    rows: list[dict] = []
    for _, row in ensemble.iterrows():
        experiment = str(row["experiment"]).upper()
        if experiment == "CONTROL":
            scopes = ["POOLED"]
        else:
            scopes = []
            if as_bool_value(row.get("DH_accepted", False)):
                scopes.append("DH")
            if as_bool_value(row.get("VH_accepted", False)):
                scopes.append("VH")
        if not scopes:
            raise RuntimeError(f"No accepted scope for {row['configuration_id']}")
        for scope in scopes:
            rows.append({
                "configuration_id": row["configuration_id"],
                "db_file": row["db_file"],
                "trial_number": int(row["trial_number"]),
                "experiment": experiment,
                "current_na": int(row["current_na"]),
                "acceptance_scope": scope,
                "objective": float(row["objective"]),
            })
    return pd.DataFrame(rows)


def prepare_ensemble(stage1: Path, stage2: Path, tables: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    robust_path = stage2 / "structural" / "structurally_robust_resolved_manifest_enriched.csv"
    raw_path = stage1 / "tables" / "screen_worker_raw_results.csv"
    params_path = stage1 / "tables" / "screened_trial_parameters_decoded.csv"
    for path in (robust_path, raw_path, params_path):
        if not path.exists():
            raise FileNotFoundError(path)
    robust = pd.read_csv(robust_path)
    raw = pd.read_csv(raw_path)
    params = pd.read_csv(params_path)
    keys = ["db_file", "trial_number"]
    ensemble = merge_missing_columns(robust, raw, keys)
    ensemble = merge_missing_columns(ensemble, params, keys)
    if not as_bool(ensemble["structural_analysis_resolved"]).all():
        raise RuntimeError("Prepared ensemble contains structurally unresolved rows.")
    if not as_bool(ensemble["structural_robust_resolved"]).all():
        raise RuntimeError("Prepared ensemble contains structurally non-robust rows.")
    if not as_bool(ensemble["physical_sanity_for_downstream"]).all():
        raise RuntimeError("Prepared ensemble contains physical-sanity failures.")
    if ensemble["configuration_id"].duplicated().any():
        raise RuntimeError("Prepared ensemble contains duplicate configuration IDs.")
    ensemble.to_csv(tables / "corrected_downstream_ensemble.csv", index=False)
    scope_manifest = build_scope_manifest(ensemble)
    scope_manifest.to_csv(tables / "corrected_downstream_scope_manifest.csv", index=False)
    print(f"Prepared corrected downstream ensemble: {len(ensemble)} configurations")
    print(f"Prepared scope manifest: {len(scope_manifest)} scope rows")
    return ensemble, scope_manifest


def load_prepared(tables: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    ensemble_path = tables / "corrected_downstream_ensemble.csv"
    scope_path = tables / "corrected_downstream_scope_manifest.csv"
    if not ensemble_path.exists() or not scope_path.exists():
        raise FileNotFoundError("Run the prepare stage first.")
    return pd.read_csv(ensemble_path), pd.read_csv(scope_path)


def stage_kiani(ensemble: pd.DataFrame, tables: Path, figures: Path) -> None:
    required = {"gki", "Pkgap", "Ko_pred_peak_depolarization_mV", "Ko_pred_rise_slope_mV_per_s"}
    missing = required - set(ensemble.columns)
    if missing:
        raise RuntimeError(f"Kiani analysis missing columns: {sorted(missing)}")
    tagged, thresholds = add_kiani_tags(ensemble)
    tagged.to_csv(tables / "kiani_qualitative_tags_corrected.csv", index=False)
    thresholds.to_csv(tables / "kiani_qualitative_classifier_thresholds_corrected.csv", index=False)
    plots.kiani(tagged, figures / "kiani_qualitative")
    print("Kiani qualitative analogue analysis complete.")


def feature_matrix(group: pd.DataFrame, feature_names: list[str]) -> np.ndarray:
    columns = [f"V_{name}" for name in feature_names]
    missing = set(columns) - set(group.columns)
    if missing:
        raise RuntimeError(f"Missing model voltage-feature columns: {sorted(missing)}")
    return group[columns].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)


def mechanism_matrix(group: pd.DataFrame, names: Iterable[str]) -> np.ndarray:
    columns = [f"stim_{name}" for name in names]
    missing = set(columns) - set(group.columns)
    if missing:
        raise RuntimeError(f"Missing mechanism columns: {sorted(missing)}")
    return group[columns].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)


def corrected_pairwise_group(group: pd.DataFrame, uncertainty: dict) -> pd.DataFrame:
    """Vectorized pairwise classification within one condition/current/scope."""
    n = len(group)
    if n < 2:
        return pd.DataFrame()
    F = feature_matrix(group, uncertainty["feature_names"])
    robust = mechanism_matrix(group, ROBUST_MECHANISM_NAMES)
    state = mechanism_matrix(group, STATE_SENSITIVE_MECHANISM_NAMES)
    Rz, _ = robust_standardize(robust)
    Sz, _ = robust_standardize(state)
    hidden = group[HIDDEN_KO_COLUMNS].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)
    Hz, _ = robust_standardize(hidden)
    threshold = float(uncertainty["pairwise_threshold"])
    ia, ib = np.triu_indices(n, k=1)

    # Voltage-feature Mahalanobis distance. Use a vectorized path when all
    # features are finite; preserve the original pairwise finite-mask behavior
    # as a fallback when any values are missing.
    if np.isfinite(F).all() and np.isfinite(uncertainty["cov"]).all():
        inverse = np.linalg.pinv(uncertainty["cov"], rcond=1e-10)
        dF = pdist(F, metric="mahalanobis", VI=inverse)
        n_features = np.full(len(dF), F.shape[1], dtype=int)
    else:
        distances = []
        counts = []
        for a, b in zip(ia, ib):
            distance, count = mahal(F[a], F[b], uncertainty["cov"])
            distances.append(distance)
            counts.append(count)
        dF = np.asarray(distances, dtype=float)
        n_features = np.asarray(counts, dtype=int)

    dR = pdist(Rz, metric="euclidean") if Rz.shape[1] else np.zeros(len(ia))
    dS = pdist(Sz, metric="euclidean") if Sz.shape[1] else np.zeros(len(ia))
    dH = pdist(Hz, metric="euclidean") if Hz.shape[1] else np.full(len(ia), np.nan)
    same_voltage = np.isfinite(dF) & (dF <= threshold)
    hidden_similar = np.isfinite(dH) & (dH <= 2.0)
    category = np.full(len(ia), "parameter_redundancy_or_practical_nonidentifiability", dtype=object)
    category[~same_voltage] = "different_observable_function"
    category[same_voltage & np.isfinite(dH) & (dH > 2.0)] = (
        "observational_equivalence_hidden_Ko_prediction_divergence"
    )
    category[
        same_voltage & ~(np.isfinite(dH) & (dH > 2.0)) & ((dR >= 2.0) | (dS >= 2.0))
    ] = "model_internal_functional_degeneracy_candidate_not_cell_level_validated"

    ids = group["configuration_id"].astype(str).to_numpy()
    dbs = group["db_file"].astype(str).to_numpy()
    trials = group["trial_number"].astype(int).to_numpy()
    return pd.DataFrame({
        "configuration_a": ids[ia],
        "configuration_b": ids[ib],
        "db_file_a": dbs[ia],
        "db_file_b": dbs[ib],
        "trial_number_a": trials[ia],
        "trial_number_b": trials[ib],
        "dF_mahalanobis": dF,
        "dF_threshold": threshold,
        "n_features": n_features,
        "dM_robust": dR,
        "dM_state_sensitive": dS,
        "dKo_model_internal": dH,
        "same_voltage_within_experimental_uncertainty": same_voltage,
        "Ko_model_internal_similar": hidden_similar,
        "degeneracy_category": category,
    })


def stage_pairwise(
    ensemble: pd.DataFrame,
    scope_manifest: pd.DataFrame,
    registry: dict,
    tables: Path,
    figures: Path,
    max_per_scope: int,
) -> None:
    lookup = ensemble.set_index("configuration_id", drop=False)
    outputs: list[pd.DataFrame] = []
    group_summary: list[dict] = []
    grouped = scope_manifest.groupby(["experiment", "current_na", "acceptance_scope"], sort=True)
    for number, ((experiment, current_na, scope), manifest_group) in enumerate(grouped, start=1):
        ids = manifest_group["configuration_id"].astype(str).tolist()
        group = lookup.loc[ids].copy().reset_index(drop=True)
        group = group.sort_values(["objective", "configuration_id"], kind="stable")
        if max_per_scope and len(group) > max_per_scope:
            group = group.head(max_per_scope)
        uncertainty = registry_entry(registry, experiment, int(current_na), scope)
        result = corrected_pairwise_group(group, uncertainty)
        if not result.empty:
            result["experiment"] = str(experiment).upper()
            result["current_na"] = int(current_na)
            result["acceptance_scope"] = str(scope).upper()
            result["uncertainty_registry_key"] = repr(uncertainty["key"])
            result["feature_names"] = ",".join(uncertainty["feature_names"])
            outputs.append(result)
        group_summary.append({
            "experiment": str(experiment).upper(),
            "current_na": int(current_na),
            "acceptance_scope": str(scope).upper(),
            "n_configurations": len(group),
            "n_pairs": len(result),
        })
        print(
            f"pairwise group {number}/{len(grouped)}: "
            f"{experiment} {current_na} {scope} | configs={len(group)} pairs={len(result)}",
            flush=True,
        )
    pairs = pd.concat(outputs, ignore_index=True) if outputs else pd.DataFrame()
    pairs.to_csv(tables / "pairwise_degeneracy_classification_corrected.csv", index=False)
    pd.DataFrame(group_summary).to_csv(tables / "pairwise_group_summary_corrected.csv", index=False)
    plots.pairwise(pairs, figures / "pairwise_corrected")
    if not pairs.empty:
        counts = (
            pairs.groupby(["experiment", "acceptance_scope", "degeneracy_category"])
            .size().reset_index(name="n")
        )
        for (experiment, scope), group in counts.groupby(["experiment", "acceptance_scope"]):
            fig, ax = plt.subplots(figsize=(10, 4.8))
            ax.bar(range(len(group)), group["n"].to_numpy())
            ax.set_xticks(range(len(group)))
            ax.set_xticklabels(group["degeneracy_category"], rotation=28, ha="right")
            ax.set_ylabel("pair count")
            ax.set_title(f"Corrected pairwise categories: {experiment} / {scope}")
            fig.tight_layout()
            out = figures / "pairwise_corrected"
            out.mkdir(parents=True, exist_ok=True)
            fig.savefig(out / f"pairwise_counts_{experiment}_{scope}.png", dpi=180)
            plt.close(fig)
    print(f"Corrected pairwise analysis complete: {len(pairs)} pairs")


def select_pairs_for_plot(pairs: pd.DataFrame, n_pairs: int) -> pd.DataFrame:
    candidates = pairs[
        pairs["degeneracy_category"].eq(
            "model_internal_functional_degeneracy_candidate_not_cell_level_validated"
        )
    ].sort_values(["dM_robust", "dM_state_sensitive"], ascending=False)
    selected: list[pd.Series] = []
    used_configs: set[str] = set()
    used_groups: set[tuple] = set()
    # First pass: diversify across experiment/current/scope.
    for _, row in candidates.iterrows():
        group_key = (row["experiment"], int(row["current_na"]), row["acceptance_scope"])
        if group_key in used_groups:
            continue
        if row["configuration_a"] in used_configs or row["configuration_b"] in used_configs:
            continue
        selected.append(row)
        used_groups.add(group_key)
        used_configs.update([row["configuration_a"], row["configuration_b"]])
        if len(selected) >= n_pairs:
            break
    # Second pass: fill remaining slots.
    if len(selected) < n_pairs:
        selected_keys = {(r["configuration_a"], r["configuration_b"]) for r in selected}
        for _, row in candidates.iterrows():
            pair_key = (row["configuration_a"], row["configuration_b"])
            if pair_key in selected_keys:
                continue
            if row["configuration_a"] in used_configs or row["configuration_b"] in used_configs:
                continue
            selected.append(row)
            selected_keys.add(pair_key)
            used_configs.update([row["configuration_a"], row["configuration_b"]])
            if len(selected) >= n_pairs:
                break
    return pd.DataFrame(selected)


def stage_selected_pairs(ensemble: pd.DataFrame, tables: Path, figures: Path, n_pairs: int, dt_ms: float) -> None:
    pair_path = tables / "pairwise_degeneracy_classification_corrected.csv"
    if not pair_path.exists():
        raise FileNotFoundError("Run the pairwise stage first.")
    pairs = pd.read_csv(pair_path)
    selected = select_pairs_for_plot(pairs, n_pairs)
    if selected.empty:
        raise RuntimeError("No corrected functional-degeneracy candidate pairs were found.")
    lookup = {str(row["configuration_id"]): row.to_dict() for _, row in ensemble.iterrows()}
    output_dir = figures / "selected_pairs_corrected"
    output_dir.mkdir(parents=True, exist_ok=True)
    records: list[dict] = []
    for index, row in selected.reset_index(drop=True).iterrows():
        a_id = str(row["configuration_a"])
        b_id = str(row["configuration_b"])
        record = row.to_dict()
        try:
            sim_a = simulate(lookup[a_id], ModelOptions(), dt_ms=dt_ms)
            sim_b = simulate(lookup[b_id], ModelOptions(), dt_ms=dt_ms)
            figure_path = output_dir / f"pair_{index + 1}.png"
            plots.selected_pair(sim_a, sim_b, a_id, b_id, figure_path)
            record["figure"] = str(figure_path)
            record["simulation_error"] = ""
        except Exception as exc:
            record["figure"] = ""
            record["simulation_error"] = f"{type(exc).__name__}: {exc}"
        records.append(record)
        print(f"selected pair {index + 1}/{len(selected)}", flush=True)
    pd.DataFrame(records).to_csv(tables / "selected_degeneracy_pairs_corrected.csv", index=False)
    print("Corrected selected-pair overlays complete.")


def aligned_local_sensitivity(
    row: dict,
    parameters: Iterable[str],
    relative_step: float,
    dt_ms: float,
    feature_names: list[str],
) -> tuple[pd.DataFrame, pd.DataFrame]:
    baseline = dict(row)
    rows: list[dict] = []
    columns: list[tuple[str, np.ndarray]] = []
    for parameter in parameters:
        value = float(baseline.get(parameter, baseline.get("Pkgap", np.nan)))
        if not np.isfinite(value) or value == 0:
            continue
        try:
            low = value * math.exp(-relative_step)
            high = value * math.exp(relative_step)
            low_metrics = trajectory_metrics(
                simulate(setp(baseline, parameter, low), ModelOptions(), dt_ms=dt_ms),
                baseline["experiment"], int(baseline["current_na"]),
            )
            high_metrics = trajectory_metrics(
                simulate(setp(baseline, parameter, high), ModelOptions(), dt_ms=dt_ms),
                baseline["experiment"], int(baseline["current_na"]),
            )
            sensitivity = (
                np.asarray([high_metrics.get(f"V_{name}", np.nan) for name in feature_names], dtype=float)
                - np.asarray([low_metrics.get(f"V_{name}", np.nan) for name in feature_names], dtype=float)
            ) / (2 * relative_step)
            for feature, value_s in zip(feature_names, sensitivity):
                rows.append({
                    "parameter": parameter,
                    "feature": feature,
                    "dfeature_dlogparam": value_s,
                    "base_value": value,
                })
            columns.append((parameter, sensitivity))
        except Exception as exc:
            rows.append({
                "parameter": parameter,
                "feature": "__ERROR__",
                "dfeature_dlogparam": np.nan,
                "base_value": value,
                "error": f"{type(exc).__name__}: {exc}",
            })
    matrix = pd.DataFrame(
        np.column_stack([values for _, values in columns]) if columns else np.empty((len(feature_names), 0)),
        index=feature_names,
        columns=[name for name, _ in columns],
    )
    return pd.DataFrame(rows), matrix


def stage_identifiability(
    ensemble: pd.DataFrame,
    scope_manifest: pd.DataFrame,
    registry: dict,
    cfg: PipelineConfig,
    tables: Path,
    figures: Path,
    logs: Path,
    top_per_db: int,
    dt_ms: float,
    limit: int | None,
    resume: bool,
) -> None:
    sources = (
        ensemble.sort_values(["db_file", "objective", "configuration_id"], kind="stable")
        .groupby("db_file", group_keys=False)
        .head(top_per_db)
        .reset_index(drop=True)
    )
    if limit is not None:
        sources = sources.head(limit).copy()
    sources.to_csv(tables / "identifiability_source_manifest_corrected.csv", index=False)
    status_path = tables / "identifiability_status_corrected.csv"
    sensitivity_path = tables / "local_feature_sensitivities_corrected.csv"
    eigen_path = tables / "FIM_eigenspectra_corrected.csv"
    loading_path = tables / "FIM_mode_loadings_corrected.csv"
    if resume and status_path.exists():
        status = pd.read_csv(status_path)
        completed = set(status["configuration_id"].astype(str))
        sensitivity_records = pd.read_csv(sensitivity_path).to_dict("records") if sensitivity_path.exists() else []
        eigen_records = pd.read_csv(eigen_path).to_dict("records") if eigen_path.exists() else []
        loading_records = pd.read_csv(loading_path).to_dict("records") if loading_path.exists() else []
        status_records = status.to_dict("records")
    else:
        completed = set()
        sensitivity_records: list[dict] = []
        eigen_records: list[dict] = []
        loading_records: list[dict] = []
        status_records: list[dict] = []
    scope_lookup = scope_manifest.groupby("configuration_id")["acceptance_scope"].apply(list).to_dict()
    started = time.time()
    pending = sources[~sources["configuration_id"].astype(str).isin(completed)]
    for count, (_, row) in enumerate(pending.iterrows(), start=1):
        config_id = str(row["configuration_id"])
        item_started = time.time()
        record = {
            "configuration_id": config_id,
            "db_file": row["db_file"],
            "trial_number": int(row["trial_number"]),
            "experiment": str(row["experiment"]).upper(),
            "current_na": int(row["current_na"]),
            "status": "error",
            "error": "",
        }
        try:
            scopes = scope_lookup[config_id]
            first_uncertainty = registry_entry(
                registry, row["experiment"], int(row["current_na"]), scopes[0]
            )
            feature_names = first_uncertainty["feature_names"]
            sensitivities, matrix = aligned_local_sensitivity(
                row.to_dict(), cfg.sensitivity_parameters, cfg.sensitivity_relative_step,
                dt_ms, feature_names,
            )
            sensitivities["configuration_id"] = config_id
            sensitivities["db_file"] = row["db_file"]
            sensitivities["experiment"] = str(row["experiment"]).upper()
            sensitivities["current_na"] = int(row["current_na"])
            sensitivities["feature_basis"] = ",".join(feature_names)
            sensitivity_records.extend(sensitivities.to_dict("records"))
            for scope in scopes:
                uncertainty = registry_entry(
                    registry, row["experiment"], int(row["current_na"]), scope
                )
                if uncertainty["feature_names"] != feature_names:
                    raise RuntimeError("Feature basis differs between accepted scopes.")
                eigen, loadings = fim(matrix, uncertainty["cov"])
                for frame in (eigen, loadings):
                    frame["configuration_id"] = config_id
                    frame["db_file"] = row["db_file"]
                    frame["experiment"] = str(row["experiment"]).upper()
                    frame["current_na"] = int(row["current_na"])
                    frame["acceptance_scope"] = str(scope).upper()
                    frame["uncertainty_registry_key"] = repr(uncertainty["key"])
                eigen_records.extend(eigen.to_dict("records"))
                loading_records.extend(loadings.to_dict("records"))
            record["status"] = "success"
        except Exception as exc:
            record["error"] = f"{type(exc).__name__}: {exc}"
            (logs / "identifiability_errors_corrected.log").open("a").write(
                f"{config_id}\n{traceback.format_exc()}\n"
            )
        status_records.append(record)
        pd.DataFrame(sensitivity_records).to_csv(sensitivity_path, index=False)
        pd.DataFrame(eigen_records).to_csv(eigen_path, index=False)
        pd.DataFrame(loading_records).to_csv(loading_path, index=False)
        pd.DataFrame(status_records).to_csv(status_path, index=False)
        elapsed = time.time() - started
        mean = elapsed / count
        eta = mean * (len(pending) - count)
        print(
            f"identifiability: {count}/{len(pending)} | last={time.time()-item_started:.2f}s "
            f"| mean={mean:.2f}s/config | ETA={eta/3600:.2f}h | {record['status']}",
            flush=True,
        )
    sensitivities = pd.DataFrame(sensitivity_records)
    eigen = pd.DataFrame(eigen_records)
    plots.ident(eigen, sensitivities, pd.DataFrame(), figures / "identifiability_corrected")
    print("Corrected identifiability analysis complete.")


def stage_profiles(stage1: Path, stage2: Path, cfg: PipelineConfig, tables: Path, figures: Path) -> None:
    raw = pd.read_csv(stage1 / "tables" / "screen_worker_raw_results.csv")
    rescore = pd.read_csv(stage2 / "tables" / "evaluation_ensemble_complete_data_rescore.csv")
    all_screen = merge_missing_columns(rescore, raw, ["db_file", "trial_number"])
    long_rows: list[pd.DataFrame] = []
    for scope, column in [
        ("POOLED", "pooled_normalized_distance"),
        ("DH", "DH_normalized_distance"),
        ("VH", "VH_normalized_distance"),
    ]:
        if column not in all_screen.columns:
            continue
        if scope == "POOLED":
            subset = all_screen[all_screen["experiment"].astype(str).str.upper().eq("CONTROL")].copy()
        else:
            subset = all_screen[all_screen["experiment"].astype(str).str.upper().isin(["MFA", "BARIUM"])].copy()
        subset["acceptance_scope"] = scope
        subset["scope_normalized_distance"] = pd.to_numeric(subset[column], errors="coerce")
        long_rows.append(subset)
    long_screen = pd.concat(long_rows, ignore_index=True)
    profile_records: list[pd.DataFrame] = []
    prediction_records: list[pd.DataFrame] = []
    for (db_file, scope), group in long_screen.groupby(["db_file", "acceptance_scope"]):
        for parameter in cfg.sensitivity_parameters:
            if parameter not in group.columns:
                continue
            profile = db_profile(group, parameter, "scope_normalized_distance", cfg.profile_bins)
            if not profile.empty:
                profile["db_file"] = db_file
                profile["acceptance_scope"] = scope
                profile["experiment"] = str(group.iloc[0]["experiment"]).upper()
                profile["current_na"] = int(group.iloc[0]["current_na"])
                profile_records.append(profile)
        # Prediction profiles are model-derived and need not be duplicated by scope.
        if scope in ("POOLED", "DH"):
            for parameter in cfg.sensitivity_parameters:
                if parameter not in group.columns:
                    continue
                pred = prediction_profile(
                    group, parameter,
                    [
                        "Ko_pred_peak_depolarization_mV",
                        "Ko_pred_decay_tau_s",
                        "stim_current_log10_kir_over_gap",
                        "stim_log10_local_uptake_over_spatial_export",
                    ],
                    cfg.profile_bins,
                )
                if not pred.empty:
                    pred["db_file"] = db_file
                    pred["experiment"] = str(group.iloc[0]["experiment"]).upper()
                    pred["current_na"] = int(group.iloc[0]["current_na"])
                    prediction_records.append(pred)
    profiles = pd.concat(profile_records, ignore_index=True) if profile_records else pd.DataFrame()
    predictions = pd.concat(prediction_records, ignore_index=True) if prediction_records else pd.DataFrame()
    profiles.to_csv(tables / "database_profile_likelihoods_corrected.csv", index=False)
    predictions.to_csv(tables / "prediction_profiles_corrected.csv", index=False)
    if not profiles.empty:
        strength = (
            profiles.groupby(["experiment", "acceptance_scope", "parameter"])
            .agg(max_delta_profile=("delta_profile", "max"), median_profile_min=("profile_min", "median"))
            .reset_index()
        )
        strength.to_csv(tables / "profile_constraint_strength_corrected.csv", index=False)
        pivot = strength.pivot_table(
            index=["experiment", "acceptance_scope"], columns="parameter",
            values="max_delta_profile", aggfunc="median"
        )
        fig, ax = plt.subplots(figsize=(12, max(4, 0.7 * len(pivot))))
        im = ax.imshow(pivot.to_numpy(dtype=float), aspect="auto")
        ax.set_xticks(range(len(pivot.columns)))
        ax.set_xticklabels(pivot.columns, rotation=55, ha="right")
        ax.set_yticks(range(len(pivot.index)))
        ax.set_yticklabels([f"{a}/{b}" for a, b in pivot.index])
        ax.set_title("Corrected profile-likelihood constraint strength")
        plt.colorbar(im, ax=ax, label="maximum Δ normalized-distance profile")
        fig.tight_layout()
        out = figures / "identifiability_corrected"
        out.mkdir(parents=True, exist_ok=True)
        fig.savefig(out / "profile_constraint_strength.png", dpi=180)
        plt.close(fig)
    print("Corrected database and prediction profiles complete.")


def heatmap_from_pivot(pivot: pd.DataFrame, title: str, ylabel: str, path: Path, fmt: str = ".2f") -> None:
    if pivot.empty:
        return
    fig, ax = plt.subplots(figsize=(1.1 * max(6, len(pivot.columns)), 0.75 * max(4, len(pivot.index))))
    values = pivot.to_numpy(dtype=float)
    image = ax.imshow(values, aspect="auto")
    ax.set_xticks(range(len(pivot.columns)))
    ax.set_xticklabels(pivot.columns)
    ax.set_yticks(range(len(pivot.index)))
    ax.set_yticklabels(pivot.index)
    for i in range(values.shape[0]):
        for j in range(values.shape[1]):
            if np.isfinite(values[i, j]):
                ax.text(j, i, format(values[i, j], fmt), ha="center", va="center", fontsize=8)
    ax.set_title(title)
    ax.set_ylabel(ylabel)
    plt.colorbar(image, ax=ax)
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=180)
    plt.close(fig)


def stage_replacement_figures(stage2: Path, figures: Path) -> None:
    tables = stage2 / "tables"
    output = figures / "corrected_replacements"
    output.mkdir(parents=True, exist_ok=True)
    anchor = pd.read_csv(tables / "operator_biological_anchor_summary.csv")
    global_shared = pd.read_csv(tables / "operator_global_shared_best.csv")
    loo = pd.read_csv(tables / "operator_leave_one_out_summary.csv")
    # Three evidence levels in one comparison table/figure.
    evidence_rows = []
    for label, frame, value_column in [
        ("biological_anchor", anchor, "pass_fraction"),
        ("global_shared", global_shared, "pass_fraction"),
        ("leave_one_configuration_out", loo, "heldout_pass_fraction"),
    ]:
        temp = frame[["target_condition", "operator_family", "region", value_column]].copy()
        temp = temp.rename(columns={value_column: "pass_fraction"})
        temp["evidence_level"] = label
        evidence_rows.append(temp)
    evidence = pd.concat(evidence_rows, ignore_index=True)
    evidence.to_csv(tables / "corrected_no_refit_replacement_summary.csv", index=False)
    for condition, group in evidence.groupby("target_condition"):
        pivot = group.pivot_table(
            index=["operator_family", "region"], columns="evidence_level",
            values="pass_fraction", aggfunc="first"
        )
        heatmap_from_pivot(
            pivot, f"Corrected pharmacology evidence: {condition}",
            "operator family / region", output / f"pharmacology_evidence_{condition}.png"
        )
    loo_stim = pd.read_csv(tables / "stimulation_leave_one_configuration_out.csv")
    loo_stim["heldout_source_current_na"] = pd.to_numeric(loo_stim["heldout_source_current_na"], errors="coerce")
    loo_stim["target_current_na"] = pd.to_numeric(loo_stim["target_current_na"], errors="coerce")
    cross = loo_stim.groupby(["heldout_source_current_na", "target_current_na"])["heldout_accepted"].mean().unstack()
    cross.to_csv(tables / "corrected_cross_current_leave_one_out_matrix.csv")
    heatmap_from_pivot(
        cross, "Corrected leave-one-configuration-out cross-current pass fraction",
        "source current (nA)", output / "cross_current_leave_one_out.png"
    )
    nominal = pd.read_csv(tables / "stimulation_nominal_anchor_detail.csv")
    source_map = pd.read_csv(tables / "operator_source_manifest.csv")[["configuration_id", "current_na"]]
    nominal = nominal.merge(source_map, on="configuration_id", how="left", validate="many_to_one")
    nominal_cross = nominal.groupby(["current_na", "target_current_na"])["accepted"].mean().unstack()
    nominal_cross.to_csv(tables / "corrected_cross_current_nominal_anchor_matrix.csv")
    heatmap_from_pivot(
        nominal_cross, "Corrected nominal-anchor cross-current pass fraction",
        "source current (nA)", output / "cross_current_nominal_anchor.png"
    )
    print("Corrected replacements for old no-refit and cross-current figures complete.")


def write_summary(root: Path, tables: Path) -> None:
    summary: dict[str, Any] = {}
    for name in [
        "corrected_downstream_ensemble.csv",
        "corrected_downstream_scope_manifest.csv",
        "kiani_qualitative_tags_corrected.csv",
        "pairwise_degeneracy_classification_corrected.csv",
        "selected_degeneracy_pairs_corrected.csv",
        "identifiability_source_manifest_corrected.csv",
        "local_feature_sensitivities_corrected.csv",
        "FIM_eigenspectra_corrected.csv",
        "FIM_mode_loadings_corrected.csv",
        "database_profile_likelihoods_corrected.csv",
        "prediction_profiles_corrected.csv",
    ]:
        path = tables / name
        if path.exists():
            try:
                summary[name] = {"rows": int(len(pd.read_csv(path)))}
            except Exception:
                summary[name] = {"exists": True}
    (root / "corrected_legacy_reanalysis_summary.json").write_text(json.dumps(summary, indent=2))


def parse_stages(values: list[str]) -> list[str]:
    stages: list[str] = []
    for value in values:
        stages.extend([item.strip() for item in value.split(",") if item.strip()])
    if "all" in stages:
        return [
            "prepare", "kiani", "pairwise", "selected-pairs", "profiles",
            "identifiability", "replacement-figures",
        ]
    return stages


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--stage1-results", required=True)
    parser.add_argument("--stage2-results", required=True)
    parser.add_argument("--config", required=True)
    parser.add_argument("--stage", action="append", required=True)
    parser.add_argument("--pairwise-max-per-scope", type=int, default=300)
    parser.add_argument("--selected-pairs", type=int, default=6)
    parser.add_argument("--identifiability-top-per-db", type=int, default=10)
    parser.add_argument("--identifiability-limit", type=int, default=None)
    parser.add_argument("--dt-ms", type=float, default=25.0)
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args()

    stage1 = Path(args.stage1_results)
    stage2 = Path(args.stage2_results)
    cfg = PipelineConfig.load(args.config)
    root = stage2 / "corrected_legacy_reanalysis"
    tables, figures, logs = ensure_dirs(root)
    stages = parse_stages(args.stage)

    ensemble: pd.DataFrame | None = None
    scope_manifest: pd.DataFrame | None = None
    registry = load_registry(stage2 / "tables" / "complete_uncertainty_registry.pkl")

    for stage in stages:
        print(f"\n=== STAGE: {stage} ===", flush=True)
        if stage == "prepare":
            ensemble, scope_manifest = prepare_ensemble(stage1, stage2, tables)
        else:
            if ensemble is None or scope_manifest is None:
                ensemble, scope_manifest = load_prepared(tables)
            if stage == "kiani":
                stage_kiani(ensemble, tables, figures)
            elif stage == "pairwise":
                stage_pairwise(
                    ensemble, scope_manifest, registry, tables, figures,
                    args.pairwise_max_per_scope,
                )
            elif stage == "selected-pairs":
                stage_selected_pairs(ensemble, tables, figures, args.selected_pairs, args.dt_ms)
            elif stage == "profiles":
                stage_profiles(stage1, stage2, cfg, tables, figures)
            elif stage == "identifiability":
                stage_identifiability(
                    ensemble, scope_manifest, registry, cfg, tables, figures, logs,
                    args.identifiability_top_per_db, args.dt_ms,
                    args.identifiability_limit, args.resume,
                )
            elif stage == "replacement-figures":
                stage_replacement_figures(stage2, figures)
            else:
                raise ValueError(f"Unknown stage: {stage}")
        write_summary(root, tables)

    print(f"\nCorrected legacy reanalysis output: {root}")


if __name__ == "__main__":
    main()
