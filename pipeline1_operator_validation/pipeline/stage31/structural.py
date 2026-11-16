from __future__ import annotations

from pathlib import Path
from typing import Mapping
import hashlib
import math
import time
import traceback

import numpy as np
import pandas as pd

from astrodeg.metrics import mahal, stationarity, trajectory_metrics
from astrodeg.operators import trace_features
from stage3.coordinates import ROBUST_MECHANISM_COORDS

from .config import Stage31Config
from .io import ensure_output_tree, load_registry, write_summary
from .model_variant import (
    VariantModelOptions,
    find_equilibrium_variant,
    options_from_row,
    simulate_variant,
)
from .phenotype import mechanistic_mode


def _feature_vector(features: Mapping, names: tuple[str, ...]) -> np.ndarray:
    return np.array([features.get(name, np.nan) for name in names], float)


def _feature_distance(a: Mapping, b: Mapping, covariance: np.ndarray, names: tuple[str, ...]) -> float:
    distance, _ = mahal(_feature_vector(a, names), _feature_vector(b, names), covariance)
    return float(distance)


def _mechanism_distance(a: Mapping, b: Mapping) -> float:
    x = np.array([a.get(name, np.nan) for name in ROBUST_MECHANISM_COORDS], float)
    y = np.array([b.get(name, np.nan) for name in ROBUST_MECHANISM_COORDS], float)
    scale = np.maximum(np.abs(x) + np.abs(y), 1.0)
    return float(np.linalg.norm(np.nan_to_num((x - y) / scale)))


def _variant_options(row: Mapping, **overrides) -> VariantModelOptions:
    payload = {
        "kir_rectification_slope_mV": float(row.get("kir_rectification_slope_mV", 19.2)),
        "kir_rectification_shift_mV": float(row.get("kir_rectification_shift_mV", 0.0)),
        **overrides,
    }
    return VariantModelOptions(**payload)


def structural_record(row: pd.Series, cfg: Stage31Config, registry) -> dict:
    base = row.to_dict()
    current = int(row["current_na"])
    model = registry.get(("CONTROL", current, "pooled"))
    if model is None:
        raise KeyError(("CONTROL", current, "pooled"))
    feature_names = tuple(model["feature_names"])
    covariance = np.asarray(model["cov"], float)
    threshold = float(model["acceptance_threshold_primary"])
    output = {
        "configuration_id": str(row["configuration_id"]),
        "source_origin": str(row.get("source_origin", "")),
        "source_parent_configuration_id": str(row.get("source_parent_configuration_id", "")),
        "experiment": "CONTROL",
        "current_na": current,
        "db_file": str(row.get("db_file", "")),
        "trial_number": row.get("trial_number", np.nan),
        "kir_rectification_slope_mV": float(row.get("kir_rectification_slope_mV", 19.2)),
        "kir_rectification_shift_mV": float(row.get("kir_rectification_shift_mV", 0.0)),
        "structural_feature_threshold": threshold,
    }
    try:
        baseline = simulate_variant(
            base,
            _variant_options(base),
            experiment="CONTROL",
            current_na=current,
            dt_ms=cfg.structural_simulation_dt_ms,
        )
        baseline_features = trace_features(baseline, "CONTROL")
        baseline_metrics = trajectory_metrics(baseline, "CONTROL", current)
        baseline_mode = mechanistic_mode(baseline_metrics)

        transformed_y = simulate_variant(
            base,
            _variant_options(base, coordinates="Y"),
            experiment="CONTROL",
            current_na=current,
            dt_ms=cfg.structural_simulation_dt_ms,
        )
        output["Y_max_abs_V_error_mV"] = float(
            np.max(np.abs(baseline["details"]["V"] - transformed_y["details"]["V"]))
        )
        output["Y_max_abs_Ko_error_mM"] = float(
            np.max(np.abs(baseline["details"]["Ko"] - transformed_y["details"]["Ko"]))
        )
        output["Y_max_abs_X_error_mM"] = float(
            np.max(np.abs(baseline["details"]["X"] - transformed_y["details"]["X"]))
        )
        output["Y_transform_pass"] = bool(
            max(
                output["Y_max_abs_V_error_mV"],
                output["Y_max_abs_Ko_error_mM"],
                output["Y_max_abs_X_error_mM"],
            )
            < 1e-4
        )

        lambda_feature_distances = []
        lambda_mechanism_distances = []
        lambda_modes = []
        for timescale in cfg.structural_lambda_s_timescales_s:
            sim = simulate_variant(
                base,
                _variant_options(base, coordinates="Y", lambda_s_per_s=1.0 / float(timescale)),
                experiment="CONTROL",
                current_na=current,
                dt_ms=cfg.structural_simulation_dt_ms,
            )
            features = trace_features(sim, "CONTROL")
            metrics = trajectory_metrics(sim, "CONTROL", current)
            lambda_feature_distances.append(_feature_distance(baseline_features, features, covariance, feature_names))
            lambda_mechanism_distances.append(_mechanism_distance(baseline_metrics, metrics))
            lambda_modes.append(mechanistic_mode(metrics))
        output["lambda_max_feature_distance"] = float(np.nanmax(lambda_feature_distances))
        output["lambda_max_robust_mechanism_distance"] = float(np.nanmax(lambda_mechanism_distances))
        output["lambda_voltage_pass"] = bool(output["lambda_max_feature_distance"] <= threshold)
        output["lambda_mode_stability_fraction"] = float(np.mean([mode == baseline_mode for mode in lambda_modes]))

        residual_distances = []
        for residual in cfg.structural_residual_r0_values:
            sim = simulate_variant(
                base,
                _variant_options(
                    base,
                    coordinates="Y",
                    lambda_s_per_s=1.0 / max(cfg.structural_lambda_s_timescales_s),
                    residual_r0=float(residual),
                ),
                experiment="CONTROL",
                current_na=current,
                dt_ms=cfg.structural_simulation_dt_ms,
            )
            residual_distances.append(
                _feature_distance(baseline_features, trace_features(sim, "CONTROL"), covariance, feature_names)
            )
        output["r0_max_feature_distance"] = float(np.nanmax(residual_distances))

        v0_feature_distances = []
        v0_mechanism_distances = []
        v0_modes = []
        for q_value in cfg.structural_v0_q_values_mM:
            sim = simulate_variant(
                base,
                _variant_options(base),
                experiment="CONTROL",
                current_na=current,
                dt_ms=cfg.structural_simulation_dt_ms,
                q_v0=float(q_value),
            )
            features = trace_features(sim, "CONTROL")
            metrics = trajectory_metrics(sim, "CONTROL", current)
            v0_feature_distances.append(_feature_distance(baseline_features, features, covariance, feature_names))
            v0_mechanism_distances.append(_mechanism_distance(baseline_metrics, metrics))
            v0_modes.append(mechanistic_mode(metrics))
        output["v0_max_feature_distance"] = float(np.nanmax(v0_feature_distances))
        output["v0_max_robust_mechanism_distance"] = float(np.nanmax(v0_mechanism_distances))
        output["v0_output_stability_pass"] = bool(output["v0_max_feature_distance"] <= threshold)
        output["v0_mode_stability_fraction"] = float(np.mean([mode == baseline_mode for mode in v0_modes]))

        alternative_feature_distances = []
        alternative_mechanism_distances = []
        alternative_modes = []
        for loading in cfg.structural_alternative_recruitment:
            sim = simulate_variant(
                base,
                _variant_options(
                    base,
                    coordinates="Y",
                    lambda_s_per_s=1.0 / max(cfg.structural_lambda_s_timescales_s),
                    recruitment_loading=str(loading),
                ),
                experiment="CONTROL",
                current_na=current,
                dt_ms=cfg.structural_simulation_dt_ms,
            )
            features = trace_features(sim, "CONTROL")
            metrics = trajectory_metrics(sim, "CONTROL", current)
            alternative_feature_distances.append(_feature_distance(baseline_features, features, covariance, feature_names))
            alternative_mechanism_distances.append(_mechanism_distance(baseline_metrics, metrics))
            alternative_modes.append(mechanistic_mode(metrics))
        output["alternative_max_feature_distance"] = float(np.nanmax(alternative_feature_distances))
        output["alternative_max_robust_mechanism_distance"] = float(np.nanmax(alternative_mechanism_distances))
        output["alternative_recruitment_pass"] = bool(output["alternative_max_feature_distance"] <= threshold)
        output["alternative_mode_stability_fraction"] = float(
            np.mean([mode == baseline_mode for mode in alternative_modes])
        )

        output["robust_mechanism_pass"] = bool(
            max(
                output["lambda_max_robust_mechanism_distance"],
                output["v0_max_robust_mechanism_distance"],
                output["alternative_max_robust_mechanism_distance"],
            )
            < cfg.structural_mechanism_distance_threshold
        )
        output["base_mode"] = baseline_mode
        output["structural_robust_all_five"] = bool(
            output["Y_transform_pass"]
            and output["lambda_voltage_pass"]
            and output["v0_output_stability_pass"]
            and output["alternative_recruitment_pass"]
            and output["robust_mechanism_pass"]
        )

        kbath = float(base.get("K_bath_value_middle", 9.5))
        original_options = _variant_options(base, coordinates="Y", constant_bath_mM=kbath)
        regularized_options = _variant_options(
            base,
            coordinates="Y",
            constant_bath_mM=kbath,
            lambda_s_per_s=1.0 / min(cfg.structural_lambda_s_timescales_s),
        )
        sustained_original = simulate_variant(
            base,
            original_options,
            duration_ms=1000.0 * cfg.structural_sustained_bath_duration_s,
            dt_ms=cfg.structural_sustained_dt_ms,
        )
        sustained_regularized = simulate_variant(
            base,
            regularized_options,
            duration_ms=1000.0 * cfg.structural_sustained_bath_duration_s,
            dt_ms=cfg.structural_sustained_dt_ms,
        )
        output.update({f"sustained_original_{key}": value for key, value in stationarity(sustained_original).items()})
        output.update({f"sustained_regularized_{key}": value for key, value in stationarity(sustained_regularized).items()})
        equilibrium = find_equilibrium_variant(base, regularized_options, sustained_regularized["state"][-1])
        output["equilibrium_root_success"] = bool(equilibrium["success"])
        output["equilibrium_residual_norm"] = float(equilibrium["residual_norm"])
        output["equilibrium_throughput_abs"] = abs(float(equilibrium["components"]["Jt"]))
        output["equilibrium_Ko_mM"] = float(equilibrium["components"]["Ko"])
        output["equilibrium_Ka_mM"] = float(equilibrium["components"]["Ka"])
        output["equilibrium_Va_mV"] = float(equilibrium["components"]["V"])
        output["equilibrium_max_real_eigenvalue_native"] = float(
            np.max(np.real(equilibrium["eigenvalues"]))
        )
        output["equilibrium_stable"] = bool(
            equilibrium["success"] and output["equilibrium_max_real_eigenvalue_native"] < 0
        )
        if output["equilibrium_stable"] and output["equilibrium_throughput_abs"] > 1e-8:
            output["equilibrium_type"] = "stable_nonzero_flux_NESS"
        elif output["equilibrium_stable"]:
            output["equilibrium_type"] = "stable_zero_throughput_equilibrium"
        else:
            output["equilibrium_type"] = "unstable_or_unresolved"
        output["error"] = ""
    except Exception as exc:
        output["error"] = f"{type(exc).__name__}: {exc}"
        output["traceback"] = traceback.format_exc(limit=3)
    return output


def _checkpoint_name(configuration_id: str) -> str:
    token = hashlib.sha256(configuration_id.encode()).hexdigest()[:24]
    return f"structural_{token}.pkl.gz"


def load_candidate_pool(cfg: Stage31Config, profile: str) -> pd.DataFrame:
    paths = ensure_output_tree(cfg)
    frames = []
    crossfit = paths["stage31_tables"] / "stage31_crossfit_CONTROL_accepted.csv"
    if crossfit.exists() and crossfit.stat().st_size > 1:
        frames.append(pd.read_csv(crossfit, low_memory=False))
    enrichment = paths["stage31_tables"] / f"stage31_enrichment_structural_shortlist_{profile}.csv"
    if enrichment.exists() and enrichment.stat().st_size > 1:
        frames.append(pd.read_csv(enrichment, low_memory=False))
    if not frames:
        return pd.DataFrame()
    pool = pd.concat(frames, ignore_index=True, sort=False).drop_duplicates("configuration_id")
    return pool.reset_index(drop=True)


def run_structural_validation(
    cfg: Stage31Config,
    profile: str,
    resume: bool = False,
    limit: int | None = None,
) -> dict:
    start = time.time()
    paths = ensure_output_tree(cfg)
    registry = load_registry(cfg)
    candidates = load_candidate_pool(cfg, profile)
    if limit is not None:
        candidates = candidates.head(int(limit))
    if candidates.empty:
        raise RuntimeError("No Stage-3.1 cross-fit or synthesized candidates are available for structural validation.")

    checkpoint_dir = paths["stage31_checkpoints"] / "structural"
    checkpoint_dir.mkdir(parents=True, exist_ok=True)
    errors = 0
    for number, (_, row) in enumerate(candidates.iterrows(), 1):
        checkpoint = checkpoint_dir / _checkpoint_name(str(row["configuration_id"]))
        if resume and checkpoint.exists():
            continue
        result = structural_record(row, cfg, registry)
        pd.DataFrame([result]).to_pickle(checkpoint, compression="gzip")
        errors += int(bool(result.get("error", "")))
        print(
            f"stage31 structural: {number}/{len(candidates)} | {row['configuration_id']} | "
            f"robust={result.get('structural_robust_all_five', False)} | error={bool(result.get('error', ''))}",
            flush=True,
        )

    requested = set(candidates["configuration_id"].astype(str))
    frames = []
    for checkpoint in sorted(checkpoint_dir.glob("structural_*.pkl.gz")):
        frame = pd.read_pickle(checkpoint, compression="gzip")
        if not frame.empty and str(frame.iloc[0]["configuration_id"]) in requested:
            frames.append(frame)
    structural = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
    structural.to_csv(paths["stage31_tables"] / f"stage31_structural_validation_{profile}.csv", index=False)
    merged = candidates.merge(structural, on="configuration_id", how="left", suffixes=("", "__struct"))
    # Newly simulated structural results must override any inherited parent
    # structural metadata carried by synthesized rows.
    for column in structural.columns:
        if column == "configuration_id":
            continue
        structural_column = f"{column}__struct"
        if structural_column in merged.columns:
            merged[column] = merged[structural_column].combine_first(merged[column] if column in merged.columns else pd.Series(np.nan, index=merged.index))
    structural_error = merged.get("error__struct", merged.get("error", pd.Series("", index=merged.index)))
    merged["stage31_structural_resolved"] = structural_error.fillna("").astype(str).str.strip().eq("")
    robust_flag = merged.get("structural_robust_all_five", pd.Series(False, index=merged.index))
    merged["stage31_structural_robust"] = robust_flag.fillna(False).astype(bool)
    robust = merged[merged["stage31_structural_resolved"] & merged["stage31_structural_robust"]].copy()
    robust.to_csv(paths["stage31_tables"] / f"stage31_structurally_robust_new_candidates_{profile}.csv", index=False)

    summary = {
        "pipeline_version": "3.1.0-source-phenotype-completion",
        "stage": "structural",
        "run_profile": profile,
        "runtime_seconds": time.time() - start,
        "n_candidates": int(len(candidates)),
        "n_structural_rows": int(len(structural)),
        "n_errors": int(structural.get("error", pd.Series(dtype=str)).fillna("").astype(str).str.strip().ne("").sum()),
        "n_structurally_robust_new_candidates": int(len(robust)),
        "equilibrium_type_counts": {
            str(key): int(value)
            for key, value in robust.get("equilibrium_type", pd.Series(dtype=object)).value_counts(dropna=False).items()
        },
    }
    write_summary(paths["stage31_root"] / f"stage31_structural_{profile}_summary.json", summary)
    return summary
