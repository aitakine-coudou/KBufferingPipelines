from __future__ import annotations

from pathlib import Path
from typing import Iterable
import hashlib
import json
import math
import pickle
import time

import numpy as np
import pandas as pd
from scipy.linalg import qr

from .config import Stage3Config
from .coordinates import (
    EFFECTIVE_CANDIDATE11,
    EFFECTIVE_DISTANCE_COORDS,
    FULL11,
    INTRINSIC_EFFECTIVE6,
    INTRINSIC_RAW7,
    KO_DISTANCE_COORDS,
    ROBUST_MECHANISM_COORDS,
    add_effective_coordinates,
    coordinate_transform,
    coordinate_value,
    perturb_coordinate,
)
from .distances import robust_location_scale, standardize
from .io import ensure_output_tree, load_registry, load_scope_manifest, write_summary
from .outputs import LATENT_OUTPUTS, OBSERVABLE_FEATURES, simulate_output_record

EPS = 1e-12

BASIS_COORDINATES = {
    "full11": FULL11,
    "intrinsic_raw7": INTRINSIC_RAW7,
    "intrinsic_effective6": INTRINSIC_EFFECTIVE6,
    "effective_candidate11": EFFECTIVE_CANDIDATE11,
}


def _finite_matrix(frame: pd.DataFrame, columns: list[str]) -> np.ndarray:
    data = frame.reindex(columns=columns).apply(pd.to_numeric, errors="coerce")
    return data.to_numpy(float)


def _weighted_min_distance(
    index: int,
    selected: list[int],
    matrices: dict[str, np.ndarray],
    weights: dict[str, float],
) -> float:
    if not selected:
        return np.inf
    components = []
    for family, matrix in matrices.items():
        if matrix.shape[1] == 0:
            continue
        diff = matrix[selected] - matrix[index]
        valid = np.isfinite(diff)
        count = valid.sum(axis=1)
        sq = np.where(valid, diff * diff, 0.0).sum(axis=1) / np.maximum(count, 1)
        distance = np.sqrt(sq)
        distance[count == 0] = np.nan
        components.append(float(weights.get(family, 0.0)) * distance * distance)
    if not components:
        return 0.0
    combined = np.sqrt(np.nansum(np.vstack(components), axis=0))
    return float(np.nanmin(combined))


def select_identifiability_sources(
    ensemble: pd.DataFrame,
    per_db: int,
    weights: dict[str, float],
    max_total: int | None = None,
) -> pd.DataFrame:
    rows = []
    for db_file, group0 in ensemble.groupby("db_file", sort=True):
        group = group0.sort_values(["objective", "trial_number"]).copy().reset_index(drop=True)
        target = min(int(per_db), len(group))
        if target <= 0:
            continue

        m, _ = standardize(group, list(ROBUST_MECHANISM_COORDS), clip=6.0)
        p, _ = standardize(group, list(EFFECTIVE_DISTANCE_COORDS), clip=6.0)
        k, _ = standardize(group, list(KO_DISTANCE_COORDS), clip=6.0)
        matrices = {"mechanism": m, "parameter": p, "Ko": k}

        selected: list[int] = []
        reason: dict[int, str] = {}

        def add(index: int, why: str) -> None:
            if index not in selected and len(selected) < target:
                selected.append(index)
                reason[index] = why

        add(0, "best_objective")
        if "base_mode" in group:
            for mode, gm in group.groupby("base_mode", dropna=False, sort=True):
                add(int(gm.sort_values(["objective", "trial_number"]).index[0]), f"best_in_mode:{mode}")

        while len(selected) < target:
            candidates = [i for i in range(len(group)) if i not in selected]
            if not candidates:
                break
            scored = [
                (
                    _weighted_min_distance(i, selected, matrices, weights),
                    -float(group.loc[i, "objective"]) if np.isfinite(group.loc[i, "objective"]) else -np.inf,
                    -int(group.loc[i, "trial_number"]),
                    i,
                )
                for i in candidates
            ]
            index = max(scored)[-1]
            add(index, "weighted_maximin_mechanism_parameter_Ko")

        chosen = group.loc[selected].copy()
        chosen["identifiability_selection_rank_within_db"] = range(1, len(chosen) + 1)
        chosen["identifiability_selection_reason"] = [reason[i] for i in selected]
        rows.append(chosen)

    result = pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()
    if max_total is not None and len(result) > int(max_total):
        maximum = int(max_total)
        first = result.sort_values(["objective", "configuration_id"]).groupby("db_file", group_keys=False).head(1)
        if maximum < len(first):
            result = first.sort_values(["objective", "configuration_id"]).head(maximum).copy()
        else:
            remaining = result[~result["configuration_id"].isin(first["configuration_id"])].sort_values(
                ["identifiability_selection_rank_within_db", "objective", "configuration_id"]
            )
            result = pd.concat([first, remaining.head(maximum - len(first))], ignore_index=True)
    if result["configuration_id"].duplicated().any():
        raise RuntimeError("Identifiability source selector produced duplicate configuration IDs.")
    return result.sort_values(["db_file", "identifiability_selection_rank_within_db"]).reset_index(drop=True)


def coordinate_linear_scales(ensemble: pd.DataFrame) -> pd.DataFrame:
    names = sorted({name for coords in BASIS_COORDINATES.values() for name in coords})
    rows = []
    for db_file, group in ensemble.groupby("db_file"):
        values = pd.DataFrame({name: [coordinate_value(row, name) for _, row in group.iterrows()] for name in names})
        scales = robust_location_scale(values, names)
        scales["db_file"] = db_file
        rows.append(scales)
    return pd.concat(rows, ignore_index=True)


def _checkpoint_path(checkpoint_dir: Path, configuration_id: str) -> Path:
    token = hashlib.sha256(configuration_id.encode()).hexdigest()[:20]
    return checkpoint_dir / f"sensitivity_{token}.pkl"


def compute_configuration_sensitivities(
    row: pd.Series,
    linear_scale_lookup: dict[tuple[str, str], float],
    relative_step: float,
    dt_ms: float,
) -> dict:
    base = row.to_dict()
    configuration_id = str(row["configuration_id"])
    db_file = str(row["db_file"])
    coordinates = sorted({name for values in BASIS_COORDINATES.values() for name in values})

    start = time.time()
    baseline_observable, baseline_latent = simulate_output_record(base, dt_ms)
    result = {
        "configuration_id": configuration_id,
        "db_file": db_file,
        "experiment": str(row["experiment"]),
        "current_na": int(row["current_na"]),
        "trial_number": int(row["trial_number"]),
        "objective": float(row["objective"]),
        "baseline_observable": baseline_observable,
        "baseline_latent": baseline_latent,
        "observable_rows": [],
        "latent_rows": [],
        "coordinate_status": [],
        "runtime_seconds": np.nan,
        "status": "success",
        "error": "",
    }

    for coordinate in coordinates:
        base_value = coordinate_value(base, coordinate)
        transform = coordinate_transform(coordinate)
        linear_scale = float(linear_scale_lookup.get((db_file, coordinate), max(abs(base_value), 1.0)))
        status = {
            "coordinate": coordinate,
            "base_value": base_value,
            "transform": transform,
            "linear_scale": linear_scale,
            "status": "success",
            "error": "",
        }
        try:
            lower_row, lower_value, denominator = perturb_coordinate(base, coordinate, -1, relative_step, linear_scale)
            upper_row, upper_value, _ = perturb_coordinate(base, coordinate, +1, relative_step, linear_scale)
            lower_obs, lower_latent = simulate_output_record(lower_row, dt_ms)
            upper_obs, upper_latent = simulate_output_record(upper_row, dt_ms)
            if not bool(lower_latent.get("physical_sanity_pass", False)) or not bool(upper_latent.get("physical_sanity_pass", False)):
                raise RuntimeError("A perturbed trajectory failed physical sanity.")

            status.update({"lower_value": lower_value, "upper_value": upper_value})
            for output in OBSERVABLE_FEATURES:
                lo = float(lower_obs.get(output, np.nan))
                hi = float(upper_obs.get(output, np.nan))
                derivative = (hi - lo) / denominator if np.isfinite(lo) and np.isfinite(hi) else np.nan
                result["observable_rows"].append({
                    "coordinate": coordinate,
                    "output": output,
                    "derivative": derivative,
                    "base_output": float(baseline_observable.get(output, np.nan)),
                    "lower_output": lo,
                    "upper_output": hi,
                    "base_coordinate_value": base_value,
                    "lower_coordinate_value": lower_value,
                    "upper_coordinate_value": upper_value,
                    "coordinate_transform": transform,
                    "relative_step": relative_step,
                    "linear_scale": linear_scale,
                })
            for output in LATENT_OUTPUTS:
                lo = float(lower_latent.get(output, np.nan))
                hi = float(upper_latent.get(output, np.nan))
                derivative = (hi - lo) / denominator if np.isfinite(lo) and np.isfinite(hi) else np.nan
                result["latent_rows"].append({
                    "coordinate": coordinate,
                    "output": output,
                    "derivative": derivative,
                    "base_output": float(baseline_latent.get(output, np.nan)),
                    "lower_output": lo,
                    "upper_output": hi,
                    "base_coordinate_value": base_value,
                    "lower_coordinate_value": lower_value,
                    "upper_coordinate_value": upper_value,
                    "coordinate_transform": transform,
                    "relative_step": relative_step,
                    "linear_scale": linear_scale,
                })
        except Exception as exc:
            status["status"] = "error"
            status["error"] = f"{type(exc).__name__}: {exc}"
        result["coordinate_status"].append(status)

    result["runtime_seconds"] = time.time() - start
    return result


def _annotate_rows(payload: dict, key: str) -> pd.DataFrame:
    rows = pd.DataFrame(payload[key])
    if rows.empty:
        return rows
    for column in ("configuration_id", "db_file", "experiment", "current_na", "trial_number", "objective"):
        rows[column] = payload[column]
    return rows


def _matrix_from_long(frame: pd.DataFrame, outputs: Iterable[str], coordinates: Iterable[str]) -> pd.DataFrame:
    subset = frame[frame["output"].isin(outputs) & frame["coordinate"].isin(coordinates)]
    matrix = subset.pivot_table(index="output", columns="coordinate", values="derivative", aggfunc="first")
    return matrix.reindex(index=list(outputs), columns=list(coordinates))


def _fim(matrix: pd.DataFrame, covariance: np.ndarray) -> tuple[pd.DataFrame, pd.DataFrame, np.ndarray]:
    if matrix.empty:
        return pd.DataFrame(), pd.DataFrame(), np.empty((0, 0))
    a = matrix.to_numpy(float)
    cov = np.asarray(covariance, float)
    valid_rows = np.isfinite(a).all(axis=1) & np.isfinite(np.diag(cov))
    a = a[valid_rows]
    cov = cov[np.ix_(valid_rows, valid_rows)]
    if a.size == 0:
        return pd.DataFrame(), pd.DataFrame(), np.empty((0, 0))
    fim = a.T @ np.linalg.pinv(cov, rcond=1e-10) @ a
    fim = (fim + fim.T) / 2.0
    eigenvalues, vectors = np.linalg.eigh(fim)
    order = np.argsort(eigenvalues)[::-1]
    eigenvalues = eigenvalues[order]
    vectors = vectors[:, order]
    eigen = pd.DataFrame({
        "mode": np.arange(1, len(eigenvalues) + 1),
        "eigenvalue": eigenvalues,
        "log10_eigenvalue": np.log10(np.maximum(eigenvalues, 1e-300)),
    })
    loading_rows = []
    for mode in range(len(eigenvalues)):
        for index, coordinate in enumerate(matrix.columns):
            loading_rows.append({"mode": mode + 1, "coordinate": coordinate, "loading": float(vectors[index, mode])})
    return eigen, pd.DataFrame(loading_rows), fim


def _mechanistic_gram(matrix: pd.DataFrame, output_scales: dict[str, float]) -> tuple[pd.DataFrame, pd.DataFrame, np.ndarray]:
    if matrix.empty:
        return pd.DataFrame(), pd.DataFrame(), np.empty((0, 0))
    scaled = matrix.copy()
    for output in scaled.index:
        scale = float(output_scales.get(output, 1.0))
        scaled.loc[output] = pd.to_numeric(scaled.loc[output], errors="coerce") / max(scale, EPS)
    a = scaled.to_numpy(float)
    valid_rows = np.isfinite(a).all(axis=1)
    a = a[valid_rows]
    if a.size == 0:
        return pd.DataFrame(), pd.DataFrame(), np.empty((0, 0))
    gram = a.T @ a
    gram = (gram + gram.T) / 2.0
    eigenvalues, vectors = np.linalg.eigh(gram)
    order = np.argsort(eigenvalues)[::-1]
    eigenvalues = eigenvalues[order]
    vectors = vectors[:, order]
    eigen = pd.DataFrame({
        "mode": np.arange(1, len(eigenvalues) + 1),
        "eigenvalue": eigenvalues,
        "log10_eigenvalue": np.log10(np.maximum(eigenvalues, 1e-300)),
    })
    loading_rows = []
    for mode in range(len(eigenvalues)):
        for index, coordinate in enumerate(matrix.columns):
            loading_rows.append({"mode": mode + 1, "coordinate": coordinate, "loading": float(vectors[index, mode])})
    return eigen, pd.DataFrame(loading_rows), gram


def _select_subset(matrix: pd.DataFrame, covariance: np.ndarray, maximum: int = 7) -> tuple[list[str], int]:
    a = matrix.to_numpy(float)
    cov = np.asarray(covariance, float)
    valid_rows = np.isfinite(a).all(axis=1) & np.isfinite(np.diag(cov))
    a = a[valid_rows]
    cov = cov[np.ix_(valid_rows, valid_rows)]
    if a.size == 0:
        return [], 0
    eigval, eigvec = np.linalg.eigh((cov + cov.T) / 2.0)
    invsqrt = eigvec @ np.diag(1.0 / np.sqrt(np.maximum(eigval, 1e-12))) @ eigvec.T
    whitened = invsqrt @ a
    _, r, pivots = qr(whitened, mode="economic", pivoting=True)
    diagonal = np.abs(np.diag(r))
    rank = int(np.sum(diagonal > (diagonal[0] * 1e-8 if len(diagonal) and diagonal[0] > 0 else 1e-12)))
    n = min(maximum, rank, matrix.shape[0], matrix.shape[1])
    return [str(matrix.columns[index]) for index in pivots[:n]], rank


def _registry_entry(registry, experiment: str, current_na: int, scope: str):
    scope_text = str(scope).strip()
    scope_key = "pooled" if scope_text.upper() == "POOLED" else scope_text.upper()
    key = (str(experiment).upper(), int(current_na), scope_key)
    entry = registry.get(key)
    if entry is None:
        raise KeyError(f"No uncertainty registry entry for {key}")
    return entry


def finalize_identifiability(
    cfg: Stage3Config,
    source_manifest: pd.DataFrame,
    checkpoint_dir: Path,
    output_dir: Path,
    ensemble: pd.DataFrame,
) -> dict:
    payloads = []
    for configuration_id in source_manifest["configuration_id"]:
        path = _checkpoint_path(checkpoint_dir, str(configuration_id))
        if path.exists():
            with path.open("rb") as handle:
                payloads.append(pickle.load(handle))

    status_rows = []
    observable_frames = []
    latent_frames = []
    coordinate_status_frames = []
    for payload in payloads:
        status_rows.append({
            "configuration_id": payload["configuration_id"],
            "db_file": payload["db_file"],
            "experiment": payload["experiment"],
            "current_na": payload["current_na"],
            "trial_number": payload["trial_number"],
            "status": payload.get("status", "success"),
            "error": payload.get("error", ""),
            "runtime_seconds": payload.get("runtime_seconds", np.nan),
            "n_coordinate_errors": int(sum(x.get("status") != "success" for x in payload.get("coordinate_status", []))),
        })
        observable_frames.append(_annotate_rows(payload, "observable_rows"))
        latent_frames.append(_annotate_rows(payload, "latent_rows"))
        cs = pd.DataFrame(payload.get("coordinate_status", []))
        if not cs.empty:
            for column in ("configuration_id", "db_file", "experiment", "current_na", "trial_number"):
                cs[column] = payload[column]
            coordinate_status_frames.append(cs)

    status = pd.DataFrame(status_rows)
    observable = pd.concat(observable_frames, ignore_index=True) if observable_frames else pd.DataFrame()
    latent = pd.concat(latent_frames, ignore_index=True) if latent_frames else pd.DataFrame()
    coordinate_status = pd.concat(coordinate_status_frames, ignore_index=True) if coordinate_status_frames else pd.DataFrame()

    status.to_csv(output_dir / "stage3_identifiability_status.csv", index=False)
    observable.to_csv(output_dir / "observable_sensitivities_all_coordinates.csv", index=False)
    latent.to_csv(output_dir / "mechanistic_sensitivities_all_coordinates.csv", index=False)
    coordinate_status.to_csv(output_dir / "sensitivity_coordinate_status.csv", index=False)

    observable[observable["coordinate"].isin(INTRINSIC_RAW7)].to_csv(output_dir / "observable_sensitivities_raw.csv", index=False)
    observable[observable["coordinate"].isin(INTRINSIC_EFFECTIVE6)].to_csv(output_dir / "observable_sensitivities_effective.csv", index=False)
    latent[latent["coordinate"].isin(INTRINSIC_RAW7)].to_csv(output_dir / "mechanistic_sensitivities_raw.csv", index=False)
    latent[latent["coordinate"].isin(INTRINSIC_EFFECTIVE6)].to_csv(output_dir / "mechanistic_sensitivities_effective.csv", index=False)

    latent_scaling = robust_location_scale(ensemble, list(LATENT_OUTPUTS))
    latent_scaling.to_csv(output_dir / "mechanistic_output_robust_scaling.csv", index=False)
    latent_scale_lookup = latent_scaling.set_index("coordinate")["scale"].to_dict()

    registry = load_registry(cfg)
    scopes = load_scope_manifest(cfg)
    source_scopes = scopes[scopes["configuration_id"].isin(source_manifest["configuration_id"])].copy()

    eig_by_basis: dict[str, list[pd.DataFrame]] = {name: [] for name in ("full11", "intrinsic_raw7", "intrinsic_effective6", "consensus_subset")}
    load_by_basis: dict[str, list[pd.DataFrame]] = {name: [] for name in eig_by_basis}
    gram_eigs = []
    gram_loads = []
    subset_rows = []
    comparison_rows = []

    meta_columns = ["configuration_id", "db_file", "experiment", "current_na", "trial_number"]
    for _, scope_row in source_scopes.iterrows():
        cid = str(scope_row["configuration_id"])
        obs = observable[observable["configuration_id"].eq(cid)]
        lat = latent[latent["configuration_id"].eq(cid)]
        if obs.empty:
            continue
        entry = _registry_entry(registry, scope_row["experiment"], int(scope_row["current_na"]), scope_row["acceptance_scope"])
        covariance = np.asarray(entry["cov"], float)
        feature_names = list(entry["feature_names"])
        base_meta = {
            "configuration_id": cid,
            "db_file": scope_row["db_file"],
            "experiment": scope_row["experiment"],
            "current_na": int(scope_row["current_na"]),
            "trial_number": int(scope_row["trial_number"]),
            "acceptance_scope": scope_row["acceptance_scope"],
        }

        for basis in ("full11", "intrinsic_raw7", "intrinsic_effective6"):
            coords = BASIS_COORDINATES[basis]
            matrix = _matrix_from_long(obs, feature_names, coords)
            eigen, loading, fim_matrix = _fim(matrix, covariance)
            if eigen.empty:
                continue
            for key, value in base_meta.items():
                eigen[key] = value
                loading[key] = value
            eigen["basis"] = basis
            loading["basis"] = basis
            eig_by_basis[basis].append(eigen)
            load_by_basis[basis].append(loading)
            vals = eigen["eigenvalue"].to_numpy(float)
            positive = vals[vals > 1e-12]
            comparison_rows.append({
                **base_meta,
                "basis": basis,
                "n_coordinates": len(coords),
                "rank_gt_1e-12": int(len(positive)),
                "condition_number_positive": float(positive.max() / positive.min()) if len(positive) > 1 else np.nan,
                "log10_eigenvalue_span_positive": float(np.log10(positive.max() / positive.min())) if len(positive) > 1 else np.nan,
                "smallest_nonzero_eigenvalue": float(positive.min()) if len(positive) else np.nan,
            })

            latent_matrix = _matrix_from_long(lat, LATENT_OUTPUTS, coords)
            ge, gl, _ = _mechanistic_gram(latent_matrix, latent_scale_lookup)
            if not ge.empty:
                for key, value in base_meta.items():
                    ge[key] = value
                    gl[key] = value
                ge["basis"] = basis
                gl["basis"] = basis
                gram_eigs.append(ge)
                gram_loads.append(gl)

        candidate_matrix = _matrix_from_long(obs, feature_names, EFFECTIVE_CANDIDATE11)
        selected, estimated_rank = _select_subset(candidate_matrix, covariance, maximum=7)
        for rank_index, coordinate in enumerate(selected, 1):
            subset_rows.append({**base_meta, "selection_rank": rank_index, "coordinate": coordinate, "estimated_whitened_rank": estimated_rank})
        if selected:
            subset_matrix = candidate_matrix[selected]
            eigen, loading, _ = _fim(subset_matrix, covariance)
            for key, value in base_meta.items():
                eigen[key] = value
                loading[key] = value
            eigen["basis"] = "consensus_subset"
            loading["basis"] = "consensus_subset"
            eig_by_basis["consensus_subset"].append(eigen)
            load_by_basis["consensus_subset"].append(loading)
            vals = eigen["eigenvalue"].to_numpy(float)
            positive = vals[vals > 1e-12]
            comparison_rows.append({
                **base_meta,
                "basis": "consensus_subset",
                "n_coordinates": len(selected),
                "rank_gt_1e-12": int(len(positive)),
                "condition_number_positive": float(positive.max() / positive.min()) if len(positive) > 1 else np.nan,
                "log10_eigenvalue_span_positive": float(np.log10(positive.max() / positive.min())) if len(positive) > 1 else np.nan,
                "smallest_nonzero_eigenvalue": float(positive.min()) if len(positive) else np.nan,
            })

    file_map = {
        "full11": "FIM_full11_eigenspectra.csv",
        "intrinsic_raw7": "FIM_intrinsic_raw7_eigenspectra.csv",
        "intrinsic_effective6": "FIM_intrinsic_effective6_eigenspectra.csv",
        "consensus_subset": "FIM_consensus_subset_eigenspectra.csv",
    }
    load_map = {
        "full11": "FIM_full11_mode_loadings.csv",
        "intrinsic_raw7": "FIM_intrinsic_raw7_mode_loadings.csv",
        "intrinsic_effective6": "FIM_intrinsic_effective6_mode_loadings.csv",
        "consensus_subset": "FIM_consensus_subset_mode_loadings.csv",
    }
    for basis in file_map:
        pd.concat(eig_by_basis[basis], ignore_index=True).to_csv(output_dir / file_map[basis], index=False) if eig_by_basis[basis] else pd.DataFrame().to_csv(output_dir / file_map[basis], index=False)
        pd.concat(load_by_basis[basis], ignore_index=True).to_csv(output_dir / load_map[basis], index=False) if load_by_basis[basis] else pd.DataFrame().to_csv(output_dir / load_map[basis], index=False)

    pd.DataFrame(subset_rows).to_csv(output_dir / "FIM_parameter_subset_selection.csv", index=False)
    pd.DataFrame(comparison_rows).to_csv(output_dir / "FIM_basis_comparison.csv", index=False)
    pd.concat(gram_eigs, ignore_index=True).to_csv(output_dir / "mechanistic_Gram_eigenspectra.csv", index=False) if gram_eigs else pd.DataFrame().to_csv(output_dir / "mechanistic_Gram_eigenspectra.csv", index=False)
    pd.concat(gram_loads, ignore_index=True).to_csv(output_dir / "mechanistic_Gram_mode_loadings.csv", index=False) if gram_loads else pd.DataFrame().to_csv(output_dir / "mechanistic_Gram_mode_loadings.csv", index=False)

    summary = {
        "n_source_configurations": int(len(source_manifest)),
        "n_completed_checkpoints": int(len(payloads)),
        "n_status_rows": int(len(status)),
        "n_successful_configurations": int(status["status"].eq("success").sum()) if not status.empty else 0,
        "n_scope_specific_FIMs_full11": int(sum(len(x) > 0 for x in eig_by_basis["full11"])),
        "n_observable_sensitivity_rows": int(len(observable)),
        "n_mechanistic_sensitivity_rows": int(len(latent)),
    }
    write_summary(output_dir.parent / "stage3_identifiability_summary.json", summary)
    return summary


def run_identifiability(
    cfg: Stage3Config,
    limit: int | None = None,
    resume: bool = False,
) -> dict:
    paths = ensure_output_tree(cfg)
    ensemble_path = paths["tables"] / "stage3_configuration_ensemble.csv"
    if not ensemble_path.exists():
        raise FileNotFoundError("Run prepare_stage3.py before Stage 3 identifiability.")
    ensemble = add_effective_coordinates(pd.read_csv(ensemble_path))

    source_path = paths["tables"] / "stage3_identifiability_source_manifest.csv"
    if source_path.exists() and resume:
        sources = pd.read_csv(source_path)
    else:
        sources = select_identifiability_sources(
            ensemble,
            cfg.identifiability_per_db,
            cfg.identifiability_weights,
            cfg.identifiability_max_total,
        )
        sources.to_csv(source_path, index=False)

    scales_path = paths["tables"] / "stage3_coordinate_linear_scales.csv"
    if scales_path.exists() and resume:
        scales = pd.read_csv(scales_path)
    else:
        scales = coordinate_linear_scales(ensemble)
        scales.to_csv(scales_path, index=False)
    scale_lookup = {(str(r.db_file), str(r.coordinate)): float(r.scale) for _, r in scales.iterrows()}

    selected = sources.head(int(limit)) if limit is not None else sources
    checkpoint_dir = paths["checkpoints"] / "identifiability"
    checkpoint_dir.mkdir(parents=True, exist_ok=True)

    pending = []
    for _, row in selected.iterrows():
        checkpoint = _checkpoint_path(checkpoint_dir, str(row["configuration_id"]))
        if resume and checkpoint.exists():
            continue
        pending.append(row)

    print(f"Identifiability sources in manifest: {len(sources)}", flush=True)
    print(f"Sources selected for this invocation: {len(selected)}", flush=True)
    print(f"Pending configurations: {len(pending)}", flush=True)

    for number, row in enumerate(pending, 1):
        cid = str(row["configuration_id"])
        checkpoint = _checkpoint_path(checkpoint_dir, cid)
        try:
            payload = compute_configuration_sensitivities(
                row,
                scale_lookup,
                cfg.sensitivity_relative_step,
                cfg.sensitivity_dt_ms,
            )
        except Exception as exc:
            payload = {
                "configuration_id": cid,
                "db_file": row.get("db_file", ""),
                "experiment": row.get("experiment", ""),
                "current_na": int(row.get("current_na", -1)),
                "trial_number": int(row.get("trial_number", -1)),
                "objective": row.get("objective", np.nan),
                "status": "error",
                "error": f"{type(exc).__name__}: {exc}",
                "runtime_seconds": np.nan,
                "observable_rows": [],
                "latent_rows": [],
                "coordinate_status": [],
            }
        with checkpoint.open("wb") as handle:
            pickle.dump(payload, handle)
        print(
            f"identifiability: {number}/{len(pending)} | {cid} | "
            f"status={payload.get('status')} | runtime={payload.get('runtime_seconds', np.nan):.2f}s",
            flush=True,
        )

    return finalize_identifiability(cfg, sources, checkpoint_dir, paths["tables"], ensemble)
