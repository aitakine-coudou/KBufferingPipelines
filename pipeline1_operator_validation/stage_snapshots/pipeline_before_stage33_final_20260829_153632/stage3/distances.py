from __future__ import annotations

from collections.abc import Iterable
import math

import numpy as np
import pandas as pd
from sklearn.covariance import LedoitWolf

EPS = 1e-12


def robust_location_scale(frame: pd.DataFrame, columns: Iterable[str]) -> pd.DataFrame:
    rows = []
    for column in columns:
        values = pd.to_numeric(frame[column], errors="coerce").replace([np.inf, -np.inf], np.nan)
        median = float(values.median())
        q1 = float(values.quantile(0.25))
        q3 = float(values.quantile(0.75))
        iqr = q3 - q1
        mad = float(np.nanmedian(np.abs(values.to_numpy(float) - median)))
        mad_scale = 1.4826 * mad
        std = float(values.std(ddof=1))
        if np.isfinite(iqr) and iqr > EPS:
            scale, method = iqr, "IQR"
        elif np.isfinite(mad_scale) and mad_scale > EPS:
            scale, method = mad_scale, "MAD"
        elif np.isfinite(std) and std > EPS:
            scale, method = std, "SD"
        else:
            scale, method = 1.0, "constant_fallback"
        rows.append({"coordinate": column, "median": median, "scale": scale, "scale_method": method})
    return pd.DataFrame(rows)


def standardize(frame: pd.DataFrame, columns: list[str], scaling: pd.DataFrame | None = None, clip: float | None = None) -> tuple[np.ndarray, pd.DataFrame]:
    if scaling is None:
        scaling = robust_location_scale(frame, columns)
    lookup = scaling.set_index("coordinate")
    arrays = []
    for column in columns:
        values = pd.to_numeric(frame[column], errors="coerce").to_numpy(float)
        center = float(lookup.loc[column, "median"])
        scale = float(lookup.loc[column, "scale"])
        z = (values - center) / scale
        if clip is not None:
            z = np.clip(z, -float(clip), float(clip))
        arrays.append(z)
    matrix = np.column_stack(arrays) if arrays else np.empty((len(frame), 0))
    return matrix, scaling


def nan_euclidean_rows(a: np.ndarray, b: np.ndarray, normalize_dim: bool = True) -> np.ndarray:
    diff = a - b
    valid = np.isfinite(diff)
    count = valid.sum(axis=1)
    squared = np.where(valid, diff * diff, 0.0).sum(axis=1)
    if normalize_dim:
        squared = squared / np.maximum(count, 1)
    out = np.sqrt(squared)
    out[count == 0] = np.nan
    return out


def pair_distances_from_ids(pairs: pd.DataFrame, vectors: pd.DataFrame, columns: list[str], id_column: str = "configuration_id") -> np.ndarray:
    lookup = vectors.set_index(id_column)[columns]
    a = lookup.reindex(pairs["configuration_a"]).to_numpy(float)
    b = lookup.reindex(pairs["configuration_b"]).to_numpy(float)
    return nan_euclidean_rows(a, b, normalize_dim=True)


def ledoit_wolf_inverse(matrix: np.ndarray) -> np.ndarray:
    complete = np.isfinite(matrix).all(axis=1)
    data = matrix[complete]
    if len(data) < 2 or data.shape[1] == 0:
        return np.eye(matrix.shape[1])
    cov = LedoitWolf().fit(data).covariance_
    return np.linalg.pinv(cov, rcond=1e-10)


def mahalanobis_pair_distances(pairs: pd.DataFrame, vectors: pd.DataFrame, columns: list[str], id_column: str = "configuration_id") -> np.ndarray:
    lookup = vectors.set_index(id_column)[columns]
    matrix = lookup.to_numpy(float)
    inv = ledoit_wolf_inverse(matrix)
    a = lookup.reindex(pairs["configuration_a"]).to_numpy(float)
    b = lookup.reindex(pairs["configuration_b"]).to_numpy(float)
    diff = a - b
    valid = np.isfinite(diff).all(axis=1)
    out = np.full(len(pairs), np.nan)
    out[valid] = np.sqrt(np.maximum(0.0, np.einsum("ij,jk,ik->i", diff[valid], inv, diff[valid])))
    return out


def greedy_cover(ids: list[str], distance_matrix: np.ndarray, radius: float, objective: pd.Series | None = None) -> tuple[list[str], dict[str, str]]:
    if not ids:
        return [], {}
    n = len(ids)
    uncovered = set(range(n))
    representatives: list[int] = []
    assignment: dict[str, str] = {}
    if objective is not None:
        order = np.argsort(pd.to_numeric(objective.reindex(ids), errors="coerce").fillna(np.inf).to_numpy())
        first = int(order[0])
    else:
        first = 0
    candidates = [first]
    while uncovered:
        if candidates:
            rep = candidates.pop(0)
            if rep not in uncovered:
                continue
        elif representatives:
            min_distance = np.min(distance_matrix[:, representatives], axis=1)
            min_distance[[i for i in range(n) if i not in uncovered]] = -np.inf
            rep = int(np.nanargmax(min_distance))
        else:
            rep = min(uncovered)
        representatives.append(rep)
        covered = [i for i in uncovered if np.isfinite(distance_matrix[i, rep]) and distance_matrix[i, rep] <= radius]
        if rep not in covered:
            covered.append(rep)
        for i in covered:
            assignment[ids[i]] = ids[rep]
            uncovered.discard(i)
    return [ids[i] for i in representatives], assignment


def nondominated_mask(frame: pd.DataFrame, maximize: list[str], minimize: list[str]) -> np.ndarray:
    if frame.empty:
        return np.array([], dtype=bool)
    values = frame[maximize + minimize].apply(pd.to_numeric, errors="coerce").to_numpy(float)
    for j in range(len(maximize), values.shape[1]):
        values[:, j] *= -1.0
    mask = np.ones(len(frame), dtype=bool)
    for i in range(len(frame)):
        if not mask[i] or not np.isfinite(values[i]).all():
            continue
        dominates_i = np.all(values >= values[i], axis=1) & np.any(values > values[i], axis=1)
        if np.any(dominates_i):
            mask[i] = False
    return mask
