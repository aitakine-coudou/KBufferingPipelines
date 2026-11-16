from __future__ import annotations

import math
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist

from .config import Stage3Config
from .coordinates import EFFECTIVE_DISTANCE_COORDS, KO_DISTANCE_COORDS, ROBUST_MECHANISM_COORDS, add_effective_coordinates
from .distances import standardize
from .io import ensure_output_tree, source_paths, write_summary

EXPECTED_REASONS = (
    "best_objective",
    "most_local_robust_mechanism",
    "most_spatial_robust_mechanism",
    "most_balanced_robust_mechanism",
    "maximin_mechanism_diversity",
)


def _distance(matrix: np.ndarray) -> np.ndarray:
    data = np.nan_to_num(matrix, nan=0.0, posinf=0.0, neginf=0.0)
    return cdist(data, data) / math.sqrt(max(data.shape[1], 1))


def _maximin_pick(candidates: list[int], selected: list[int], distance: np.ndarray, objective: np.ndarray) -> int:
    if not candidates:
        raise RuntimeError("No candidates available for maximin selection.")
    if not selected:
        return min(candidates, key=lambda i: (objective[i], i))
    scores = []
    for index in candidates:
        min_distance = float(np.min(distance[index, selected]))
        scores.append((min_distance, -objective[index] if np.isfinite(objective[index]) else -np.inf, -index, index))
    return max(scores)[-1]


def _select_neighbourhood(
    group: pd.DataFrame,
    indices: list[int],
    anchor_index: int,
    target: int,
    parameter_distance: np.ndarray,
    mechanism_distance: np.ndarray,
    Ko_distance: np.ndarray,
    objective: np.ndarray,
    globally_used: set[int],
) -> tuple[list[int], dict[int, str]]:
    available = [i for i in indices if i not in globally_used]
    selected: list[int] = []
    reasons: dict[int, str] = {}

    def add(index: int, reason: str) -> None:
        if index not in selected and index not in globally_used and len(selected) < target:
            selected.append(index)
            globally_used.add(index)
            reasons[index] = reason

    add(anchor_index, "anchor")

    # Mechanism medoid within the assigned neighbourhood.
    medoid_candidates = [i for i in available if i not in selected]
    if medoid_candidates:
        local = mechanism_distance[np.ix_(medoid_candidates, medoid_candidates)]
        medoid = medoid_candidates[int(np.argmin(np.nanmean(local, axis=1)))]
        add(medoid, "mechanism_medoid")

    anchor_ko = Ko_distance[anchor_index]
    assigned = [i for i in available if i not in selected]
    finite_ko = np.array([anchor_ko[i] for i in assigned], float)
    median_ko = float(np.nanmedian(finite_ko)) if len(finite_ko) else np.nan
    similar_pool = [i for i in assigned if np.isfinite(anchor_ko[i]) and anchor_ko[i] <= median_ko]
    divergent_pool = [i for i in assigned if np.isfinite(anchor_ko[i]) and anchor_ko[i] > median_ko]

    for _ in range(4):
        pool = [i for i in similar_pool if i not in selected and i not in globally_used]
        if not pool or len(selected) >= target:
            break
        pick = _maximin_pick(pool, selected or [anchor_index], parameter_distance, objective)
        add(pick, "parameter_far_Ko_similar")

    for _ in range(4):
        pool = [i for i in divergent_pool if i not in selected and i not in globally_used]
        if not pool or len(selected) >= target:
            break
        pick = _maximin_pick(pool, selected or [anchor_index], parameter_distance, objective)
        add(pick, "parameter_far_Ko_divergent")

    while len(selected) < target:
        pool = [i for i in available if i not in selected and i not in globally_used]
        if not pool:
            break
        pick = _maximin_pick(pool, selected or [anchor_index], parameter_distance, objective)
        add(pick, "parameter_maximin_fill")

    return selected, reasons


def select_hierarchical_sources(cfg: Stage3Config) -> dict:
    paths = ensure_output_tree(cfg)
    ensemble_path = paths["tables"] / "stage3_configuration_ensemble.csv"
    if not ensemble_path.exists():
        raise FileNotFoundError("Run prepare_stage3.py first.")
    ensemble = add_effective_coordinates(pd.read_csv(ensemble_path))
    control = ensemble[ensemble["experiment"].astype(str).str.upper().eq("CONTROL")].copy()
    anchor_path = source_paths(cfg)["operator_sources_30"]
    anchors = pd.read_csv(anchor_path)

    selected_rows = []
    assignment_rows = []
    coverage_rows = []

    for current_na, group0 in control.groupby("current_na", sort=True):
        group = group0.sort_values(["objective", "configuration_id"]).reset_index(drop=True)
        current_anchors = anchors[pd.to_numeric(anchors["current_na"], errors="coerce").eq(int(current_na))].copy()
        if len(current_anchors) != cfg.mechanism_neighbourhoods_per_current:
            raise RuntimeError(
                f"Expected {cfg.mechanism_neighbourhoods_per_current} anchors at {current_na} nA; found {len(current_anchors)}."
            )
        if set(current_anchors["selection_reason"]) != set(EXPECTED_REASONS):
            raise RuntimeError(f"Unexpected anchor roles at {current_na} nA.")

        index_by_id = {cid: i for i, cid in enumerate(group["configuration_id"])}
        anchor_indices = []
        anchor_labels = []
        for _, anchor in current_anchors.sort_values("selection_rank_within_current").iterrows():
            cid = str(anchor["configuration_id"])
            if cid not in index_by_id:
                raise RuntimeError(f"Anchor {cid} is absent from the robust CONTROL ensemble.")
            anchor_indices.append(index_by_id[cid])
            anchor_labels.append(str(anchor["selection_reason"]))

        mechanism_z, mechanism_scaling = standardize(group, list(ROBUST_MECHANISM_COORDS), clip=6.0)
        parameter_z, parameter_scaling = standardize(group, list(EFFECTIVE_DISTANCE_COORDS), clip=8.0)
        Ko_z, Ko_scaling = standardize(group, list(KO_DISTANCE_COORDS), clip=8.0)
        mechanism_distance = _distance(mechanism_z)
        parameter_distance = _distance(parameter_z)
        Ko_distance = _distance(Ko_z)
        objective = pd.to_numeric(group["objective"], errors="coerce").to_numpy(float)

        anchor_matrix = mechanism_z[anchor_indices]
        to_anchor = cdist(np.nan_to_num(mechanism_z), np.nan_to_num(anchor_matrix)) / math.sqrt(max(mechanism_z.shape[1], 1))
        assignment = np.argmin(to_anchor, axis=1)

        for index, row in group.iterrows():
            anchor_slot = int(assignment[index])
            assignment_rows.append({
                "configuration_id": row["configuration_id"],
                "current_na": int(current_na),
                "mechanism_neighbourhood": anchor_labels[anchor_slot],
                "anchor_configuration_id": group.loc[anchor_indices[anchor_slot], "configuration_id"],
                "distance_to_anchor_mechanism": float(to_anchor[index, anchor_slot]),
                "assigned_neighbourhood_size": int(np.sum(assignment == anchor_slot)),
            })

        globally_used: set[int] = set()
        per_neighbourhood: dict[int, tuple[list[int], dict[int, str]]] = {}
        for slot, anchor_index in enumerate(anchor_indices):
            indices = np.where(assignment == slot)[0].tolist()
            selected, reasons = _select_neighbourhood(
                group,
                indices,
                anchor_index,
                cfg.sources_per_neighbourhood,
                parameter_distance,
                mechanism_distance,
                Ko_distance,
                objective,
                globally_used,
            )
            per_neighbourhood[slot] = (selected, reasons)

        # Fill sparse neighbourhoods from the nearest globally unused candidates.
        for slot, anchor_index in enumerate(anchor_indices):
            selected, reasons = per_neighbourhood[slot]
            while len(selected) < cfg.sources_per_neighbourhood:
                pool = [i for i in range(len(group)) if i not in globally_used]
                if not pool:
                    raise RuntimeError(f"Insufficient unique CONTROL sources at {current_na} nA.")
                pool.sort(key=lambda i: (to_anchor[i, slot], objective[i], str(group.loc[i, "configuration_id"])))
                pick = pool[0]
                selected.append(pick)
                globally_used.add(pick)
                reasons[pick] = "borrowed_nearest_to_sparse_neighbourhood"
            per_neighbourhood[slot] = (selected, reasons)

        if len(globally_used) != cfg.mechanism_neighbourhoods_per_current * cfg.sources_per_neighbourhood:
            raise RuntimeError(f"Unexpected selected-source count at {current_na} nA: {len(globally_used)}")

        for slot, (selected, reasons) in per_neighbourhood.items():
            anchor_index = anchor_indices[slot]
            for rank, index in enumerate(selected, 1):
                row = group.loc[index].to_dict()
                row.update({
                    "mechanism_neighbourhood": anchor_labels[slot],
                    "anchor_configuration_id": group.loc[anchor_index, "configuration_id"],
                    "source_rank_within_neighbourhood": rank,
                    "source_selection_reason_stage3": reasons[index],
                    "mechanism_distance_to_anchor": float(mechanism_distance[index, anchor_index]),
                    "parameter_distance_to_anchor": float(parameter_distance[index, anchor_index]),
                    "Ko_distance_to_anchor": float(Ko_distance[index, anchor_index]),
                    "source_panel_version": "3.0-hierarchical-300",
                })
                selected_rows.append(row)

            coverage_rows.append({
                "current_na": int(current_na),
                "mechanism_neighbourhood": anchor_labels[slot],
                "assigned_population_size": int(np.sum(assignment == slot)),
                "n_selected": len(selected),
                "maximum_selected_parameter_distance_to_anchor": float(max(parameter_distance[i, anchor_index] for i in selected)),
                "maximum_selected_Ko_distance_to_anchor": float(max(Ko_distance[i, anchor_index] for i in selected)),
                "maximum_selected_mechanism_distance_to_anchor": float(max(mechanism_distance[i, anchor_index] for i in selected)),
            })

    manifest = pd.DataFrame(selected_rows)
    assignments = pd.DataFrame(assignment_rows)
    coverage = pd.DataFrame(coverage_rows)

    expected = 6 * cfg.mechanism_neighbourhoods_per_current * cfg.sources_per_neighbourhood
    if len(manifest) != expected or manifest["configuration_id"].nunique() != expected:
        raise RuntimeError(
            f"Expected {expected} unique Stage 3 operator sources; found {len(manifest)} rows and "
            f"{manifest['configuration_id'].nunique()} unique IDs."
        )

    manifest.to_csv(paths["tables"] / "operator_source_manifest_hierarchical_300.csv", index=False)
    assignments.to_csv(paths["tables"] / "operator_source_neighbourhood_assignments.csv", index=False)
    coverage.to_csv(paths["tables"] / "operator_source_selection_summary_stage3.csv", index=False)

    stable = manifest[manifest["equilibrium_type"].isin(["stable_nonzero_flux_NESS", "stable_zero_throughput_equilibrium"])].copy()
    stable.to_csv(paths["tables"] / "operator_source_stable_forward_subset.csv", index=False)

    summary = {
        "n_sources": int(len(manifest)),
        "n_unique_sources": int(manifest["configuration_id"].nunique()),
        "n_stable_forward_sources": int(len(stable)),
        "sources_per_current": {str(int(k)): int(v) for k, v in manifest.groupby("current_na").size().items()},
        "sources_per_neighbourhood": int(cfg.sources_per_neighbourhood),
        "neighbourhoods_per_current": int(cfg.mechanism_neighbourhoods_per_current),
        "selection_reason_counts": {str(k): int(v) for k, v in manifest["source_selection_reason_stage3"].value_counts().items()},
    }
    write_summary(paths["root"] / "stage3_source_selection_summary.json", summary)
    return summary
