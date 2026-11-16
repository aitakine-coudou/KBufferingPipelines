from __future__ import annotations

from pathlib import Path
import json
import math

import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist

from .config import Stage3Config
from .coordinates import EFFECTIVE_DISTANCE_COORDS, add_effective_coordinates
from .distances import (
    greedy_cover,
    mahalanobis_pair_distances,
    pair_distances_from_ids,
    robust_location_scale,
    standardize,
)
from .io import ensure_output_tree, source_paths, write_summary

RAW_DISTANCE_COORDS = (
    "gki", "d", "pk", "gs", "gt", "eps", "K_bath_value_middle",
    "gl_a", "Va_s", "Va_l", "zth", "zs", "ca", "w_a", "wo",
)

CATEGORIES = (
    "parameter_redundancy_or_practical_nonidentifiability",
    "observational_equivalence_hidden_Ko_prediction_divergence",
    "model_internal_functional_degeneracy_candidate_not_cell_level_validated",
    "different_observable_function",
)


def _transform_parameter_frame(frame: pd.DataFrame, columns: tuple[str, ...]) -> pd.DataFrame:
    out = pd.DataFrame(index=frame.index)
    linear = {"K_bath_value_middle", "Va_s", "Va_l", "zth", "gate_midpoint_mM"}
    for column in columns:
        values = pd.to_numeric(frame[column], errors="coerce")
        if column in linear:
            out[column] = values
        else:
            out[column] = np.log10(values.where(values > 0))
    return out


def _distance_matrix(matrix: np.ndarray) -> np.ndarray:
    if matrix.shape[1] == 0:
        return np.zeros((len(matrix), len(matrix)))
    data = np.asarray(matrix, float)
    # Missing values are replaced by coordinate medians (zero after standardization).
    data = np.nan_to_num(data, nan=0.0, posinf=0.0, neginf=0.0)
    return cdist(data, data, metric="euclidean") / math.sqrt(max(data.shape[1], 1))


def _thresholds(
    matrix: np.ndarray,
    near_quantile: float,
    far_quantile: float,
) -> tuple[float, float]:
    if len(matrix) < 2:
        return np.nan, np.nan
    if not 0.0 < float(near_quantile) < 1.0:
        raise ValueError("parameter_near_quantile must lie strictly between 0 and 1.")
    if not 0.0 < float(far_quantile) < 1.0:
        raise ValueError("parameter_far_quantile must lie strictly between 0 and 1.")
    dist = _distance_matrix(matrix)
    np.fill_diagonal(dist, np.inf)
    nearest = np.nanmin(dist, axis=1)
    upper = dist[np.triu_indices(len(dist), 1)]
    upper = upper[np.isfinite(upper)]
    near = float(np.quantile(nearest[np.isfinite(nearest)], near_quantile)) if np.isfinite(nearest).any() else np.nan
    far = float(np.quantile(upper, far_quantile)) if len(upper) else np.nan
    if np.isfinite(near) and np.isfinite(far) and far < near:
        far = near
    return near, far


def _parameter_relation(distance: pd.Series, near: float, far: float) -> pd.Series:
    values = pd.to_numeric(distance, errors="coerce")
    result = pd.Series("parameter_intermediate", index=distance.index, dtype=object)
    result[values <= near] = "parameter_near"
    result[values >= far] = "parameter_far"
    result[~np.isfinite(values)] = "parameter_undefined"
    return result


def _combined_interpretation(base: str, relation: str) -> str:
    if base == "parameter_redundancy_or_practical_nonidentifiability":
        return "numerical_or_practical_duplicate" if relation == "parameter_near" else (
            "parameter_compensation_same_realized_function" if relation == "parameter_far" else "practical_nonidentifiability_intermediate_parameter_distance"
        )
    if base == "observational_equivalence_hidden_Ko_prediction_divergence":
        return "hidden_Ko_divergence_parameter_distinct" if relation == "parameter_far" else "hidden_Ko_divergence_parameter_near_or_intermediate"
    if base == "model_internal_functional_degeneracy_candidate_not_cell_level_validated":
        return "strongest_model_internal_functional_degeneracy_candidate" if relation == "parameter_far" else "mechanism_divergence_without_large_effective_parameter_separation"
    return "different_observable_function"


def _membership_table(group: pd.DataFrame) -> pd.DataFrame:
    if group.empty:
        return pd.DataFrame()
    common = [
        "experiment", "current_na", "acceptance_scope", "degeneracy_category",
        "dF_mahalanobis", "dM_robust", "dM_state_sensitive",
        "dKo_model_internal", "dP_effective", "parameter_relation",
    ]
    left = group[common + ["configuration_a", "configuration_b"]].rename(
        columns={"configuration_a": "configuration_id", "configuration_b": "partner_id"}
    )
    right = group[common + ["configuration_a", "configuration_b"]].rename(
        columns={"configuration_b": "configuration_id", "configuration_a": "partner_id"}
    )
    long = pd.concat([left, right], ignore_index=True)
    return long.groupby(
        ["experiment", "current_na", "acceptance_scope", "degeneracy_category", "configuration_id"],
        as_index=False,
        sort=False,
    ).agg(
        n_partners_in_category=("partner_id", "nunique"),
        minimum_dF=("dF_mahalanobis", "min"),
        median_dP_effective=("dP_effective", "median"),
        maximum_dP_effective=("dP_effective", "max"),
        median_dM=("dM_robust", "median"),
        median_dM_state_sensitive=("dM_state_sensitive", "median"),
        median_dKo=("dKo_model_internal", "median"),
        dominant_parameter_relation=("parameter_relation", lambda x: x.value_counts().index[0]),
    )


def augment_pairwise(cfg: Stage3Config, resume: bool = False) -> dict:
    paths = ensure_output_tree(cfg)
    ensemble_path = paths["tables"] / "stage3_configuration_ensemble.csv"
    if not ensemble_path.exists():
        raise FileNotFoundError("Run prepare_stage3.py first.")
    ensemble = add_effective_coordinates(pd.read_csv(ensemble_path))
    source = source_paths(cfg)["pairwise"]
    augmented_path = paths["tables"] / "pairwise_degeneracy_augmented_stage3.csv"
    if resume and augmented_path.exists():
        pairs = pd.read_csv(augmented_path)
        if len(pairs) != 577633:
            raise RuntimeError(f"Existing augmented pair table has {len(pairs)} rows, expected 577633.")
        augmented = pairs
        output_groups = []
    else:
        pairs = pd.read_csv(source)
        if len(pairs) != 577633:
            raise RuntimeError(f"Expected 577633 corrected pair rows; found {len(pairs)}.")
        augmented = None
        output_groups = []

    ensemble_lookup = ensemble.set_index("configuration_id")
    threshold_rows = []
    prototype_rows = []
    representative_rows = []

    group_columns = ["experiment", "current_na", "acceptance_scope"]
    pair_groups = list((augmented if augmented is not None else pairs).groupby(group_columns, sort=True))
    for keys, group0 in pair_groups:
        experiment, current_na, scope = keys
        ids = sorted(set(group0["configuration_a"]) | set(group0["configuration_b"]))
        configs = ensemble_lookup.reindex(ids).reset_index()
        if configs["configuration_id"].isna().any():
            raise RuntimeError(f"Missing configuration metadata in pair group {keys}.")

        eff_t = _transform_parameter_frame(configs, EFFECTIVE_DISTANCE_COORDS)
        eff_z, eff_scaling = standardize(eff_t, list(EFFECTIVE_DISTANCE_COORDS), clip=8.0)

        group = group0.copy()
        if augmented is None:
            raw_t = _transform_parameter_frame(configs, RAW_DISTANCE_COORDS)
            raw_z, raw_scaling = standardize(raw_t, list(RAW_DISTANCE_COORDS), clip=8.0)
            raw_vectors = pd.DataFrame(raw_z, columns=list(RAW_DISTANCE_COORDS))
            raw_vectors.insert(0, "configuration_id", ids)
            eff_vectors = pd.DataFrame(eff_z, columns=list(EFFECTIVE_DISTANCE_COORDS))
            eff_vectors.insert(0, "configuration_id", ids)

            group["dP_raw"] = pair_distances_from_ids(group, raw_vectors, list(RAW_DISTANCE_COORDS))
            group["dP_effective"] = pair_distances_from_ids(group, eff_vectors, list(EFFECTIVE_DISTANCE_COORDS))
            group["dP_shrinkage"] = mahalanobis_pair_distances(group, eff_vectors, list(EFFECTIVE_DISTANCE_COORDS))

            families = configs.set_index("configuration_id")["gate_family"]
            group["gate_family_a"] = families.reindex(group["configuration_a"]).to_numpy()
            group["gate_family_b"] = families.reindex(group["configuration_b"]).to_numpy()
            group["same_gate_family"] = group["gate_family_a"].eq(group["gate_family_b"])

            near, far = _thresholds(eff_z, cfg.parameter_near_quantile, cfg.parameter_far_quantile)
            group["parameter_distance_percentile"] = group["dP_effective"].rank(pct=True, method="average")
            group["parameter_relation"] = _parameter_relation(group["dP_effective"], near, far)
            group["combined_degeneracy_interpretation"] = [
                _combined_interpretation(base, relation)
                for base, relation in zip(group["degeneracy_category"], group["parameter_relation"])
            ]
            threshold_rows.append({
                "experiment": experiment,
                "current_na": int(current_na),
                "acceptance_scope": scope,
                "n_configurations": len(ids),
                "parameter_near_threshold": near,
                "parameter_far_threshold": far,
                "near_rule": f"{cfg.parameter_near_quantile:.3f} quantile of within-group nearest-neighbour distance",
                "far_rule": f"{cfg.parameter_far_quantile:.3f} quantile of all within-group pair distances",
            })
            output_groups.append(group)

        distance = _distance_matrix(eff_z)
        objective = ensemble_lookup["objective"]
        for category, category_pairs in group.groupby("degeneracy_category", sort=True):
            category_ids = sorted(set(category_pairs["configuration_a"]) | set(category_pairs["configuration_b"]))
            if not category_ids:
                continue
            subset_indices = [ids.index(cid) for cid in category_ids]
            subdistance = distance[np.ix_(subset_indices, subset_indices)]
            for radius in cfg.parameter_radii:
                reps, assignment = greedy_cover(category_ids, subdistance, float(radius), objective=objective)
                prototype_rows.append({
                    "experiment": experiment,
                    "current_na": int(current_na),
                    "acceptance_scope": scope,
                    "degeneracy_category": category,
                    "parameter_radius": float(radius),
                    "n_configurations": len(category_ids),
                    "n_parameter_prototypes": len(reps),
                })
                counts = pd.Series(assignment).value_counts()
                for rep in reps:
                    representative_rows.append({
                        "experiment": experiment,
                        "current_na": int(current_na),
                        "acceptance_scope": scope,
                        "degeneracy_category": category,
                        "parameter_radius": float(radius),
                        "representative_configuration_id": rep,
                        "n_configurations_covered": int(counts.get(rep, 0)),
                        "representative_objective": float(objective.get(rep, np.nan)),
                    })

    if augmented is None:
        augmented = pd.concat(output_groups, ignore_index=True)
        if len(augmented) != len(pairs):
            raise RuntimeError("Pairwise augmentation changed the pair-row count.")
        augmented.to_csv(augmented_path, index=False)
        pd.DataFrame(threshold_rows).to_csv(paths["tables"] / "parameter_distance_thresholds_stage3.csv", index=False)
    elif not (paths["tables"] / "parameter_distance_thresholds_stage3.csv").exists():
        raise FileNotFoundError("Resume requested but parameter_distance_thresholds_stage3.csv is missing.")

    membership = _membership_table(augmented)
    membership.to_csv(paths["tables"] / "configuration_category_membership.csv", index=False)
    membership[membership["experiment"].eq("CONTROL")].to_csv(paths["tables"] / "control_configuration_category_membership.csv", index=False)
    pd.DataFrame(prototype_rows).to_csv(paths["tables"] / "prototype_counts_vs_parameter_radius.csv", index=False)
    pd.DataFrame(representative_rows).to_csv(paths["tables"] / "category_parameter_representatives.csv", index=False)

    # Representative pairs emphasizing hidden-Ko and mechanism divergence.
    reps = []
    for keys, group in augmented.groupby(group_columns + ["degeneracy_category"], sort=True):
        q = group.sort_values(
            ["dP_effective", "dM_robust", "dKo_model_internal"],
            ascending=[False, False, False],
        ).head(10)
        reps.append(q)
    representative_pairs = pd.concat(reps, ignore_index=True)
    representative_pairs.to_csv(paths["tables"] / "category_Ko_representatives.csv", index=False)

    summary = {
        "n_augmented_pairs": int(len(augmented)),
        "n_membership_rows": int(len(membership)),
        "n_control_membership_rows": int(membership["experiment"].eq("CONTROL").sum()),
        "category_counts": {str(k): int(v) for k, v in augmented["degeneracy_category"].value_counts().items()},
        "parameter_relation_counts": {str(k): int(v) for k, v in augmented["parameter_relation"].value_counts().items()},
    }
    write_summary(paths["root"] / "stage3_pairwise_summary.json", summary)
    return summary
