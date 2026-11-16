from __future__ import annotations

import math
import time

import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist

from stage3.coordinates import EFFECTIVE_DISTANCE_COORDS, add_effective_coordinates
from stage3.distances import standardize

from .config import Stage31Config
from .io import ensure_output_tree, write_summary


SOURCE_DISTANCE_COORDS = (*EFFECTIVE_DISTANCE_COORDS, "kir_rectification_slope_mV", "kir_rectification_shift_mV")
STABLE_TYPES = {"stable_nonzero_flux_NESS", "stable_zero_throughput_equilibrium"}


def _region_candidates(frame: pd.DataFrame, region: str, cfg: Stage31Config) -> pd.DataFrame:
    region = region.upper()
    if region == "DH":
        candidates = frame[frame["baseline_source_phenotype"].eq("DH_LIKE")].copy()
        candidates["_region_score"] = pd.to_numeric(candidates["baseline_DH_directional_fraction"], errors="coerce")
    elif region == "VH":
        allowed = {"VH_LIKE_STRICT_SPATIAL", "VH_LIKE_RECRUITED"}
        if cfg.source_library_allow_vh_proximal:
            allowed.add("VH_PROXIMAL")
        candidates = frame[frame["baseline_source_phenotype"].isin(allowed)].copy()
        candidates["_region_score"] = (
            0.55 * pd.to_numeric(candidates["baseline_VH_directional_fraction"], errors="coerce").fillna(0.0)
            + 0.45 * pd.to_numeric(candidates["baseline_spatial_readiness_score"], errors="coerce").fillna(0.0)
        )
    else:
        raise ValueError(region)
    candidates["_stable"] = candidates.get("equilibrium_type", "").isin(STABLE_TYPES).astype(int)
    candidates["_objective"] = pd.to_numeric(candidates.get("objective", np.nan), errors="coerce").fillna(np.inf)
    candidates["baseline_expected_region"] = region
    return candidates


def _maximin_select(group0: pd.DataFrame, target: int, cfg: Stage31Config) -> pd.DataFrame:
    if group0.empty or target <= 0:
        return group0.head(0).copy()
    group = add_effective_coordinates(group0.copy()).reset_index(drop=True)
    group["kir_rectification_slope_mV"] = pd.to_numeric(
        group.get("kir_rectification_slope_mV", 19.2), errors="coerce"
    ).fillna(19.2)
    group["kir_rectification_shift_mV"] = pd.to_numeric(
        group.get("kir_rectification_shift_mV", 0.0), errors="coerce"
    ).fillna(0.0)
    group = group.sort_values(
        ["_stable", "_region_score", "_objective", "configuration_id"],
        ascending=[False, False, True, True],
    ).reset_index(drop=True)
    if len(group) <= target:
        return group.copy()
    matrix, _ = standardize(group, list(SOURCE_DISTANCE_COORDS), clip=8.0)
    matrix = np.nan_to_num(matrix)
    selected = [0]
    # Preserve source-origin coverage where possible.
    for origin in group["source_origin"].dropna().astype(str).unique():
        if len(selected) >= target:
            break
        pool = [i for i in group.index if i not in selected and str(group.loc[i, "source_origin"]) == origin]
        if not pool:
            continue
        distances = cdist(matrix[pool], matrix[selected]) / math.sqrt(max(matrix.shape[1], 1))
        score = distances.min(axis=1) + 0.15 * group.loc[pool, "_region_score"].to_numpy(float)
        selected.append(pool[int(np.argmax(score))])
    while len(selected) < target:
        remaining = [i for i in group.index if i not in selected]
        distances = cdist(matrix[remaining], matrix[selected]) / math.sqrt(max(matrix.shape[1], 1))
        min_distance = distances.min(axis=1)
        stability_bonus = 0.10 * group.loc[remaining, "_stable"].to_numpy(float)
        phenotype_bonus = 0.15 * group.loc[remaining, "_region_score"].to_numpy(float)
        objective = group.loc[remaining, "_objective"].to_numpy(float)
        finite_objective = np.where(np.isfinite(objective), objective, np.nanmax(objective[np.isfinite(objective)]) if np.isfinite(objective).any() else 1.0)
        objective_rank = pd.Series(finite_objective).rank(pct=True, ascending=False).to_numpy(float)
        score = min_distance + stability_bonus + phenotype_bonus + 0.05 * objective_rank
        selected.append(remaining[int(np.argmax(score))])
    return group.iloc[selected].copy()


def select_stage31_sources(cfg: Stage31Config, profile: str = "full") -> dict:
    start = time.time()
    paths = ensure_output_tree(cfg)
    baseline_path = paths["stage31_tables"] / "stage31_baseline_CONTROL_source_audit.csv"
    if not baseline_path.exists():
        raise FileNotFoundError("Run prepare_stage31.py first.")
    baseline = pd.read_csv(baseline_path, low_memory=False)
    baseline["stage31_structural_resolved"] = True
    baseline["stage31_structural_robust"] = True

    new_path = paths["stage31_tables"] / f"stage31_structurally_robust_new_candidates_{profile}.csv"
    new_candidates = pd.read_csv(new_path, low_memory=False) if new_path.exists() and new_path.stat().st_size > 1 else pd.DataFrame()
    combined = pd.concat([baseline, new_candidates], ignore_index=True, sort=False).drop_duplicates("configuration_id")
    combined = combined[
        combined.get("stage31_structural_resolved", True).fillna(False)
        & combined.get("stage31_structural_robust", True).fillna(False)
    ].copy()

    selected_frames = []
    shortage_rows = []
    target = int(cfg.source_library_per_current_per_region)
    for current in sorted(pd.to_numeric(combined["current_na"], errors="coerce").dropna().astype(int).unique()):
        current_group = combined[pd.to_numeric(combined["current_na"], errors="coerce").eq(current)].copy()
        for region in ("DH", "VH"):
            candidates = _region_candidates(current_group, region, cfg)
            selected = _maximin_select(candidates, min(target, len(candidates)), cfg)
            selected["phenotype_source_group"] = f"{region}_LIKE"
            selected["source_rank_within_current_region"] = np.arange(1, len(selected) + 1)
            selected["stage31_source_library_version"] = "3.1-baseline-phenotype-completed"
            selected_frames.append(selected)
            shortage_rows.append(
                {
                    "current_na": current,
                    "baseline_expected_region": region,
                    "n_candidates_available": int(len(candidates)),
                    "n_selected": int(len(selected)),
                    "target": target,
                    "shortage": int(max(0, target - len(selected))),
                    "n_strict_spatial_available": int(
                        candidates.get("baseline_source_phenotype", pd.Series(dtype=object)).eq("VH_LIKE_STRICT_SPATIAL").sum()
                    ),
                    "n_recruited_VH_available": int(
                        candidates.get("baseline_source_phenotype", pd.Series(dtype=object)).eq("VH_LIKE_RECRUITED").sum()
                    ),
                    "n_proximal_VH_available": int(
                        candidates.get("baseline_source_phenotype", pd.Series(dtype=object)).eq("VH_PROXIMAL").sum()
                    ),
                }
            )
    library = pd.concat(selected_frames, ignore_index=True) if selected_frames else pd.DataFrame()
    library = library.drop(columns=[column for column in library.columns if column.startswith("_")], errors="ignore")
    if not library.empty and library["configuration_id"].duplicated().any():
        duplicates = library[library["configuration_id"].duplicated(False)][
            ["configuration_id", "current_na", "baseline_expected_region"]
        ]
        raise RuntimeError("Stage-3.1 source library contains duplicate IDs:\n" + duplicates.to_string(index=False))

    library.to_csv(paths["stage31_tables"] / "stage31_source_library.csv", index=False)
    library[library["baseline_expected_region"].eq("DH")].to_csv(
        paths["stage31_tables"] / "stage31_DH_source_library.csv", index=False
    )
    library[library["baseline_expected_region"].eq("VH")].to_csv(
        paths["stage31_tables"] / "stage31_VH_source_library.csv", index=False
    )
    shortages = pd.DataFrame(shortage_rows)
    shortages.to_csv(paths["stage31_tables"] / "stage31_source_library_coverage.csv", index=False)

    summary = {
        "pipeline_version": "3.1.0-source-phenotype-completion",
        "stage": "source_selection",
        "runtime_seconds": time.time() - start,
        "n_combined_eligible_sources": int(len(combined)),
        "n_selected_sources": int(len(library)),
        "n_DH_sources": int(library["baseline_expected_region"].eq("DH").sum()) if not library.empty else 0,
        "n_VH_sources": int(library["baseline_expected_region"].eq("VH").sum()) if not library.empty else 0,
        "n_strict_spatial_sources": int(library.get("baseline_source_phenotype", pd.Series(dtype=object)).eq("VH_LIKE_STRICT_SPATIAL").sum()),
        "n_source_shortages": int((shortages["shortage"] > 0).sum()) if not shortages.empty else 0,
        "source_origin_counts": {
            str(key): int(value)
            for key, value in library.get("source_origin", pd.Series(dtype=object)).value_counts(dropna=False).items()
        },
    }
    write_summary(paths["stage31_root"] / "stage31_source_selection_summary.json", summary)
    return summary
