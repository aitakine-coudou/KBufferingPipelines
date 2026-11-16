#!/usr/bin/env python3
"""Select a mechanism-diverse panel of robust CONTROL operator sources.

The input must be the enriched structurally robust/resolved manifest containing
realized mechanism metrics from the Stage 1 screen.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

CURRENTS_NA = (50, 75, 100, 125, 150, 175)
MECHANISM_COLUMNS = (
    "stim_log10_Q_Kir",
    "stim_log10_Q_gap_electrical",
    "stim_current_log10_kir_over_gap",
    "stim_mean_Va_minus_EK",
    "stim_voltage_coupling_fraction",
    "stim_kir_current_fraction",
)
REASONS = (
    "best_objective",
    "most_local_robust_mechanism",
    "most_spatial_robust_mechanism",
    "most_balanced_robust_mechanism",
    "maximin_mechanism_diversity",
)


def as_bool(series: pd.Series) -> pd.Series:
    return (
        series.astype(str)
        .str.strip()
        .str.lower()
        .isin({"true", "1", "1.0", "yes"})
    )


def robust_standardize(
    frame: pd.DataFrame,
    current_na: int,
) -> tuple[pd.DataFrame, list[dict]]:
    out = frame.copy()
    scaling: list[dict] = []

    for column in MECHANISM_COLUMNS:
        values = pd.to_numeric(out[column], errors="coerce")
        median = float(values.median())
        q1 = float(values.quantile(0.25))
        q3 = float(values.quantile(0.75))
        iqr = q3 - q1
        mad = float(np.nanmedian(np.abs(values.to_numpy(dtype=float) - median)))
        mad_scale = 1.4826 * mad
        std = float(values.std(ddof=1))

        if np.isfinite(iqr) and iqr > 1e-12:
            scale, method = iqr, "IQR"
        elif np.isfinite(mad_scale) and mad_scale > 1e-12:
            scale, method = mad_scale, "MAD"
        elif np.isfinite(std) and std > 1e-12:
            scale, method = std, "SD"
        else:
            scale, method = 1.0, "constant_fallback"

        # Preserve the uncapped standardized value for audit.
        raw_zcol = f"M_z_raw__{column}"
        raw_z = (values - median) / scale
        out[raw_zcol] = raw_z

        # Use a bounded version for source selection and distances.
        # This prevents one heavy-tailed coordinate from dominating
        # the six-dimensional mechanism geometry.
        zcol = f"M_z__{column}"
        out[zcol] = raw_z.clip(lower=-6.0, upper=6.0)

        scaling.append(
            {
                "current_na": current_na,
                "mechanism_column": column,
                "median": median,
                "q1": q1,
                "q3": q3,
                "scale": scale,
                "scale_method": method,
                "selection_z_clip_lower": -6.0,
                "selection_z_clip_upper": 6.0,
                "n_candidates": len(out),
            }
        )

    return out, scaling


def normalized_mode(series: pd.Series) -> pd.Series:
    return series.fillna("UNKNOWN").astype(str).str.strip().str.upper()


def select_one(
    frame: pd.DataFrame,
    sort_columns: list[str],
    ascending: list[bool],
) -> int:
    if frame.empty:
        raise RuntimeError("The selection pool is empty.")
    ordered = frame.sort_values(
        sort_columns + ["configuration_id"],
        ascending=ascending + [True],
        kind="stable",
    )
    return int(ordered.index[0])


def select_current(
    frame: pd.DataFrame,
    current_na: int,
) -> tuple[pd.DataFrame, list[dict], list[dict]]:
    complete = frame[list(MECHANISM_COLUMNS)].apply(
        pd.to_numeric, errors="coerce"
    ).replace([np.inf, -np.inf], np.nan).notna().all(axis=1)
    dropped = int((~complete).sum())
    if dropped:
        print(
            f"{current_na} nA: excluding {dropped} incomplete mechanism vectors.",
            flush=True,
        )
    frame = frame.loc[complete].copy()
    if len(frame) < 5:
        raise RuntimeError(
            f"{current_na} nA has only {len(frame)} complete robust CONTROL candidates."
        )

    frame, scaling = robust_standardize(frame, current_na)
    zcols = [f"M_z__{column}" for column in MECHANISM_COLUMNS]

    # Positive = relatively Kir/local; negative = relatively gap/spatial.
    frame["local_spatial_axis_score"] = (
        frame["M_z__stim_log10_Q_Kir"]
        - frame["M_z__stim_log10_Q_gap_electrical"]
        + frame["M_z__stim_current_log10_kir_over_gap"]
        - frame["M_z__stim_voltage_coupling_fraction"]
        + frame["M_z__stim_kir_current_fraction"]
    ) / 5.0
    frame["mechanism_center_distance"] = np.linalg.norm(
        frame[zcols].to_numpy(dtype=float), axis=1
    )
    frame["mechanism_balance_score"] = (
        frame["local_spatial_axis_score"].abs()
        + 0.05 * frame["mechanism_center_distance"]
    )

    selected: list[int] = []
    metadata: dict[int, dict] = {}

    def remaining() -> pd.DataFrame:
        return frame.loc[~frame.index.isin(selected)].copy()

    # 1. Best objective anchor.
    idx = select_one(remaining(), ["_objective"], [True])
    selected.append(idx)
    metadata[idx] = {
        "selection_rank_within_current": 1,
        "selection_reason": REASONS[0],
        "selection_candidate_pool": "all_robust_CONTROL",
        "maximin_distance_at_selection": np.nan,
    }

    # 2. Most local, preferring the explicit robust mode.
    pool = remaining()
    preferred = pool.loc[pool["_mode"].eq("STRICTLY_LOCAL")]
    if not preferred.empty:
        pool, label = preferred, "STRICTLY_LOCAL"
    else:
        label = "fallback_all_remaining"
    idx = select_one(
        pool,
        ["local_spatial_axis_score", "_objective"],
        [False, True],
    )
    selected.append(idx)
    metadata[idx] = {
        "selection_rank_within_current": 2,
        "selection_reason": REASONS[1],
        "selection_candidate_pool": label,
        "maximin_distance_at_selection": np.nan,
    }

    # 3. Most spatial, preferring the explicit robust mode.
    pool = remaining()
    preferred = pool.loc[pool["_mode"].eq("STRICTLY_SPATIAL")]
    if not preferred.empty:
        pool, label = preferred, "STRICTLY_SPATIAL"
    else:
        label = "fallback_all_remaining"
    idx = select_one(
        pool,
        ["local_spatial_axis_score", "_objective"],
        [True, True],
    )
    selected.append(idx)
    metadata[idx] = {
        "selection_rank_within_current": 3,
        "selection_reason": REASONS[2],
        "selection_candidate_pool": label,
        "maximin_distance_at_selection": np.nan,
    }

    # 4. Most balanced, preferring the explicit balanced mode.
    pool = remaining()
    preferred = pool.loc[pool["_mode"].eq("BALANCED_OR_WEAK")]
    if not preferred.empty:
        pool, label = preferred, "BALANCED_OR_WEAK"
    else:
        label = "fallback_all_remaining"
    idx = select_one(
        pool,
        ["mechanism_balance_score", "_objective"],
        [True, True],
    )
    selected.append(idx)
    metadata[idx] = {
        "selection_rank_within_current": 4,
        "selection_reason": REASONS[3],
        "selection_candidate_pool": label,
        "maximin_distance_at_selection": np.nan,
    }

    # 5. Maximin candidate in the full standardized six-dimensional space.
    pool = remaining()
    selected_matrix = frame.loc[selected, zcols].to_numpy(dtype=float)
    pool_matrix = pool[zcols].to_numpy(dtype=float)
    distances = np.linalg.norm(
        pool_matrix[:, None, :] - selected_matrix[None, :, :], axis=2
    )
    pool["_maximin_distance"] = distances.min(axis=1)
    idx = select_one(pool, ["_maximin_distance", "_objective"], [False, True])
    selected.append(idx)
    metadata[idx] = {
        "selection_rank_within_current": 5,
        "selection_reason": REASONS[4],
        "selection_candidate_pool": "all_remaining",
        "maximin_distance_at_selection": float(pool.loc[idx, "_maximin_distance"]),
    }

    chosen = frame.loc[selected].copy()
    chosen["selection_rank_within_current"] = [
        metadata[i]["selection_rank_within_current"] for i in chosen.index
    ]
    chosen["selection_reason"] = [metadata[i]["selection_reason"] for i in chosen.index]
    chosen["selection_candidate_pool"] = [
        metadata[i]["selection_candidate_pool"] for i in chosen.index
    ]
    chosen["maximin_distance_at_selection"] = [
        metadata[i]["maximin_distance_at_selection"] for i in chosen.index
    ]
    chosen["mechanism_vector_columns"] = ",".join(MECHANISM_COLUMNS)
    chosen["operator_source_manifest_version"] = "1.1-mechanism-diverse-robust-clipped-z"
    chosen = chosen.sort_values("selection_rank_within_current")

    pairwise: list[dict] = []
    for i in range(len(selected)):
        for j in range(i + 1, len(selected)):
            ia, ib = selected[i], selected[j]
            va = frame.loc[ia, zcols].to_numpy(dtype=float)
            vb = frame.loc[ib, zcols].to_numpy(dtype=float)
            pairwise.append(
                {
                    "current_na": current_na,
                    "configuration_a": frame.loc[ia, "configuration_id"],
                    "reason_a": metadata[ia]["selection_reason"],
                    "configuration_b": frame.loc[ib, "configuration_id"],
                    "reason_b": metadata[ib]["selection_reason"],
                    "robust_scaled_mechanism_distance": float(np.linalg.norm(va - vb)),
                }
            )

    return chosen, scaling, pairwise


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True)
    parser.add_argument("--output-dir", required=True)
    args = parser.parse_args()

    input_path = Path(args.input)
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    if not input_path.exists():
        raise FileNotFoundError(input_path)

    frame = pd.read_csv(input_path)
    required = {
        "configuration_id",
        "db_file",
        "trial_number",
        "experiment",
        "current_na",
        "objective",
        "base_mode",
        "accepted_regions",
        "structural_robust_all_five_all_scopes",
        "structural_analysis_resolved",
        "equilibrium_type",
        *MECHANISM_COLUMNS,
    }
    missing = required - set(frame.columns)
    if missing:
        raise RuntimeError(f"Input manifest is missing columns: {sorted(missing)}")

    frame["experiment"] = frame["experiment"].astype(str).str.strip().str.upper()
    frame["current_na"] = pd.to_numeric(frame["current_na"], errors="raise").astype(int)
    frame["_objective"] = pd.to_numeric(frame["objective"], errors="coerce")
    frame["_mode"] = normalized_mode(frame["base_mode"])

    frame = frame.loc[
        frame["experiment"].eq("CONTROL")
        & as_bool(frame["structural_analysis_resolved"])
        & as_bool(frame["structural_robust_all_five_all_scopes"])
        & np.isfinite(frame["_objective"])
    ].copy()
    if "physical_sanity_for_downstream" in frame.columns:
        frame = frame.loc[as_bool(frame["physical_sanity_for_downstream"])].copy()

    observed = tuple(sorted(frame["current_na"].unique()))
    if observed != CURRENTS_NA:
        raise RuntimeError(
            f"Expected robust CONTROL candidates for {CURRENTS_NA}; found {observed}."
        )
    if frame["configuration_id"].duplicated().any():
        raise RuntimeError("Duplicate configuration IDs in robust CONTROL input.")

    selections: list[pd.DataFrame] = []
    scaling_rows: list[dict] = []
    pairwise_rows: list[dict] = []
    selection_summary_rows: list[dict] = []

    for current_na in CURRENTS_NA:
        group = frame.loc[frame["current_na"].eq(current_na)].copy()
        chosen, scaling, pairwise = select_current(group, current_na)
        selections.append(chosen)
        scaling_rows.extend(scaling)
        pairwise_rows.extend(pairwise)
        p = pd.DataFrame(pairwise)
        selection_summary_rows.append(
            {
                "current_na": current_na,
                "n_robust_control_candidates": len(group),
                "n_selected": len(chosen),
                "minimum_selected_pairwise_distance": float(
                    p["robust_scaled_mechanism_distance"].min()
                ),
                "median_selected_pairwise_distance": float(
                    p["robust_scaled_mechanism_distance"].median()
                ),
                "maximum_selected_pairwise_distance": float(
                    p["robust_scaled_mechanism_distance"].max()
                ),
            }
        )

    manifest = pd.concat(selections, ignore_index=True)
    scaling = pd.DataFrame(scaling_rows)
    pairwise = pd.DataFrame(pairwise_rows)
    selection_summary = pd.DataFrame(selection_summary_rows)

    manifest_path = output_dir / "operator_source_manifest.csv"
    scaling_path = output_dir / "operator_source_mechanism_scaling.csv"
    pairwise_path = output_dir / "operator_source_pairwise_distances.csv"
    summary_csv_path = output_dir / "operator_source_selection_summary.csv"
    summary_json_path = output_dir / "operator_source_selection_summary.json"

    manifest.to_csv(manifest_path, index=False)
    scaling.to_csv(scaling_path, index=False)
    pairwise.to_csv(pairwise_path, index=False)
    selection_summary.to_csv(summary_csv_path, index=False)

    summary = {
        "input_manifest": str(input_path),
        "n_robust_control_candidates": int(len(frame)),
        "n_currents": len(CURRENTS_NA),
        "sources_per_current": 5,
        "n_selected_sources": int(len(manifest)),
        "selection_reasons": list(REASONS),
        "mechanism_vector_columns": list(MECHANISM_COLUMNS),
        "equilibrium_stability_used_as_filter": False,
    }
    summary_json_path.write_text(json.dumps(summary, indent=2))

    print(json.dumps(summary, indent=2))
    print("\nSelected sources:")
    print(
        manifest[
            [
                "current_na",
                "selection_rank_within_current",
                "selection_reason",
                "configuration_id",
                "base_mode",
                "local_spatial_axis_score",
                "mechanism_center_distance",
                "maximin_distance_at_selection",
                "equilibrium_type",
            ]
        ].to_string(index=False)
    )
    print("\nSaved:")
    for path in (
        manifest_path,
        scaling_path,
        pairwise_path,
        summary_csv_path,
        summary_json_path,
    ):
        print(path)


if __name__ == "__main__":
    main()
