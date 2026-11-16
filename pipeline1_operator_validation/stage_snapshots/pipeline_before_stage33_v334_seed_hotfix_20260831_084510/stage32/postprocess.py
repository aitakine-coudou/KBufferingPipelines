from __future__ import annotations

from pathlib import Path
import json
import math
import time

import numpy as np
import pandas as pd

from stage31.config import Stage31Config
from stage31.io import ensure_output_tree, write_summary
from .operators import FAMILIES, IDENTITY_POINT, apply_operator


SUMMARY_COLUMNS = (
    "configuration_id",
    "source_current_na",
    "baseline_expected_region",
    "baseline_source_phenotype",
    "source_origin",
    "source_parent_configuration_id",
    "target_condition",
    "operator_family",
    "operator_hypothesis_class",
    "operator_exploratory",
    "operator_phase",
    "operator_point_id",
    "operator_point_type",
    "expected_region_accepted",
    "other_region_accepted",
    "joint_accepted",
    "expected_region_normalized_distance",
    "other_region_normalized_distance",
    "expected_region_closer",
    "regional_closeness_margin",
    "regional_specificity_class",
    "post_operator_direction_fraction",
    "simulation_ok",
    "error",
    *IDENTITY_POINT.keys(),
)


def operator_complexity(row: pd.Series) -> float:
    values = []
    for name in (
        "Pkgap_factor",
        "alpha_s_factor",
        "rho_alpha_factor",
        "gate_slope_factor",
        "gki_factor",
        "kir_rectification_slope_factor",
    ):
        value = float(row.get(name, 1.0))
        values.append(math.log(max(value, 1e-12)) ** 2)
    values.append((float(row.get("gate_midpoint_shift_mM", 0.0)) / 50.0) ** 2)
    values.append((float(row.get("kir_rectification_shift_mV", 0.0)) / 30.0) ** 2)
    return float(math.sqrt(sum(values)))


def _existing_columns(path: Path) -> list[str]:
    return pd.read_csv(path, nrows=0).columns.tolist()


def read_summary_predictions(paths: list[Path], chunksize: int = 100000) -> pd.DataFrame:
    frames = []
    for path in paths:
        if not path.exists() or path.stat().st_size <= 1:
            continue
        available = set(_existing_columns(path))
        usecols = [column for column in SUMMARY_COLUMNS if column in available]
        for chunk in pd.read_csv(path, usecols=usecols, chunksize=chunksize, low_memory=False):
            frames.append(chunk)
    if not frames:
        return pd.DataFrame()
    frame = pd.concat(frames, ignore_index=True)
    frame["expected_region_accepted"] = frame["expected_region_accepted"].fillna(False).astype(bool)
    frame["other_region_accepted"] = frame["other_region_accepted"].fillna(False).astype(bool)
    frame["joint_accepted"] = frame["joint_accepted"].fillna(False).astype(bool)
    frame["simulation_ok"] = frame["simulation_ok"].fillna(False).astype(bool)
    return frame


def shared_point_scores(predictions: pd.DataFrame) -> pd.DataFrame:
    if predictions.empty:
        return pd.DataFrame()
    predictions = predictions.copy()
    if "operator_hypothesis_class" not in predictions.columns:
        predictions["operator_hypothesis_class"] = "legacy_unclassified"
    if "operator_exploratory" not in predictions.columns:
        predictions["operator_exploratory"] = False
    rows = []
    group_columns = [
        "target_condition",
        "operator_family",
        "operator_hypothesis_class",
        "operator_exploratory",
        "operator_phase",
        "operator_point_id",
        "operator_point_type",
    ]
    for keys, group in predictions.groupby(group_columns, dropna=False, sort=False):
        record = dict(zip(group_columns, keys))
        valid = group[group["simulation_ok"].fillna(False)].copy()
        dh = valid[valid["baseline_expected_region"].eq("DH")]
        vh = valid[valid["baseline_expected_region"].eq("VH")]
        dh_pass = float(dh["expected_region_accepted"].mean()) if len(dh) else np.nan
        vh_pass = float(vh["expected_region_accepted"].mean()) if len(vh) else np.nan
        if np.isfinite(dh_pass) and np.isfinite(vh_pass):
            balanced = min(dh_pass, vh_pass)
            harmonic = 2.0 * dh_pass * vh_pass / (dh_pass + vh_pass + 1e-12)
        else:
            balanced = np.nan
            harmonic = np.nan
        record.update(
            {
                "n_configurations": int(valid["configuration_id"].nunique()),
                "n_DH_like_sources": int(dh["configuration_id"].nunique()),
                "n_VH_like_sources": int(vh["configuration_id"].nunique()),
                "simulation_success_fraction": float(len(valid) / max(len(group), 1)),
                "DH_expected_pass_fraction": dh_pass,
                "VH_expected_pass_fraction": vh_pass,
                "overall_expected_pass_fraction": float(valid["expected_region_accepted"].mean()) if len(valid) else np.nan,
                "balanced_expected_pass_fraction": balanced,
                "harmonic_expected_pass_fraction": harmonic,
                "expected_region_specific_fraction": float(valid["regional_specificity_class"].eq("expected_region_specific").mean()) if len(valid) else np.nan,
                "joint_expected_region_closer_fraction": float(valid["regional_specificity_class"].eq("joint_accepted_expected_region_closer").mean()) if len(valid) else np.nan,
                "joint_overlap_fraction": float(valid["joint_accepted"].mean()) if len(valid) else np.nan,
                "wrong_region_only_fraction": float(valid["regional_specificity_class"].eq("wrong_region_only").mean()) if len(valid) else np.nan,
                "median_expected_region_normalized_distance": float(pd.to_numeric(valid["expected_region_normalized_distance"], errors="coerce").median()),
                "median_other_region_normalized_distance": float(pd.to_numeric(valid["other_region_normalized_distance"], errors="coerce").median()),
                "median_regional_closeness_margin": float(pd.to_numeric(valid["regional_closeness_margin"], errors="coerce").median()),
                "median_post_operator_direction_fraction": float(pd.to_numeric(valid["post_operator_direction_fraction"], errors="coerce").median()),
            }
        )
        for coordinate in IDENTITY_POINT:
            record[coordinate] = float(group.iloc[0].get(coordinate, IDENTITY_POINT[coordinate]))
        record["operator_complexity"] = operator_complexity(pd.Series(record))
        rows.append(record)
    return pd.DataFrame(rows)


def _rank_scores(frame: pd.DataFrame) -> pd.DataFrame:
    if frame.empty:
        return frame
    return frame.sort_values(
        [
            "balanced_expected_pass_fraction",
            "overall_expected_pass_fraction",
            "median_post_operator_direction_fraction",
            "median_expected_region_normalized_distance",
            "operator_complexity",
            "operator_point_id",
        ],
        ascending=[False, False, False, True, True, True],
        kind="stable",
    )


def best_per_family(scores: pd.DataFrame) -> pd.DataFrame:
    if scores.empty:
        return scores
    return (
        _rank_scores(scores)
        .groupby(["target_condition", "operator_family"], group_keys=False)
        .head(1)
        .reset_index(drop=True)
    )


def best_per_target(scores: pd.DataFrame) -> pd.DataFrame:
    if scores.empty:
        return scores
    return (
        _rank_scores(scores)
        .groupby("target_condition", group_keys=False)
        .head(1)
        .reset_index(drop=True)
    )


def best_per_hypothesis(scores: pd.DataFrame) -> pd.DataFrame:
    if scores.empty or "operator_hypothesis_class" not in scores.columns:
        return pd.DataFrame()
    return (
        _rank_scores(scores)
        .groupby(["target_condition", "operator_hypothesis_class"], group_keys=False)
        .head(1)
        .reset_index(drop=True)
    )


def refinement_seeds(screen_scores: pd.DataFrame, seeds_per_family: int = 4) -> pd.DataFrame:
    if screen_scores.empty:
        return pd.DataFrame()
    return (
        _rank_scores(screen_scores)
        .groupby(["target_condition", "operator_family"], group_keys=False)
        .head(int(seeds_per_family))
        .reset_index(drop=True)
    )


def _choose_point(training: pd.DataFrame) -> pd.Series | None:
    scores = shared_point_scores(training)
    if scores.empty:
        return None
    return _rank_scores(scores).iloc[0]


def leave_one_group_out(predictions: pd.DataFrame, group_column: str) -> tuple[pd.DataFrame, pd.DataFrame]:
    rows = []
    if predictions.empty or group_column not in predictions:
        return pd.DataFrame(), pd.DataFrame()
    for (target, family), family_group in predictions.groupby(["target_condition", "operator_family"], sort=True):
        for heldout_value in family_group[group_column].dropna().astype(str).unique():
            heldout_mask = family_group[group_column].astype(str).eq(heldout_value)
            training = family_group[~heldout_mask]
            heldout = family_group[heldout_mask]
            best = _choose_point(training)
            if best is None:
                continue
            selected = heldout[
                heldout["operator_point_id"].astype(str).eq(str(best["operator_point_id"]))
                & heldout["operator_phase"].astype(str).eq(str(best["operator_phase"]))
            ].copy()
            if selected.empty:
                continue
            for _, row in selected.iterrows():
                rows.append(
                    {
                        "target_condition": target,
                        "operator_family": family,
                        "heldout_group_column": group_column,
                        "heldout_group_value": heldout_value,
                        "configuration_id": row["configuration_id"],
                        "baseline_expected_region": row["baseline_expected_region"],
                        "selected_operator_phase": best["operator_phase"],
                        "selected_operator_point_id": best["operator_point_id"],
                        "training_balanced_expected_pass_fraction": best["balanced_expected_pass_fraction"],
                        "heldout_expected_region_accepted": bool(row["expected_region_accepted"]),
                        "heldout_joint_accepted": bool(row["joint_accepted"]),
                        "heldout_regional_specificity_class": row["regional_specificity_class"],
                        "heldout_expected_region_normalized_distance": row["expected_region_normalized_distance"],
                        "heldout_post_operator_direction_fraction": row["post_operator_direction_fraction"],
                    }
                )
    detail = pd.DataFrame(rows)
    if detail.empty:
        return detail, pd.DataFrame()
    summary = (
        detail.groupby(["target_condition", "operator_family", "heldout_group_column"], as_index=False)
        .agg(
            n_heldout_predictions=("configuration_id", "size"),
            heldout_expected_pass_fraction=("heldout_expected_region_accepted", "mean"),
            heldout_joint_fraction=("heldout_joint_accepted", "mean"),
            heldout_median_expected_distance=("heldout_expected_region_normalized_distance", "median"),
            heldout_median_direction_fraction=("heldout_post_operator_direction_fraction", "median"),
        )
    )
    return detail, summary


def _read_best_rows(paths: list[Path], preferred: pd.DataFrame) -> pd.DataFrame:
    if preferred.empty:
        return pd.DataFrame()
    keys = {
        (str(row.target_condition), str(row.operator_family), str(row.operator_phase), str(row.operator_point_id))
        for _, row in preferred.iterrows()
    }
    frames = []
    for path in paths:
        if not path.exists() or path.stat().st_size <= 1:
            continue
        for chunk in pd.read_csv(path, chunksize=50000, low_memory=False):
            mask = [
                (
                    str(target),
                    str(family),
                    str(phase),
                    str(point),
                )
                in keys
                for target, family, phase, point in zip(
                    chunk["target_condition"],
                    chunk["operator_family"],
                    chunk["operator_phase"],
                    chunk["operator_point_id"],
                )
            ]
            selected = chunk.loc[mask]
            if not selected.empty:
                frames.append(selected)
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()


def postprocess_stage32(cfg: Stage31Config, profile: str, phase: str) -> dict:
    if profile not in {"pilot", "full"}:
        raise ValueError("profile must be pilot or full")
    if phase not in {"screen", "final"}:
        raise ValueError("phase must be screen or final")
    start = time.time()
    paths = ensure_output_tree(cfg)
    screen_path = paths["stage32_tables"] / f"stage32_shared_operator_predictions_{profile}_screen.csv.gz"
    refine_path = paths["stage32_tables"] / f"stage32_shared_operator_predictions_{profile}_refine.csv.gz"
    if phase == "screen":
        prediction_paths = [screen_path]
    else:
        prediction_paths = [screen_path, refine_path]
    missing = [str(path) for path in prediction_paths if not path.exists()]
    if missing:
        raise FileNotFoundError("Missing Stage-3.2 prediction files:\n" + "\n".join(missing))

    predictions = read_summary_predictions(prediction_paths)
    scores = shared_point_scores(predictions)
    scores.to_csv(paths["stage32_tables"] / f"stage32_shared_operator_scores_{profile}_{phase}.csv", index=False)
    family_best = best_per_family(scores)
    family_best.to_csv(paths["stage32_tables"] / f"stage32_best_shared_point_per_family_{profile}_{phase}.csv", index=False)
    target_best = best_per_target(scores)
    target_best.to_csv(paths["stage32_tables"] / f"stage32_preferred_shared_operator_{profile}_{phase}.csv", index=False)
    hypothesis_best = best_per_hypothesis(scores)
    hypothesis_best.to_csv(
        paths["stage32_tables"] / f"stage32_preferred_shared_operator_by_hypothesis_{profile}_{phase}.csv",
        index=False,
    )

    anchors = scores[scores["operator_point_type"].eq("biological_anchor")].copy()
    anchors.to_csv(paths["stage32_tables"] / f"stage32_biological_anchor_summary_{profile}_{phase}.csv", index=False)

    if phase == "screen":
        seeds = refinement_seeds(scores)
        seeds.to_csv(paths["stage32_tables"] / f"stage32_operator_refinement_seeds_{profile}.csv", index=False)
        summary = {
            "pipeline_version": "3.2.2-bidirectional-rectification",
            "stage": "postprocess_screen",
            "run_profile": profile,
            "runtime_seconds": time.time() - start,
            "n_prediction_rows": int(len(predictions)),
            "n_shared_point_scores": int(len(scores)),
            "n_hypothesis_level_best_points": int(len(hypothesis_best)),
            "n_refinement_seeds": int(len(seeds)),
        }
        write_summary(paths["stage32_root"] / f"stage32_postprocess_{profile}_screen_summary.json", summary)
        return summary

    current_detail, current_summary = leave_one_group_out(predictions, "source_current_na")
    current_detail.to_csv(paths["stage32_tables"] / "stage32_leave_one_current_out.csv", index=False)
    current_summary.to_csv(paths["stage32_tables"] / "stage32_leave_one_current_out_summary.csv", index=False)
    origin_detail, origin_summary = leave_one_group_out(predictions, "source_origin")
    origin_detail.to_csv(paths["stage32_tables"] / "stage32_leave_one_source_origin_out.csv", index=False)
    origin_summary.to_csv(paths["stage32_tables"] / "stage32_leave_one_source_origin_out_summary.csv", index=False)

    best_rows = _read_best_rows(prediction_paths, target_best)
    source_library = pd.read_csv(paths["stage31_tables"] / "stage31_source_library.csv", low_memory=False)
    source_columns = [
        column
        for column in source_library.columns
        if column not in best_rows.columns or column == "configuration_id"
    ]
    paired = best_rows.merge(source_library[source_columns], on="configuration_id", how="left", suffixes=("", "__source"))
    paired.to_csv(paths["stage32_tables"] / "stage32_best_shared_operator_source_results.csv", index=False)
    accepted = paired[paired.get("expected_region_accepted", False).fillna(False)].copy()
    accepted.to_csv(paths["stage32_tables"] / "stage32_expected_region_accepted_source_transform_pairs.csv", index=False)

    handoff_columns = [
        "configuration_id",
        "source_current_na",
        "baseline_expected_region",
        "baseline_source_phenotype",
        "source_origin",
        "source_parent_configuration_id",
        "target_condition",
        "operator_family",
        "operator_hypothesis_class",
        "operator_exploratory",
        "operator_phase",
        "operator_point_id",
        "regional_specificity_class",
        "expected_region_accepted",
        "expected_region_normalized_distance",
        "other_region_normalized_distance",
        "regional_closeness_margin",
        "post_operator_direction_fraction",
        "base_kir_rectification_probe_ratio",
        "result_kir_rectification_probe_ratio",
        "kir_rectification_probe_log10_ratio_change",
        "kir_rectification_probe_direction",
        *IDENTITY_POINT.keys(),
    ]
    handoff_columns += [
        column
        for column in accepted.columns
        if column.startswith("feature__")
        or column.startswith("Ko_pred_")
        or column.startswith("stim_")
        or column.startswith("result_")
    ]
    handoff_columns = list(dict.fromkeys([column for column in handoff_columns if column in accepted.columns]))
    handoff = accepted[handoff_columns].copy()
    handoff["JN_placeholder"] = "Pipeline2_must_supply_JN_t"
    handoff["handoff_status"] = "Stage3.2_shared_operator_expected_region_accepted_Pipeline2_must_validate_population_Ko_out_of_sample"
    handoff.to_csv(paths["stage32_tables"] / "pipeline2_forward_model_manifest_stage32.csv", index=False)

    summary = {
        "pipeline_version": "3.2.2-bidirectional-rectification",
        "stage": "postprocess_final",
        "run_profile": profile,
        "runtime_seconds": time.time() - start,
        "n_prediction_rows_summary_view": int(len(predictions)),
        "n_shared_point_scores": int(len(scores)),
        "n_preferred_target_operators": int(len(target_best)),
        "n_hypothesis_level_best_points": int(len(hypothesis_best)),
        "n_best_source_rows": int(len(paired)),
        "n_expected_region_accepted_source_rows": int(len(accepted)),
        "n_pipeline2_handoff_rows": int(len(handoff)),
        "preferred_operators": target_best.to_dict(orient="records"),
        "preferred_operators_by_hypothesis": hypothesis_best.to_dict(orient="records"),
        "same_operator_was_selected_across_DH_like_and_VH_like_sources": True,
        "joint_acceptance_is_retained_and_reported_separately": True,
    }
    write_summary(paths["stage32_root"] / f"stage32_postprocess_{profile}_final_summary.json", summary)
    return summary
