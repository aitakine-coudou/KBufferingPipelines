from __future__ import annotations

from pathlib import Path
import gzip
import json
import math

import numpy as np
import pandas as pd
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler

from .config import Stage3Config
from .distances import nondominated_mask
from .io import ensure_output_tree, source_paths, write_summary
from .operators_extended import FAMILIES, IDENTITY_POINT

POINT_COLUMNS = list(IDENTITY_POINT)
BASELINE_STATE_COLUMNS = [
    "base_gki", "base_Pkgap", "base_alpha_s", "base_rho_alpha",
    "base_gate_midpoint_mM", "base_gate_midpoint_slope_per_mM",
    "base_stim_log10_Q_Kir", "base_stim_log10_Q_gap_electrical",
    "base_stim_current_log10_kir_over_gap", "base_stim_mean_Va_minus_EK",
    "base_stim_voltage_coupling_fraction", "base_stim_kir_current_fraction",
    "base_stim_dKs_activation_score", "base_stim_gate_end",
]


def _load_family(cfg: Stage3Config, profile: str, phases: tuple[str, ...], family: str) -> pd.DataFrame:
    paths = ensure_output_tree(cfg)
    frames = []
    for phase in phases:
        manifest_path = paths["tables"] / f"operator_checkpoint_manifest_{profile}_{phase}.csv"
        if not manifest_path.exists():
            continue
        manifest = pd.read_csv(manifest_path)
        subset = manifest[manifest["operator_family"].eq(family)]
        for checkpoint in subset["checkpoint_path"]:
            frame = pd.read_pickle(checkpoint, compression="gzip")
            frames.append(frame)
    if not frames:
        return pd.DataFrame()
    frame = pd.concat(frames, ignore_index=True)
    frame = frame.drop_duplicates(["configuration_id", "operator_point_id"], keep="last")
    return frame


def _scope(region: str) -> tuple[str, str, str]:
    if region == "DH":
        return "DH_accepted", "DH_normalized_distance", "DH_mechanistic_phenotype_fraction"
    if region == "VH":
        return "VH_accepted", "VH_normalized_distance", "VH_mechanistic_phenotype_fraction"
    if region == "joint":
        return "joint_accepted", "joint_normalized_distance", "joint_phenotype_fraction"
    raise ValueError(region)


def _operator_complexity(frame: pd.DataFrame, cfg: Stage3Config) -> pd.Series:
    positive = ["Pkgap_factor", "alpha_s_factor", "rho_alpha_factor", "gate_slope_factor"]
    squared = np.zeros(len(frame), dtype=float)
    for column in positive:
        values = pd.to_numeric(frame[column], errors="coerce").fillna(1.0).clip(lower=1e-12)
        squared += np.log(values.to_numpy(float)) ** 2
    shift_scale = max(cfg.gate_midpoint_shift_bounds_mM[1] - cfg.gate_midpoint_shift_bounds_mM[0], 1.0)
    squared += (pd.to_numeric(frame["gate_midpoint_shift_mM"], errors="coerce").fillna(0).to_numpy(float) / shift_scale) ** 2
    squared += (1.0 - pd.to_numeric(frame["gkir_factor"], errors="coerce").fillna(1.0).to_numpy(float)) ** 2
    return pd.Series(np.sqrt(squared), index=frame.index)


def _add_joint(frame: pd.DataFrame, cfg: Stage3Config) -> pd.DataFrame:
    out = frame.copy()
    out["joint_accepted"] = out.get("joint_accepted", out.get("DH_accepted", False).fillna(False) & out.get("VH_accepted", False).fillna(False))
    if "joint_normalized_distance" not in out:
        out["joint_normalized_distance"] = np.fmax(
            pd.to_numeric(out.get("DH_normalized_distance"), errors="coerce"),
            pd.to_numeric(out.get("VH_normalized_distance"), errors="coerce"),
        )
    out["joint_phenotype_fraction"] = np.fmin(
        pd.to_numeric(out.get("DH_mechanistic_phenotype_fraction"), errors="coerce"),
        pd.to_numeric(out.get("VH_mechanistic_phenotype_fraction"), errors="coerce"),
    )
    out["joint_external_phenotype_fraction"] = np.fmin(
        pd.to_numeric(out.get("DH_external_phenotype_fraction"), errors="coerce"),
        pd.to_numeric(out.get("VH_external_phenotype_fraction"), errors="coerce"),
    )
    out["joint_recruitment_hypothesis_fraction"] = np.fmin(
        pd.to_numeric(out.get("DH_recruitment_hypothesis_fraction"), errors="coerce"),
        pd.to_numeric(out.get("VH_recruitment_hypothesis_fraction"), errors="coerce"),
    )
    out["operator_complexity"] = _operator_complexity(out, cfg)
    return out


def shared_scores(frame: pd.DataFrame, cfg: Stage3Config) -> pd.DataFrame:
    frame = _add_joint(frame, cfg)
    rows = []
    for region in ("DH", "VH", "joint"):
        accepted_col, distance_col, phenotype_col = _scope(region)
        external_col = f"{region}_external_phenotype_fraction" if region in {"DH", "VH"} else "joint_external_phenotype_fraction"
        recruitment_col = f"{region}_recruitment_hypothesis_fraction" if region in {"DH", "VH"} else "joint_recruitment_hypothesis_fraction"
        for point_id, group in frame.groupby("operator_point_id"):
            values = pd.to_numeric(group[distance_col], errors="coerce")
            phenotype = pd.to_numeric(group[phenotype_col], errors="coerce")
            external = pd.to_numeric(group.get(external_col), errors="coerce")
            recruitment = pd.to_numeric(group.get(recruitment_col), errors="coerce")
            first = group.iloc[0]
            row = {
                "target_condition": first["target_condition"],
                "operator_family": first["operator_family"],
                "operator_phase": first["operator_phase"],
                "operator_point_id": point_id,
                "operator_point_type": first.get("operator_point_type", ""),
                "region": region,
                "n_configurations": int(group["configuration_id"].nunique()),
                "n_currents": int(group["source_current_na"].nunique()),
                "n_neighbourhoods": int(group["mechanism_neighbourhood"].nunique()),
                "pass_fraction": float(group[accepted_col].fillna(False).astype(bool).mean()),
                "median_normalized_distance": float(values.median()),
                "mean_normalized_distance": float(values.mean()),
                "max_normalized_distance": float(values.max()),
                "median_mechanistic_phenotype_fraction": float(phenotype.median()),
                "median_external_phenotype_fraction": float(external.median()),
                "median_recruitment_hypothesis_fraction": float(recruitment.median()),
                "operator_complexity": float(group["operator_complexity"].iloc[0]),
            }
            for column in POINT_COLUMNS:
                row[column] = float(first[column])
            rows.append(row)
    return pd.DataFrame(rows)


def _best_shared(scores: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for keys, group in scores.groupby(["target_condition", "operator_family", "region"], sort=True):
        ordered = group.sort_values(
            ["pass_fraction", "median_mechanistic_phenotype_fraction", "median_normalized_distance", "operator_complexity", "operator_point_id"],
            ascending=[False, False, True, True, True],
        )
        rows.append(ordered.iloc[0])
    return pd.DataFrame(rows).reset_index(drop=True)


def _anchor_summary(scores: pd.DataFrame) -> pd.DataFrame:
    anchor = scores[scores["operator_point_type"].eq("biological_anchor")].copy()
    return anchor.sort_values(["target_condition", "operator_family", "region"])


def _pareto(scores: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for keys, group in scores.groupby(["target_condition", "operator_family", "region"], sort=True):
        valid = group.dropna(subset=["pass_fraction", "median_normalized_distance", "median_mechanistic_phenotype_fraction", "operator_complexity"]).copy()
        if valid.empty:
            continue
        mask = nondominated_mask(
            valid,
            maximize=["pass_fraction", "median_mechanistic_phenotype_fraction"],
            minimize=["median_normalized_distance", "operator_complexity"],
        )
        rows.append(valid.loc[mask])
    return pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()


def _seed_points(scores: pd.DataFrame, per_family: int = 8) -> pd.DataFrame:
    rows = []
    for keys, group in scores.groupby(["target_condition", "operator_family"], sort=True):
        chosen = []
        for region, n in (("joint", 4), ("DH", 2), ("VH", 2)):
            q = group[group["region"].eq(region)].sort_values(
                ["pass_fraction", "median_mechanistic_phenotype_fraction", "median_normalized_distance", "operator_complexity"],
                ascending=[False, False, True, True],
            ).head(n)
            chosen.append(q)
        frame = pd.concat(chosen, ignore_index=True).drop_duplicates("operator_point_id").head(per_family)
        rows.append(frame)
    if not rows:
        return pd.DataFrame()
    columns = ["target_condition", "operator_family", "operator_point_id", *POINT_COLUMNS]
    return pd.concat(rows, ignore_index=True)[columns]


def _point_matrices(frame: pd.DataFrame, region: str):
    accepted_col, distance_col, phenotype_col = _scope(region)
    source_meta = frame.drop_duplicates("configuration_id").set_index("configuration_id")
    points = frame.drop_duplicates("operator_point_id").set_index("operator_point_id")
    accepted = frame.pivot(index="configuration_id", columns="operator_point_id", values=accepted_col).reindex(index=source_meta.index, columns=points.index).fillna(False).astype(bool)
    distance = frame.pivot(index="configuration_id", columns="operator_point_id", values=distance_col).reindex(index=source_meta.index, columns=points.index).apply(pd.to_numeric, errors="coerce")
    phenotype = frame.pivot(index="configuration_id", columns="operator_point_id", values=phenotype_col).reindex(index=source_meta.index, columns=points.index).apply(pd.to_numeric, errors="coerce")
    return source_meta, points, accepted, distance, phenotype


def _select_point_from_training(accepted: np.ndarray, distance: np.ndarray, phenotype: np.ndarray, train_mask: np.ndarray) -> int:
    if not train_mask.any():
        return 0
    train_acc = np.nanmean(accepted[train_mask].astype(float), axis=0)
    train_dist = np.nanmean(distance[train_mask], axis=0)
    train_pheno = np.nanmean(phenotype[train_mask], axis=0)
    train_acc = np.nan_to_num(train_acc, nan=-np.inf)
    train_dist = np.nan_to_num(train_dist, nan=np.inf)
    train_pheno = np.nan_to_num(train_pheno, nan=-np.inf)
    order = np.lexsort((train_dist, -train_pheno, -train_acc))
    return int(order[0])


def leave_one_unit_out(frame: pd.DataFrame, cfg: Stage3Config, region: str, unit_column: str) -> tuple[pd.DataFrame, pd.DataFrame]:
    frame = _add_joint(frame, cfg)
    source_meta, points, accepted, distance, phenotype = _point_matrices(frame, region)
    units = (
        pd.Series(source_meta.index.astype(str), index=source_meta.index)
        if unit_column == "configuration_id"
        else source_meta[unit_column].astype(str)
    )
    rows = []
    for unit in sorted(units.unique()):
        heldout_mask = units.eq(unit).to_numpy()
        train_mask = ~heldout_mask
        if not train_mask.any():
            continue
        point_index = _select_point_from_training(accepted.to_numpy(), distance.to_numpy(), phenotype.to_numpy(), train_mask)
        point_id = points.index[point_index]
        for source_id in source_meta.index[heldout_mask]:
            source_index = accepted.index.get_loc(source_id)
            rows.append({
                "heldout_unit": unit,
                "heldout_configuration_id": source_id,
                "heldout_unit_type": unit_column,
                "target_condition": frame["target_condition"].iloc[0],
                "operator_family": frame["operator_family"].iloc[0],
                "region": region,
                "selected_operator_point_id": point_id,
                "heldout_accepted": bool(accepted.iloc[source_index, point_index]),
                "heldout_normalized_distance": float(distance.iloc[source_index, point_index]),
                "heldout_mechanistic_phenotype_fraction": float(phenotype.iloc[source_index, point_index]),
            })
    detail = pd.DataFrame(rows)
    summary = detail.groupby(["target_condition", "operator_family", "region", "heldout_unit_type"], as_index=False).agg(
        n_heldout_configurations=("heldout_configuration_id", "nunique"),
        heldout_pass_fraction=("heldout_accepted", "mean"),
        heldout_median_normalized_distance=("heldout_normalized_distance", "median"),
        heldout_median_mechanistic_phenotype_fraction=("heldout_mechanistic_phenotype_fraction", "median"),
    ) if not detail.empty else pd.DataFrame()
    return detail, summary


def _operator_coordinate_matrix(points: pd.DataFrame, active: list[str]) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    values = points[active].apply(pd.to_numeric, errors="coerce").to_numpy(float)
    lower = np.nanmin(values, axis=0)
    upper = np.nanmax(values, axis=0)
    scale = np.where(upper > lower, upper - lower, 1.0)
    return (values - lower) / scale, lower, scale


def _baseline_design(source_meta: pd.DataFrame) -> tuple[np.ndarray, list[str], StandardScaler]:
    numeric = source_meta.reindex(columns=BASELINE_STATE_COLUMNS).apply(pd.to_numeric, errors="coerce")
    numeric = numeric.fillna(numeric.median()).fillna(0.0)
    gate = pd.get_dummies(source_meta["gate_family"].astype(str), prefix="gate", dtype=float)
    design = pd.concat([numeric, gate], axis=1)
    scaler = StandardScaler()
    X = scaler.fit_transform(design.to_numpy(float))
    return X, list(design.columns), scaler


def _source_specific_best(frame: pd.DataFrame, region: str) -> pd.DataFrame:
    accepted_col, distance_col, phenotype_col = _scope(region)
    rows = []
    for source_id, group in frame.groupby("configuration_id"):
        q = group.copy()
        q["_accepted"] = q[accepted_col].fillna(False).astype(bool).astype(int)
        q["_distance"] = pd.to_numeric(q[distance_col], errors="coerce")
        q["_phenotype"] = pd.to_numeric(q[phenotype_col], errors="coerce")
        q = q.sort_values(["_accepted", "_phenotype", "_distance", "operator_complexity"], ascending=[False, False, True, True])
        rows.append(q.iloc[0])
    return pd.DataFrame(rows).reset_index(drop=True)


def state_dependent_operator(frame: pd.DataFrame, cfg: Stage3Config, region: str) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    frame = _add_joint(frame, cfg)
    family_name = str(frame["operator_family"].iloc[0])
    family = next(f for f in FAMILIES if f.name == family_name)
    active = list(family.active_coordinates)
    best = _source_specific_best(frame, region)
    source_meta = frame.drop_duplicates("configuration_id").set_index("configuration_id").reindex(best["configuration_id"])
    X, feature_names, scaler = _baseline_design(source_meta)
    Y = best[active].apply(pd.to_numeric, errors="coerce").to_numpy(float)
    valid = np.isfinite(Y).all(axis=1)
    model = Ridge(alpha=1.0)
    model.fit(X[valid], Y[valid])
    predicted = model.predict(X)

    points = frame.drop_duplicates("operator_point_id").set_index("operator_point_id")
    point_z, lower, scale = _operator_coordinate_matrix(points, active)
    predicted_z = (predicted - lower) / scale
    nearest = np.argmin(((predicted_z[:, None, :] - point_z[None, :, :]) ** 2).sum(axis=2), axis=1)

    rows = []
    for source_index, source_id in enumerate(source_meta.index):
        point_id = points.index[nearest[source_index]]
        hit = frame[(frame["configuration_id"].eq(source_id)) & (frame["operator_point_id"].eq(point_id))]
        if hit.empty:
            continue
        row = hit.iloc[0].copy()
        row["state_dependent_predicted_operator_point_id"] = point_id
        row["state_dependent_region"] = region
        rows.append(row)
    predictions = pd.DataFrame(rows)

    coefficients = []
    for output_index, coordinate in enumerate(active):
        coefficients.append({
            "target_condition": frame["target_condition"].iloc[0],
            "operator_family": family_name,
            "region": region,
            "operator_coordinate": coordinate,
            "predictor": "intercept",
            "coefficient": float(model.intercept_[output_index]),
        })
        for input_index, predictor in enumerate(feature_names):
            coefficients.append({
                "target_condition": frame["target_condition"].iloc[0],
                "operator_family": family_name,
                "region": region,
                "operator_coordinate": coordinate,
                "predictor": predictor,
                "coefficient": float(model.coef_[output_index, input_index]),
            })

    cv_rows = []
    for unit_column in ("mechanism_neighbourhood", "source_current_na"):
        units = source_meta[unit_column].astype(str)
        for unit in sorted(units.unique()):
            test = units.eq(unit).to_numpy(); train = ~test
            if train.sum() < max(3, len(active)):
                continue
            cv_model = Ridge(alpha=1.0).fit(X[train & valid], Y[train & valid])
            cv_pred = cv_model.predict(X[test])
            cv_z = (cv_pred - lower) / scale
            cv_nearest = np.argmin(((cv_z[:, None, :] - point_z[None, :, :]) ** 2).sum(axis=2), axis=1)
            test_ids = source_meta.index[test]
            for local_index, source_id in enumerate(test_ids):
                point_id = points.index[cv_nearest[local_index]]
                hit = frame[(frame["configuration_id"].eq(source_id)) & (frame["operator_point_id"].eq(point_id))]
                if hit.empty:
                    continue
                z = hit.iloc[0]
                accepted_col, distance_col, phenotype_col = _scope(region)
                cv_rows.append({
                    "heldout_unit_type": unit_column,
                    "heldout_unit": unit,
                    "heldout_configuration_id": source_id,
                    "target_condition": z["target_condition"],
                    "operator_family": family_name,
                    "region": region,
                    "selected_operator_point_id": point_id,
                    "heldout_accepted": bool(z[accepted_col]),
                    "heldout_normalized_distance": float(z[distance_col]),
                    "heldout_mechanistic_phenotype_fraction": float(z[phenotype_col]),
                })
    return predictions, pd.DataFrame(coefficients), pd.DataFrame(cv_rows)


def _append(frame: pd.DataFrame, path: Path, first: bool) -> bool:
    if frame.empty:
        return first
    frame.to_csv(path, mode="w" if first else "a", index=False, header=first)
    return False


def postprocess_operator_phase(cfg: Stage3Config, profile: str, phase: str) -> dict:
    paths = ensure_output_tree(cfg)
    if phase not in {"screen", "final"}:
        raise ValueError("phase must be screen or final")

    phases = ("screen",) if phase == "screen" else ("screen", "refine")
    all_shared = []
    all_best = []
    all_anchor = []
    all_pareto = []
    loo_config = []; loo_config_summary = []
    loo_neighbourhood = []; loo_neighbourhood_summary = []
    loo_current = []; loo_current_summary = []
    loo_gate = []; loo_gate_summary = []
    state_predictions = []; state_coefficients = []; state_cv = []

    combined_path = paths["tables"] / f"extended_operator_predictions_{profile}_final.csv.gz"
    combined_handle = gzip.open(combined_path, "wt", encoding="utf-8") if phase == "final" else None
    combined_header = True
    combined_rows = 0

    for family in FAMILIES:
        frame = _load_family(cfg, profile, phases, family.name)
        if frame.empty:
            continue
        frame = _add_joint(frame, cfg)
        scores = shared_scores(frame, cfg)
        all_shared.append(scores)
        all_best.append(_best_shared(scores))
        all_anchor.append(_anchor_summary(scores))
        all_pareto.append(_pareto(scores))

        if phase == "final":
            frame.to_csv(combined_handle, index=False, header=combined_header)
            combined_header = False
            combined_rows += len(frame)
            for region in ("DH", "VH", "joint"):
                for unit_col, details, summaries in (
                    ("configuration_id", loo_config, loo_config_summary),
                    ("mechanism_neighbourhood", loo_neighbourhood, loo_neighbourhood_summary),
                    ("source_current_na", loo_current, loo_current_summary),
                    ("gate_family", loo_gate, loo_gate_summary),
                ):
                    detail, summary = leave_one_unit_out(frame, cfg, region, unit_col)
                    details.append(detail); summaries.append(summary)
                prediction, coefficients, cv = state_dependent_operator(frame, cfg, region)
                state_predictions.append(prediction); state_coefficients.append(coefficients); state_cv.append(cv)

    if combined_handle is not None:
        combined_handle.close()

    shared = pd.concat(all_shared, ignore_index=True) if all_shared else pd.DataFrame()
    best = pd.concat(all_best, ignore_index=True) if all_best else pd.DataFrame()
    anchor = pd.concat(all_anchor, ignore_index=True) if all_anchor else pd.DataFrame()
    pareto = pd.concat(all_pareto, ignore_index=True) if all_pareto else pd.DataFrame()
    shared.to_csv(paths["tables"] / f"extended_operator_shared_scores_{profile}_{phase}.csv", index=False)
    best.to_csv(paths["tables"] / f"extended_operator_global_shared_best_{profile}_{phase}.csv", index=False)
    anchor.to_csv(paths["tables"] / f"extended_operator_biological_anchors_{profile}_{phase}.csv", index=False)
    pareto.to_csv(paths["tables"] / f"extended_operator_Pareto_front_{profile}_{phase}.csv", index=False)

    if phase == "screen":
        seeds = _seed_points(shared)
        seeds.to_csv(paths["tables"] / f"operator_refinement_seed_points_{profile}.csv", index=False)
        summary = {
            "profile": profile,
            "phase": phase,
            "n_shared_score_rows": int(len(shared)),
            "n_refinement_seed_points": int(len(seeds)),
            "n_families": int(shared["operator_family"].nunique()) if not shared.empty else 0,
        }
        write_summary(paths["root"] / f"stage3_postprocess_{profile}_screen_summary.json", summary)
        return summary

    tables = {
        "extended_operator_leave_one_configuration_out.csv": pd.concat(loo_config, ignore_index=True) if loo_config else pd.DataFrame(),
        "extended_operator_leave_one_configuration_out_summary.csv": pd.concat(loo_config_summary, ignore_index=True) if loo_config_summary else pd.DataFrame(),
        "extended_operator_leave_one_neighbourhood_out.csv": pd.concat(loo_neighbourhood, ignore_index=True) if loo_neighbourhood else pd.DataFrame(),
        "extended_operator_leave_one_neighbourhood_out_summary.csv": pd.concat(loo_neighbourhood_summary, ignore_index=True) if loo_neighbourhood_summary else pd.DataFrame(),
        "extended_operator_leave_one_current_out.csv": pd.concat(loo_current, ignore_index=True) if loo_current else pd.DataFrame(),
        "extended_operator_leave_one_current_out_summary.csv": pd.concat(loo_current_summary, ignore_index=True) if loo_current_summary else pd.DataFrame(),
        "extended_operator_leave_one_gate_family_out.csv": pd.concat(loo_gate, ignore_index=True) if loo_gate else pd.DataFrame(),
        "extended_operator_leave_one_gate_family_out_summary.csv": pd.concat(loo_gate_summary, ignore_index=True) if loo_gate_summary else pd.DataFrame(),
        "generalized_operator_predictions.csv": pd.concat(state_predictions, ignore_index=True) if state_predictions else pd.DataFrame(),
        "generalized_operator_coefficients.csv": pd.concat(state_coefficients, ignore_index=True) if state_coefficients else pd.DataFrame(),
        "generalized_operator_cross_validation.csv": pd.concat(state_cv, ignore_index=True) if state_cv else pd.DataFrame(),
    }
    for name, frame in tables.items():
        frame.to_csv(paths["tables"] / name, index=False)

    cv = tables["generalized_operator_cross_validation.csv"]
    comparison_rows = []
    # Level 1: one shared point jointly across DH/VH.
    for _, row in best[best["region"].eq("joint")].iterrows():
        comparison_rows.append({
            "model_level": "Level1_shared_joint",
            "target_condition": row["target_condition"],
            "operator_family": row["operator_family"],
            "region": "joint",
            "pass_fraction": row["pass_fraction"],
            "median_normalized_distance": row["median_normalized_distance"],
            "median_mechanistic_phenotype_fraction": row["median_mechanistic_phenotype_fraction"],
            "complexity_dimensions": int(next(f for f in FAMILIES if f.name == row["operator_family"]).active_coordinates.__len__()),
        })
    # Level 2: one shared point for each regional phenotype.
    for _, row in best[best["region"].isin(["DH", "VH"])].iterrows():
        comparison_rows.append({
            "model_level": "Level2_region_stratified_shared",
            "target_condition": row["target_condition"],
            "operator_family": row["operator_family"],
            "region": row["region"],
            "pass_fraction": row["pass_fraction"],
            "median_normalized_distance": row["median_normalized_distance"],
            "median_mechanistic_phenotype_fraction": row["median_mechanistic_phenotype_fraction"],
            "complexity_dimensions": int(len(next(f for f in FAMILIES if f.name == row["operator_family"]).active_coordinates)),
        })
    # Level 3: state-dependent cross-validation.
    if not cv.empty:
        for keys, group in cv.groupby(["heldout_unit_type", "target_condition", "operator_family", "region"]):
            unit_type, target, family, region = keys
            comparison_rows.append({
                "model_level": f"Level3_state_dependent_{unit_type}_CV",
                "target_condition": target,
                "operator_family": family,
                "region": region,
                "pass_fraction": float(group["heldout_accepted"].mean()),
                "median_normalized_distance": float(group["heldout_normalized_distance"].median()),
                "median_mechanistic_phenotype_fraction": float(group["heldout_mechanistic_phenotype_fraction"].median()),
                "complexity_dimensions": int(len(next(f for f in FAMILIES if f.name == family).active_coordinates)),
            })

    comparison = pd.DataFrame(comparison_rows)
    # Add Stage 2 reference rows as Level 0.
    stage2_global_path = source_paths(cfg)["operator_global"]
    if stage2_global_path.exists():
        old = pd.read_csv(stage2_global_path)
        for _, row in old.iterrows():
            comparison_rows.append({
                "model_level": "Level0_existing_operator_30_sources",
                "target_condition": row.get("target_condition"),
                "operator_family": row.get("operator_family"),
                "region": row.get("region"),
                "pass_fraction": row.get("pass_fraction"),
                "median_normalized_distance": row.get("median_normalized_distance"),
                "median_mechanistic_phenotype_fraction": np.nan,
                "complexity_dimensions": np.nan,
            })
        comparison = pd.DataFrame(comparison_rows)
    comparison.to_csv(paths["tables"] / "generalized_operator_model_comparison.csv", index=False)

    # Select the preferred family per target/region from leave-one-neighbourhood-out state-dependent CV.
    preferred = []
    if not cv.empty:
        q = cv[
            cv["heldout_unit_type"].eq("mechanism_neighbourhood")
            & cv["region"].isin(["DH", "VH"])
        ]
        summary_cv = q.groupby(["target_condition", "operator_family", "region"], as_index=False).agg(
            pass_fraction=("heldout_accepted", "mean"),
            median_normalized_distance=("heldout_normalized_distance", "median"),
            median_mechanistic_phenotype_fraction=("heldout_mechanistic_phenotype_fraction", "median"),
        )
        for keys, group in summary_cv.groupby(["target_condition", "region"]):
            ordered = group.sort_values(
                ["pass_fraction", "median_mechanistic_phenotype_fraction", "median_normalized_distance"],
                ascending=[False, False, True],
            )
            preferred.append(ordered.iloc[0])
    preferred_frame = pd.DataFrame(preferred)
    preferred_frame.to_csv(paths["tables"] / "generalized_operator_preferred_families.csv", index=False)

    # Pipeline 2 handoff from the all-source state-dependent mapping of the preferred families.
    predictions = tables["generalized_operator_predictions.csv"]
    handoff_rows = []
    if not predictions.empty and not preferred_frame.empty:
        for _, pref in preferred_frame.iterrows():
            subset = predictions[
                predictions["target_condition"].eq(pref["target_condition"])
                & predictions["operator_family"].eq(pref["operator_family"])
                & predictions["state_dependent_region"].eq(pref["region"])
            ]
            for _, row in subset.iterrows():
                rec = {
                    "source_configuration_id": row["configuration_id"],
                    "source_current_na": int(row["source_current_na"]),
                    "mechanism_neighbourhood": row.get("mechanism_neighbourhood", ""),
                    "operator_family": row["operator_family"],
                    "operator_point_id": row["state_dependent_predicted_operator_point_id"],
                    "predicted_region": row["state_dependent_region"],
                    "target_condition": row["target_condition"],
                    "cell_level_accepted": bool(row[f"{row['state_dependent_region']}_accepted"]),
                    "cell_level_normalized_distance": row[f"{row['state_dependent_region']}_normalized_distance"],
                    "mechanistic_phenotype_fraction": row[f"{row['state_dependent_region']}_mechanistic_phenotype_fraction"],
                    "external_phenotype_fraction": row.get(f"{row['state_dependent_region']}_external_phenotype_fraction", np.nan),
                    "recruitment_hypothesis_fraction": row.get(f"{row['state_dependent_region']}_recruitment_hypothesis_fraction", np.nan),
                    "JN_placeholder": 0.0,
                    "handoff_status": "Stage3_state_dependent_fit_all_sources_Pipeline2_must_validate_out_of_sample",
                }
                for column in POINT_COLUMNS:
                    rec[column] = row.get(column, np.nan)
                for column in row.index:
                    if column.startswith("result_raw__") or column.startswith("feature__") or column.startswith("Ko_pred_") or column.startswith("stim_") or column.startswith("result_"):
                        rec[column] = row[column]
                handoff_rows.append(rec)
    handoff = pd.DataFrame(handoff_rows)
    handoff.to_csv(paths["tables"] / "pipeline2_forward_model_manifest.csv", index=False)

    summary = {
        "profile": profile,
        "phase": phase,
        "n_combined_prediction_rows": int(combined_rows),
        "n_shared_score_rows": int(len(shared)),
        "n_global_best_rows": int(len(best)),
        "n_Pareto_rows": int(len(pareto)),
        "n_generalized_predictions": int(len(predictions)),
        "n_pipeline2_handoff_rows": int(len(handoff)),
    }
    write_summary(paths["root"] / f"stage3_postprocess_{profile}_final_summary.json", summary)
    return summary
