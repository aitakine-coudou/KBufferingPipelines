from __future__ import annotations

from pathlib import Path
import hashlib
import math

import numpy as np
import pandas as pd
from scipy.stats import qmc

from .config import Stage33Config
from .io import atomic_to_csv, atomic_write_json, read_csv
from .loaders import load_stage2_registry
from .operators import (
    FAMILIES, OperatorFamily, _bounds, load_frozen_sources_and_profiles,
    simulate_operator_point, score_operator_points, rank_operator_scores,
)
from .provenance import design_signature
from .runtime import effective_coordinates
from sklearn.preprocessing import RobustScaler

COORDINATES = ["Pkgap_factor", "alpha_s_factor", "rho_alpha_factor", "gate_midpoint_shift_mM", "gate_slope_factor", "gki_factor"]


def _local_points(cfg: Stage33Config, family: OperatorFamily, seeds: pd.DataFrame, n_total: int, seed: int) -> pd.DataFrame:
    n_seeds = max(1, len(seeds))
    per_seed = max(1, int(math.ceil(n_total / n_seeds)))
    rows = []
    for sidx, (_, center) in enumerate(seeds.iterrows()):
        sampler = qmc.Sobol(d=len(family.active), scramble=True, seed=seed + sidx * 1000)
        m = int(math.ceil(math.log2(per_seed)))
        u = sampler.random_base2(m=m)[:per_seed]
        for i, vector in enumerate(u):
            point = {c: float(center.get(c, 1.0 if c != "gate_midpoint_shift_mM" else 0.0)) for c in COORDINATES}
            for k, coordinate in enumerate(family.active):
                full_lo, full_hi = _bounds(cfg, coordinate)
                center_value = float(center[coordinate])
                radius = 0.15 * (full_hi - full_lo)
                lo = max(full_lo, center_value - radius)
                hi = min(full_hi, center_value + radius)
                if coordinate == "gate_midpoint_shift_mM":
                    point[coordinate] = float(lo + vector[k] * (hi - lo))
                else:
                    lo = max(lo, 1e-12); hi = max(hi, lo * 1.00001)
                    point[coordinate] = float(np.exp(np.log(lo) + vector[k] * (np.log(hi) - np.log(lo))))
            rows.append({
                **point,
                "operator_point_type": "local_refinement_sobol",
                "refinement_seed_role": center.get("refinement_seed_role", f"seed_{sidx}"),
                "refinement_seed_point_id": center.get("operator_point_id"),
            })
    frame = pd.DataFrame(rows).head(n_total).copy()
    frame["operator_family"] = family.name
    frame["target_condition"] = family.target_condition
    frame["operator_point_id"] = [f"{family.name}:refine:{i:04d}" for i in range(len(frame))]
    return frame


def run_refinement(cfg: Stage33Config, profile: str = "pilot", panel: str = "discovery", resume: bool = False) -> dict:
    paths = cfg.ensure_dirs()
    seeds = read_csv(paths["tables"] / f"stage33_operator_refinement_seeds_{profile}_{panel}.csv")
    sources, profiles = load_frozen_sources_and_profiles(cfg, panel)
    source_lookup = {str(r.source_configuration_id): r.to_dict() for _, r in sources.iterrows()}
    registry = load_stage2_registry(cfg)
    signature_files = [
        paths["tables"] / f"stage33_operator_refinement_seeds_{profile}_{panel}.csv",
        paths["tables"] / "stage33_frozen_source_manifest.csv",
        paths["tables"] / "stage33_frozen_source_current_profiles.csv",
    ]
    signature = design_signature(cfg, [p for p in signature_files if p.exists()])
    checkpoint_root = paths["checkpoints"] / f"operator_refine_{profile}_{panel}_{signature[:16]}"
    checkpoint_root.mkdir(parents=True, exist_ok=True)
    frames = []
    manifests = []
    for fidx, family in enumerate(FAMILIES):
        family_seeds = seeds.loc[seeds.operator_family.eq(family.name)].copy()
        points = _local_points(cfg, family, family_seeds, 8 if profile == "pilot" else cfg.operator_refinement_points, cfg.random_seed + 700000 + fidx * 1000)
        for sid, source_profiles in profiles.groupby("source_configuration_id"):
            if sid not in source_lookup:
                continue
            source = source_lookup[sid]
            token = hashlib.sha256(f"{profile}|{panel}|refine|{family.name}|{sid}".encode()).hexdigest()[:24]
            checkpoint = checkpoint_root / f"job_{token}.csv.gz"
            if resume and checkpoint.exists():
                frame = pd.read_csv(checkpoint, low_memory=False); frames.append(frame); continue
            rows = []
            for _, point in points.iterrows():
                for _, stim in source_profiles.iterrows():
                    rows.append(simulate_operator_point(cfg, family, point.to_dict(), source, stim.to_dict(), registry))
            frame = pd.DataFrame(rows)
            frame.to_csv(checkpoint, index=False, compression="gzip")
            frames.append(frame)
            manifests.append({"source_configuration_id": sid, "operator_family": family.name, "n_rows": len(frame), "n_failures": int((~frame.simulation_ok.fillna(False)).sum())})
    combined = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
    combined.to_csv(paths["tables"] / f"stage33_operator_predictions_{profile}_{panel}_refine.csv.gz", index=False, compression="gzip")
    atomic_to_csv(pd.DataFrame(manifests), paths["tables"] / f"stage33_operator_refinement_checkpoint_manifest_{profile}_{panel}.csv")
    summary = {"stage": "operator_refinement", "profile": profile, "panel": panel, "n_rows": int(len(combined)), "n_failures": int((~combined.simulation_ok.fillna(False)).sum()) if len(combined) else 0, "design_signature": signature, "checkpoint_namespace": str(checkpoint_root)}
    atomic_write_json(summary, cfg.out / f"stage33_operator_refinement_summary_{profile}_{panel}.json")
    return summary


def postprocess_final_discovery(cfg: Stage33Config, profile: str = "pilot", panel: str = "discovery") -> dict:
    paths = cfg.ensure_dirs()
    screen = pd.read_csv(paths["tables"] / f"stage33_operator_predictions_{profile}_{panel}.csv.gz", low_memory=False)
    refine = pd.read_csv(paths["tables"] / f"stage33_operator_predictions_{profile}_{panel}_refine.csv.gz", low_memory=False)
    combined = pd.concat([screen, refine], ignore_index=True)
    combined.to_csv(paths["tables"] / f"stage33_operator_predictions_{profile}_{panel}_final.csv.gz", index=False, compression="gzip")
    scores = score_operator_points(combined)
    ranked = rank_operator_scores(scores)
    atomic_to_csv(scores, paths["tables"] / f"stage33_operator_scores_{profile}_{panel}_final.csv")
    atomic_to_csv(ranked.groupby("operator_family", group_keys=False).head(1), paths["tables"] / f"stage33_best_operator_per_family_{profile}_{panel}_final.csv")
    preferred = ranked.groupby("target_condition", group_keys=False).head(1)
    atomic_to_csv(preferred, paths["tables"] / f"stage33_preferred_operator_{profile}_{panel}_final.csv")
    summary = {"stage": "operator_discovery_final", "profile": profile, "panel": panel, "n_predictions": len(combined), "n_scores": len(scores), "n_preferred": len(preferred)}
    atomic_write_json(summary, cfg.out / f"stage33_operator_discovery_final_summary_{profile}_{panel}.json")
    return summary


def _soft_maximin_sources(group: pd.DataFrame, n: int) -> pd.DataFrame:
    """Representative subset for convergence only; never a source-eligibility gate."""
    if len(group) <= n:
        return group.copy()
    eff = pd.DataFrame([effective_coordinates(r) for _, r in group.iterrows()], index=group.index)
    cols = [c for c in eff.columns if eff[c].notna().all()]
    if not cols:
        return group.head(n).copy()
    z = RobustScaler().fit_transform(eff[cols])
    # Deterministic first point: smallest regularized path cost when available.
    if "regularized_path_total_cost" in group:
        first = int(np.argmin(pd.to_numeric(group["regularized_path_total_cost"], errors="coerce").fillna(np.inf).to_numpy()))
    else:
        first = 0
    chosen=[first]
    remaining=set(range(len(group)))-{first}
    while len(chosen)<n and remaining:
        i=max(remaining,key=lambda k:min(float(np.linalg.norm(z[k]-z[j])) for j in chosen))
        chosen.append(i); remaining.remove(i)
    return group.iloc[chosen].copy()

def convergence_source_subset(cfg: Stage33Config, panel: str | None = None) -> tuple[pd.DataFrame, pd.DataFrame]:
    panel = panel or (cfg.realized_core_primary_panel if cfg.realized_core_mode else "discovery")
    sources, profiles = load_frozen_sources_and_profiles(cfg, panel)
    chosen = []
    for phenotype, group in sources.groupby("expected_phenotype"):
        chosen.append(_soft_maximin_sources(group, cfg.operator_convergence_sources_per_phenotype))
    sources = pd.concat(chosen, ignore_index=True)
    profiles = profiles.loc[profiles.source_configuration_id.isin(set(sources.source_configuration_id))]
    return sources, profiles


def run_sobol_convergence(cfg: Stage33Config, resume: bool = False, max_budget: int | None = None, panel: str | None = None) -> dict:
    paths = cfg.ensure_dirs()
    panel = panel or (cfg.realized_core_primary_panel if cfg.realized_core_mode else "discovery")
    sources, profiles = convergence_source_subset(cfg, panel)
    source_lookup = {str(r.source_configuration_id): r.to_dict() for _, r in sources.iterrows()}
    registry = load_stage2_registry(cfg)
    max_budget = max_budget or 2 ** cfg.operator_sobol_max_power
    budgets = [2 ** m for m in range(6, int(math.log2(max_budget)) + 1)]
    signature_files = [
        paths["tables"] / "stage33_frozen_source_manifest.csv",
        paths["tables"] / "stage33_frozen_source_current_profiles.csv",
    ]
    signature = design_signature(cfg, [p for p in signature_files if p.exists()])
    checkpoint_root = paths["checkpoints"] / f"sobol_convergence_{signature[:16]}"
    checkpoint_root.mkdir(parents=True, exist_ok=True)
    summaries = []
    winner_rows = []
    for scramble in range(cfg.operator_sobol_scrambles):
        for fidx, family in enumerate(FAMILIES):
            # One nested max-budget sequence; smaller budgets are prefixes.
            sampler = qmc.Sobol(d=len(family.active), scramble=True, seed=cfg.random_seed + scramble * 1000000 + fidx * 1000)
            u = sampler.random_base2(m=int(math.log2(max_budget)))
            points = []
            from .operators import _point_from_unit
            for i, vector in enumerate(u):
                points.append({**_point_from_unit(cfg, family, vector), "operator_point_type": f"convergence_scramble_{scramble}", "operator_point_index": i, "operator_family": family.name, "target_condition": family.target_condition, "operator_point_id": f"{family.name}:scr{scramble}:{i:04d}"})
            points = pd.DataFrame(points)
            token = hashlib.sha256(f"conv|{scramble}|{family.name}|{max_budget}".encode()).hexdigest()[:24]
            checkpoint = checkpoint_root / f"job_{token}.csv.gz"
            if resume and checkpoint.exists():
                predictions = pd.read_csv(checkpoint, low_memory=False)
            else:
                rows = []
                for sid, source_profiles in profiles.groupby("source_configuration_id"):
                    source = source_lookup[sid]
                    for _, point in points.iterrows():
                        for _, stim in source_profiles.iterrows():
                            rows.append(simulate_operator_point(cfg, family, point.to_dict(), source, stim.to_dict(), registry))
                predictions = pd.DataFrame(rows)
                predictions.to_csv(checkpoint, index=False, compression="gzip")
            for budget in budgets:
                allowed = set(points.head(budget).operator_point_id)
                subset = predictions.loc[predictions.operator_point_id.isin(allowed)]
                scores = rank_operator_scores(score_operator_points(subset))
                best = scores.iloc[0]
                summaries.append({"scramble": scramble, "operator_family": family.name, "target_condition": family.target_condition, "budget": budget, "best_current_coverage_count": best.current_coverage_count, "best_current_balanced_q25": best.current_balanced_q25, "best_current_balanced_mean": best.current_balanced_mean, "best_balanced_expected_pass_fraction": best.balanced_expected_pass_fraction, "best_operator_point_id": best.operator_point_id})
                winner_rows.append({"scramble": scramble, "budget": budget, **best.to_dict()})
    summary_df = pd.DataFrame(summaries)
    winners = pd.DataFrame(winner_rows)
    atomic_to_csv(summary_df, paths["tables"] / "stage33_sobol_convergence_summary.csv")
    atomic_to_csv(winners, paths["tables"] / "stage33_sobol_convergence_winners.csv")
    summary = {"stage": "sobol_convergence", "panel": panel, "n_sources": sources.source_configuration_id.nunique(), "n_scrambles": cfg.operator_sobol_scrambles, "max_budget": max_budget, "n_rows": len(summary_df), "design_signature": signature, "checkpoint_namespace": str(checkpoint_root)}
    atomic_write_json(summary, cfg.out / "stage33_sobol_convergence_run_summary.json")
    return summary


def basin_points(cfg: Stage33Config, family: OperatorFamily, center: pd.Series, n: int, seed: int) -> pd.DataFrame:
    sampler = qmc.Sobol(d=len(family.active), scramble=True, seed=seed)
    m = int(math.ceil(math.log2(n)))
    u = sampler.random_base2(m=m)[:n]
    rows = []
    for i, vector in enumerate(u):
        point = {c: float(center.get(c, 1.0 if c != "gate_midpoint_shift_mM" else 0.0)) for c in COORDINATES}
        for k, coordinate in enumerate(family.active):
            full_lo, full_hi = _bounds(cfg, coordinate)
            c = float(center[coordinate])
            radius = 0.08 * (full_hi - full_lo)
            lo = max(full_lo, c - radius); hi = min(full_hi, c + radius)
            if coordinate == "gate_midpoint_shift_mM":
                point[coordinate] = lo + vector[k] * (hi - lo)
            else:
                lo = max(lo, 1e-12); hi = max(hi, lo * 1.00001)
                point[coordinate] = float(np.exp(np.log(lo) + vector[k] * (np.log(hi) - np.log(lo))))
        rows.append({**point, "operator_point_type": "basin_jitter", "basin_center_point_id": center.operator_point_id, "operator_point_id": f"{family.name}:basin:{hashlib.sha256((str(center.operator_point_id)+str(i)).encode()).hexdigest()[:12]}"})
    return pd.DataFrame(rows)


def confirmatory_registry_from_basins(cfg: Stage33Config, scores: pd.DataFrame, basin_summary: pd.DataFrame) -> pd.DataFrame:
    """Select the point eligible for held-out confirmation after the basin gate."""
    confirm_rows = []
    for target in ["MFA", "BARIUM"]:
        if basin_summary.empty:
            eligible = pd.DataFrame()
        else:
            eligible = basin_summary.loc[
                basin_summary["target_condition"].astype(str).str.upper().eq(target)
                & basin_summary["basin_confirmation_eligible"].fillna(False)
            ].copy()
        if eligible.empty:
            confirm_rows.append({
                "target_condition": target,
                "confirmation_eligible": False,
                "confirmation_status": "NO_BASIN_SUPPORTED_OPERATOR",
                "operator_family": "",
                "operator_point_id": "",
                "basin_robust_fraction": 0.0,
            })
            continue
        center_ids = set(eligible["basin_center_point_id"].astype(str))
        candidate_scores = scores.loc[
            scores["target_condition"].astype(str).str.upper().eq(target)
            & scores["operator_point_id"].astype(str).isin(center_ids)
        ].copy()
        candidate_scores = candidate_scores.merge(
            eligible[["operator_family", "basin_center_point_id", "basin_robust_fraction", "basin_success_fraction"]],
            left_on=["operator_family", "operator_point_id"],
            right_on=["operator_family", "basin_center_point_id"],
            how="inner",
        )
        ranked = rank_operator_scores(candidate_scores)
        if len(ranked) > 1:
            top_metrics = ranked.iloc[0]
            candidate_pool = ranked.loc[
                ranked["current_coverage_count"].eq(top_metrics.current_coverage_count)
                & np.isclose(ranked["current_balanced_q25"], top_metrics.current_balanced_q25, rtol=0, atol=1e-12)
            ].copy()
            if len(candidate_pool):
                ranked = pd.concat([
                    candidate_pool.sort_values("basin_robust_fraction", ascending=False),
                    ranked.loc[~ranked.index.isin(candidate_pool.index)],
                ])
        selected = ranked.iloc[0].to_dict()
        selected.update({
            "confirmation_eligible": True,
            "confirmation_status": "BASIN_SUPPORTED_FROZEN_OPERATOR",
        })
        confirm_rows.append(selected)
    return pd.DataFrame(confirm_rows)


def run_operator_basins(cfg: Stage33Config, profile: str = "full", resume: bool = False, panel: str | None = None) -> dict:
    paths = cfg.ensure_dirs()
    panel = panel or (cfg.realized_core_primary_panel if cfg.realized_core_mode else "discovery")
    scores = read_csv(paths["tables"] / f"stage33_operator_scores_{profile}_{panel}_final.csv")
    sources, profiles = load_frozen_sources_and_profiles(cfg, panel)
    source_lookup = {str(r.source_configuration_id): r.to_dict() for _, r in sources.iterrows()}
    registry = load_stage2_registry(cfg)
    frames = []
    basin_registry = []
    center_lookup: dict[tuple[str, str], pd.Series] = {}
    for fidx, family in enumerate(FAMILIES):
        centers = rank_operator_scores(scores.loc[scores.operator_family.eq(family.name)]).head(cfg.operator_basin_top_points_per_family)
        for cidx, (_, center) in enumerate(centers.iterrows()):
            center_lookup[(family.name, str(center.operator_point_id))] = center
            points = basin_points(cfg, family, center, cfg.operator_basin_jitter_points, cfg.random_seed + 900000 + fidx * 10000 + cidx * 100)
            rows = []
            for sid, source_profiles in profiles.groupby("source_configuration_id"):
                source = source_lookup[sid]
                for _, point in points.iterrows():
                    for _, stim in source_profiles.iterrows():
                        rows.append(simulate_operator_point(cfg, family, point.to_dict(), source, stim.to_dict(), registry))
            frame = pd.DataFrame(rows)
            if len(frame):
                frame["basin_center_point_id"] = str(center.operator_point_id)
                frame["basin_center_current_coverage"] = float(center.current_coverage_count)
                frame["basin_center_current_balanced_mean"] = float(center.current_balanced_mean)
                frame["basin_center_balanced_pass"] = float(center.balanced_expected_pass_fraction)
            frames.append(frame)
            basin_registry.append({
                "operator_family": family.name,
                "target_condition": family.target_condition,
                "basin_center_point_id": center.operator_point_id,
                "n_jitter_points": len(points),
                "center_current_coverage_count": float(center.current_coverage_count),
                "center_current_balanced_mean": float(center.current_balanced_mean),
                "center_balanced_expected_pass_fraction": float(center.balanced_expected_pass_fraction),
            })
    predictions = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
    predictions.to_csv(paths["tables"] / "stage33_operator_basin_predictions.csv.gz", index=False, compression="gzip")
    basin_scores = score_operator_points(predictions) if len(predictions) else pd.DataFrame()
    atomic_to_csv(basin_scores, paths["tables"] / "stage33_operator_basin_scores.csv")

    basin_summary = []
    if len(predictions):
        for (family_name, center_id), group in predictions.groupby(["operator_family", "basin_center_point_id"]):
            point_scores = score_operator_points(group)
            center = center_lookup[(str(family_name), str(center_id))]
            min_coverage = max(0, int(center.current_coverage_count) - int(cfg.operator_basin_max_current_coverage_loss))
            relative_floor = float(cfg.operator_basin_relative_performance_floor) * max(float(center.current_balanced_mean), 0.0)
            robust_mask = (
                point_scores["balanced_expected_pass_fraction"].ge(cfg.operator_basin_min_success_fraction)
                & point_scores["current_coverage_count"].ge(min_coverage)
                & point_scores["current_balanced_mean"].ge(relative_floor)
                & point_scores["simulation_success_fraction"].ge(0.999)
            )
            legacy_success = point_scores.balanced_expected_pass_fraction.ge(cfg.operator_basin_min_success_fraction)
            basin_summary.append({
                "operator_family": family_name,
                "target_condition": center.target_condition,
                "basin_center_point_id": center_id,
                "n_points": len(point_scores),
                "basin_success_fraction": float(legacy_success.mean()),
                "basin_robust_fraction": float(robust_mask.mean()),
                "basin_confirmation_eligible": bool(float(robust_mask.mean()) >= cfg.operator_basin_min_robust_fraction),
                "median_balanced_pass": float(point_scores.balanced_expected_pass_fraction.median()),
                "median_current_coverage": float(point_scores.current_coverage_count.median()),
                "center_current_coverage_count": int(center.current_coverage_count),
                "center_current_balanced_mean": float(center.current_balanced_mean),
                "center_balanced_expected_pass_fraction": float(center.balanced_expected_pass_fraction),
                "robust_min_current_coverage_required": int(min_coverage),
                "robust_current_balanced_mean_floor": float(relative_floor),
            })
    basin_summary = pd.DataFrame(basin_summary)
    atomic_to_csv(basin_summary, paths["tables"] / "stage33_operator_basin_summary.csv")
    atomic_to_csv(pd.DataFrame(basin_registry), paths["tables"] / "stage33_operator_basin_registry.csv")

    confirmatory = confirmatory_registry_from_basins(cfg, scores, basin_summary)
    atomic_to_csv(confirmatory, paths["tables"] / "stage33_confirmatory_operator_registry.csv")

    summary = {
        "stage": "operator_basins",
        "panel": panel,
        "n_predictions": len(predictions),
        "n_basins": len(basin_summary),
        "n_families": basin_summary.operator_family.nunique() if len(basin_summary) else 0,
        "n_confirmation_eligible_basins": int(basin_summary.get("basin_confirmation_eligible", pd.Series(False, index=basin_summary.index)).fillna(False).sum()) if len(basin_summary) else 0,
        "n_confirmation_eligible_targets": int(confirmatory.get("confirmation_eligible", pd.Series(False, index=confirmatory.index)).fillna(False).sum()) if len(confirmatory) else 0,
    }
    atomic_write_json(summary, cfg.out / "stage33_operator_basin_run_summary.json")
    return summary

