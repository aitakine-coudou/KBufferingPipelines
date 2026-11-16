from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import hashlib
import math

import numpy as np
import pandas as pd
from scipy.stats import qmc

from .config import Stage33Config
from .io import atomic_to_csv, atomic_write_json, find_file, read_csv
from .runtime import apply_effective_operator, set_stimulation, simulate_metrics, score_metrics, registry_entry
from .phenotypes import current_mechanism
from .loaders import load_stage2_registry
from .provenance import design_signature


@dataclass(frozen=True)
class OperatorFamily:
    name: str
    target_condition: str
    active: tuple[str, ...]
    parent_mfa_family: str | None = None


MFA_FAMILIES = (
    OperatorFamily("alphaS_x_Pkgap", "MFA", ("alpha_s_factor", "Pkgap_factor")),
    OperatorFamily("rhoAlpha_x_Pkgap", "MFA", ("rho_alpha_factor", "Pkgap_factor")),
    OperatorFamily("alphaS_x_Pkgap_x_T50", "MFA", ("alpha_s_factor", "Pkgap_factor", "gate_midpoint_shift_mM")),
    OperatorFamily("alphaS_x_Pkgap_x_kappa", "MFA", ("alpha_s_factor", "Pkgap_factor", "gate_slope_factor")),
    OperatorFamily("rhoAlpha_x_Pkgap_x_T50", "MFA", ("rho_alpha_factor", "Pkgap_factor", "gate_midpoint_shift_mM")),
    OperatorFamily("rhoAlpha_x_Pkgap_x_kappa", "MFA", ("rho_alpha_factor", "Pkgap_factor", "gate_slope_factor")),
)
BARIUM_FAMILIES = tuple(
    OperatorFamily(f"{family.name}_x_gki", "BARIUM", (*family.active, "gki_factor"), family.name)
    for family in MFA_FAMILIES
)
FAMILIES = (*MFA_FAMILIES, *BARIUM_FAMILIES)


def family_registry() -> pd.DataFrame:
    return pd.DataFrame([
        {
            "operator_family": f.name,
            "target_condition": f.target_condition,
            "active_coordinates": ",".join(f.active),
            "parent_MFA_family": f.parent_mfa_family,
            "nested_BARIUM_equals_MFA_times_gki": bool(f.target_condition == "BARIUM"),
            "kir_rectification_is_changed": False,
        }
        for f in FAMILIES
    ])


def _bounds(cfg: Stage33Config, coordinate: str) -> tuple[float, float]:
    mapping = {
        "Pkgap_factor": cfg.pkgap_factor_bounds,
        "alpha_s_factor": cfg.alpha_factor_bounds,
        "rho_alpha_factor": cfg.rho_factor_bounds,
        "gate_midpoint_shift_mM": cfg.gate_midpoint_shift_bounds_mM,
        "gate_slope_factor": cfg.gate_slope_factor_bounds,
        "gki_factor": [10 ** cfg.gki_factor_log10_bounds[0], 10 ** cfg.gki_factor_log10_bounds[1]],
    }
    lo, hi = mapping[coordinate]
    return float(lo), float(hi)


def _point_from_unit(cfg: Stage33Config, family: OperatorFamily, u: np.ndarray) -> dict:
    point = {
        "Pkgap_factor": 1.0,
        "alpha_s_factor": 1.0,
        "rho_alpha_factor": 1.0,
        "gate_midpoint_shift_mM": 0.0,
        "gate_slope_factor": 1.0,
        "gki_factor": 1.0,
    }
    for i, coordinate in enumerate(family.active):
        lo, hi = _bounds(cfg, coordinate)
        if coordinate == "gate_midpoint_shift_mM":
            point[coordinate] = float(lo + u[i] * (hi - lo))
        else:
            point[coordinate] = float(np.exp(np.log(max(lo, 1e-12)) + u[i] * (np.log(hi) - np.log(max(lo, 1e-12)))))
    return point


def global_sobol_points(cfg: Stage33Config, family: OperatorFamily, n: int, seed: int, point_type: str = "global_sobol") -> pd.DataFrame:
    sampler = qmc.Sobol(d=len(family.active), scramble=True, seed=seed)
    m = int(math.ceil(math.log2(max(1, n))))
    u = sampler.random_base2(m=m)[:n]
    rows = []
    for i, vector in enumerate(u):
        rows.append({**_point_from_unit(cfg, family, vector), "operator_point_type": point_type, "operator_point_index": i})
    return pd.DataFrame(rows)


def identity_anchor_points(cfg: Stage33Config, family: OperatorFamily) -> pd.DataFrame:
    identity = {
        "Pkgap_factor": 1.0, "alpha_s_factor": 1.0, "rho_alpha_factor": 1.0,
        "gate_midpoint_shift_mM": 0.0, "gate_slope_factor": 1.0, "gki_factor": 1.0,
        "operator_point_type": "identity", "operator_point_index": -1,
    }
    anchor = {
        "Pkgap_factor": 0.30, "alpha_s_factor": 0.30, "rho_alpha_factor": 0.30,
        "gate_midpoint_shift_mM": 20.0, "gate_slope_factor": 0.50,
        "gki_factor": 0.10 if family.target_condition == "BARIUM" else 1.0,
        "operator_point_type": "biological_anchor", "operator_point_index": -2,
    }
    # Coordinates inactive in this family remain identity.
    for coordinate in ["Pkgap_factor", "alpha_s_factor", "rho_alpha_factor", "gate_midpoint_shift_mM", "gate_slope_factor", "gki_factor"]:
        if coordinate not in family.active:
            anchor[coordinate] = identity[coordinate]
    return pd.DataFrame([identity, anchor])


def build_previous_screen_prior(cfg: Stage33Config) -> tuple[pd.DataFrame, pd.DataFrame]:
    paths = cfg.ensure_dirs()
    heavy = find_file(cfg.stage31_32, ["stage32_shared_operator_predictions_full_screen.csv.gz"], required=False)
    if heavy is None:
        bounds = pd.DataFrame([
            {"operator_family": f.name, "coordinate": c, "focused_lower": _bounds(cfg, c)[0], "focused_upper": _bounds(cfg, c)[1], "prior_mode": "full_range_fallback"}
            for f in FAMILIES for c in f.active
        ])
        return pd.DataFrame(), bounds
    predictions = pd.read_csv(heavy, low_memory=False)
    # Keep only the 12 nested families that survive into Stage 3.3.
    family_names = {f.name for f in FAMILIES}
    predictions = predictions.loc[predictions["operator_family"].isin(family_names)].copy()
    if predictions.empty:
        return pd.DataFrame(), pd.DataFrame()
    # Normalize expected phenotype/current fields.
    phenotype_col = next(c for c in [
        "expected_phenotype",
        "baseline_expected_phenotype",
        "source_phenotype",
        "baseline_expected_region",
        "expected_region",
    ] if c in predictions.columns)
    current_col = next(c for c in ["source_current_na", "target_current_na", "current_na"] if c in predictions)
    accepted_col = next(c for c in ["expected_region_accepted", "expected_accepted"] if c in predictions)
    point_keys = ["operator_family", "operator_point_id"]
    rows = []
    for keys, group in predictions.groupby(point_keys):
        per_current = []
        for current, cg in group.groupby(current_col):
            pass_rates = {}
            for phenotype in ["DH", "VH"]:
                pg = cg.loc[cg[phenotype_col].astype(str).str.upper().eq(phenotype)]
                if len(pg):
                    k = float(pg[accepted_col].fillna(False).sum())
                    n = float(len(pg))
                    if cfg.prior_use_jeffreys_smoothing:
                        pass_rates[phenotype] = float((k + 0.5) / (n + 1.0))
                    else:
                        pass_rates[phenotype] = float(k / n)
                else:
                    pass_rates[phenotype] = 0.0
            per_current.append(min(pass_rates.values()))
        rows.append({
            "operator_family": keys[0], "operator_point_id": keys[1],
            "currents_with_both_nonzero": int(sum(v > 0 for v in per_current)),
            "current_balanced_q25": float(np.quantile(per_current, 0.25)) if per_current else 0.0,
            "current_balanced_mean": float(np.mean(per_current)) if per_current else 0.0,
            "prior_smoothing": "jeffreys" if cfg.prior_use_jeffreys_smoothing else "raw",
            **{c: group[c].iloc[0] for c in ["Pkgap_factor", "alpha_s_factor", "rho_alpha_factor", "gate_midpoint_shift_mM", "gate_slope_factor", "gki_factor"] if c in group},
        })
    scores = pd.DataFrame(rows)
    score_path = paths["tables"] / "stage33_previous_screen_prior_scores.csv"
    atomic_to_csv(scores, score_path)
    bound_rows = []
    elite_rows = []
    for family in FAMILIES:
        fg = scores.loc[scores["operator_family"].eq(family.name)].sort_values(
            ["currents_with_both_nonzero", "current_balanced_q25", "current_balanced_mean"], ascending=False
        )
        n_elite = max(8, int(math.ceil(0.05 * len(fg)))) if len(fg) else 0
        elite = fg.head(n_elite).copy()
        elite_rows.append(elite)
        for coordinate in family.active:
            full_lo, full_hi = _bounds(cfg, coordinate)
            if elite.empty or coordinate not in elite:
                lo, hi = full_lo, full_hi
            else:
                values = pd.to_numeric(elite[coordinate], errors="coerce").dropna()
                if values.empty:
                    lo, hi = full_lo, full_hi
                else:
                    q05, q95 = values.quantile([0.05, 0.95])
                    width = full_hi - full_lo
                    lo = max(full_lo, float(q05) - 0.15 * width)
                    hi = min(full_hi, float(q95) + 0.15 * width)
                    if values.min() <= full_lo + 0.02 * width: lo = full_lo
                    if values.max() >= full_hi - 0.02 * width: hi = full_hi
            bound_rows.append({"operator_family": family.name, "coordinate": coordinate, "focused_lower": lo, "focused_upper": hi, "full_lower": full_lo, "full_upper": full_hi, "prior_mode": "heavy_screen_balanced_proposal"})
    elite_df = pd.concat(elite_rows, ignore_index=True) if elite_rows else pd.DataFrame()
    bounds_df = pd.DataFrame(bound_rows)
    atomic_to_csv(elite_df, paths["tables"] / "stage33_previous_screen_prior_elite_points.csv")
    atomic_to_csv(bounds_df, paths["tables"] / "stage33_operator_focused_bounds.csv")
    return scores, bounds_df


def focused_sobol_points(cfg: Stage33Config, family: OperatorFamily, bounds: pd.DataFrame, n: int, seed: int) -> pd.DataFrame:
    fg = bounds.loc[bounds["operator_family"].eq(family.name)].set_index("coordinate")
    sampler = qmc.Sobol(d=len(family.active), scramble=True, seed=seed)
    m = int(math.ceil(math.log2(max(1, n))))
    u = sampler.random_base2(m=m)[:n]
    rows = []
    for i, vector in enumerate(u):
        point = {"Pkgap_factor": 1.0, "alpha_s_factor": 1.0, "rho_alpha_factor": 1.0, "gate_midpoint_shift_mM": 0.0, "gate_slope_factor": 1.0, "gki_factor": 1.0}
        for k, coordinate in enumerate(family.active):
            if coordinate in fg.index:
                lo = float(fg.loc[coordinate, "focused_lower"]); hi = float(fg.loc[coordinate, "focused_upper"])
            else:
                lo, hi = _bounds(cfg, coordinate)
            if coordinate == "gate_midpoint_shift_mM":
                point[coordinate] = float(lo + vector[k] * (hi - lo))
            else:
                point[coordinate] = float(np.exp(np.log(max(lo, 1e-12)) + vector[k] * (np.log(hi) - np.log(max(lo, 1e-12)))))
        rows.append({**point, "operator_point_type": "prior_focused_sobol", "operator_point_index": i})
    return pd.DataFrame(rows)


def publication_points(cfg: Stage33Config, family: OperatorFamily, bounds: pd.DataFrame, seed: int) -> pd.DataFrame:
    if cfg.realized_core_mode:
        # Dimension-dependent publication density.  Within each family, half of the
        # Sobol budget remains global and half is prior-focused.  All counts are
        # powers of two, preserving the balance properties of random_base2.
        total = int(cfg.realized_core_operator_total_points_by_dimension.get(str(len(family.active)), 512))
        total = max(2, total)
        n_global = total // 2
        n_focused = total - n_global
    else:
        n_global = int(cfg.operator_full_range_points)
        n_focused = int(cfg.operator_prior_focused_points)
    global_points = global_sobol_points(cfg, family, n_global, seed, "global_sobol")
    focused = focused_sobol_points(cfg, family, bounds, n_focused, seed + 100000)
    special = identity_anchor_points(cfg, family)
    points = pd.concat([global_points, focused, special], ignore_index=True)
    points["operator_family"] = family.name
    points["target_condition"] = family.target_condition
    points["operator_point_id"] = [f"{family.name}:screen:{i:04d}" for i in range(len(points))]
    return points


def _post_operator_direction(baseline: dict, result: dict, family: OperatorFamily) -> float:
    checks = []
    for key in ["gap_fraction", "Qgap", "activation", "gate_end"]:
        from .runtime import metric
        a = metric(baseline, key); b = metric(result, key)
        if np.isfinite(a) and np.isfinite(b): checks.append(b <= a)
    if family.target_condition == "BARIUM":
        from .runtime import metric
        a = metric(baseline, "Qkir"); b = metric(result, "Qkir")
        if np.isfinite(a) and np.isfinite(b): checks.append(b <= a)
    return float(np.mean(checks)) if checks else np.nan


def load_frozen_sources_and_profiles(cfg: Stage33Config, panel: str = "discovery") -> tuple[pd.DataFrame, pd.DataFrame]:
    paths = cfg.ensure_dirs()
    sources = read_csv(paths["tables"] / "stage33_frozen_source_manifest.csv")
    profiles = read_csv(paths["tables"] / "stage33_frozen_source_current_profiles.csv")
    if panel != "all":
        sources = sources.loc[sources["analysis_panel"].eq(panel)].copy()
        profiles = profiles.loc[profiles["analysis_panel"].eq(panel)].copy()
    return sources, profiles


def simulate_operator_point(cfg: Stage33Config, family: OperatorFamily, point: dict, source: dict, stim: dict, registry: dict) -> dict:
    current = int(stim["target_current_na"])
    params = set_stimulation(source, stim["Kbath_middle_mM"], stim["epsilon_effective_stim"])
    baseline_params = params.copy()
    transformed = apply_effective_operator(params, point)
    base = {
        "source_configuration_id": source["source_configuration_id"],
        "parent_configuration_id": source["parent_configuration_id"],
        "source_origin": source["source_origin"],
        "expected_phenotype": source["expected_phenotype"],
        "analysis_panel": source["analysis_panel"],
        "target_current_na": current,
        "operator_family": family.name,
        "target_condition": family.target_condition,
        **point,
    }
    try:
        _, baseline_metrics = simulate_metrics(baseline_params, "CONTROL", current, cfg.simulation_dt_ms)
        _, metrics = simulate_metrics(transformed, family.target_condition, current, cfg.simulation_dt_ms)
        expected_scope = str(source["expected_phenotype"]).upper()
        other_scope = "VH" if expected_scope == "DH" else "DH"
        expected_score = score_metrics(metrics, registry_entry(registry, family.target_condition, current, expected_scope), cfg.feature_names)
        other_score = score_metrics(metrics, registry_entry(registry, family.target_condition, current, other_scope), cfg.feature_names)
        return {
            **base,
            **metrics,
            "simulation_ok": True,
            "expected_region": expected_scope,
            "other_region": other_scope,
            "expected_region_accepted": expected_score["accepted"],
            "other_region_accepted": other_score["accepted"],
            "expected_region_normalized_distance": expected_score["normalized_distance"],
            "other_region_normalized_distance": other_score["normalized_distance"],
            "regional_closeness_margin": other_score["normalized_distance"] - expected_score["normalized_distance"] if np.isfinite(other_score["normalized_distance"]) and np.isfinite(expected_score["normalized_distance"]) else np.nan,
            "joint_accepted": bool(expected_score["accepted"] and other_score["accepted"]),
            "expected_region_specific": bool(expected_score["accepted"] and not other_score["accepted"]),
            "wrong_region_only": bool(other_score["accepted"] and not expected_score["accepted"]),
            "post_operator_direction_fraction": _post_operator_direction(baseline_metrics, metrics, family),
            "error": "",
        }
    except Exception as exc:
        return {**base, "simulation_ok": False, "expected_region_accepted": False, "other_region_accepted": False, "error": f"{type(exc).__name__}: {exc}"}


def run_operator_screen(
    cfg: Stage33Config,
    profile: str = "pilot",
    panel: str = "discovery",
    resume: bool = False,
    convergence_scramble: int | None = None,
    convergence_budget: int | None = None,
) -> dict:
    paths = cfg.ensure_dirs()
    sources, profiles = load_frozen_sources_and_profiles(cfg, panel)
    source_lookup = {str(r.source_configuration_id): r.to_dict() for _, r in sources.iterrows()}
    registry = load_stage2_registry(cfg)
    _, focused_bounds = build_previous_screen_prior(cfg)
    source_manifest_path = paths["tables"] / "stage33_frozen_source_manifest.csv"
    source_profiles_path = paths["tables"] / "stage33_frozen_source_current_profiles.csv"
    extra = [p for p in [source_manifest_path, source_profiles_path, paths["tables"] / "stage33_operator_focused_bounds.csv"] if p.exists()]
    signature = design_signature(cfg, extra)
    checkpoint_root = paths["checkpoints"] / f"operator_{profile}_{panel}_{signature[:16]}"
    checkpoint_root.mkdir(parents=True, exist_ok=True)
    manifests = []
    all_frames = []
    for fidx, family in enumerate(FAMILIES):
        if convergence_budget is not None:
            points = global_sobol_points(
                cfg, family, convergence_budget,
                cfg.random_seed + fidx * 10000 + int(convergence_scramble or 0) * 1000000,
                f"convergence_sobol_scramble_{int(convergence_scramble or 0)}",
            )
            points = pd.concat([points, identity_anchor_points(cfg, family)], ignore_index=True)
            points["operator_family"] = family.name
            points["target_condition"] = family.target_condition
            points["operator_point_id"] = [f"{family.name}:conv{int(convergence_scramble or 0)}:{i:04d}" for i in range(len(points))]
        elif profile == "pilot":
            points = global_sobol_points(cfg, family, 16, cfg.random_seed + fidx * 1000, "pilot_sobol")
            points = pd.concat([points, identity_anchor_points(cfg, family)], ignore_index=True)
            points["operator_family"] = family.name
            points["target_condition"] = family.target_condition
            points["operator_point_id"] = [f"{family.name}:pilot:{i:04d}" for i in range(len(points))]
        else:
            points = publication_points(cfg, family, focused_bounds, cfg.random_seed + fidx * 1000)
        for sid, source_profiles in profiles.groupby("source_configuration_id"):
            if sid not in source_lookup:
                continue
            source = source_lookup[sid]
            token = hashlib.sha256(f"{profile}|{panel}|{family.name}|{sid}|{convergence_scramble}|{convergence_budget}".encode()).hexdigest()[:24]
            checkpoint = checkpoint_root / f"job_{token}.csv.gz"
            if resume and checkpoint.exists():
                frame = pd.read_csv(checkpoint, low_memory=False)
                all_frames.append(frame)
                manifests.append({"source_configuration_id": sid, "operator_family": family.name, "checkpoint": str(checkpoint), "resumed": True, "n_rows": len(frame)})
                continue
            rows = []
            for _, point in points.iterrows():
                point_dict = point.to_dict()
                for _, stim in source_profiles.iterrows():
                    rows.append(simulate_operator_point(cfg, family, point_dict, source, stim.to_dict(), registry))
            frame = pd.DataFrame(rows)
            frame.to_csv(checkpoint, index=False, compression="gzip")
            all_frames.append(frame)
            manifests.append({"source_configuration_id": sid, "operator_family": family.name, "checkpoint": str(checkpoint), "resumed": False, "n_rows": len(frame), "n_failures": int((~frame.simulation_ok.fillna(False)).sum())})
    combined = pd.concat(all_frames, ignore_index=True) if all_frames else pd.DataFrame()
    suffix = f"{profile}_{panel}"
    if convergence_budget is not None:
        suffix = f"convergence_b{convergence_budget}_s{convergence_scramble}"
    out_path = paths["tables"] / f"stage33_operator_predictions_{suffix}.csv.gz"
    combined.to_csv(out_path, index=False, compression="gzip")
    atomic_to_csv(pd.DataFrame(manifests), paths["tables"] / f"stage33_operator_checkpoint_manifest_{suffix}.csv")
    summary = {
        "stage": "operator_screen",
        "profile": profile,
        "panel": panel,
        "convergence_budget": convergence_budget,
        "convergence_scramble": convergence_scramble,
        "n_sources": int(sources.source_configuration_id.nunique()),
        "n_source_current_rows": int(len(profiles)),
        "n_families": len(FAMILIES),
        "n_prediction_rows": int(len(combined)),
        "n_failures": int((~combined.simulation_ok.fillna(False)).sum()) if len(combined) else 0,
        "design_signature": signature,
        "checkpoint_namespace": str(checkpoint_root),
    }
    atomic_write_json(summary, cfg.out / f"stage33_operator_screen_summary_{suffix}.json")
    return summary


def score_operator_points(predictions: pd.DataFrame) -> pd.DataFrame:
    """Score shared operators with source-equal primary weighting.

    Stage 3.3.5 deliberately separates biological/model source eligibility from
    synthetic-parent provenance.  Every strict Core source receives equal primary
    weight.  Parent-lineage-weighted quantities are retained as sensitivity
    diagnostics and never used as a hard source-exclusion rule.
    """
    rows = []
    point_keys = ["operator_family", "operator_point_id", "target_condition"]
    for keys, group in predictions.groupby(point_keys):
        group = group.copy()
        # Simulation failures count as failed predictions, not missing data.
        if "expected_region_accepted" not in group:
            group["expected_region_accepted"] = False
        group["expected_region_accepted"] = group["expected_region_accepted"].fillna(False).astype(bool)
        group["simulation_ok"] = group.get("simulation_ok", pd.Series(False, index=group.index)).fillna(False).astype(bool)

        per_current = {}
        current_balanced = []
        current_balanced_lineage = []
        for current, cg in group.groupby("target_current_na"):
            rates = {}
            lineage_rates = {}
            for phenotype in ["DH", "VH"]:
                pg = cg.loc[cg["expected_phenotype"].astype(str).str.upper().eq(phenotype)].copy()
                # Primary: each source is one unit at this current.
                if len(pg):
                    source_rates = pg.groupby("source_configuration_id")["expected_region_accepted"].mean() if "source_configuration_id" in pg else pg["expected_region_accepted"]
                    rates[phenotype] = float(source_rates.mean()) if len(source_rates) else 0.0
                    if "parent_configuration_id" in pg:
                        parent_rates = pg.groupby("parent_configuration_id")["expected_region_accepted"].mean()
                        lineage_rates[phenotype] = float(parent_rates.mean()) if len(parent_rates) else 0.0
                    else:
                        lineage_rates[phenotype] = rates[phenotype]
                else:
                    rates[phenotype] = 0.0
                    lineage_rates[phenotype] = 0.0
                per_current[f"c{int(current)}_{phenotype}_pass_fraction"] = rates[phenotype]
                per_current[f"c{int(current)}_{phenotype}_lineage_weighted_pass_fraction"] = lineage_rates[phenotype]
            balanced = min(rates.values())
            balanced_lineage = min(lineage_rates.values())
            per_current[f"c{int(current)}_balanced_pass_fraction"] = balanced
            per_current[f"c{int(current)}_lineage_weighted_balanced_pass_fraction"] = balanced_lineage
            current_balanced.append(balanced)
            current_balanced_lineage.append(balanced_lineage)

        phenotype_rates = {}
        lineage_phenotype_rates = {}
        for phenotype in ["DH", "VH"]:
            pg = group.loc[group.expected_phenotype.astype(str).str.upper().eq(phenotype)].copy()
            if len(pg):
                if "source_configuration_id" in pg:
                    source_rates = pg.groupby("source_configuration_id")["expected_region_accepted"].mean()
                    phenotype_rates[phenotype] = float(source_rates.mean()) if len(source_rates) else 0.0
                else:
                    phenotype_rates[phenotype] = float(pg.expected_region_accepted.mean())
                if "parent_configuration_id" in pg:
                    lineage_phenotype_rates[phenotype] = float(pg.groupby("parent_configuration_id")["expected_region_accepted"].mean().mean())
                else:
                    lineage_phenotype_rates[phenotype] = phenotype_rates[phenotype]
            else:
                phenotype_rates[phenotype] = 0.0
                lineage_phenotype_rates[phenotype] = 0.0

        dh_rate, vh_rate = phenotype_rates["DH"], phenotype_rates["VH"]
        ldh, lvh = lineage_phenotype_rates["DH"], lineage_phenotype_rates["VH"]
        first = group.iloc[0]
        margin = pd.to_numeric(group.get("regional_closeness_margin"), errors="coerce")
        rows.append({
            "operator_family": keys[0], "operator_point_id": keys[1], "target_condition": keys[2],
            "n_predictions": len(group),
            "n_sources": int(group["source_configuration_id"].nunique()) if "source_configuration_id" in group else int(len(group)),
            "n_parent_lineages": int(group["parent_configuration_id"].nunique()) if "parent_configuration_id" in group else 0,
            "primary_weighting": "source_equal",
            "simulation_success_fraction": float(group.simulation_ok.mean()),
            "DH_expected_pass_fraction": dh_rate,
            "VH_expected_pass_fraction": vh_rate,
            "overall_expected_pass_fraction": float(np.mean([dh_rate, vh_rate])),
            "balanced_expected_pass_fraction": min(dh_rate, vh_rate),
            "lineage_weighted_DH_expected_pass_fraction": ldh,
            "lineage_weighted_VH_expected_pass_fraction": lvh,
            "lineage_weighted_balanced_expected_pass_fraction": min(ldh, lvh),
            "current_coverage_count": int(sum(x > 0 for x in current_balanced)),
            "current_balanced_q25": float(np.quantile(current_balanced, 0.25)) if current_balanced else 0.0,
            "current_balanced_mean": float(np.mean(current_balanced)) if current_balanced else 0.0,
            "current_balanced_min": float(np.min(current_balanced)) if current_balanced else 0.0,
            "lineage_weighted_current_balanced_mean": float(np.mean(current_balanced_lineage)) if current_balanced_lineage else 0.0,
            "expected_margin_q20": float(margin.quantile(0.20)) if margin.notna().any() else np.nan,
            "expected_margin_mean": float(margin.mean()) if margin.notna().any() else np.nan,
            "expected_region_specific_fraction": float(group.expected_region_specific.fillna(False).mean()),
            "wrong_region_only_fraction": float(group.wrong_region_only.fillna(False).mean()),
            "joint_fraction": float(group.joint_accepted.fillna(False).mean()),
            "median_expected_region_normalized_distance": float(pd.to_numeric(group.expected_region_normalized_distance, errors="coerce").median()),
            "median_regional_closeness_margin": float(margin.median()),
            "median_post_operator_direction_fraction": float(pd.to_numeric(group.post_operator_direction_fraction, errors="coerce").median()),
            **{c: first.get(c, np.nan) for c in ["Pkgap_factor", "alpha_s_factor", "rho_alpha_factor", "gate_midpoint_shift_mM", "gate_slope_factor", "gki_factor", "operator_point_type"]},
            **per_current,
        })
    return pd.DataFrame(rows)

def rank_operator_scores(scores: pd.DataFrame) -> pd.DataFrame:
    return scores.sort_values(
        [
            "current_coverage_count", "current_balanced_q25", "current_balanced_mean",
            "expected_margin_q20", "expected_margin_mean",
            "balanced_expected_pass_fraction", "expected_region_specific_fraction",
            "wrong_region_only_fraction", "median_expected_region_normalized_distance",
            "median_post_operator_direction_fraction",
        ],
        ascending=[False, False, False, False, False, False, False, True, True, False],
        kind="stable",
    )

def _normalized_operator_coordinate(family: OperatorFamily, cfg: Stage33Config, coordinate: str, value: float) -> float:
    lo, hi = _bounds(cfg, coordinate)
    if coordinate == "gate_midpoint_shift_mM":
        return float((value - lo) / max(hi - lo, 1e-12))
    lo = max(float(lo), 1e-12); hi = max(float(hi), lo * (1.0 + 1e-12))
    value = max(float(value), 1e-12)
    return float((np.log(value) - np.log(lo)) / max(np.log(hi) - np.log(lo), 1e-12))


def operator_point_distance(cfg: Stage33Config, family: OperatorFamily, a: pd.Series | dict, b: pd.Series | dict) -> float:
    if not family.active:
        return 0.0
    aa = dict(a); bb = dict(b)
    diffs = []
    defaults = {"Pkgap_factor":1.0,"alpha_s_factor":1.0,"rho_alpha_factor":1.0,"gate_midpoint_shift_mM":0.0,"gate_slope_factor":1.0,"gki_factor":1.0}
    for coordinate in family.active:
        av = float(aa.get(coordinate, defaults[coordinate])); bv = float(bb.get(coordinate, defaults[coordinate]))
        diffs.append((_normalized_operator_coordinate(family, cfg, coordinate, av) - _normalized_operator_coordinate(family, cfg, coordinate, bv)) ** 2)
    return float(np.sqrt(np.mean(diffs)))


def operator_point_boundary_distance(cfg: Stage33Config, family: OperatorFamily, point: pd.Series | dict) -> float:
    """Minimum normalized distance of an active coordinate from either global bound."""
    if not family.active:
        return 1.0
    p = dict(point)
    defaults = {"Pkgap_factor":1.0,"alpha_s_factor":1.0,"rho_alpha_factor":1.0,"gate_midpoint_shift_mM":0.0,"gate_slope_factor":1.0,"gki_factor":1.0}
    values = []
    for coordinate in family.active:
        z = _normalized_operator_coordinate(family, cfg, coordinate, float(p.get(coordinate, defaults[coordinate])))
        values.append(min(z, 1.0-z))
    return float(min(values)) if values else 1.0


def _select_diverse_seed(
    cfg: Stage33Config, family: OperatorFamily, ordered: pd.DataFrame, chosen: list[pd.Series]
) -> tuple[pd.Series, float, bool]:
    if ordered.empty:
        raise RuntimeError(f"No operator points available for refinement seed in {family.name}")
    pool = ordered.head(max(cfg.operator_refinement_seed_candidate_pool, cfg.operator_refinement_seeds_per_family)).copy()
    if not chosen:
        return pool.iloc[0], np.nan, False
    used = {str(x["operator_point_id"]) for x in chosen}
    candidates = []
    for _, row in pool.iterrows():
        if str(row["operator_point_id"]) in used:
            continue
        d = min(operator_point_distance(cfg, family, row, prev) for prev in chosen)
        candidates.append((float(d), row))
        if d >= cfg.operator_refinement_seed_min_distance:
            return row, float(d), False
    if candidates:
        # If the family genuinely has only one narrow high-performing region, keep the
        # most separated unused point and explicitly record the diversity shortfall.
        d, row = max(candidates, key=lambda x: x[0])
        return row, float(d), True
    # Degenerate fallback: all candidate roles selected the same point. Retain it only
    # as an explicitly flagged shortfall rather than silently claiming four basins.
    return pool.iloc[0], 0.0, True


def postprocess_screen(cfg: Stage33Config, profile: str = "pilot", panel: str = "discovery") -> dict:
    paths = cfg.ensure_dirs()
    predictions = pd.read_csv(paths["tables"] / f"stage33_operator_predictions_{profile}_{panel}.csv.gz", low_memory=False)
    scores = score_operator_points(predictions)
    ranked = rank_operator_scores(scores)
    atomic_to_csv(scores, paths["tables"] / f"stage33_operator_scores_{profile}_{panel}.csv")
    best_family = ranked.groupby("operator_family", group_keys=False).head(1)
    atomic_to_csv(best_family, paths["tables"] / f"stage33_best_operator_per_family_{profile}_{panel}.csv")
    preferred = ranked.groupby("target_condition", group_keys=False).head(1)
    atomic_to_csv(preferred, paths["tables"] / f"stage33_preferred_operator_{profile}_{panel}.csv")
    # Four role-specific seeds per family, with a declared minimum distance in
    # normalized active operator coordinates. A real single-basin family is allowed
    # to show a diversity shortfall, but duplicate roles are no longer silently used.
    seed_rows = []
    family_lookup = {f.name: f for f in FAMILIES}
    coordinate_cols = ["Pkgap_factor", "alpha_s_factor", "rho_alpha_factor", "gate_midpoint_shift_mM", "gate_slope_factor", "gki_factor"]
    for family_name, group in scores.groupby("operator_family"):
        family = family_lookup[family_name]
        ranked_default = rank_operator_scores(group)
        role_orders: dict[str, pd.DataFrame] = {
            "best_current_balanced": ranked_default,
            "best_worst_current": group.sort_values(["current_balanced_min", "current_balanced_mean"], ascending=False),
            "best_regional_specificity": group.sort_values(["expected_region_specific_fraction", "wrong_region_only_fraction", "current_balanced_mean"], ascending=[False, True, False]),
        }
        anchor = group.copy()
        active = [c for c in coordinate_cols if c in anchor and anchor[c].notna().any()]
        if active:
            distance = np.zeros(len(anchor))
            identity = {"Pkgap_factor": 1.0, "alpha_s_factor": 1.0, "rho_alpha_factor": 1.0, "gate_midpoint_shift_mM": 0.0, "gate_slope_factor": 1.0, "gki_factor": 1.0}
            for c in active:
                vals = pd.to_numeric(anchor[c], errors="coerce").fillna(identity[c]).to_numpy()
                if c == "gate_midpoint_shift_mM":
                    lo, hi = _bounds(cfg, c); distance += ((vals - identity[c]) / max(hi-lo, 1e-12)) ** 2
                else:
                    distance += np.log(np.maximum(vals, 1e-12) / identity[c]) ** 2
            anchor["anchor_distance"] = np.sqrt(distance)
            role_orders["best_anchor_proximal"] = anchor.sort_values(["balanced_expected_pass_fraction", "anchor_distance"], ascending=[False, True])
        else:
            role_orders["best_anchor_proximal"] = ranked_default

        chosen: list[pd.Series] = []
        for role in ["best_current_balanced", "best_worst_current", "best_regional_specificity", "best_anchor_proximal"]:
            row, min_dist, shortfall = _select_diverse_seed(cfg, family, role_orders[role], chosen)
            chosen.append(row)
            record = row.to_dict()
            record["refinement_seed_role"] = role
            record["seed_min_distance_to_previous"] = min_dist
            record["seed_diversity_shortfall"] = bool(shortfall)
            record["seed_duplicate_of_previous"] = bool(sum(str(x["operator_point_id"]) == str(row["operator_point_id"]) for x in chosen[:-1]) > 0)
            seed_rows.append(record)
    seeds = pd.DataFrame(seed_rows)
    atomic_to_csv(seeds, paths["tables"] / f"stage33_operator_refinement_seeds_{profile}_{panel}.csv")
    summary = {
        "stage": "operator_screen_postprocess",
        "profile": profile,
        "panel": panel,
        "n_scores": int(len(scores)),
        "n_families": int(scores.operator_family.nunique()),
        "n_refinement_seeds": int(len(seeds)),
        "n_seed_diversity_shortfalls": int(seeds.get("seed_diversity_shortfall", pd.Series(False, index=seeds.index)).fillna(False).sum()) if len(seeds) else 0,
        "n_preferred_targets": int(len(preferred)),
    }
    atomic_write_json(summary, cfg.out / f"stage33_operator_postprocess_summary_{profile}_{panel}.json")
    return summary
