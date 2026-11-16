from __future__ import annotations

from pathlib import Path
import hashlib
import json
import math

import numpy as np
import pandas as pd

from .config import Stage33Config
from .constants import CALIBRATED_KBATH_MIDDLE_MM, CURRENTS_NA
from .io import atomic_to_csv, atomic_write_json, find_file, intrinsic_hash, read_csv
from .loaders import load_epsilon_grids, load_stage2_registry, load_stage31_sources
from .phenotypes import coverage_tier, profile_gate_summary
from .runtime import effective_coordinates, registry_entry, score_metrics, set_stimulation, simulate_metrics
from stage3.coordinates import gate_family
from .phenotypes import current_mechanism
from .provenance import design_signature

INTRINSIC_HASH_COLUMNS = [
    # Fixed source coordinates. Deliberately excludes current, Kbath and eps_middle/current-specific
    # stimulation coordinates, but includes baseline exchange and gate-family identity.
    "gki", "g_k_a", "pk", "d", "gs", "gt", "zth", "zs", "gl_a", "Va_s", "Va_l",
    "ca", "w_a", "wo", "wo_middle", "eps", "switching_function", "K_d", "hill_coefficient",
]


def assemble_candidate_pool(cfg: Stage33Config, profile: str = "full") -> pd.DataFrame:
    tables = cfg.out / "tables"
    dh_path = tables / f"stage33_DH_origin_current_seed_library_{profile}.csv"
    if not dh_path.exists():
        dh_path = tables / f"stage33_DH_structurally_robust_candidates_{profile}.csv"
    if not dh_path.exists() and profile == "pilot":
        dh_path = tables / "stage33_DH_structurally_robust_candidates_pilot.csv"
    dh = read_csv(dh_path)
    dh["expected_phenotype"] = "DH"
    stage31 = load_stage31_sources(cfg)
    vh = stage31.loc[stage31["expected_phenotype"].str.contains("VH")].copy()
    vh["expected_phenotype"] = "VH"
    common = pd.concat([dh, vh], ignore_index=True, sort=False)
    if "source_configuration_id" in common and "configuration_id" not in common:
        common["configuration_id"] = common["source_configuration_id"]
    common["source_configuration_id"] = common["configuration_id"].astype(str)
    common["parent_configuration_id"] = common.get("parent_configuration_id", common["source_configuration_id"]).fillna(common["source_configuration_id"])
    common["source_origin"] = common.get("source_origin", "unknown").fillna("unknown")
    # Defragment after schema alignment; large upstream source tables can otherwise
    # accumulate hundreds of blocks before the hash column is appended.
    common = common.copy()
    # Intrinsic hashes intentionally exclude forcing coordinates/current provenance.
    rows = []
    for _, row in common.iterrows():
        available = [c for c in INTRINSIC_HASH_COLUMNS if c in row.index]
        if not available:
            eff = effective_coordinates(row)
            tokens = [f"{k}={eff[k]:.12g}" for k in sorted(eff)]
            tokens.append(f"gate_family={gate_family(row)}")
            if "eps" in row.index:
                tokens.append(f"eps={float(row.get('eps', np.nan)):.12g}")
            h = hashlib.sha256("|".join(tokens).encode()).hexdigest()
        else:
            h = intrinsic_hash(row, available)
        rows.append(h)
    common["intrinsic_parameter_hash"] = rows
    common = common.sort_values(["expected_phenotype", "objective"] if "objective" in common else ["expected_phenotype"])
    common = common.drop_duplicates("intrinsic_parameter_hash")
    return common


def stimulation_grid(cfg: Stage33Config) -> pd.DataFrame:
    eps = load_epsilon_grids(cfg)
    rows = []
    for current in cfg.currents_na:
        center = CALIBRATED_KBATH_MIDDLE_MM[int(current)]
        kbath = np.linspace(center - cfg.stimulation_kbath_half_width_mM, center + cfg.stimulation_kbath_half_width_mM, cfg.stimulation_kbath_n)
        e = eps.loc[pd.to_numeric(eps["current_na"], errors="coerce").eq(int(current)), "epsilon_effective_stim"]
        e = np.sort(pd.to_numeric(e, errors="coerce").dropna().unique())
        if len(e) == 0:
            e = np.geomspace(1e-4, 1e-2, cfg.stimulation_epsilon_n)
        if len(e) > cfg.stimulation_epsilon_n:
            idx = np.linspace(0, len(e) - 1, cfg.stimulation_epsilon_n).round().astype(int)
            e = e[idx]
        for i, k in enumerate(kbath):
            for j, value in enumerate(e):
                rows.append({
                    "target_current_na": int(current),
                    "stimulation_point_id": f"{current}:K{i}:E{j}",
                    "Kbath_middle_mM": float(k),
                    "epsilon_effective_stim": float(value),
                    "nominal_Kbath_middle_mM": float(center),
                    "nominal_epsilon_effective_stim": float(np.median(e)),
                })
    return pd.DataFrame(rows)


def nominal_stimulation_map(cfg: Stage33Config) -> dict[int, dict]:
    """Return one common nominal stimulation vector for every current."""
    grid = stimulation_grid(cfg)
    out: dict[int, dict] = {}
    for current, group in grid.groupby("target_current_na"):
        group = group.copy()
        kscale = max(float(cfg.stimulation_kbath_half_width_mM), 1e-12)
        group["_nominal_cost"] = (
            ((pd.to_numeric(group["Kbath_middle_mM"], errors="coerce") - pd.to_numeric(group["nominal_Kbath_middle_mM"], errors="coerce")) / kscale) ** 2
            + np.log(
                np.maximum(pd.to_numeric(group["epsilon_effective_stim"], errors="coerce"), 1e-15)
                / np.maximum(pd.to_numeric(group["nominal_epsilon_effective_stim"], errors="coerce"), 1e-15)
            ) ** 2
        )
        row = group.sort_values("_nominal_cost").iloc[0]
        out[int(current)] = {
            "target_current_na": int(current),
            "stimulation_point_id": str(row["stimulation_point_id"]),
            "Kbath_middle_mM": float(row["Kbath_middle_mM"]),
            "epsilon_effective_stim": float(row["epsilon_effective_stim"]),
            "nominal_Kbath_middle_mM": float(row["nominal_Kbath_middle_mM"]),
            "nominal_epsilon_effective_stim": float(row["nominal_epsilon_effective_stim"]),
        }
    return out


def nominal_stimulation_point(cfg: Stage33Config, current_na: int) -> dict:
    """Return the common current-specific nominal stimulation point."""
    out = nominal_stimulation_map(cfg)
    if int(current_na) not in out:
        raise KeyError(f"No stimulation grid for current {current_na}")
    return out[int(current_na)]


def run_stimulation_scan(cfg: Stage33Config, profile: str = "pilot", limit_sources: int | None = None, resume: bool = False) -> dict:
    paths = cfg.ensure_dirs()
    sources = assemble_candidate_pool(cfg, profile)
    if limit_sources:
        sources = sources.head(limit_sources)
    grid = stimulation_grid(cfg)
    atomic_to_csv(sources, paths["tables"] / f"stage33_multicurrent_candidate_sources_{profile}.csv")
    atomic_to_csv(grid, paths["tables"] / "stage33_stimulation_grid.csv")
    registry = load_stage2_registry(cfg)
    source_manifest_path = paths["tables"] / f"stage33_multicurrent_candidate_sources_{profile}.csv"
    grid_path = paths["tables"] / "stage33_stimulation_grid.csv"
    signature = design_signature(cfg, [source_manifest_path, grid_path])
    checkpoint_dir = paths["checkpoints"] / f"stimulation_{profile}_{signature[:16]}"
    checkpoint_dir.mkdir(parents=True, exist_ok=True)
    all_rows = []
    for _, source in sources.iterrows():
        sid = str(source["source_configuration_id"])
        safe = hashlib.sha256(sid.encode()).hexdigest()[:20]
        checkpoint = checkpoint_dir / f"source_{safe}.csv.gz"
        if resume and checkpoint.exists():
            all_rows.append(pd.read_csv(checkpoint, low_memory=False))
            continue
        rows = []
        for _, point in grid.iterrows():
            current = int(point["target_current_na"])
            params = set_stimulation(source, point["Kbath_middle_mM"], point["epsilon_effective_stim"])
            base = {
                "source_configuration_id": sid,
                "configuration_id": sid,
                "intrinsic_parameter_hash": source["intrinsic_parameter_hash"],
                "parent_configuration_id": source["parent_configuration_id"],
                "source_origin": source["source_origin"],
                "expected_phenotype": source["expected_phenotype"],
                "origin_current_na": source.get("origin_current_na", source.get("current_na", np.nan)),
                **point.to_dict(),
            }
            try:
                _, metrics = simulate_metrics(params, "CONTROL", current, cfg.stimulation_dt_ms)
                score = score_metrics(metrics, registry_entry(registry, "CONTROL", current, "POOLED"), cfg.feature_names)
                mechanism = current_mechanism(metrics)
                rows.append({**base, **metrics, **score, **mechanism, "simulation_ok": True, "error": ""})
            except Exception as exc:
                rows.append({**base, "accepted": False, "simulation_ok": False, "error": f"{type(exc).__name__}: {exc}"})
        frame = pd.DataFrame(rows)
        frame.to_csv(checkpoint, index=False, compression="gzip")
        all_rows.append(frame)
    combined = pd.concat(all_rows, ignore_index=True) if all_rows else pd.DataFrame()
    out_path = paths["tables"] / f"stage33_multicurrent_stimulation_predictions_{profile}.csv.gz"
    combined.to_csv(out_path, index=False, compression="gzip")
    summary = {
        "stage": "multicurrent_stimulation_scan",
        "profile": profile,
        "n_sources": int(sources["source_configuration_id"].nunique()),
        "n_rows": int(len(combined)),
        "n_failures": int((~combined["simulation_ok"].fillna(False)).sum()) if len(combined) else 0,
        "design_signature": signature,
        "checkpoint_namespace": str(checkpoint_dir),
    }
    atomic_write_json(summary, cfg.out / f"stage33_stimulation_scan_summary_{profile}.json")
    return summary


def _node_cost(row: pd.Series, cfg: Stage33Config) -> float:
    accepted_penalty = 0.0 if bool(row.get("accepted", False)) else cfg.stimulation_failure_penalty
    distance = float(row.get("normalized_distance", 100.0)) if np.isfinite(row.get("normalized_distance", np.nan)) else 100.0
    kdev = (float(row["Kbath_middle_mM"]) - float(row["nominal_Kbath_middle_mM"])) / max(cfg.stimulation_kbath_half_width_mM, 1e-9)
    edev = math.log(max(float(row["epsilon_effective_stim"]), 1e-12) / max(float(row["nominal_epsilon_effective_stim"]), 1e-12))
    anchor = kdev * kdev + edev * edev
    return accepted_penalty + distance + cfg.stimulation_anchor_weight * anchor


def _transition_cost(a: pd.Series, b: pd.Series, cfg: Stage33Config) -> float:
    ka = (float(a["Kbath_middle_mM"]) - float(a["nominal_Kbath_middle_mM"])) / max(cfg.stimulation_kbath_half_width_mM, 1e-9)
    kb = (float(b["Kbath_middle_mM"]) - float(b["nominal_Kbath_middle_mM"])) / max(cfg.stimulation_kbath_half_width_mM, 1e-9)
    ea = math.log(max(float(a["epsilon_effective_stim"]), 1e-12) / max(float(a["nominal_epsilon_effective_stim"]), 1e-12))
    eb = math.log(max(float(b["epsilon_effective_stim"]), 1e-12) / max(float(b["nominal_epsilon_effective_stim"]), 1e-12))
    return cfg.stimulation_smoothness_weight * ((kb - ka) ** 2 + (eb - ea) ** 2)


def regularized_path(group: pd.DataFrame, cfg: Stage33Config) -> pd.DataFrame:
    currents = list(map(int, cfg.currents_na))
    levels = [group.loc[group["target_current_na"].eq(c)].reset_index(drop=False) for c in currents]
    if any(level.empty for level in levels):
        return pd.DataFrame()
    dp = [np.full(len(level), np.inf) for level in levels]
    back = [np.full(len(level), -1, dtype=int) for level in levels]
    dp[0] = np.asarray([_node_cost(r, cfg) for _, r in levels[0].iterrows()])
    for i in range(1, len(levels)):
        for j, (_, current_row) in enumerate(levels[i].iterrows()):
            costs = [dp[i - 1][k] + _transition_cost(prev_row, current_row, cfg) for k, (_, prev_row) in enumerate(levels[i - 1].iterrows())]
            k = int(np.argmin(costs))
            dp[i][j] = costs[k] + _node_cost(current_row, cfg)
            back[i][j] = k
    j = int(np.argmin(dp[-1]))
    chosen = [j]
    for i in range(len(levels) - 1, 0, -1):
        j = int(back[i][j])
        chosen.append(j)
    chosen.reverse()
    selected = pd.concat([levels[i].iloc[[chosen[i]]] for i in range(len(levels))], ignore_index=True)
    selected["regularized_path_total_cost"] = float(np.min(dp[-1]))
    return selected


def postprocess_stimulation_profiles(cfg: Stage33Config, profile: str = "pilot") -> dict:
    paths = cfg.ensure_dirs()
    predictions = pd.read_csv(paths["tables"] / f"stage33_multicurrent_stimulation_predictions_{profile}.csv.gz", low_memory=False)
    independent = predictions.sort_values(["source_configuration_id", "target_current_na", "accepted", "normalized_distance"], ascending=[True, True, False, True]).groupby(["source_configuration_id", "target_current_na"], as_index=False).head(1)
    atomic_to_csv(independent, paths["tables"] / f"stage33_stimulation_best_per_source_current_{profile}.csv")
    regularized_rows = []
    source_rows = []
    for sid, group in predictions.groupby("source_configuration_id"):
        selected = regularized_path(group, cfg)
        if selected.empty:
            continue
        regularized_rows.append(selected)
        phenotype = str(selected["expected_phenotype"].iloc[0]).upper()
        n_acc = int(selected["accepted"].fillna(False).sum())
        independent_n = int(independent.loc[independent["source_configuration_id"].eq(sid), "accepted"].fillna(False).sum())
        gate = profile_gate_summary(
            selected,
            phenotype,
            cfg.dh_challenge_currents_na,
            cfg.vh_low_currents_na,
            cfg.dh_gate_end_max_high_current,
            cfg.dh_activation_max_high_current,
            cfg.vh_gate_end_min_low_current,
            cfg.vh_activation_min_low_current,
            cfg.profile_mechanism_consistency_min,
        )
        profile_hash = hashlib.sha256(
            "|".join(
                f"{int(r.target_current_na)}:{r.Kbath_middle_mM:.10g}:{r.epsilon_effective_stim:.10g}"
                for _, r in selected.sort_values("target_current_na").iterrows()
            ).encode()
        ).hexdigest()
        source_rows.append({
            "source_configuration_id": sid,
            "intrinsic_parameter_hash": selected["intrinsic_parameter_hash"].iloc[0],
            "parent_configuration_id": selected["parent_configuration_id"].iloc[0],
            "source_origin": selected["source_origin"].iloc[0],
            "expected_phenotype": phenotype,
            "origin_current_na": selected["origin_current_na"].iloc[0],
            "independent_best_n_currents_accepted": independent_n,
            "regularized_path_n_currents_accepted": n_acc,
            "coverage_tier": coverage_tier(n_acc),
            "physical_pass_all_currents": bool(selected["physical_sanity_pass"].fillna(False).all()),
            "stimulation_profile_hash": profile_hash,
            "regularized_path_total_cost": selected["regularized_path_total_cost"].iloc[0],
            **gate,
        })
    regularized = pd.concat(regularized_rows, ignore_index=True) if regularized_rows else pd.DataFrame()
    qualification = pd.DataFrame(source_rows)
    atomic_to_csv(regularized, paths["tables"] / f"stage33_stimulation_regularized_path_{profile}.csv")
    atomic_to_csv(qualification, paths["tables"] / f"stage33_source_multicurrent_qualification_{profile}.csv")
    summary = {
        "stage": "stimulation_profile_postprocess",
        "profile": profile,
        "n_sources": int(len(qualification)),
        "n_core": int(qualification["coverage_tier"].eq("CORE_6_OF_6").sum()),
        "n_core_gate_policy_pass": int((qualification["coverage_tier"].eq("CORE_6_OF_6") & qualification["profile_gate_policy_pass"]).sum()),
        "n_DH_core_gate_pass": int((qualification["expected_phenotype"].eq("DH") & qualification["coverage_tier"].eq("CORE_6_OF_6") & qualification["profile_gate_policy_pass"]).sum()),
        "n_VH_core_gate_pass": int((qualification["expected_phenotype"].eq("VH") & qualification["coverage_tier"].eq("CORE_6_OF_6") & qualification["profile_gate_policy_pass"]).sum()),
    }
    atomic_write_json(summary, cfg.out / f"stage33_stimulation_profile_summary_{profile}.json")
    return summary

# Preserve original implementation and extend it with optional Stage-3.3 VH completion.
_assemble_candidate_pool_base = assemble_candidate_pool

def assemble_candidate_pool(cfg: Stage33Config, profile: str = "full") -> pd.DataFrame:  # type: ignore[override]
    base = _assemble_candidate_pool_base(cfg, profile)
    vh_path = cfg.out / "tables" / f"stage33_VH_structurally_robust_candidates_{profile}.csv"
    if vh_path.exists():
        vh = pd.read_csv(vh_path, low_memory=False)
        vh["expected_phenotype"] = "VH"
        if "source_configuration_id" not in vh:
            vh["source_configuration_id"] = vh["configuration_id"]
        if "source_origin" not in vh:
            vh["source_origin"] = "stage33_vh_low_current_synthesis"
        if "parent_configuration_id" not in vh:
            vh["parent_configuration_id"] = vh["source_configuration_id"]
        # Recompute intrinsic hash using the same logic by combining through the base function's fields.
        # Compute the intrinsic hash before aligning columns.
        hashes = []
        for _, row in vh.iterrows():
            available = [c for c in INTRINSIC_HASH_COLUMNS if c in row.index]
            if available:
                hashes.append(intrinsic_hash(row, available))
            else:
                eff = effective_coordinates(row)
                token = "|".join(f"{k}={eff[k]:.12g}" for k in sorted(eff))
                hashes.append(hashlib.sha256(token.encode()).hexdigest())
        vh["intrinsic_parameter_hash"] = hashes
        union = list(dict.fromkeys([*base.columns.tolist(), *vh.columns.tolist()]))
        base = base.reindex(columns=union).copy()
        vh = vh.reindex(columns=union).copy()
        base = pd.concat([base, vh], ignore_index=True, sort=False)
        base = base.drop_duplicates("source_configuration_id")
    return base
