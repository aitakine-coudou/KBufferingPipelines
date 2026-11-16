from __future__ import annotations

from pathlib import Path
import hashlib
import json
import numpy as np
import pandas as pd
from sklearn.preprocessing import RobustScaler

from .config import Stage33Config
from .io import atomic_to_csv, atomic_write_json, read_csv
from .runtime import effective_coordinates, set_stimulation
from .stimulation import assemble_candidate_pool
from .structural import structural_one


def run_profile_structural(cfg: Stage33Config, profile: str = "pilot", limit_sources: int | None = None) -> dict:
    paths = cfg.ensure_dirs()
    qualification = read_csv(paths["tables"] / f"stage33_source_multicurrent_qualification_{profile}.csv")
    selected = qualification.loc[
        qualification["coverage_tier"].eq("CORE_6_OF_6")
        & qualification["profile_gate_policy_pass"].fillna(False)
        & qualification["physical_pass_all_currents"].fillna(False)
    ].copy()
    if limit_sources:
        selected = selected.head(limit_sources)
    path_rows = read_csv(paths["tables"] / f"stage33_stimulation_regularized_path_{profile}.csv")
    pool = assemble_candidate_pool(cfg, profile).set_index("source_configuration_id", drop=False)
    detail_columns = [
        "source_configuration_id", "target_current_na", "profile_structural_robust",
        "profile_structural_error", "equilibrium_type", "equilibrium_stable",
    ]
    if selected.empty:
        detail = pd.DataFrame({c: pd.Series(dtype="object") for c in detail_columns})
        aggregate = pd.DataFrame({
            "source_configuration_id": pd.Series(dtype="object"),
            "profile_structural_pass_count": pd.Series(dtype="int64"),
            "profile_structural_all_six": pd.Series(dtype="bool"),
            "profile_structural_error_count": pd.Series(dtype="int64"),
            "profile_equilibrium_types": pd.Series(dtype="object"),
        })
        final = selected.merge(aggregate, on="source_configuration_id", how="left")
        atomic_to_csv(detail, paths["tables"] / f"stage33_profile_structural_by_current_{profile}.csv")
        atomic_to_csv(final, paths["tables"] / f"stage33_source_multicurrent_structural_qualification_{profile}.csv")
        summary = {
            "stage": "profile_structural", "profile": profile,
            "n_sources_tested": 0, "n_all_six_structural": 0, "n_errors": 0,
            "skipped": True, "reason": "no Core sources satisfied the pre-structural profile gates",
        }
        atomic_write_json(summary, cfg.out / f"stage33_profile_structural_summary_{profile}.json")
        return summary
    rows = []
    for _, q in selected.iterrows():
        sid = q["source_configuration_id"]
        if sid not in pool.index:
            rows.append({
                "source_configuration_id": sid, "target_current_na": np.nan,
                "profile_structural_robust": False,
                "profile_structural_error": "source parameters not found",
                "equilibrium_type": np.nan, "equilibrium_stable": np.nan,
            })
            continue
        source = pool.loc[sid].to_dict()
        source_paths = path_rows.loc[path_rows["source_configuration_id"].eq(sid)]
        if source_paths.empty:
            rows.append({
                "source_configuration_id": sid, "target_current_na": np.nan,
                "profile_structural_robust": False,
                "profile_structural_error": "no frozen regularized stimulation path found",
                "equilibrium_type": np.nan, "equilibrium_stable": np.nan,
            })
            continue
        for _, stim in source_paths.iterrows():
            current = int(stim["target_current_na"])
            params = set_stimulation(source, stim["Kbath_middle_mM"], stim["epsilon_effective_stim"])
            params["configuration_id"] = sid
            result = structural_one(cfg, params, current)
            flat = {
                "source_configuration_id": sid,
                "target_current_na": current,
                "profile_structural_robust": bool(result.get("structural_robust_all_five", False)),
                "profile_structural_error": result.get("structural_analysis_error", ""),
                "equilibrium_type": result.get("equilibrium_type", np.nan),
                "equilibrium_stable": result.get("equilibrium_stable", np.nan),
            }
            for k, v in result.items():
                if k not in flat:
                    flat[k] = v
            rows.append(flat)
    detail = pd.DataFrame(rows) if rows else pd.DataFrame({c: pd.Series(dtype="object") for c in detail_columns})
    atomic_to_csv(detail, paths["tables"] / f"stage33_profile_structural_by_current_{profile}.csv")
    aggregate_rows = []
    for sid, group in detail.groupby("source_configuration_id"):
        errors = group["profile_structural_error"].fillna("").astype(str).str.strip()
        valid_current_rows = group["target_current_na"].notna()
        robust_rows = group.loc[valid_current_rows, "profile_structural_robust"].fillna(False)
        aggregate_rows.append({
            "source_configuration_id": sid,
            "profile_structural_pass_count": int(robust_rows.sum()),
            "profile_structural_all_six": bool(valid_current_rows.sum() == 6 and robust_rows.all()),
            "profile_structural_error_count": int(errors.ne("").sum()),
            "profile_equilibrium_types": ",".join(sorted(set(group["equilibrium_type"].dropna().astype(str)))),
        })
    aggregate = pd.DataFrame(aggregate_rows)
    final = selected.merge(aggregate, on="source_configuration_id", how="left")
    for c, default in [
        ("profile_structural_pass_count", 0),
        ("profile_structural_all_six", False),
        ("profile_structural_error_count", 0),
        ("profile_equilibrium_types", ""),
    ]:
        if c not in final.columns:
            final[c] = default
    atomic_to_csv(final, paths["tables"] / f"stage33_source_multicurrent_structural_qualification_{profile}.csv")
    summary = {
        "stage": "profile_structural",
        "profile": profile,
        "n_sources_tested": int(len(final)),
        "n_all_six_structural": int(final["profile_structural_all_six"].fillna(False).sum()),
        "n_errors": int(final["profile_structural_error_count"].fillna(0).sum()),
        "skipped": False,
    }
    atomic_write_json(summary, cfg.out / f"stage33_profile_structural_summary_{profile}.json")
    return summary


def _maximin_with_parent_cap(frame: pd.DataFrame, n: int, parent_cap: int, min_distance: float) -> pd.DataFrame:
    if frame.empty:
        return frame.copy()
    eff = pd.DataFrame([effective_coordinates(r) for _, r in frame.iterrows()], index=frame.index)
    cols = [c for c in eff if eff[c].notna().all()]
    if not cols:
        return frame.head(n).copy()
    z = RobustScaler().fit_transform(eff[cols])
    # Begin with best path cost, then maximin while respecting lineage cap.
    if "regularized_path_total_cost" in frame:
        priority = pd.to_numeric(frame["regularized_path_total_cost"], errors="coerce").fillna(np.inf).to_numpy()
    else:
        priority = np.arange(len(frame), dtype=float)
    order = np.argsort(priority)
    chosen = []
    parent_counts = {}
    for candidate in order:
        parent = str(frame.iloc[candidate].get("parent_configuration_id", frame.iloc[candidate]["source_configuration_id"]))
        if parent_counts.get(parent, 0) < parent_cap:
            chosen.append(int(candidate)); parent_counts[parent] = parent_counts.get(parent, 0) + 1; break
    remaining = set(range(len(frame))) - set(chosen)
    while len(chosen) < n and remaining:
        ranked = sorted(
            remaining,
            key=lambda i: min(float(np.linalg.norm(z[i] - z[j])) for j in chosen),
            reverse=True,
        )
        added = False
        for i in ranked:
            parent = str(frame.iloc[i].get("parent_configuration_id", frame.iloc[i]["source_configuration_id"]))
            distance = min(float(np.linalg.norm(z[i] - z[j])) for j in chosen)
            if parent_counts.get(parent, 0) >= parent_cap or distance < min_distance:
                continue
            chosen.append(i); remaining.remove(i); parent_counts[parent] = parent_counts.get(parent, 0) + 1; added = True; break
        if not added:
            break
    return frame.iloc[chosen].copy()


def freeze_source_library(cfg: Stage33Config, profile: str = "full", allow_shortage: bool = False) -> dict:
    paths = cfg.ensure_dirs()
    qualification = read_csv(paths["tables"] / f"stage33_source_multicurrent_structural_qualification_{profile}.csv")
    pool = assemble_candidate_pool(cfg, profile)
    merged = pool.merge(qualification, on=[c for c in ["source_configuration_id", "intrinsic_parameter_hash", "parent_configuration_id", "source_origin", "expected_phenotype"] if c in pool and c in qualification], how="inner", suffixes=("", "__qual"))
    eligible = merged.loc[
        merged["coverage_tier"].eq("CORE_6_OF_6")
        & merged["profile_gate_policy_pass"].fillna(False)
        & merged["profile_mechanism_consistent"].fillna(False)
        & merged["profile_structural_all_six"].fillna(False)
    ].copy()
    selected_parts = []
    coverage = []
    for phenotype in ["DH", "VH"]:
        group = eligible.loc[eligible["expected_phenotype"].astype(str).str.upper().eq(phenotype)].drop_duplicates("intrinsic_parameter_hash").copy()
        chosen = _maximin_with_parent_cap(group, cfg.final_sources_per_phenotype, cfg.final_max_children_per_parent, cfg.final_min_effective_parameter_distance)
        selected_parts.append(chosen)
        coverage.append({"phenotype": phenotype, "n_eligible": len(group), "n_selected": len(chosen), "shortage": max(0, cfg.final_sources_per_phenotype - len(chosen))})
    selected = pd.concat(selected_parts, ignore_index=True) if selected_parts else pd.DataFrame()
    coverage_df = pd.DataFrame(coverage)
    atomic_to_csv(coverage_df, paths["tables"] / "stage33_final_source_library_coverage.csv")
    atomic_to_csv(selected, paths["tables"] / "stage33_unique_source_manifest.csv")
    shortages = int(coverage_df["shortage"].sum())
    if shortages and not allow_shortage:
        atomic_write_json({"stage": "freeze_sources", "status": "SHORTAGE", "coverage": coverage}, cfg.out / "stage33_source_freeze_summary.json")
        raise RuntimeError("Unable to freeze 30 unique Core sources per phenotype. See stage33_final_source_library_coverage.csv")
    if shortages and allow_shortage:
        # Diagnostic quick-check library: retain every selected source as discovery.
        final = selected.copy()
        final["analysis_panel"] = "discovery"
        atomic_to_csv(final, paths["tables"] / "stage33_frozen_source_manifest.csv")
        regularized = read_csv(paths["tables"] / f"stage33_stimulation_regularized_path_{profile}.csv")
        frozen_paths = regularized.loc[regularized["source_configuration_id"].isin(set(final["source_configuration_id"]))].copy()
        frozen_paths["analysis_panel"] = "discovery"
        atomic_to_csv(frozen_paths, paths["tables"] / "stage33_frozen_source_current_profiles.csv")
        split = final[["source_configuration_id", "parent_configuration_id", "expected_phenotype", "analysis_panel"]].copy()
        atomic_to_csv(split, paths["tables"] / "stage33_parent_lineage_split.csv")
        summary = {
            "stage": "freeze_sources", "status": "DIAGNOSTIC_SHORTAGE_ALLOWED",
            "n_unique_sources": int(final["source_configuration_id"].nunique()),
            "n_DH": int(final["expected_phenotype"].eq("DH").sum()),
            "n_VH": int(final["expected_phenotype"].eq("VH").sum()),
            "n_discovery": int(len(final)), "n_confirmation": 0,
            "n_source_current_rows": int(len(frozen_paths)), "lineage_overlap": 0,
            "total_shortage": shortages,
        }
        atomic_write_json(summary, cfg.out / "stage33_source_freeze_summary.json")
        return summary

    # Deterministic lineage-stratified discovery/confirmation split.
    split_rows = []
    for phenotype, group in selected.groupby("expected_phenotype"):
        group = group.sort_values(["parent_configuration_id", "source_origin", "source_configuration_id"])
        parent_ids = list(dict.fromkeys(group["parent_configuration_id"].astype(str)))
        # Greedy: confirmation lineages are selected from the end so no lineage overlaps.
        confirmation_parents = set()
        count = 0
        for parent in reversed(parent_ids):
            n_parent = int(group["parent_configuration_id"].astype(str).eq(parent).sum())
            if count < cfg.confirmation_sources_per_phenotype:
                confirmation_parents.add(parent); count += n_parent
        for _, row in group.iterrows():
            panel = "confirmation" if str(row["parent_configuration_id"]) in confirmation_parents else "discovery"
            split_rows.append({"source_configuration_id": row["source_configuration_id"], "parent_configuration_id": row["parent_configuration_id"], "expected_phenotype": phenotype, "analysis_panel": panel})
    split = pd.DataFrame(split_rows)
    final = selected.merge(split, on=["source_configuration_id", "parent_configuration_id", "expected_phenotype"], how="left")
    # Enforce exact 20/10 after lineage split, selecting maximin within each panel if needed.
    adjusted = []
    for phenotype in ["DH", "VH"]:
        ph = final.loc[final["expected_phenotype"].eq(phenotype)]
        conf = ph.loc[ph["analysis_panel"].eq("confirmation")].head(cfg.confirmation_sources_per_phenotype)
        disc = ph.loc[~ph["parent_configuration_id"].isin(set(conf["parent_configuration_id"]))]
        disc = disc.head(cfg.discovery_sources_per_phenotype)
        adjusted.extend([disc, conf])
    final = pd.concat(adjusted, ignore_index=True)
    if final.groupby(["expected_phenotype", "analysis_panel"]).size().to_dict() != {("DH", "confirmation"): cfg.confirmation_sources_per_phenotype, ("DH", "discovery"): cfg.discovery_sources_per_phenotype, ("VH", "confirmation"): cfg.confirmation_sources_per_phenotype, ("VH", "discovery"): cfg.discovery_sources_per_phenotype}:
        raise RuntimeError("Lineage-separated 20/10 split could not be constructed")
    atomic_to_csv(final, paths["tables"] / "stage33_frozen_source_manifest.csv")
    atomic_to_csv(split, paths["tables"] / "stage33_parent_lineage_split.csv")
    regularized = read_csv(paths["tables"] / f"stage33_stimulation_regularized_path_{profile}.csv")
    frozen_paths = regularized.loc[regularized["source_configuration_id"].isin(set(final["source_configuration_id"]))].copy()
    frozen_paths = frozen_paths.merge(final[["source_configuration_id", "analysis_panel"]], on="source_configuration_id", how="left")
    atomic_to_csv(frozen_paths, paths["tables"] / "stage33_frozen_source_current_profiles.csv")
    summary = {
        "stage": "freeze_sources",
        "n_unique_sources": int(final["source_configuration_id"].nunique()),
        "n_DH": int(final["expected_phenotype"].eq("DH").sum()),
        "n_VH": int(final["expected_phenotype"].eq("VH").sum()),
        "n_discovery": int(final["analysis_panel"].eq("discovery").sum()),
        "n_confirmation": int(final["analysis_panel"].eq("confirmation").sum()),
        "n_source_current_rows": int(len(frozen_paths)),
        "lineage_overlap": int(len(set(final.loc[final.analysis_panel.eq("discovery"), "parent_configuration_id"]) & set(final.loc[final.analysis_panel.eq("confirmation"), "parent_configuration_id"]))),
    }
    atomic_write_json(summary, cfg.out / "stage33_source_freeze_summary.json")
    return summary


def select_origin_current_seed_library(cfg: Stage33Config, profile: str = "full", allow_shortage: bool = False) -> dict:
    paths = cfg.ensure_dirs()
    dh_path = paths["tables"] / f"stage33_DH_structurally_robust_candidates_{profile}.csv"
    dh = read_csv(dh_path)
    parts = []
    coverage = []
    for current in cfg.currents_na:
        group = dh.loc[pd.to_numeric(dh["origin_current_na"], errors="coerce").eq(int(current))].drop_duplicates("configuration_id").copy()
        group["source_configuration_id"] = group["configuration_id"]
        group["expected_phenotype"] = "DH"
        chosen = _maximin_with_parent_cap(
            group,
            cfg.dh_target_seeds_per_origin_current,
            cfg.dh_max_children_per_parent,
            cfg.dh_min_effective_parameter_distance,
        )
        parts.append(chosen)
        coverage.append({"origin_current_na": int(current), "n_eligible": len(group), "n_selected": len(chosen), "shortage": max(0, cfg.dh_target_seeds_per_origin_current - len(chosen))})
    seeds = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame()
    coverage_df = pd.DataFrame(coverage)
    atomic_to_csv(seeds, paths["tables"] / f"stage33_DH_origin_current_seed_library_{profile}.csv")
    atomic_to_csv(coverage_df, paths["tables"] / f"stage33_DH_origin_current_seed_coverage_{profile}.csv")
    shortage = int(coverage_df.shortage.sum())
    if shortage and not allow_shortage:
        raise RuntimeError("DH origin-current seed target not reached. See seed coverage table.")
    summary = {"stage": "origin_current_seed_selection", "profile": profile, "n_unique_seeds": int(seeds.configuration_id.nunique()) if len(seeds) else 0, "n_origin_strata": int((coverage_df.n_selected > 0).sum()), "total_shortage": shortage}
    atomic_write_json(summary, cfg.out / f"stage33_origin_seed_selection_summary_{profile}.json")
    return summary
