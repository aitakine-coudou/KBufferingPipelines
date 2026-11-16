from __future__ import annotations

from pathlib import Path
import json
import numpy as np
import pandas as pd

from .config import Stage33Config
from .io import atomic_to_csv, atomic_write_json, find_file, read_csv
from .loaders import load_stage2_registry
from .runtime import registry_entry


def _upayload(entry: dict) -> dict:
    center = entry.get("center", entry.get("target"))
    cov = entry.get("cov", entry.get("covariance"))
    threshold = entry.get("acceptance_threshold_primary", entry.get("threshold", entry.get("acceptance_threshold_chi")))
    return {
        "target": np.asarray(center, dtype=float),
        "cov": np.asarray(cov, dtype=float),
        "threshold": float(threshold),
        "pairwise_threshold": float(entry.get("pairwise_threshold", entry.get("pairwise_equivalence_threshold", threshold))),
        "source": entry.get("source", "stage2_complete_data"),
    }


def _resolved_stage2_config(cfg: Stage33Config) -> dict:
    p = find_file(cfg.stage2, ["resolved_config.json", "resolved_stage2_config.json"], required=False)
    return json.loads(p.read_text()) if p else {}


def structural_one(cfg: Stage33Config, row: dict, current_na: int) -> dict:
    try:
        from astrodeg.pipeline import structural_worker
    except Exception as exc:
        return {
            "configuration_id": row.get("configuration_id"),
            "current_na": int(current_na),
            "structural_analysis_error": f"ImportError: {exc}",
            "structural_robust_all_five": False,
        }
    registry = load_stage2_registry(cfg)
    rcfg = _resolved_stage2_config(cfg)
    payload = (
        dict(row),
        _upayload(registry_entry(registry, "CONTROL", int(current_na), "POOLED")),
        float(rcfg.get("simulation_dt_ms", cfg.simulation_dt_ms)),
        rcfg.get("lambda_s_timescales_s", [1.0, 10.0, 100.0]),
        rcfg.get("residual_r0_values", [0.0, 1e-6]),
        rcfg.get("v0_q_values_mM", [0.0, 1e-3]),
        rcfg.get("alternative_recruitment", True),
        float(rcfg.get("sustained_bath_duration_s", 300.0)),
        float(rcfg.get("sustained_dt_ms", 50.0)),
    )
    try:
        result = structural_worker(payload)
        if isinstance(result, pd.Series):
            result = result.to_dict()
        result = dict(result)
        result.setdefault("configuration_id", row.get("configuration_id"))
        result.setdefault("current_na", int(current_na))
        error = str(result.get("error", result.get("structural_analysis_error", "")) or "").strip()
        flags = [
            "structural_robust_all_five",
            "structural_robust_all_five_all_scopes",
            "structural_robust",
        ]
        robust = next((bool(result[f]) for f in flags if f in result), not bool(error))
        result["structural_analysis_error"] = error
        result["structural_robust_all_five"] = bool(robust and not error)
        return result
    except Exception as exc:
        return {
            "configuration_id": row.get("configuration_id"),
            "current_na": int(current_na),
            "structural_analysis_error": f"{type(exc).__name__}: {exc}",
            "structural_robust_all_five": False,
        }


def run_enrichment_structural(cfg: Stage33Config, profile: str = "pilot", limit: int | None = None) -> dict:
    paths = cfg.ensure_dirs()
    shortlist_path = paths["tables"] / f"stage33_DH_structural_shortlist_{profile}.csv"
    shortlist = read_csv(shortlist_path)
    if limit:
        shortlist = shortlist.head(limit)
    rows = []
    for _, source in shortlist.iterrows():
        rows.append(structural_one(cfg, source.to_dict(), int(source["origin_current_na"])))
    frame = pd.DataFrame(rows)
    merged = shortlist.merge(frame, on=["configuration_id"], how="left", suffixes=("", "__struct"))
    atomic_to_csv(merged, paths["tables"] / f"stage33_DH_structural_validation_{profile}.csv")
    robust = merged.loc[merged["structural_robust_all_five"].fillna(False)].copy()
    atomic_to_csv(robust, paths["tables"] / f"stage33_DH_structurally_robust_candidates_{profile}.csv")
    summary = {
        "stage": "DH_enrichment_structural",
        "profile": profile,
        "n_candidates": int(len(merged)),
        "n_robust": int(len(robust)),
        "n_errors": int(merged["structural_analysis_error"].fillna("").astype(str).str.strip().ne("").sum()),
    }
    atomic_write_json(summary, cfg.out / f"stage33_DH_structural_summary_{profile}.json")
    return summary


def run_vh_enrichment_structural(cfg: Stage33Config, profile: str = "pilot", limit: int | None = None) -> dict:
    paths = cfg.ensure_dirs()
    shortlist_path = paths["tables"] / f"stage33_VH_structural_shortlist_{profile}.csv"
    if not shortlist_path.exists():
        summary = {"stage": "VH_enrichment_structural", "profile": profile, "n_candidates": 0, "n_robust": 0, "n_errors": 0, "skipped": True}
        atomic_write_json(summary, cfg.out / f"stage33_VH_structural_summary_{profile}.json")
        return summary
    shortlist = read_csv(shortlist_path)
    if limit: shortlist = shortlist.head(limit)
    rows = [structural_one(cfg, row.to_dict(), 50) for _, row in shortlist.iterrows()]
    frame = pd.DataFrame(rows)
    merged = shortlist.merge(frame, on="configuration_id", how="left", suffixes=("", "__struct"))
    atomic_to_csv(merged, paths["tables"] / f"stage33_VH_structural_validation_{profile}.csv")
    robust = merged.loc[merged.structural_robust_all_five.fillna(False)].copy()
    atomic_to_csv(robust, paths["tables"] / f"stage33_VH_structurally_robust_candidates_{profile}.csv")
    summary = {"stage": "VH_enrichment_structural", "profile": profile, "n_candidates": len(merged), "n_robust": len(robust), "n_errors": int(merged.structural_analysis_error.fillna("").astype(str).str.strip().ne("").sum()), "skipped": False}
    atomic_write_json(summary, cfg.out / f"stage33_VH_structural_summary_{profile}.json")
    return summary
