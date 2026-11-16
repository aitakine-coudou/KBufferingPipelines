from __future__ import annotations

from pathlib import Path
import json
import numpy as np
import pandas as pd

from .config import Stage33Config
from .io import atomic_to_csv, atomic_write_json, find_file, read_csv
from .loaders import load_stage2_registry
from .runtime import registry_entry


STRUCTURAL_RESULT_COLUMNS = [
    "configuration_id",
    "current_na",
    "experiment",
    "structural_analysis_error",
    "structural_robust_all_five",
]


def _empty_structural_result_frame() -> pd.DataFrame:
    return pd.DataFrame({
        "configuration_id": pd.Series(dtype="object"),
        "current_na": pd.Series(dtype="float64"),
        "experiment": pd.Series(dtype="object"),
        "structural_analysis_error": pd.Series(dtype="object"),
        "structural_robust_all_five": pd.Series(dtype="bool"),
    })


def _write_empty_structural_outputs(
    cfg: Stage33Config,
    shortlist: pd.DataFrame,
    profile: str,
    phenotype: str,
    reason: str,
) -> dict:
    paths = cfg.ensure_dirs()
    merged = shortlist.copy()
    if "configuration_id" not in merged.columns:
        merged["configuration_id"] = pd.Series(dtype="object")
    if "structural_analysis_error" not in merged.columns:
        merged["structural_analysis_error"] = pd.Series(dtype="object")
    if "structural_robust_all_five" not in merged.columns:
        merged["structural_robust_all_five"] = pd.Series(dtype="bool")
    validation_path = paths["tables"] / f"stage33_{phenotype}_structural_validation_{profile}.csv"
    robust_path = paths["tables"] / f"stage33_{phenotype}_structurally_robust_candidates_{profile}.csv"
    atomic_to_csv(merged, validation_path)
    atomic_to_csv(merged.iloc[0:0].copy(), robust_path)
    summary = {
        "stage": f"{phenotype}_enrichment_structural",
        "profile": profile,
        "n_candidates": 0,
        "n_robust": 0,
        "n_errors": 0,
        "skipped": True,
        "reason": reason,
    }
    atomic_write_json(summary, cfg.out / f"stage33_{phenotype}_structural_summary_{profile}.json")
    return summary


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
        "feature_names": list(entry.get("feature_names", [])),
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
    source_id = str(row.get("configuration_id", row.get("source_configuration_id", "stage33_unknown")))
    r = dict(row)
    # Structural worker keys its calculation to the row experiment/current. Force the requested
    # Stage-3.3 target current and preserve the synthesized source identity separately.
    r["experiment"] = "CONTROL"
    r["current_na"] = int(current_na)
    r.setdefault("db_file", str(row.get("db_file", f"stage33_{source_id}.db")))
    r.setdefault("trial_number", int(row.get("trial_number", 0) or 0))
    u = _upayload(registry_entry(registry, "CONTROL", int(current_na), "POOLED"))
    u["feature_names"] = list(cfg.feature_names)
    payload = (
        r,
        u,
        float(rcfg.get("simulation_dt_ms", cfg.simulation_dt_ms)),
        tuple(rcfg.get("lambda_s_timescales_s", [300.0, 1800.0, 7200.0])),
        tuple(rcfg.get("residual_r0_values", [0.0, 0.01, 0.05])),
        tuple(rcfg.get("v0_q_values_mM", [-5.0, -1.0, 0.0, 1.0, 5.0])),
        tuple(rcfg.get("alternative_recruitment", ["original_signed", "positive_part", "saturating_positive"])),
        float(rcfg.get("sustained_bath_duration_s", 180.0)),
        float(rcfg.get("sustained_dt_ms", 100.0)),
    )
    try:
        result = structural_worker(payload)
        if isinstance(result, pd.Series):
            result = result.to_dict()
        result = dict(result)
        # structural_worker builds its own legacy CID. Never allow that to replace a Stage-3.3 ID.
        result["configuration_id"] = source_id
        result["current_na"] = int(current_na)
        result["experiment"] = "CONTROL"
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
            "configuration_id": source_id,
            "current_na": int(current_na),
            "experiment": "CONTROL",
            "structural_analysis_error": f"{type(exc).__name__}: {exc}",
            "structural_robust_all_five": False,
        }

def run_enrichment_structural(cfg: Stage33Config, profile: str = "pilot", limit: int | None = None) -> dict:
    paths = cfg.ensure_dirs()
    shortlist_path = paths["tables"] / f"stage33_DH_structural_shortlist_{profile}.csv"
    shortlist = read_csv(shortlist_path)
    if limit:
        shortlist = shortlist.head(limit)
    if shortlist.empty:
        return _write_empty_structural_outputs(
            cfg, shortlist, profile, "DH", "structural shortlist is empty"
        )
    rows = []
    for _, source in shortlist.iterrows():
        rows.append(structural_one(cfg, source.to_dict(), int(source["origin_current_na"])))
    frame = pd.DataFrame(rows) if rows else _empty_structural_result_frame()
    if "configuration_id" not in frame.columns:
        frame["configuration_id"] = pd.Series(dtype="object")
    merged = shortlist.merge(frame, on=["configuration_id"], how="left", suffixes=("", "__struct"))
    if "structural_analysis_error" not in merged.columns:
        merged["structural_analysis_error"] = ""
    if "structural_robust_all_five" not in merged.columns:
        merged["structural_robust_all_five"] = False
    atomic_to_csv(merged, paths["tables"] / f"stage33_DH_structural_validation_{profile}.csv")
    robust = merged.loc[merged["structural_robust_all_five"].fillna(False)].copy()
    atomic_to_csv(robust, paths["tables"] / f"stage33_DH_structurally_robust_candidates_{profile}.csv")
    summary = {
        "stage": "DH_enrichment_structural",
        "profile": profile,
        "n_candidates": int(len(merged)),
        "n_robust": int(len(robust)),
        "n_errors": int(merged["structural_analysis_error"].fillna("").astype(str).str.strip().ne("").sum()),
        "skipped": False,
    }
    atomic_write_json(summary, cfg.out / f"stage33_DH_structural_summary_{profile}.json")
    return summary


def run_vh_enrichment_structural(cfg: Stage33Config, profile: str = "pilot", limit: int | None = None) -> dict:
    paths = cfg.ensure_dirs()
    shortlist_path = paths["tables"] / f"stage33_VH_structural_shortlist_{profile}.csv"
    if not shortlist_path.exists():
        empty = pd.DataFrame({"configuration_id": pd.Series(dtype="object")})
        return _write_empty_structural_outputs(
            cfg, empty, profile, "VH", "no VH structural shortlist was generated"
        )
    shortlist = read_csv(shortlist_path)
    if limit:
        shortlist = shortlist.head(limit)
    if shortlist.empty:
        return _write_empty_structural_outputs(
            cfg, shortlist, profile, "VH", "VH structural shortlist exists but contains no eligible candidates"
        )
    rows = [structural_one(cfg, row.to_dict(), 50) for _, row in shortlist.iterrows()]
    frame = pd.DataFrame(rows) if rows else _empty_structural_result_frame()
    if "configuration_id" not in frame.columns:
        frame["configuration_id"] = pd.Series(dtype="object")
    merged = shortlist.merge(frame, on="configuration_id", how="left", suffixes=("", "__struct"))
    if "structural_analysis_error" not in merged.columns:
        merged["structural_analysis_error"] = ""
    if "structural_robust_all_five" not in merged.columns:
        merged["structural_robust_all_five"] = False
    atomic_to_csv(merged, paths["tables"] / f"stage33_VH_structural_validation_{profile}.csv")
    robust = merged.loc[merged["structural_robust_all_five"].fillna(False)].copy()
    atomic_to_csv(robust, paths["tables"] / f"stage33_VH_structurally_robust_candidates_{profile}.csv")
    summary = {
        "stage": "VH_enrichment_structural",
        "profile": profile,
        "n_candidates": int(len(merged)),
        "n_robust": int(len(robust)),
        "n_errors": int(merged["structural_analysis_error"].fillna("").astype(str).str.strip().ne("").sum()),
        "skipped": False,
    }
    atomic_write_json(summary, cfg.out / f"stage33_VH_structural_summary_{profile}.json")
    return summary

