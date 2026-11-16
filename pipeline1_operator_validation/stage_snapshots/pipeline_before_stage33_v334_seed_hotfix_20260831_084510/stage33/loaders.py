from __future__ import annotations

from pathlib import Path
import numpy as np
import pandas as pd

from .config import Stage33Config
from .io import find_file, read_csv, read_pickle, as_bool


def load_stage2_registry(cfg: Stage33Config):
    return read_pickle(find_file(cfg.stage2, ["complete_uncertainty_registry.pkl"]))


def load_robust_control(cfg: Stage33Config) -> pd.DataFrame:
    path = find_file(cfg.stage2, [
        "structurally_robust_resolved_manifest_enriched.csv",
        "structurally_robust_resolved_manifest.csv",
    ])
    frame = read_csv(path)
    if "experiment" in frame:
        frame = frame.loc[frame["experiment"].astype(str).str.upper().eq("CONTROL")].copy()
    for flag in ["structural_analysis_resolved", "structural_robust_resolved", "structural_robust_all_five_all_scopes"]:
        if flag in frame:
            frame = frame.loc[as_bool(frame[flag])].copy()
    if "configuration_id" not in frame:
        frame["configuration_id"] = (
            frame["db_file"].astype(str) + "_trial" + frame["trial_number"].astype(int).astype(str)
        )
    frame["current_na"] = pd.to_numeric(frame["current_na"], errors="raise").astype(int)
    return frame.drop_duplicates("configuration_id")


def load_stage31_sources(cfg: Stage33Config) -> pd.DataFrame:
    path = find_file(cfg.stage31_32, ["stage31_source_library.csv"])
    frame = read_csv(path)
    if "source_configuration_id" in frame and "configuration_id" not in frame:
        frame["configuration_id"] = frame["source_configuration_id"]
    if "expected_phenotype" not in frame:
        for candidate in [
            "baseline_expected_region", "phenotype_source_group", "baseline_source_phenotype",
            "baseline_phenotype", "source_phenotype", "phenotype",
        ]:
            if candidate in frame:
                values = frame[candidate].astype(str).str.upper()
                mapped = np.where(values.str.contains("DH", na=False), "DH",
                         np.where(values.str.contains("VH", na=False), "VH", values))
                frame["expected_phenotype"] = mapped
                break
    if "expected_phenotype" not in frame:
        raise RuntimeError("Stage-3.1 source table has no recognizable phenotype column")
    frame["expected_phenotype"] = frame["expected_phenotype"].astype(str).str.upper()
    if "source_origin" not in frame:
        frame["source_origin"] = frame.get("source_origin_group", "stage31")
    if "parent_configuration_id" not in frame:
        frame["parent_configuration_id"] = frame["configuration_id"]
    return frame


def load_epsilon_grids(cfg: Stage33Config) -> pd.DataFrame:
    path = find_file(cfg.stage2, [
        "stimulation_epsilon_grids_from_databases.csv",
        "stimulation_epsilon_grids_from_databases_full.csv",
    ], required=False)
    if path is not None:
        frame = read_csv(path)
        if "condition" in frame:
            frame = frame.loc[frame["condition"].astype(str).str.upper().eq("CONTROL")].copy()
        return frame
    robust = load_robust_control(cfg)
    eps = pd.to_numeric(robust.get("eps", np.nan), errors="coerce")
    middle = pd.to_numeric(robust.get("eps_middle", 1.0), errors="coerce")
    robust = robust.assign(epsilon_effective_stim=eps * middle)
    rows = []
    for current, group in robust.groupby("current_na"):
        values = group["epsilon_effective_stim"].replace([np.inf, -np.inf], np.nan).dropna()
        if values.empty:
            values = pd.Series([1e-3])
        lo, hi = values.quantile([0.05, 0.95])
        lo = max(float(lo), 1e-8)
        hi = max(float(hi), lo * 1.01)
        for value in np.geomspace(lo, hi, cfg.stimulation_epsilon_n):
            rows.append({"condition": "CONTROL", "current_na": int(current), "epsilon_effective_stim": value})
    return pd.DataFrame(rows)
