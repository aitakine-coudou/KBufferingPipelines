from __future__ import annotations

import numpy as np
import pandas as pd

from .config import Stage33Config
from .io import atomic_to_csv, atomic_write_json, read_csv
from .loaders import load_stage2_registry
from .operators import FAMILIES, load_frozen_sources_and_profiles
from .runtime import apply_effective_operator, set_stimulation, simulate_metrics, score_metrics, registry_entry


def run_sequential_barium(cfg: Stage33Config, panel: str = "confirmation") -> dict:
    paths = cfg.ensure_dirs()
    preferred = read_csv(paths["tables"] / "stage33_confirmatory_operator_registry.csv")
    mfa_rows = preferred.loc[
        preferred.target_condition.astype(str).str.upper().eq("MFA")
        & preferred.confirmation_eligible.fillna(False)
    ]
    if mfa_rows.empty:
        empty = pd.DataFrame(columns=["source_configuration_id", "incremental_gki_factor", "sequential_success"])
        empty.to_csv(paths["tables"] / "stage33_sequential_MFA_then_BARIUM_predictions.csv.gz", index=False, compression="gzip")
        atomic_to_csv(pd.DataFrame(columns=["incremental_gki_factor", "DH_sequential_success_fraction", "VH_sequential_success_fraction", "balanced_sequential_success_fraction", "overall_sequential_success_fraction"]), paths["tables"] / "stage33_sequential_MFA_then_BARIUM_summary.csv")
        summary = {"stage": "sequential_MFA_then_BARIUM", "panel": panel, "status": "SKIPPED_NO_BASIN_SUPPORTED_MFA", "n_predictions": 0, "n_gki_points": 0, "best_balanced_success": 0.0}
        atomic_write_json(summary, cfg.out / "stage33_sequential_BARIUM_run_summary.json")
        return summary
    mfa = mfa_rows.iloc[0].to_dict()
    sources, profiles = load_frozen_sources_and_profiles(cfg, panel)
    lookup = {str(r.source_configuration_id): r.to_dict() for _, r in sources.iterrows()}
    registry = load_stage2_registry(cfg)
    gki_values = np.geomspace(1e-3, 1.0, cfg.sequential_barium_gki_n)
    if cfg.exact_zero_gki_test:
        gki_values = np.r_[0.0, gki_values]
    rows = []
    for sid, source_profiles in profiles.groupby("source_configuration_id"):
        source = lookup[sid]
        for _, stim in source_profiles.iterrows():
            current = int(stim.target_current_na)
            base = set_stimulation(source, stim.Kbath_middle_mM, stim.epsilon_effective_stim)
            after_mfa = apply_effective_operator(base, mfa)
            try:
                _, mfa_metrics = simulate_metrics(after_mfa, "MFA", current, cfg.simulation_dt_ms)
                scope = str(source["expected_phenotype"]).upper()
                mfa_score = score_metrics(mfa_metrics, registry_entry(registry, "MFA", current, scope), cfg.feature_names)
            except Exception as exc:
                mfa_score = {"accepted": False, "normalized_distance": np.nan}
            for factor in gki_values:
                after_ba = apply_effective_operator(after_mfa, {"gki_factor": factor})
                base_row = {"source_configuration_id": sid, "parent_configuration_id": source.get("parent_configuration_id", sid), "expected_phenotype": source.get("expected_phenotype"), "analysis_panel": panel, "target_current_na": current, "MFA_operator_family": mfa["operator_family"], "MFA_operator_point_id": mfa["operator_point_id"], "MFA_expected_accepted": mfa_score["accepted"], "MFA_expected_normalized_distance": mfa_score["normalized_distance"], "incremental_gki_factor": factor}
                try:
                    _, metrics = simulate_metrics(after_ba, "BARIUM", current, cfg.simulation_dt_ms)
                    expected = score_metrics(metrics, registry_entry(registry, "BARIUM", current, str(source.get("expected_phenotype")).upper()), cfg.feature_names)
                    rows.append({**base_row, **metrics, "BARIUM_expected_accepted": expected["accepted"], "BARIUM_expected_normalized_distance": expected["normalized_distance"], "sequential_success": bool(mfa_score["accepted"] and expected["accepted"]), "simulation_ok": True, "error": ""})
                except Exception as exc:
                    rows.append({**base_row, "BARIUM_expected_accepted": False, "sequential_success": False, "simulation_ok": False, "error": f"{type(exc).__name__}: {exc}"})
    detail = pd.DataFrame(rows)
    detail.to_csv(paths["tables"] / "stage33_sequential_MFA_then_BARIUM_predictions.csv.gz", index=False, compression="gzip")
    summary_rows = []
    for factor, group in detail.groupby("incremental_gki_factor"):
        dh = group.loc[group.expected_phenotype.eq("DH")]
        vh = group.loc[group.expected_phenotype.eq("VH")]
        summary_rows.append({"incremental_gki_factor": factor, "DH_sequential_success_fraction": float(dh.sequential_success.mean()) if len(dh) else 0, "VH_sequential_success_fraction": float(vh.sequential_success.mean()) if len(vh) else 0, "balanced_sequential_success_fraction": min(float(dh.sequential_success.mean()) if len(dh) else 0, float(vh.sequential_success.mean()) if len(vh) else 0), "overall_sequential_success_fraction": float(group.sequential_success.mean())})
    summary_df = pd.DataFrame(summary_rows)
    atomic_to_csv(summary_df, paths["tables"] / "stage33_sequential_MFA_then_BARIUM_summary.csv")
    summary = {"stage": "sequential_MFA_then_BARIUM", "panel": panel, "n_predictions": len(detail), "n_gki_points": len(gki_values), "best_balanced_success": float(summary_df.balanced_sequential_success_fraction.max()) if len(summary_df) else 0.0}
    atomic_write_json(summary, cfg.out / "stage33_sequential_BARIUM_run_summary.json")
    return summary
