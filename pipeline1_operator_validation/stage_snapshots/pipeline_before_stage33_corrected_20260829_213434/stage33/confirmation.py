from __future__ import annotations

from copy import deepcopy
from pathlib import Path
import hashlib
import pickle

import numpy as np
import pandas as pd
from scipy.stats import qmc

from .config import Stage33Config
from .io import atomic_to_csv, atomic_write_json, find_file, read_csv
from .loaders import load_stage2_registry
from .operators import FAMILIES, load_frozen_sources_and_profiles, simulate_operator_point, score_operator_points, rank_operator_scores
from .runtime import apply_effective_operator, set_stimulation, simulate_metrics, score_metrics, registry_entry, feature_vector, set_first_existing
from .classifier import classify_feature_vector_from_bootstrap
from .constants import RAW_INTRINSIC_ALIASES


def _preferred_points(cfg: Stage33Config, profile: str = "full") -> pd.DataFrame:
    paths = cfg.ensure_dirs()
    preferred = read_csv(paths["tables"] / f"stage33_preferred_operator_{profile}_discovery_final.csv")
    basin_path = paths["tables"] / "stage33_operator_basin_summary.csv"
    if basin_path.exists():
        basins = read_csv(basin_path)
        # Keep discovery preferred unless a basin around another center is materially more robust.
        preferred = preferred.merge(
            basins.sort_values(["basin_success_fraction", "median_balanced_pass"], ascending=False).groupby("operator_family", as_index=False).head(1)[["operator_family", "basin_center_point_id", "basin_success_fraction"]],
            on="operator_family", how="left",
        )
    return preferred


def _control_points(point: dict) -> list[dict]:
    identity = {k: point.get(k, 1.0 if k != "gate_midpoint_shift_mM" else 0.0) for k in ["Pkgap_factor", "alpha_s_factor", "rho_alpha_factor", "gate_midpoint_shift_mM", "gate_slope_factor", "gki_factor"]}
    identity.update({"Pkgap_factor": 1.0, "alpha_s_factor": 1.0, "rho_alpha_factor": 1.0, "gate_midpoint_shift_mM": 0.0, "gate_slope_factor": 1.0, "gki_factor": 1.0, "control_type": "identity"})
    reverse = {}
    for k in ["Pkgap_factor", "alpha_s_factor", "rho_alpha_factor", "gate_slope_factor", "gki_factor"]:
        v = max(float(point.get(k, 1.0)), 1e-12); reverse[k] = min(10.0, 1.0 / v)
    reverse["gate_midpoint_shift_mM"] = -float(point.get("gate_midpoint_shift_mM", 0.0))
    reverse["control_type"] = "operator_reversal"
    return [identity, reverse]


def run_locked_confirmation(cfg: Stage33Config, profile: str = "full") -> dict:
    paths = cfg.ensure_dirs()
    preferred = _preferred_points(cfg, profile)
    sources, profiles = load_frozen_sources_and_profiles(cfg, "confirmation")
    source_lookup = {str(r.source_configuration_id): r.to_dict() for _, r in sources.iterrows()}
    registry = load_stage2_registry(cfg)
    family_lookup = {f.name: f for f in FAMILIES}
    rows = []
    for _, selected in preferred.iterrows():
        family = family_lookup[selected.operator_family]
        point = selected.to_dict(); point["operator_point_id"] = selected.operator_point_id; point["confirmation_control"] = "frozen_operator"
        variants = [point]
        for control in _control_points(point):
            variants.append({**point, **control, "operator_point_id": f"{selected.operator_point_id}:{control['control_type']}", "confirmation_control": control["control_type"]})
        for sid, source_profiles in profiles.groupby("source_configuration_id"):
            source = source_lookup[sid]
            for variant in variants:
                for _, stim in source_profiles.iterrows():
                    result = simulate_operator_point(cfg, family, variant, source, stim.to_dict(), registry)
                    result["confirmation_control"] = variant["confirmation_control"]
                    rows.append(result)
    detail = pd.DataFrame(rows)
    # Experimental-cell bootstrap regional probabilities for the frozen operator and controls.
    bootstrap_path = paths["tables"] / "stage33_experimental_classifier_bootstrap.pkl"
    if bootstrap_path.exists() and len(detail):
        with open(bootstrap_path, "rb") as handle:
            classifier_registry = pickle.load(handle)
        feature_names = classifier_registry.get("feature_names", cfg.feature_names)
        bootstrap_rows = []
        for _, row in detail.iterrows():
            vector = feature_vector(row.to_dict(), feature_names)
            bootstrap_rows.append(classify_feature_vector_from_bootstrap(
                vector, row.target_condition, int(row.target_current_na), row.expected_phenotype,
                classifier_registry, "LDA",
            ))
        detail = pd.concat([detail.reset_index(drop=True), pd.DataFrame(bootstrap_rows)], axis=1)
    # Label permutation negative control is evaluated without resimulation by swapping expected labels.
    permuted = detail.loc[detail.confirmation_control.eq("frozen_operator")].copy()
    permuted["expected_phenotype"] = permuted.expected_phenotype.map({"DH": "VH", "VH": "DH"})
    permuted["expected_region_accepted"], permuted["other_region_accepted"] = detail.loc[detail.confirmation_control.eq("frozen_operator"), "other_region_accepted"].to_numpy(), detail.loc[detail.confirmation_control.eq("frozen_operator"), "expected_region_accepted"].to_numpy()
    permuted["confirmation_control"] = "phenotype_label_permutation"
    detail = pd.concat([detail, permuted], ignore_index=True)
    detail.to_csv(paths["tables"] / "stage33_locked_confirmation_predictions.csv.gz", index=False, compression="gzip")
    scores = []
    for control, group in detail.groupby("confirmation_control"):
        s = score_operator_points(group)
        s["confirmation_control"] = control
        scores.append(s)
    score_df = pd.concat(scores, ignore_index=True)
    atomic_to_csv(score_df, paths["tables"] / "stage33_locked_confirmation_scores.csv")
    summary = {
        "stage": "locked_confirmation",
        "n_confirmation_sources": int(sources.source_configuration_id.nunique()),
        "n_predictions": int(len(detail)),
        "n_controls": int(detail.confirmation_control.nunique()),
        "n_failures": int((~detail.simulation_ok.fillna(False)).sum()),
    }
    atomic_write_json(summary, cfg.out / "stage33_locked_confirmation_summary.json")
    return summary


def _loading_table(cfg: Stage33Config) -> pd.DataFrame:
    p = find_file(cfg.stage3, ["FIM_intrinsic_effective6_mode_loadings.csv", "FIM_full11_mode_loadings.csv"], required=False)
    return read_csv(p) if p else pd.DataFrame()


def run_fim_null_robustness(cfg: Stage33Config, limit_sources: int | None = None) -> dict:
    paths = cfg.ensure_dirs()
    sources, profiles = load_frozen_sources_and_profiles(cfg, "confirmation")
    if limit_sources:
        sources = sources.head(limit_sources); profiles = profiles.loc[profiles.source_configuration_id.isin(set(sources.source_configuration_id))]
    preferred = _preferred_points(cfg, "full")
    family_lookup = {f.name: f for f in FAMILIES}
    registry = load_stage2_registry(cfg)
    loadings = _loading_table(cfg)
    # Global weak-coordinate fallback: parameters least frequently selected/lowest absolute loading.
    coordinate_alias = {
        "effective_gki": RAW_INTRINSIC_ALIASES["gki"],
        "effective_Pkgap": RAW_INTRINSIC_ALIASES["pk"],
        "effective_alpha_s_proxy": RAW_INTRINSIC_ALIASES["gs"],
        "effective_rho_alpha": RAW_INTRINSIC_ALIASES["gs"],
        "effective_gate_midpoint": RAW_INTRINSIC_ALIASES["zth"],
        "effective_gate_slope": RAW_INTRINSIC_ALIASES["zs"],
    }
    rng = np.random.default_rng(cfg.random_seed + 7007)
    rows = []
    source_lookup = {str(r.source_configuration_id): r.to_dict() for _, r in sources.iterrows()}
    for _, selected in preferred.iterrows():
        family = family_lookup[selected.operator_family]
        for sid, source_profiles in profiles.groupby("source_configuration_id"):
            source = source_lookup[sid]
            for perturbation in range(cfg.confirmation_fim_null_perturbations):
                alternative = deepcopy(source)
                # Use small, CONTROL-equivalent perturbations along weak gate/spatial directions.
                factors = {
                    "effective_alpha_s_proxy": float(np.exp(rng.normal(0, 0.08))),
                    "effective_gate_midpoint": float(rng.normal(0, 3.0)),
                    "effective_gate_slope": float(np.exp(rng.normal(0, 0.08))),
                }
                for coord, value in factors.items():
                    aliases = coordinate_alias[coord]
                    existing = next((a for a in aliases if a in alternative), aliases[0])
                    base = float(alternative.get(existing, 0.0))
                    alternative[existing] = base + value if coord == "effective_gate_midpoint" else base * value
                # Require all-six CONTROL validity before testing operator.
                control_ok = True
                for _, stim in source_profiles.iterrows():
                    params = set_stimulation(alternative, stim.Kbath_middle_mM, stim.epsilon_effective_stim)
                    try:
                        _, metrics = simulate_metrics(params, "CONTROL", int(stim.target_current_na), cfg.simulation_dt_ms)
                        sc = score_metrics(metrics, registry_entry(registry, "CONTROL", int(stim.target_current_na), "POOLED"), cfg.feature_names)
                        if not sc["accepted"]: control_ok = False; break
                    except Exception:
                        control_ok = False; break
                if not control_ok:
                    rows.append({"source_configuration_id": sid, "operator_family": family.name, "perturbation_index": perturbation, "CONTROL_equivalent": False, "operator_tested": False})
                    continue
                for _, stim in source_profiles.iterrows():
                    result = simulate_operator_point(cfg, family, selected.to_dict(), alternative, stim.to_dict(), registry)
                    result.update({"perturbation_index": perturbation, "CONTROL_equivalent": True, "operator_tested": True})
                    rows.append(result)
    detail = pd.DataFrame(rows)
    detail.to_csv(paths["tables"] / "stage33_FIM_null_robustness_predictions.csv.gz", index=False, compression="gzip")
    tested = detail.loc[detail.get("operator_tested", False).fillna(False)] if len(detail) else detail
    scores = score_operator_points(tested) if len(tested) else pd.DataFrame()
    atomic_to_csv(scores, paths["tables"] / "stage33_FIM_null_robustness_scores.csv")
    summary = {"stage": "FIM_null_robustness", "n_rows": len(detail), "n_CONTROL_equivalent_perturbations": int(detail.get("CONTROL_equivalent", False).fillna(False).sum()) if len(detail) else 0, "n_operator_test_rows": len(tested)}
    atomic_write_json(summary, cfg.out / "stage33_FIM_null_robustness_summary.json")
    return summary
