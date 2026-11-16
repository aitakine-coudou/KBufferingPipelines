from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Mapping
import gzip
import hashlib
import json
import math
import time

import numpy as np
import pandas as pd
from scipy.stats import qmc

from astrodeg.metrics import trajectory_metrics
from astrodeg.model import ModelOptions, simulate, simulate_safe
from astrodeg.operators import score_regions, simulation_timeout, trace_features

from .config import Stage3Config
from .coordinates import add_effective_coordinates, coordinate_value, set_coordinate
from .io import ensure_output_tree, load_registry, source_paths, write_summary
from .outputs import LATENT_OUTPUTS
from .phenotypes import load_phenotype_registry, phenotype_scores


@dataclass(frozen=True)
class ExtendedOperatorFamily:
    name: str
    target_condition: str
    active_coordinates: tuple[str, ...]
    nested_control_family: str
    biological_interpretation: str


FAMILIES = (
    ExtendedOperatorFamily("alphaS_x_Pkgap", "MFA", ("alpha_s_factor", "Pkgap_factor"), "existing_gs_x_Pkgap", "Reduced available spatial capacity and gap permeability."),
    ExtendedOperatorFamily("rhoAlpha_x_Pkgap", "MFA", ("rho_alpha_factor", "Pkgap_factor"), "existing_gsOverGt_x_Pkgap", "Reduced relative spatial conversion and gap permeability."),
    ExtendedOperatorFamily("alphaS_x_Pkgap_x_T50", "MFA", ("alpha_s_factor", "Pkgap_factor", "gate_midpoint_shift_mM"), "alphaS_x_Pkgap", "Available spatial capacity, gap permeability and delayed recruitment threshold."),
    ExtendedOperatorFamily("alphaS_x_Pkgap_x_kappa", "MFA", ("alpha_s_factor", "Pkgap_factor", "gate_slope_factor"), "alphaS_x_Pkgap", "Available spatial capacity, gap permeability and reduced gate steepness."),
    ExtendedOperatorFamily("rhoAlpha_x_Pkgap_x_T50", "MFA", ("rho_alpha_factor", "Pkgap_factor", "gate_midpoint_shift_mM"), "rhoAlpha_x_Pkgap", "Relative spatial conversion, gap permeability and delayed recruitment threshold."),
    ExtendedOperatorFamily("rhoAlpha_x_Pkgap_x_kappa", "MFA", ("rho_alpha_factor", "Pkgap_factor", "gate_slope_factor"), "rhoAlpha_x_Pkgap", "Relative spatial conversion, gap permeability and reduced gate steepness."),
    ExtendedOperatorFamily("alphaS_x_Pkgap_x_gkir", "BARIUM", ("alpha_s_factor", "Pkgap_factor", "gkir_factor"), "existing_gs_x_Pkgap_x_gkir", "MFA-like spatial perturbation with Kir suppression."),
    ExtendedOperatorFamily("rhoAlpha_x_Pkgap_x_gkir", "BARIUM", ("rho_alpha_factor", "Pkgap_factor", "gkir_factor"), "existing_gsOverGt_x_Pkgap_x_gkir", "Relative spatial perturbation with Kir suppression."),
    ExtendedOperatorFamily("alphaS_x_Pkgap_x_T50_x_gkir", "BARIUM", ("alpha_s_factor", "Pkgap_factor", "gate_midpoint_shift_mM", "gkir_factor"), "alphaS_x_Pkgap_x_T50", "Gate-threshold-aware spatial perturbation with Kir suppression."),
    ExtendedOperatorFamily("alphaS_x_Pkgap_x_kappa_x_gkir", "BARIUM", ("alpha_s_factor", "Pkgap_factor", "gate_slope_factor", "gkir_factor"), "alphaS_x_Pkgap_x_kappa", "Gate-slope-aware spatial perturbation with Kir suppression."),
    ExtendedOperatorFamily("rhoAlpha_x_Pkgap_x_T50_x_gkir", "BARIUM", ("rho_alpha_factor", "Pkgap_factor", "gate_midpoint_shift_mM", "gkir_factor"), "rhoAlpha_x_Pkgap_x_T50", "Relative spatial and threshold perturbation with Kir suppression."),
    ExtendedOperatorFamily("rhoAlpha_x_Pkgap_x_kappa_x_gkir", "BARIUM", ("rho_alpha_factor", "Pkgap_factor", "gate_slope_factor", "gkir_factor"), "rhoAlpha_x_Pkgap_x_kappa", "Relative spatial and gate-slope perturbation with Kir suppression."),
)

IDENTITY_POINT = {
    "Pkgap_factor": 1.0,
    "alpha_s_factor": 1.0,
    "rho_alpha_factor": 1.0,
    "gate_midpoint_shift_mM": 0.0,
    "gate_slope_factor": 1.0,
    "gkir_factor": 1.0,
}


def family_registry(cfg: Stage3Config) -> pd.DataFrame:
    ranges = {
        "Pkgap_factor": cfg.pkgap_factor_bounds,
        "alpha_s_factor": cfg.alpha_s_factor_bounds,
        "rho_alpha_factor": cfg.rho_alpha_factor_bounds,
        "gate_midpoint_shift_mM": cfg.gate_midpoint_shift_bounds_mM,
        "gate_slope_factor": cfg.gate_slope_factor_bounds,
        "gkir_factor": cfg.gkir_factor_bounds,
    }
    anchor = {
        "Pkgap_factor": cfg.anchor_pkgap_factor,
        "alpha_s_factor": cfg.anchor_alpha_s_factor,
        "rho_alpha_factor": cfg.anchor_rho_alpha_factor,
        "gate_midpoint_shift_mM": cfg.anchor_gate_midpoint_shift_mM,
        "gate_slope_factor": cfg.anchor_gate_slope_factor,
        "gkir_factor": cfg.anchor_gkir_factor,
    }
    rows = []
    for family in FAMILIES:
        rows.append({
            "operator_family": family.name,
            "target_condition": family.target_condition,
            "active_coordinates": ",".join(family.active_coordinates),
            "number_of_free_dimensions": len(family.active_coordinates),
            "coordinate_ranges": json.dumps({name: ranges[name] for name in family.active_coordinates}),
            "anchor_point": json.dumps({name: anchor[name] for name in family.active_coordinates}),
            "nested_control_family": family.nested_control_family,
            "biological_interpretation": family.biological_interpretation,
            "molecular_specificity_claim": "reduced_model_hypothesis_not_direct_drug_binding",
        })
    return pd.DataFrame(rows)


def _stable_seed(text: str, base: int) -> int:
    digest = hashlib.sha256(text.encode()).digest()
    return int(base + int.from_bytes(digest[:4], "little")) % (2**32 - 1)


def _bounds(cfg: Stage3Config, coordinate: str) -> tuple[float, float]:
    return {
        "Pkgap_factor": cfg.pkgap_factor_bounds,
        "alpha_s_factor": cfg.alpha_s_factor_bounds,
        "rho_alpha_factor": cfg.rho_alpha_factor_bounds,
        "gate_midpoint_shift_mM": cfg.gate_midpoint_shift_bounds_mM,
        "gate_slope_factor": cfg.gate_slope_factor_bounds,
        "gkir_factor": cfg.gkir_factor_bounds,
    }[coordinate]


def _map_unit(value: float, lower: float, upper: float, coordinate: str) -> float:
    if coordinate in {"Pkgap_factor", "alpha_s_factor", "rho_alpha_factor", "gate_slope_factor"} and lower > 0:
        return float(math.exp(math.log(lower) + value * (math.log(upper) - math.log(lower))))
    return float(lower + value * (upper - lower))


def _anchor_point(cfg: Stage3Config) -> dict[str, float]:
    return {
        "Pkgap_factor": cfg.anchor_pkgap_factor,
        "alpha_s_factor": cfg.anchor_alpha_s_factor,
        "rho_alpha_factor": cfg.anchor_rho_alpha_factor,
        "gate_midpoint_shift_mM": cfg.anchor_gate_midpoint_shift_mM,
        "gate_slope_factor": cfg.anchor_gate_slope_factor,
        "gkir_factor": cfg.anchor_gkir_factor,
    }


def operator_points_screen(cfg: Stage3Config, family: ExtendedOperatorFamily, n_points: int) -> pd.DataFrame:
    dimension = len(family.active_coordinates)
    m = int(math.ceil(math.log2(max(1, int(n_points)))))
    sampler = qmc.Sobol(d=dimension, scramble=True, seed=_stable_seed(family.name, cfg.random_seed))
    unit = sampler.random_base2(m=m)[: int(n_points)]
    rows = []
    for index, sample in enumerate(unit):
        row = dict(IDENTITY_POINT)
        for coordinate, value in zip(family.active_coordinates, sample):
            row[coordinate] = _map_unit(float(value), *_bounds(cfg, coordinate), coordinate)
        row.update({"operator_family": family.name, "target_condition": family.target_condition, "operator_phase": "screen", "operator_point_type": "sobol", "operator_point_order": index})
        rows.append(row)
    identity = dict(IDENTITY_POINT)
    identity.update({"operator_family": family.name, "target_condition": family.target_condition, "operator_phase": "screen", "operator_point_type": "no_change", "operator_point_order": -2})
    anchor = dict(IDENTITY_POINT)
    for coordinate in family.active_coordinates:
        anchor[coordinate] = _anchor_point(cfg)[coordinate]
    anchor.update({"operator_family": family.name, "target_condition": family.target_condition, "operator_phase": "screen", "operator_point_type": "biological_anchor", "operator_point_order": -1})
    frame = pd.DataFrame([identity, anchor, *rows]).drop_duplicates(list(IDENTITY_POINT)).reset_index(drop=True)
    frame["operator_point_id"] = [f"{family.name}:screen:{i:04d}" for i in range(len(frame))]
    return frame


def operator_points_refine(cfg: Stage3Config, family: ExtendedOperatorFamily, seeds: pd.DataFrame, n_points: int) -> pd.DataFrame:
    family_seeds = seeds[seeds["operator_family"].eq(family.name)].copy()
    if family_seeds.empty:
        raise RuntimeError(f"No refinement seed points for {family.name}.")
    rows = []
    per_seed = max(1, int(math.ceil(n_points / len(family_seeds))))
    for seed_index, (_, seed) in enumerate(family_seeds.iterrows()):
        dimension = len(family.active_coordinates)
        m = int(math.ceil(math.log2(per_seed)))
        sampler = qmc.Sobol(d=dimension, scramble=True, seed=_stable_seed(f"{family.name}:{seed_index}", cfg.random_seed + 991))
        unit = sampler.random_base2(m=m)[:per_seed]
        for sample_index, sample in enumerate(unit):
            row = dict(IDENTITY_POINT)
            for coordinate, u in zip(family.active_coordinates, sample):
                lower, upper = _bounds(cfg, coordinate)
                center = float(seed[coordinate])
                radius = 0.10 * (upper - lower)
                value = max(lower, min(upper, center + (2.0 * float(u) - 1.0) * radius))
                row[coordinate] = value
            row.update({
                "operator_family": family.name,
                "target_condition": family.target_condition,
                "operator_phase": "refine",
                "operator_point_type": "local_sobol",
                "operator_point_order": len(rows),
                "refinement_seed_point_id": seed.get("operator_point_id", ""),
            })
            rows.append(row)
        seed_row = dict(IDENTITY_POINT)
        for coordinate in family.active_coordinates:
            seed_row[coordinate] = float(seed[coordinate])
        seed_row.update({
            "operator_family": family.name,
            "target_condition": family.target_condition,
            "operator_phase": "refine",
            "operator_point_type": "refinement_seed",
            "operator_point_order": len(rows),
            "refinement_seed_point_id": seed.get("operator_point_id", ""),
        })
        rows.append(seed_row)
    frame = pd.DataFrame(rows).drop_duplicates(list(IDENTITY_POINT)).head(int(n_points)).reset_index(drop=True)
    frame["operator_point_id"] = [f"{family.name}:refine:{i:04d}" for i in range(len(frame))]
    return frame


def apply_operator(base: Mapping, point: Mapping) -> dict:
    row = dict(base)
    pkgap = coordinate_value(row, "Pkgap") * float(point.get("Pkgap_factor", 1.0))
    row = set_coordinate(row, "Pkgap", max(pkgap, 1e-15))

    if not math.isclose(float(point.get("alpha_s_factor", 1.0)), 1.0):
        alpha_s = coordinate_value(row, "alpha_s") * float(point["alpha_s_factor"])
        row = set_coordinate(row, "alpha_s", max(alpha_s, 1e-15))
    if not math.isclose(float(point.get("rho_alpha_factor", 1.0)), 1.0):
        rho = coordinate_value(row, "rho_alpha") * float(point["rho_alpha_factor"])
        row = set_coordinate(row, "rho_alpha", max(rho, 1e-15))
    if not math.isclose(float(point.get("gate_midpoint_shift_mM", 0.0)), 0.0):
        midpoint = coordinate_value(row, "gate_midpoint_mM") + float(point["gate_midpoint_shift_mM"])
        row = set_coordinate(row, "gate_midpoint_mM", midpoint)
    if not math.isclose(float(point.get("gate_slope_factor", 1.0)), 1.0):
        slope = coordinate_value(row, "gate_midpoint_slope_per_mM") * float(point["gate_slope_factor"])
        row = set_coordinate(row, "gate_midpoint_slope_per_mM", max(slope, 1e-15))
    row["gki"] = max(float(row.get("gki", 1.0)) * float(point.get("gkir_factor", 1.0)), 0.0)
    return row


def _simulate_point(base: pd.Series, point: pd.Series, cfg: Stage3Config, registry, thresholds: dict) -> dict:
    transformed = apply_operator(base.to_dict(), point.to_dict())
    current = int(base["current_na"])
    target = str(point["target_condition"]).upper()
    record = {
        "configuration_id": base["configuration_id"],
        "db_file": base["db_file"],
        "source_current_na": current,
        "target_current_na": current,
        "target_condition": target,
        "mechanism_neighbourhood": base.get("mechanism_neighbourhood", ""),
        "anchor_configuration_id": base.get("anchor_configuration_id", ""),
        "source_selection_reason_stage3": base.get("source_selection_reason_stage3", ""),
        "gate_family": base.get("gate_family", base.get("switching_function", "")),
        "base_objective": base.get("objective", np.nan),
        "base_gki": float(base.get("gki", np.nan)),
        "base_Pkgap": coordinate_value(base, "Pkgap"),
        "base_alpha_s": coordinate_value(base, "alpha_s"),
        "base_rho_alpha": coordinate_value(base, "rho_alpha"),
        "base_gate_midpoint_mM": coordinate_value(base, "gate_midpoint_mM"),
        "base_gate_midpoint_slope_per_mM": coordinate_value(base, "gate_midpoint_slope_per_mM"),
        "base_stim_log10_Q_Kir": base.get("stim_log10_Q_Kir", np.nan),
        "base_stim_log10_Q_gap_electrical": base.get("stim_log10_Q_gap_electrical", np.nan),
        "base_stim_current_log10_kir_over_gap": base.get("stim_current_log10_kir_over_gap", np.nan),
        "base_stim_mean_Va_minus_EK": base.get("stim_mean_Va_minus_EK", np.nan),
        "base_stim_voltage_coupling_fraction": base.get("stim_voltage_coupling_fraction", np.nan),
        "base_stim_kir_current_fraction": base.get("stim_kir_current_fraction", np.nan),
        "base_stim_dKs_activation_score": base.get("stim_dKs_activation_score", np.nan),
        "base_stim_gate_end": base.get("stim_gate_end", np.nan),
        **point.to_dict(),
    }
    try:
        if cfg.operator_safe_integrator:
            sim = simulate_safe(transformed, ModelOptions(), experiment=target, current_na=current, dt_ms=cfg.operator_dt_ms, max_nfev=80000)
        else:
            with simulation_timeout(cfg.operator_timeout_s):
                sim = simulate(transformed, ModelOptions(), experiment=target, current_na=current, dt_ms=cfg.operator_dt_ms)
        features = trace_features(sim, target)
        metrics = trajectory_metrics(sim, target, current)
        record.update({f"feature__{key}": value for key, value in features.items()})
        record.update(score_regions(features, registry, target, current))
        for name in LATENT_OUTPUTS:
            record[name] = metrics.get(name, np.nan)
        record.update(phenotype_scores(current, transformed, metrics, thresholds))
        record["joint_accepted"] = bool(record.get("DH_accepted", False) and record.get("VH_accepted", False))
        dhd = float(record.get("DH_normalized_distance", np.nan)); vhd = float(record.get("VH_normalized_distance", np.nan))
        record["joint_normalized_distance"] = max(dhd, vhd) if np.isfinite(dhd) and np.isfinite(vhd) else np.nan
        record["simulation_ok"] = bool(sim["physical"])
        record["error"] = ""
        record["min_Ko_mM"] = float(np.nanmin(sim["details"]["Ko"]))
        record["max_Ko_mM"] = float(np.nanmax(sim["details"]["Ko"]))
        record["result_gki"] = float(transformed.get("gki", np.nan))
        record["result_Pkgap"] = coordinate_value(transformed, "Pkgap")
        record["result_alpha_s"] = coordinate_value(transformed, "alpha_s")
        record["result_rho_alpha"] = coordinate_value(transformed, "rho_alpha")
        record["result_gate_midpoint_mM"] = coordinate_value(transformed, "gate_midpoint_mM")
        record["result_gate_midpoint_slope_per_mM"] = coordinate_value(transformed, "gate_midpoint_slope_per_mM")
        for parameter in ("gki", "pk", "d", "gs", "gt", "zth", "zs", "hill_coefficient", "K_d", "eps", "eps_middle", "K_bath_value_middle", "gl_a", "Va_s", "Va_l", "ca", "w_a", "wo"):
            record[f"result_raw__{parameter}"] = transformed.get(parameter, np.nan)
    except Exception as exc:
        record.update({
            "simulation_ok": False,
            "error": f"{type(exc).__name__}: {exc}",
            "regional_acceptance_class": "simulation_failed",
            "joint_accepted": False,
            "joint_normalized_distance": np.nan,
        })
    return record


def _checkpoint_name(profile: str, phase: str, source_id: str, family: str) -> str:
    token = hashlib.sha256(f"{profile}|{phase}|{source_id}|{family}".encode()).hexdigest()[:24]
    return f"operator_{token}.pkl.gz"


def _combine_checkpoints(checkpoint_dir: Path, output_path: Path, profile: str, phase: str) -> tuple[int, pd.DataFrame]:
    files = sorted(checkpoint_dir.glob("operator_*.pkl.gz"))
    selected: list[tuple[Path, pd.DataFrame]] = []
    manifest_rows = []
    for path in files:
        frame = pd.read_pickle(path, compression="gzip")
        if frame.empty:
            continue
        if frame.get("run_profile", pd.Series([""])).iloc[0] == profile and frame.get("operator_phase", pd.Series([""])).iloc[0] == phase:
            selected.append((path, frame))
            first = frame.iloc[0]
            manifest_rows.append({
                "checkpoint_path": str(path),
                "run_profile": profile,
                "operator_phase": phase,
                "configuration_id": first.get("configuration_id", ""),
                "operator_family": first.get("operator_family", ""),
                "target_condition": first.get("target_condition", ""),
                "n_rows": int(len(frame)),
                "n_failed": int((~frame["simulation_ok"].fillna(False)).sum()) if "simulation_ok" in frame else int(len(frame)),
            })
    if not selected:
        pd.DataFrame().to_csv(output_path, index=False, compression="gzip")
        return 0, pd.DataFrame(manifest_rows)
    first_header = True
    rows = 0
    with gzip.open(output_path, "wt", encoding="utf-8") as handle:
        for _, frame in selected:
            frame.to_csv(handle, index=False, header=first_header)
            first_header = False
            rows += len(frame)
    return rows, pd.DataFrame(manifest_rows)


def run_extended_operators(
    cfg: Stage3Config,
    profile: str,
    phase: str,
    resume: bool = False,
    limit_sources: int | None = None,
    limit_families: int | None = None,
) -> dict:
    if profile not in {"pilot", "full"}:
        raise ValueError("profile must be pilot or full")
    if phase not in {"screen", "refine"}:
        raise ValueError("phase must be screen or refine")

    paths = ensure_output_tree(cfg)
    source_path = paths["tables"] / "operator_source_manifest_hierarchical_300.csv"
    if not source_path.exists():
        raise FileNotFoundError("Run select_stage3_sources.py before the operator stage.")
    sources = add_effective_coordinates(pd.read_csv(source_path))
    if profile == "pilot":
        sources = sources[pd.to_numeric(sources["current_na"], errors="coerce").eq(cfg.operator_pilot_current_na)]
        sources = sources.sort_values(["mechanism_neighbourhood", "source_rank_within_neighbourhood"]).groupby("mechanism_neighbourhood", group_keys=False).head(cfg.operator_pilot_sources_per_neighbourhood)
    if limit_sources is not None:
        sources = sources.head(int(limit_sources))

    families = list(FAMILIES)
    if limit_families is not None:
        families = families[: int(limit_families)]

    family_registry(cfg).to_csv(paths["tables"] / "extended_operator_family_registry.csv", index=False)
    registry = load_registry(cfg)
    phenotype_registry_path = paths["tables"] / "stage3_phenotype_direction_registry.csv"
    if not phenotype_registry_path.exists():
        raise FileNotFoundError("Run prepare_stage3.py to create the phenotype-direction registry.")
    thresholds = load_phenotype_registry(phenotype_registry_path)

    if phase == "screen":
        n_points = cfg.operator_sobol_points_pilot if profile == "pilot" else cfg.operator_sobol_points_full
        points_by_family = {family.name: operator_points_screen(cfg, family, n_points) for family in families}
    else:
        seed_path = paths["tables"] / f"operator_refinement_seed_points_{profile}.csv"
        if not seed_path.exists():
            raise FileNotFoundError(f"Run postprocess_stage3.py --phase screen first: {seed_path}")
        seeds = pd.read_csv(seed_path)
        points_by_family = {family.name: operator_points_refine(cfg, family, seeds, cfg.operator_local_refine_points) for family in families}

    point_table = pd.concat(points_by_family.values(), ignore_index=True)
    point_table.to_csv(paths["tables"] / f"extended_operator_points_{profile}_{phase}.csv", index=False)

    checkpoint_dir = paths["checkpoints"] / "operators"
    checkpoint_dir.mkdir(parents=True, exist_ok=True)
    total_jobs = len(sources) * len(families)
    completed = 0
    errors = 0
    start = time.time()

    for source_number, (_, source) in enumerate(sources.iterrows(), 1):
        for family_number, family in enumerate(families, 1):
            checkpoint = checkpoint_dir / _checkpoint_name(profile, phase, str(source["configuration_id"]), family.name)
            if resume and checkpoint.exists():
                completed += 1
                continue
            points = points_by_family[family.name]
            records = []
            for _, point in points.iterrows():
                record = _simulate_point(source, point, cfg, registry, thresholds)
                record["run_profile"] = profile
                records.append(record)
            frame = pd.DataFrame(records)
            frame.to_pickle(checkpoint, compression="gzip")
            completed += 1
            errors += int((~frame["simulation_ok"].fillna(False)).sum()) if "simulation_ok" in frame else len(frame)
            print(
                f"operators {profile}/{phase}: job {completed}/{total_jobs} | "
                f"source {source_number}/{len(sources)} | family {family_number}/{len(families)} "
                f"{family.name} | rows={len(frame)} | failed={(~frame['simulation_ok'].fillna(False)).sum()}",
                flush=True,
            )

    output_path = paths["tables"] / f"extended_operator_predictions_{profile}_{phase}.csv.gz"
    n_rows, checkpoint_manifest = _combine_checkpoints(checkpoint_dir, output_path, profile, phase)
    checkpoint_manifest.to_csv(paths["tables"] / f"operator_checkpoint_manifest_{profile}_{phase}.csv", index=False)
    summary = {
        "pipeline_version": "3.0.0",
        "run_profile": profile,
        "operator_phase": phase,
        "n_sources": int(len(sources)),
        "n_families": int(len(families)),
        "n_source_family_jobs": int(total_jobs),
        "n_prediction_rows": int(n_rows),
        "n_failed_simulations_seen_in_new_jobs": int(errors),
        "runtime_seconds": time.time() - start,
        "predictions_file": str(output_path),
    }
    write_summary(paths["root"] / f"stage3_operator_{profile}_{phase}_summary.json", summary)
    return summary
