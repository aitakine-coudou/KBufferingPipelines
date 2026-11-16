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
from astrodeg.operators import score_regions, simulation_timeout, trace_features
from stage3.coordinates import coordinate_value, set_coordinate

from stage31.config import Stage31Config
from stage31.io import ensure_output_tree, load_registry, write_summary
from stage31.model_variant import options_from_row, simulate_variant, simulate_variant_safe
from stage31.phenotype import post_operator_direction_scores, regional_specificity


@dataclass(frozen=True)
class SharedOperatorFamily:
    name: str
    target_condition: str
    active_coordinates: tuple[str, ...]
    interpretation: str
    hypothesis_class: str
    exploratory: bool = False


FAMILIES = (
    # Primary shared MFA hypotheses.
    SharedOperatorFamily("alphaS_x_Pkgap", "MFA", ("alpha_s_factor", "Pkgap_factor"), "Reduced available spatial capacity and gap permeability.", "mfa_shared_spatial_primary"),
    SharedOperatorFamily("rhoAlpha_x_Pkgap", "MFA", ("rho_alpha_factor", "Pkgap_factor"), "Reduced relative spatial conversion and gap permeability.", "mfa_shared_spatial_primary"),
    SharedOperatorFamily("alphaS_x_Pkgap_x_T50", "MFA", ("alpha_s_factor", "Pkgap_factor", "gate_midpoint_shift_mM"), "MFA-like spatial perturbation with delayed recruitment.", "mfa_shared_spatial_primary"),
    SharedOperatorFamily("alphaS_x_Pkgap_x_kappa", "MFA", ("alpha_s_factor", "Pkgap_factor", "gate_slope_factor"), "MFA-like spatial perturbation with reduced gate steepness.", "mfa_shared_spatial_primary"),
    SharedOperatorFamily("rhoAlpha_x_Pkgap_x_T50", "MFA", ("rho_alpha_factor", "Pkgap_factor", "gate_midpoint_shift_mM"), "Relative spatial perturbation with delayed recruitment.", "mfa_shared_spatial_primary"),
    SharedOperatorFamily("rhoAlpha_x_Pkgap_x_kappa", "MFA", ("rho_alpha_factor", "Pkgap_factor", "gate_slope_factor"), "Relative spatial perturbation with reduced gate steepness.", "mfa_shared_spatial_primary"),

    # BARIUM rectification-required families. These replace the previous
    # spatial-only null branch. Nominal gki is fixed, while Kir rectification
    # is explored bidirectionally around the nominal curve.
    SharedOperatorFamily(
        "BARIUM_rect_alphaS_x_Pkgap",
        "BARIUM",
        ("alpha_s_factor", "Pkgap_factor", "kir_rectification_slope_factor", "kir_rectification_shift_mV"),
        "Exploratory BARIUM hypothesis: spatial/gap perturbation plus bidirectionally altered Kir rectification with nominal gki unchanged.",
        "barium_rectification_required_test",
        exploratory=True,
    ),
    SharedOperatorFamily(
        "BARIUM_rect_rhoAlpha_x_Pkgap",
        "BARIUM",
        ("rho_alpha_factor", "Pkgap_factor", "kir_rectification_slope_factor", "kir_rectification_shift_mV"),
        "Exploratory BARIUM hypothesis: relative spatial/gap perturbation plus bidirectionally altered Kir rectification with nominal gki unchanged.",
        "barium_rectification_required_test",
        exploratory=True,
    ),
    SharedOperatorFamily(
        "BARIUM_rect_alphaS_x_Pkgap_x_T50",
        "BARIUM",
        ("alpha_s_factor", "Pkgap_factor", "gate_midpoint_shift_mM", "kir_rectification_slope_factor", "kir_rectification_shift_mV"),
        "Exploratory BARIUM hypothesis: threshold-aware spatial/gap perturbation plus bidirectionally altered Kir rectification with nominal gki unchanged.",
        "barium_rectification_required_test",
        exploratory=True,
    ),
    SharedOperatorFamily(
        "BARIUM_rect_alphaS_x_Pkgap_x_kappa",
        "BARIUM",
        ("alpha_s_factor", "Pkgap_factor", "gate_slope_factor", "kir_rectification_slope_factor", "kir_rectification_shift_mV"),
        "Exploratory BARIUM hypothesis: gate-slope-aware spatial/gap perturbation plus bidirectionally altered Kir rectification with nominal gki unchanged.",
        "barium_rectification_required_test",
        exploratory=True,
    ),
    SharedOperatorFamily(
        "BARIUM_rect_rhoAlpha_x_Pkgap_x_T50",
        "BARIUM",
        ("rho_alpha_factor", "Pkgap_factor", "gate_midpoint_shift_mM", "kir_rectification_slope_factor", "kir_rectification_shift_mV"),
        "Exploratory BARIUM hypothesis: relative spatial/threshold perturbation plus bidirectionally altered Kir rectification with nominal gki unchanged.",
        "barium_rectification_required_test",
        exploratory=True,
    ),
    SharedOperatorFamily(
        "BARIUM_rect_rhoAlpha_x_Pkgap_x_kappa",
        "BARIUM",
        ("rho_alpha_factor", "Pkgap_factor", "gate_slope_factor", "kir_rectification_slope_factor", "kir_rectification_shift_mV"),
        "Exploratory BARIUM hypothesis: relative spatial/gate-slope perturbation plus bidirectionally altered Kir rectification with nominal gki unchanged.",
        "barium_rectification_required_test",
        exploratory=True,
    ),

    # Explicit Kir-conductance-reduction sensitivity-test branches.
    SharedOperatorFamily("alphaS_x_Pkgap_x_gki", "BARIUM", ("alpha_s_factor", "Pkgap_factor", "gki_factor"), "Sensitivity test: spatial/gap perturbation plus Kir-conductance reduction.", "barium_gki_reduction_test", exploratory=True),
    SharedOperatorFamily("rhoAlpha_x_Pkgap_x_gki", "BARIUM", ("rho_alpha_factor", "Pkgap_factor", "gki_factor"), "Sensitivity test: relative spatial/gap perturbation plus Kir-conductance reduction.", "barium_gki_reduction_test", exploratory=True),
    SharedOperatorFamily("alphaS_x_Pkgap_x_T50_x_gki", "BARIUM", ("alpha_s_factor", "Pkgap_factor", "gate_midpoint_shift_mM", "gki_factor"), "Sensitivity test: threshold-aware spatial perturbation plus Kir-conductance reduction.", "barium_gki_reduction_test", exploratory=True),
    SharedOperatorFamily("alphaS_x_Pkgap_x_kappa_x_gki", "BARIUM", ("alpha_s_factor", "Pkgap_factor", "gate_slope_factor", "gki_factor"), "Sensitivity test: gate-slope-aware spatial perturbation plus Kir-conductance reduction.", "barium_gki_reduction_test", exploratory=True),
    SharedOperatorFamily("rhoAlpha_x_Pkgap_x_T50_x_gki", "BARIUM", ("rho_alpha_factor", "Pkgap_factor", "gate_midpoint_shift_mM", "gki_factor"), "Sensitivity test: relative spatial/threshold perturbation plus Kir-conductance reduction.", "barium_gki_reduction_test", exploratory=True),
    SharedOperatorFamily("rhoAlpha_x_Pkgap_x_kappa_x_gki", "BARIUM", ("rho_alpha_factor", "Pkgap_factor", "gate_slope_factor", "gki_factor"), "Sensitivity test: relative spatial/gate-slope perturbation plus Kir-conductance reduction.", "barium_gki_reduction_test", exploratory=True),

    # Combined Kir-conductance + rectification sensitivity tests. These replace
    # the previous rectification-only pair so that every BARIUM rectification
    # branch either keeps gki fixed but changes rectification, or
    # explicitly tests the combined conductance+rectification hypothesis.
    SharedOperatorFamily(
        "alphaS_x_Pkgap_x_T50_x_gki_x_rectification",
        "BARIUM",
        (
            "alpha_s_factor",
            "Pkgap_factor",
            "gate_midpoint_shift_mM",
            "gki_factor",
            "kir_rectification_slope_factor",
            "kir_rectification_shift_mV",
        ),
        "Exploratory BARIUM branch: spatial/gap/recruitment perturbation plus both Kir-conductance reduction and bidirectionally altered Kir rectification.",
        "barium_gki_plus_rectification_test",
        exploratory=True,
    ),
    SharedOperatorFamily(
        "rhoAlpha_x_Pkgap_x_T50_x_gki_x_rectification",
        "BARIUM",
        (
            "rho_alpha_factor",
            "Pkgap_factor",
            "gate_midpoint_shift_mM",
            "gki_factor",
            "kir_rectification_slope_factor",
            "kir_rectification_shift_mV",
        ),
        "Exploratory BARIUM branch: relative spatial/gap/recruitment perturbation plus both Kir-conductance reduction and bidirectionally altered Kir rectification.",
        "barium_gki_plus_rectification_test",
        exploratory=True,
    ),
)

IDENTITY_POINT = {
    "Pkgap_factor": 1.0,
    "alpha_s_factor": 1.0,
    "rho_alpha_factor": 1.0,
    "gate_midpoint_shift_mM": 0.0,
    "gate_slope_factor": 1.0,
    "gki_factor": 1.0,
    "kir_rectification_slope_factor": 1.0,
    "kir_rectification_shift_mV": 0.0,
}


def family_registry(cfg: Stage31Config) -> pd.DataFrame:
    bounds = {
        "Pkgap_factor": cfg.operator_pkgap_factor_bounds,
        "alpha_s_factor": cfg.operator_alpha_s_factor_bounds,
        "rho_alpha_factor": cfg.operator_rho_alpha_factor_bounds,
        "gate_midpoint_shift_mM": cfg.operator_gate_midpoint_shift_bounds_mM,
        "gate_slope_factor": cfg.operator_gate_slope_factor_bounds,
        "gki_factor": cfg.operator_gki_factor_bounds,
        "kir_rectification_slope_factor": cfg.operator_kir_rectification_slope_factor_bounds,
        "kir_rectification_shift_mV": cfg.operator_kir_rectification_shift_bounds_mV,
    }
    anchor = {
        "Pkgap_factor": cfg.anchor_pkgap_factor,
        "alpha_s_factor": cfg.anchor_alpha_s_factor,
        "rho_alpha_factor": cfg.anchor_rho_alpha_factor,
        "gate_midpoint_shift_mM": cfg.anchor_gate_midpoint_shift_mM,
        "gate_slope_factor": cfg.anchor_gate_slope_factor,
        "gki_factor": cfg.anchor_gki_factor,
        "kir_rectification_slope_factor": cfg.anchor_kir_rectification_slope_factor,
        "kir_rectification_shift_mV": cfg.anchor_kir_rectification_shift_mV,
    }
    rows = []
    for family in FAMILIES:
        rows.append(
            {
                "operator_family": family.name,
                "target_condition": family.target_condition,
                "active_coordinates": ",".join(family.active_coordinates),
                "number_of_free_dimensions": len(family.active_coordinates),
                "coordinate_ranges": json.dumps({name: bounds[name] for name in family.active_coordinates}),
                "anchor_point": json.dumps({name: anchor[name] for name in family.active_coordinates}),
                "biological_interpretation": family.interpretation,
                "operator_hypothesis_class": family.hypothesis_class,
                "exploratory": family.exploratory,
                "gki_is_changed": "gki_factor" in family.active_coordinates,
                "kir_rectification_is_changed": any("rectification" in name for name in family.active_coordinates),
                "rectification_search_policy": (
                    "bidirectional_about_identity_with_reduced_inward_anchor"
                    if any("rectification" in name for name in family.active_coordinates)
                    else "not_active"
                ),
                "rectification_probe_definition": (
                    "gate(-20mV)/gate(+20mV); larger means stronger inward rectification at probe"
                    if any("rectification" in name for name in family.active_coordinates)
                    else "not_applicable"
                ),
                "shared_across_DH_like_and_VH_like_sources": True,
                "baseline_regional_identity_is_defined_pre_perturbation": True,
                "molecular_specificity_claim": "reduced_model_hypothesis_not_direct_drug_binding",
            }
        )
    return pd.DataFrame(rows)


def _stable_seed(text: str, base: int) -> int:
    digest = hashlib.sha256(text.encode()).digest()
    return int(base + int.from_bytes(digest[:4], "little")) % (2**32 - 1)


def _bounds(cfg: Stage31Config, coordinate: str) -> tuple[float, float]:
    return {
        "Pkgap_factor": cfg.operator_pkgap_factor_bounds,
        "alpha_s_factor": cfg.operator_alpha_s_factor_bounds,
        "rho_alpha_factor": cfg.operator_rho_alpha_factor_bounds,
        "gate_midpoint_shift_mM": cfg.operator_gate_midpoint_shift_bounds_mM,
        "gate_slope_factor": cfg.operator_gate_slope_factor_bounds,
        "gki_factor": cfg.operator_gki_factor_bounds,
        "kir_rectification_slope_factor": cfg.operator_kir_rectification_slope_factor_bounds,
        "kir_rectification_shift_mV": cfg.operator_kir_rectification_shift_bounds_mV,
    }[coordinate]


def _anchor(cfg: Stage31Config, coordinate: str) -> float:
    return {
        "Pkgap_factor": cfg.anchor_pkgap_factor,
        "alpha_s_factor": cfg.anchor_alpha_s_factor,
        "rho_alpha_factor": cfg.anchor_rho_alpha_factor,
        "gate_midpoint_shift_mM": cfg.anchor_gate_midpoint_shift_mM,
        "gate_slope_factor": cfg.anchor_gate_slope_factor,
        "gki_factor": cfg.anchor_gki_factor,
        "kir_rectification_slope_factor": cfg.anchor_kir_rectification_slope_factor,
        "kir_rectification_shift_mV": cfg.anchor_kir_rectification_shift_mV,
    }[coordinate]


def _map_unit(value: float, lower: float, upper: float, coordinate: str) -> float:
    if coordinate in {
        "Pkgap_factor",
        "alpha_s_factor",
        "rho_alpha_factor",
        "gate_slope_factor",
        "gki_factor",
        "kir_rectification_slope_factor",
    } and lower > 0:
        return float(math.exp(math.log(lower) + value * (math.log(upper) - math.log(lower))))
    return float(lower + value * (upper - lower))


def operator_points_screen(cfg: Stage31Config, family: SharedOperatorFamily, n_points: int) -> pd.DataFrame:
    dimension = len(family.active_coordinates)
    m = int(math.ceil(math.log2(max(1, int(n_points)))))
    sampler = qmc.Sobol(d=dimension, scramble=True, seed=_stable_seed(family.name, cfg.random_seed))
    unit = sampler.random_base2(m=m)[: int(n_points)]
    rows = []
    for order, sample in enumerate(unit):
        row = dict(IDENTITY_POINT)
        for coordinate, value in zip(family.active_coordinates, sample):
            row[coordinate] = _map_unit(float(value), *_bounds(cfg, coordinate), coordinate)
        row.update(
            {
                "operator_family": family.name,
                "target_condition": family.target_condition,
                "operator_hypothesis_class": family.hypothesis_class,
                "operator_exploratory": family.exploratory,
                "operator_phase": "screen",
                "operator_point_type": "sobol",
                "operator_point_order": order,
            }
        )
        rows.append(row)
    identity = dict(IDENTITY_POINT)
    identity.update(
        {
            "operator_family": family.name,
            "target_condition": family.target_condition,
            "operator_hypothesis_class": family.hypothesis_class,
            "operator_exploratory": family.exploratory,
            "operator_phase": "screen",
            "operator_point_type": "no_change",
            "operator_point_order": -2,
        }
    )
    anchor = dict(IDENTITY_POINT)
    for coordinate in family.active_coordinates:
        anchor[coordinate] = _anchor(cfg, coordinate)
    anchor.update(
        {
            "operator_family": family.name,
            "target_condition": family.target_condition,
            "operator_hypothesis_class": family.hypothesis_class,
            "operator_exploratory": family.exploratory,
            "operator_phase": "screen",
            "operator_point_type": "biological_anchor",
            "operator_point_order": -1,
        }
    )
    frame = pd.DataFrame([identity, anchor, *rows]).drop_duplicates(list(IDENTITY_POINT)).reset_index(drop=True)
    frame["operator_point_id"] = [f"{family.name}:screen:{index:04d}" for index in range(len(frame))]
    return frame


def operator_points_refine(
    cfg: Stage31Config,
    family: SharedOperatorFamily,
    seeds: pd.DataFrame,
    n_points: int,
) -> pd.DataFrame:
    family_seeds = seeds[seeds["operator_family"].eq(family.name)].copy()
    if family_seeds.empty:
        raise RuntimeError(f"No Stage-3.2 refinement seeds for {family.name}.")
    rows = []
    per_seed = max(1, int(math.ceil(n_points / len(family_seeds))))
    for seed_number, (_, seed) in enumerate(family_seeds.iterrows()):
        dimension = len(family.active_coordinates)
        m = int(math.ceil(math.log2(per_seed)))
        sampler = qmc.Sobol(
            d=dimension,
            scramble=True,
            seed=_stable_seed(f"{family.name}|{seed_number}", cfg.random_seed),
        )
        unit = sampler.random_base2(m=m)[:per_seed]
        for sample in unit:
            row = dict(IDENTITY_POINT)
            for coordinate, value in zip(family.active_coordinates, sample):
                low, high = _bounds(cfg, coordinate)
                center = float(seed[coordinate])
                if coordinate in {
                    "Pkgap_factor",
                    "alpha_s_factor",
                    "rho_alpha_factor",
                    "gate_slope_factor",
                    "gki_factor",
                    "kir_rectification_slope_factor",
                } and low > 0:
                    log_low = math.log(low)
                    log_high = math.log(high)
                    center_log = math.log(max(center, 1e-12))
                    half = 0.15 * (log_high - log_low)
                    local_low = max(log_low, center_log - half)
                    local_high = min(log_high, center_log + half)
                    row[coordinate] = math.exp(local_low + float(value) * (local_high - local_low))
                else:
                    half = 0.15 * (high - low)
                    local_low = max(low, center - half)
                    local_high = min(high, center + half)
                    row[coordinate] = local_low + float(value) * (local_high - local_low)
            row.update(
                {
                    "operator_family": family.name,
                    "target_condition": family.target_condition,
                    "operator_hypothesis_class": family.hypothesis_class,
                    "operator_exploratory": family.exploratory,
                    "operator_phase": "refine",
                    "operator_point_type": "local_sobol",
                    "refinement_seed_point_id": str(seed.get("operator_point_id", "")),
                }
            )
            rows.append(row)
    frame = pd.DataFrame(rows).drop_duplicates(list(IDENTITY_POINT)).head(int(n_points)).reset_index(drop=True)
    frame["operator_point_id"] = [f"{family.name}:refine:{index:04d}" for index in range(len(frame))]
    return frame


RECTIFICATION_PROBE_INWARD_DRIVING_FORCE_MV = -20.0
RECTIFICATION_PROBE_OUTWARD_DRIVING_FORCE_MV = 20.0


def kir_rectification_gate(driving_force_mV: float, slope_mV: float, shift_mV: float) -> float:
    """Return the dimensionless Kir rectification gate at a probe driving force."""
    slope = max(float(slope_mV), 1e-9)
    exponent = (float(driving_force_mV) - float(shift_mV)) / slope
    exponent = float(np.clip(exponent, -700.0, 700.0))
    return float(1.0 / (1.0 + math.exp(exponent)))


def kir_rectification_probe_ratio(slope_mV: float, shift_mV: float) -> float:
    """Heuristic inward/outward preference at -20 and +20 mV driving force.

    A larger ratio indicates stronger inward rectification at these fixed probes.
    The metric is an audit aid, not a replacement for trajectory-level Kir current.
    """
    inward = kir_rectification_gate(
        RECTIFICATION_PROBE_INWARD_DRIVING_FORCE_MV, slope_mV, shift_mV
    )
    outward = kir_rectification_gate(
        RECTIFICATION_PROBE_OUTWARD_DRIVING_FORCE_MV, slope_mV, shift_mV
    )
    return float(inward / max(outward, 1e-12))


def kir_rectification_probe_direction(
    base_ratio: float, result_ratio: float, tolerance_log10: float = 0.02
) -> str:
    """Classify the probe-ratio change without assuming parameter-sign direction."""
    if not np.isfinite(base_ratio) or not np.isfinite(result_ratio) or base_ratio <= 0 or result_ratio <= 0:
        return "undefined_rectification_change"
    change = math.log10(result_ratio / base_ratio)
    if change < -abs(float(tolerance_log10)):
        return "reduced_inward_rectification_at_probe"
    if change > abs(float(tolerance_log10)):
        return "strengthened_inward_rectification_at_probe"
    return "near_identity_rectification_at_probe"


def apply_operator(base: Mapping, point: Mapping) -> dict:
    row = dict(base)
    base_rect_slope = float(row.get("kir_rectification_slope_mV", 19.2))
    base_rect_shift = float(row.get("kir_rectification_shift_mV", 0.0))
    row = set_coordinate(
        row,
        "Pkgap",
        max(coordinate_value(row, "Pkgap") * float(point.get("Pkgap_factor", 1.0)), 1e-15),
    )
    if not math.isclose(float(point.get("alpha_s_factor", 1.0)), 1.0):
        row = set_coordinate(
            row,
            "alpha_s",
            max(coordinate_value(row, "alpha_s") * float(point["alpha_s_factor"]), 1e-15),
        )
    if not math.isclose(float(point.get("rho_alpha_factor", 1.0)), 1.0):
        row = set_coordinate(
            row,
            "rho_alpha",
            max(coordinate_value(row, "rho_alpha") * float(point["rho_alpha_factor"]), 1e-15),
        )
    if not math.isclose(float(point.get("gate_midpoint_shift_mM", 0.0)), 0.0):
        row = set_coordinate(
            row,
            "gate_midpoint_mM",
            coordinate_value(row, "gate_midpoint_mM") + float(point["gate_midpoint_shift_mM"]),
        )
    if not math.isclose(float(point.get("gate_slope_factor", 1.0)), 1.0):
        row = set_coordinate(
            row,
            "gate_midpoint_slope_per_mM",
            max(
                coordinate_value(row, "gate_midpoint_slope_per_mM")
                * float(point["gate_slope_factor"]),
                1e-15,
            ),
        )
    row["gki"] = max(float(row.get("gki", 1.0)) * float(point.get("gki_factor", 1.0)), 0.0)
    row["kir_rectification_slope_mV"] = max(
        base_rect_slope * float(point.get("kir_rectification_slope_factor", 1.0)), 1e-6
    )
    row["kir_rectification_shift_mV"] = (
        base_rect_shift + float(point.get("kir_rectification_shift_mV", 0.0))
    )
    return row


def _base_metrics(source: Mapping) -> dict:
    names = (
        "stim_log10_Q_Kir",
        "stim_log10_Q_gap_electrical",
        "stim_current_log10_kir_over_gap",
        "stim_log10_local_uptake_over_spatial_export",
        "stim_dKs_activation_score",
        "stim_gate_mean",
        "stim_gate_end",
        "stim_lag_dKs_vs_Igap_s",
        "stim_voltage_coupling_fraction",
        "stim_kir_current_fraction",
        "stim_mean_Va_minus_EK",
    )
    return {name: source.get(name, np.nan) for name in names}


def simulate_point(source: pd.Series, point: pd.Series, cfg: Stage31Config, registry) -> dict:
    transformed = apply_operator(source.to_dict(), point.to_dict())
    current = int(source["current_na"])
    target = str(point["target_condition"]).upper()
    expected_region = str(source["baseline_expected_region"]).upper()
    record = {
        "configuration_id": str(source["configuration_id"]),
        "source_current_na": current,
        "target_current_na": current,
        "baseline_expected_region": expected_region,
        "baseline_source_phenotype": str(source.get("baseline_source_phenotype", "")),
        "source_origin": str(source.get("source_origin", "")),
        "source_parent_configuration_id": str(source.get("source_parent_configuration_id", "")),
        "source_rank_within_current_region": source.get("source_rank_within_current_region", np.nan),
        "target_condition": target,
        "base_objective": source.get("objective", np.nan),
        "base_DH_directional_fraction": source.get("baseline_DH_directional_fraction", np.nan),
        "base_VH_directional_fraction": source.get("baseline_VH_directional_fraction", np.nan),
        "base_spatial_readiness_score": source.get("baseline_spatial_readiness_score", np.nan),
        "base_mechanistic_mode": source.get("baseline_mechanistic_mode", ""),
        "base_gki": float(source.get("gki", np.nan)),
        "base_Pkgap": coordinate_value(source, "Pkgap"),
        "base_alpha_s": coordinate_value(source, "alpha_s"),
        "base_rho_alpha": coordinate_value(source, "rho_alpha"),
        "base_gate_midpoint_mM": coordinate_value(source, "gate_midpoint_mM"),
        "base_gate_midpoint_slope_per_mM": coordinate_value(source, "gate_midpoint_slope_per_mM"),
        "base_kir_rectification_slope_mV": float(source.get("kir_rectification_slope_mV", 19.2)),
        "base_kir_rectification_shift_mV": float(source.get("kir_rectification_shift_mV", 0.0)),
        **point.to_dict(),
    }
    base_rectification_probe_ratio = kir_rectification_probe_ratio(
        float(source.get("kir_rectification_slope_mV", 19.2)),
        float(source.get("kir_rectification_shift_mV", 0.0)),
    )
    result_rectification_probe_ratio = kir_rectification_probe_ratio(
        float(transformed.get("kir_rectification_slope_mV", 19.2)),
        float(transformed.get("kir_rectification_shift_mV", 0.0)),
    )
    record["base_kir_rectification_probe_ratio"] = base_rectification_probe_ratio
    record["result_kir_rectification_probe_ratio"] = result_rectification_probe_ratio
    record["kir_rectification_probe_log10_ratio_change"] = float(
        math.log10(result_rectification_probe_ratio / base_rectification_probe_ratio)
    ) if base_rectification_probe_ratio > 0 and result_rectification_probe_ratio > 0 else np.nan
    record["kir_rectification_probe_direction"] = kir_rectification_probe_direction(
        base_rectification_probe_ratio, result_rectification_probe_ratio
    )
    try:
        options = options_from_row(transformed)
        if cfg.operator_safe_integrator:
            sim = simulate_variant_safe(
                transformed,
                options,
                experiment=target,
                current_na=current,
                dt_ms=cfg.operator_dt_ms,
                max_nfev=cfg.safe_integrator_max_nfev,
            )
        else:
            with simulation_timeout(cfg.operator_timeout_s):
                sim = simulate_variant(
                    transformed,
                    options,
                    experiment=target,
                    current_na=current,
                    dt_ms=cfg.operator_dt_ms,
                )
        features = trace_features(sim, target)
        metrics = trajectory_metrics(sim, target, current)
        record.update({f"feature__{key}": value for key, value in features.items()})
        record.update(score_regions(features, registry, target, current))
        record.update({name: metrics.get(name, np.nan) for name in metrics})
        record["joint_accepted"] = bool(record.get("DH_accepted", False) and record.get("VH_accepted", False))
        record["joint_normalized_distance"] = max(
            float(record.get("DH_normalized_distance", np.nan)),
            float(record.get("VH_normalized_distance", np.nan)),
        ) if np.isfinite(record.get("DH_normalized_distance", np.nan)) and np.isfinite(record.get("VH_normalized_distance", np.nan)) else np.nan
        record.update(
            regional_specificity(
                bool(record.get("DH_accepted", False)),
                bool(record.get("VH_accepted", False)),
                float(record.get("DH_normalized_distance", np.nan)),
                float(record.get("VH_normalized_distance", np.nan)),
                expected_region,
                cfg.regional_closeness_margin,
            )
        )
        record.update(
            post_operator_direction_scores(
                source.to_dict(),
                transformed,
                _base_metrics(source),
                metrics,
                target,
            )
        )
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
        record["result_kir_rectification_slope_mV"] = float(transformed.get("kir_rectification_slope_mV", 19.2))
        record["result_kir_rectification_shift_mV"] = float(transformed.get("kir_rectification_shift_mV", 0.0))
        for parameter in (
            "gki", "pk", "d", "gs", "gt", "zth", "zs", "hill_coefficient", "K_d",
            "eps", "eps_middle", "K_bath_value_middle", "gl_a", "Va_s", "Va_l", "ca", "w_a", "wo",
        ):
            record[f"result_raw__{parameter}"] = transformed.get(parameter, np.nan)
    except Exception as exc:
        record.update(
            {
                "simulation_ok": False,
                "error": f"{type(exc).__name__}: {exc}",
                "regional_specificity_class": "simulation_failed",
                "expected_region_accepted": False,
                "other_region_accepted": False,
                "joint_accepted": False,
            }
        )
    return record


def _checkpoint_name(profile: str, phase: str, source_id: str, family: str) -> str:
    token = hashlib.sha256(f"{profile}|{phase}|{source_id}|{family}".encode()).hexdigest()[:24]
    return f"shared_operator_{token}.pkl.gz"


def _combine_checkpoints(checkpoint_dir: Path, output_path: Path, profile: str, phase: str) -> tuple[int, pd.DataFrame]:
    frames = []
    manifest_rows = []
    for path in sorted(checkpoint_dir.glob("shared_operator_*.pkl.gz")):
        frame = pd.read_pickle(path, compression="gzip")
        if frame.empty:
            continue
        if str(frame.iloc[0].get("run_profile", "")) != profile or str(frame.iloc[0].get("operator_phase", "")) != phase:
            continue
        frames.append(frame)
        manifest_rows.append(
            {
                "checkpoint_path": str(path),
                "configuration_id": str(frame.iloc[0].get("configuration_id", "")),
                "operator_family": str(frame.iloc[0].get("operator_family", "")),
                "target_condition": str(frame.iloc[0].get("target_condition", "")),
                "baseline_expected_region": str(frame.iloc[0].get("baseline_expected_region", "")),
                "n_rows": int(len(frame)),
                "n_failed": int((~frame["simulation_ok"].fillna(False)).sum()),
            }
        )
    if not frames:
        pd.DataFrame().to_csv(output_path, index=False, compression="gzip")
        return 0, pd.DataFrame(manifest_rows)
    # Checkpoint frames from different operator families can contain slightly
    # different post-operator audit columns. Build a stable union schema before
    # streaming the combined CSV so every row has the same number and order of
    # fields.
    ordered_columns: list[str] = []
    seen_columns: set[str] = set()
    for frame in frames:
        for column in frame.columns:
            if column not in seen_columns:
                seen_columns.add(column)
                ordered_columns.append(column)

    first_header = True
    rows = 0
    with gzip.open(output_path, "wt", encoding="utf-8") as handle:
        for frame in frames:
            normalized = frame.reindex(columns=ordered_columns)
            normalized.to_csv(handle, index=False, header=first_header)
            first_header = False
            rows += len(normalized)
    return rows, pd.DataFrame(manifest_rows)


def run_shared_operators(
    cfg: Stage31Config,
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
    start = time.time()
    paths = ensure_output_tree(cfg)
    source_path = paths["stage31_tables"] / "stage31_source_library.csv"
    if not source_path.exists():
        raise FileNotFoundError("Run select_stage31_sources.py first.")
    sources = pd.read_csv(source_path, low_memory=False)
    sources = sources[sources["baseline_expected_region"].isin(["DH", "VH"])].copy()
    if profile == "pilot":
        sources = sources[pd.to_numeric(sources["current_na"], errors="coerce").eq(cfg.operator_pilot_current_na)]
        sources = (
            sources.sort_values(["baseline_expected_region", "source_rank_within_current_region"])
            .groupby("baseline_expected_region", group_keys=False)
            .head(cfg.operator_pilot_sources_per_region)
        )
    if limit_sources is not None:
        sources = sources.head(int(limit_sources))
    if not set(sources["baseline_expected_region"]) >= {"DH", "VH"}:
        raise RuntimeError("Stage-3.2 requires both DH-like and VH-like source groups.")

    families = list(FAMILIES)
    if limit_families is not None:
        families = families[: int(limit_families)]
    family_registry(cfg).to_csv(paths["stage32_tables"] / "stage32_shared_operator_family_registry.csv", index=False)
    registry = load_registry(cfg)

    if phase == "screen":
        n_points = cfg.operator_sobol_points_pilot if profile == "pilot" else cfg.operator_sobol_points_full
        points_by_family = {family.name: operator_points_screen(cfg, family, n_points) for family in families}
    else:
        seed_path = paths["stage32_tables"] / f"stage32_operator_refinement_seeds_{profile}.csv"
        if not seed_path.exists():
            raise FileNotFoundError(f"Run postprocess_stage32.py --phase screen first: {seed_path}")
        seeds = pd.read_csv(seed_path)
        points_by_family = {
            family.name: operator_points_refine(cfg, family, seeds, cfg.operator_local_refine_points)
            for family in families
        }
    pd.concat(points_by_family.values(), ignore_index=True).to_csv(
        paths["stage32_tables"] / f"stage32_operator_points_{profile}_{phase}.csv", index=False
    )

    checkpoint_dir = paths["stage32_checkpoints"] / "operators"
    checkpoint_dir.mkdir(parents=True, exist_ok=True)
    total_jobs = len(sources) * len(families)
    completed = 0
    new_failures = 0
    for source_number, (_, source) in enumerate(sources.iterrows(), 1):
        for family_number, family in enumerate(families, 1):
            checkpoint = checkpoint_dir / _checkpoint_name(profile, phase, str(source["configuration_id"]), family.name)
            if resume and checkpoint.exists():
                completed += 1
                continue
            frame = pd.DataFrame(
                [simulate_point(source, point, cfg, registry) for _, point in points_by_family[family.name].iterrows()]
            )
            frame["run_profile"] = profile
            frame.to_pickle(checkpoint, compression="gzip")
            failures = int((~frame["simulation_ok"].fillna(False)).sum())
            new_failures += failures
            completed += 1
            print(
                f"stage32 operators {profile}/{phase}: job {completed}/{total_jobs} | "
                f"source {source_number}/{len(sources)} {source['baseline_expected_region']} | "
                f"family {family_number}/{len(families)} {family.name} | rows={len(frame)} | "
                f"expected-pass={int(frame['expected_region_accepted'].fillna(False).sum())} | failed={failures}",
                flush=True,
            )

    output_path = paths["stage32_tables"] / f"stage32_shared_operator_predictions_{profile}_{phase}.csv.gz"
    n_rows, manifest = _combine_checkpoints(checkpoint_dir, output_path, profile, phase)
    manifest.to_csv(paths["stage32_tables"] / f"stage32_operator_checkpoint_manifest_{profile}_{phase}.csv", index=False)
    summary = {
        "pipeline_version": "3.2.2-bidirectional-rectification",
        "stage": "operators",
        "run_profile": profile,
        "operator_phase": phase,
        "runtime_seconds": time.time() - start,
        "n_sources": int(len(sources)),
        "n_DH_like_sources": int(sources["baseline_expected_region"].eq("DH").sum()),
        "n_VH_like_sources": int(sources["baseline_expected_region"].eq("VH").sum()),
        "n_families": int(len(families)),
        "n_source_family_jobs": int(total_jobs),
        "n_prediction_rows": int(n_rows),
        "n_new_simulation_failures": int(new_failures),
        "same_operator_is_applied_to_both_source_phenotypes": True,
        "state_dependent_regression_operator_is_not_primary": True,
    }
    write_summary(paths["stage32_root"] / f"stage32_operator_{profile}_{phase}_summary.json", summary)
    return summary
