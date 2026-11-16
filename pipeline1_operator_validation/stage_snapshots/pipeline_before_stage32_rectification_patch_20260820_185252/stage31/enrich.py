from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Mapping
import hashlib
import math
import time

import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from scipy.stats import qmc

from astrodeg.metrics import trajectory_metrics
from astrodeg.operators import score_regions, simulation_timeout, trace_features
from stage3.coordinates import EFFECTIVE_DISTANCE_COORDS, add_effective_coordinates, coordinate_value, set_coordinate
from stage3.distances import standardize

from .config import Stage31Config
from .io import ensure_output_tree, load_registry, source_paths, write_summary
from .model_variant import VariantModelOptions, options_from_row, simulate_variant, simulate_variant_safe
from .phenotype import add_source_phenotype_scores


@dataclass(frozen=True)
class SynthesisFamily:
    name: str
    active_coordinates: tuple[str, ...]
    interpretation: str
    exploratory: bool = False


BASE_FAMILIES = (
    SynthesisFamily(
        "alphaS_Pkgap_gate",
        ("Pkgap_factor", "alpha_s_factor", "gate_midpoint_shift_mM", "gate_slope_factor"),
        "Increase available gap permeability and spatial conversion while moving recruitment earlier.",
    ),
    SynthesisFamily(
        "rhoAlpha_Pkgap_gate",
        ("Pkgap_factor", "rho_alpha_factor", "gate_midpoint_shift_mM", "gate_slope_factor"),
        "Increase relative spatial conversion and gap permeability while moving recruitment earlier.",
    ),
    SynthesisFamily(
        "alphaS_Pkgap_gate_rectification",
        (
            "Pkgap_factor",
            "alpha_s_factor",
            "gate_midpoint_shift_mM",
            "gate_slope_factor",
            "kir_rectification_slope_factor",
            "kir_rectification_shift_mV",
        ),
        "Primary spatial enrichment plus exploratory Kir-rectification changes with gki held fixed.",
        exploratory=True,
    ),
    SynthesisFamily(
        "rhoAlpha_Pkgap_gate_rectification",
        (
            "Pkgap_factor",
            "rho_alpha_factor",
            "gate_midpoint_shift_mM",
            "gate_slope_factor",
            "kir_rectification_slope_factor",
            "kir_rectification_shift_mV",
        ),
        "Relative spatial enrichment plus exploratory Kir-rectification changes with gki held fixed.",
        exploratory=True,
    ),
    SynthesisFamily(
        "alphaS_Pkgap_gate_gki_test",
        ("Pkgap_factor", "alpha_s_factor", "gate_midpoint_shift_mM", "gate_slope_factor", "gki_factor"),
        "Sensitivity branch that allows lower gki while enriching spatial recruitment.",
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


def active_families(cfg: Stage31Config) -> tuple[SynthesisFamily, ...]:
    families = []
    for family in BASE_FAMILIES:
        if "rectification" in family.name and not cfg.enrichment_include_rectification_test:
            continue
        if "gki_test" in family.name and not cfg.enrichment_include_gki_reduction_test:
            continue
        families.append(family)
    return tuple(families)


def family_registry(cfg: Stage31Config) -> pd.DataFrame:
    bounds = {
        "Pkgap_factor": cfg.synthesis_pkgap_factor_bounds,
        "alpha_s_factor": cfg.synthesis_alpha_s_factor_bounds,
        "rho_alpha_factor": cfg.synthesis_rho_alpha_factor_bounds,
        "gate_midpoint_shift_mM": cfg.synthesis_gate_midpoint_shift_bounds_mM,
        "gate_slope_factor": cfg.synthesis_gate_slope_factor_bounds,
        "gki_factor": cfg.synthesis_gki_factor_bounds,
        "kir_rectification_slope_factor": cfg.synthesis_kir_rectification_slope_factor_bounds,
        "kir_rectification_shift_mV": cfg.synthesis_kir_rectification_shift_bounds_mV,
    }
    return pd.DataFrame(
        [
            {
                "synthesis_family": family.name,
                "active_coordinates": ",".join(family.active_coordinates),
                "number_of_free_dimensions": len(family.active_coordinates),
                "coordinate_bounds": str({name: bounds[name] for name in family.active_coordinates}),
                "interpretation": family.interpretation,
                "exploratory": family.exploratory,
                "gki_is_fixed": "gki_factor" not in family.active_coordinates,
                "rectification_is_modified": any("rectification" in name for name in family.active_coordinates),
            }
            for family in active_families(cfg)
        ]
    )


def _stable_seed(text: str, base: int) -> int:
    digest = hashlib.sha256(text.encode()).digest()
    return int(base + int.from_bytes(digest[:4], "little")) % (2**32 - 1)


def _bounds(cfg: Stage31Config, coordinate: str) -> tuple[float, float]:
    return {
        "Pkgap_factor": cfg.synthesis_pkgap_factor_bounds,
        "alpha_s_factor": cfg.synthesis_alpha_s_factor_bounds,
        "rho_alpha_factor": cfg.synthesis_rho_alpha_factor_bounds,
        "gate_midpoint_shift_mM": cfg.synthesis_gate_midpoint_shift_bounds_mM,
        "gate_slope_factor": cfg.synthesis_gate_slope_factor_bounds,
        "gki_factor": cfg.synthesis_gki_factor_bounds,
        "kir_rectification_slope_factor": cfg.synthesis_kir_rectification_slope_factor_bounds,
        "kir_rectification_shift_mV": cfg.synthesis_kir_rectification_shift_bounds_mV,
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


def synthesis_points(cfg: Stage31Config, family: SynthesisFamily, n_points: int) -> pd.DataFrame:
    dimension = len(family.active_coordinates)
    m = int(math.ceil(math.log2(max(1, int(n_points)))))
    sampler = qmc.Sobol(d=dimension, scramble=True, seed=_stable_seed(family.name, cfg.random_seed))
    samples = sampler.random_base2(m=m)[: int(n_points)]
    rows = []
    for order, sample in enumerate(samples):
        row = dict(IDENTITY_POINT)
        for coordinate, value in zip(family.active_coordinates, sample):
            row[coordinate] = _map_unit(float(value), *_bounds(cfg, coordinate), coordinate)
        row.update(
            {
                "synthesis_family": family.name,
                "synthesis_point_type": "sobol",
                "synthesis_point_order": order,
            }
        )
        rows.append(row)
    identity = dict(IDENTITY_POINT)
    identity.update(
        {
            "synthesis_family": family.name,
            "synthesis_point_type": "no_change",
            "synthesis_point_order": -1,
        }
    )
    frame = pd.DataFrame([identity, *rows]).drop_duplicates(list(IDENTITY_POINT)).reset_index(drop=True)
    frame["synthesis_point_id"] = [f"{family.name}:{index:04d}" for index in range(len(frame))]
    return frame


def apply_synthesis(base: Mapping, point: Mapping) -> dict:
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
        base_rect_slope * float(point.get("kir_rectification_slope_factor", 1.0)),
        1e-6,
    )
    row["kir_rectification_shift_mV"] = (
        base_rect_shift + float(point.get("kir_rectification_shift_mV", 0.0))
    )
    return row


def _select_parents(pool: pd.DataFrame, cfg: Stage31Config) -> pd.DataFrame:
    selected_rows = []
    for current, group0 in pool.groupby("current_na", sort=True):
        group = add_effective_coordinates(group0.copy()).reset_index(drop=True)
        group["_priority"] = (
            pd.to_numeric(group["baseline_spatial_readiness_score"], errors="coerce").fillna(0.0)
            + pd.to_numeric(group["baseline_VH_directional_fraction"], errors="coerce").fillna(0.0)
            + group["baseline_recruitment_active"].fillna(False).astype(float)
            - 0.25 * pd.to_numeric(group.get("pooled_normalized_distance", 1.0), errors="coerce").fillna(1.0)
        )
        group = group.sort_values(["_priority", "objective"], ascending=[False, True]).reset_index(drop=True)
        candidate_count = min(len(group), max(cfg.enrichment_parent_sources_per_current * 5, cfg.enrichment_parent_sources_per_current))
        group = group.head(candidate_count).copy()
        if len(group) <= cfg.enrichment_parent_sources_per_current:
            selected_rows.append(group)
            continue
        matrix, _ = standardize(group, list(EFFECTIVE_DISTANCE_COORDS), clip=8.0)
        matrix = np.nan_to_num(matrix)
        selected = [0]
        while len(selected) < cfg.enrichment_parent_sources_per_current:
            remaining = [index for index in range(len(group)) if index not in selected]
            distances = cdist(matrix[remaining], matrix[selected]) / math.sqrt(max(matrix.shape[1], 1))
            min_distance = distances.min(axis=1)
            pick_position = int(np.argmax(min_distance))
            selected.append(remaining[pick_position])
        selected_rows.append(group.iloc[selected].copy())
    parents = pd.concat(selected_rows, ignore_index=True) if selected_rows else pd.DataFrame()
    parents["stage31_parent_rank"] = parents.groupby("current_na").cumcount() + 1
    return parents


def _candidate_id(parent: Mapping, family: str, point_id: str) -> str:
    text = f"{parent['configuration_id']}|{family}|{point_id}"
    token = hashlib.sha256(text.encode()).hexdigest()[:18]
    return f"SYNTH_{int(parent['current_na'])}nA_{token}"


def _simulate_candidate(parent: pd.Series, point: pd.Series, cfg: Stage31Config, registry) -> dict:
    transformed = apply_synthesis(parent.to_dict(), point.to_dict())
    current = int(parent["current_na"])
    record = {
        **transformed,
        "configuration_id": _candidate_id(parent, str(point["synthesis_family"]), str(point["synthesis_point_id"])),
        "source_origin": "stage31_mechanism_directed_synthesis",
        "source_parent_configuration_id": str(parent["configuration_id"]),
        "parent_source_origin": str(parent.get("source_origin", "")),
        "parent_baseline_source_phenotype": str(parent.get("baseline_source_phenotype", "")),
        "base_gki": float(parent.get("gki", np.nan)),
        "base_Pkgap": coordinate_value(parent, "Pkgap"),
        "base_alpha_s": coordinate_value(parent, "alpha_s"),
        "base_rho_alpha": coordinate_value(parent, "rho_alpha"),
        "base_gate_midpoint_mM": coordinate_value(parent, "gate_midpoint_mM"),
        "base_gate_midpoint_slope_per_mM": coordinate_value(parent, "gate_midpoint_slope_per_mM"),
        "base_kir_rectification_slope_mV": float(parent.get("kir_rectification_slope_mV", 19.2)),
        "base_kir_rectification_shift_mV": float(parent.get("kir_rectification_shift_mV", 0.0)),
        "experiment": "CONTROL",
        "current_na": current,
        **point.to_dict(),
    }
    try:
        options = options_from_row(record)
        if cfg.safe_integrator:
            sim = simulate_variant_safe(
                record,
                options,
                experiment="CONTROL",
                current_na=current,
                dt_ms=cfg.simulation_dt_ms,
                max_nfev=cfg.safe_integrator_max_nfev,
            )
        else:
            with simulation_timeout(cfg.simulation_timeout_s):
                sim = simulate_variant(
                    record,
                    options,
                    experiment="CONTROL",
                    current_na=current,
                    dt_ms=cfg.simulation_dt_ms,
                )
        features = trace_features(sim, "CONTROL")
        metrics = trajectory_metrics(sim, "CONTROL", current)
        record.update({f"feature__{key}": value for key, value in features.items()})
        record.update(score_regions(features, registry, "CONTROL", current))
        record.update(metrics)
        record["simulation_ok"] = bool(sim["physical"])
        record["error"] = ""
    except Exception as exc:
        record.update(
            {
                "simulation_ok": False,
                "physical_sanity_pass": False,
                "pooled_accepted": False,
                "error": f"{type(exc).__name__}: {exc}",
            }
        )
    return record


def _checkpoint_name(profile: str, parent_id: str, family: str) -> str:
    token = hashlib.sha256(f"{profile}|{parent_id}|{family}".encode()).hexdigest()[:22]
    return f"enrichment_{token}.pkl.gz"


def _shortlist(candidates: pd.DataFrame, cfg: Stage31Config) -> pd.DataFrame:
    accepted = candidates[
        candidates["simulation_ok"].fillna(False)
        & candidates["physical_sanity_pass"].fillna(False)
        & candidates["pooled_accepted"].fillna(False)
    ].copy()
    if accepted.empty:
        return accepted
    accepted["_strict"] = accepted["baseline_mechanistic_mode"].eq("STRICTLY_SPATIAL").astype(int)
    accepted["_vh"] = pd.to_numeric(accepted["baseline_VH_directional_fraction"], errors="coerce").fillna(0.0)
    accepted["_spatial"] = pd.to_numeric(accepted["baseline_spatial_readiness_score"], errors="coerce").fillna(0.0)
    accepted["_distance"] = pd.to_numeric(accepted["pooled_normalized_distance"], errors="coerce").fillna(np.inf)
    rows = []
    for current, group0 in accepted.groupby("current_na", sort=True):
        group = add_effective_coordinates(group0.copy()).sort_values(
            ["_strict", "_vh", "_spatial", "_distance"],
            ascending=[False, False, False, True],
        ).reset_index(drop=True)
        target = min(cfg.enrichment_structural_shortlist_per_current, len(group))
        if target == len(group):
            rows.append(group)
            continue
        matrix, _ = standardize(group, list(EFFECTIVE_DISTANCE_COORDS), clip=8.0)
        matrix = np.nan_to_num(matrix)
        selected = [0]
        while len(selected) < target:
            remaining = [i for i in range(len(group)) if i not in selected]
            distance = cdist(matrix[remaining], matrix[selected]) / math.sqrt(max(matrix.shape[1], 1))
            min_distance = distance.min(axis=1)
            priority = (
                0.60 * min_distance
                + 0.20 * group.loc[remaining, "_vh"].to_numpy(float)
                + 0.20 * group.loc[remaining, "_spatial"].to_numpy(float)
            )
            selected.append(remaining[int(np.argmax(priority))])
        rows.append(group.iloc[selected].copy())
    return pd.concat(rows, ignore_index=True).drop(columns=["_strict", "_vh", "_spatial", "_distance"], errors="ignore")


def run_enrichment(
    cfg: Stage31Config,
    profile: str,
    resume: bool = False,
    limit_parents: int | None = None,
    limit_families: int | None = None,
) -> dict:
    if profile not in {"pilot", "full"}:
        raise ValueError("profile must be pilot or full")
    start = time.time()
    paths = ensure_output_tree(cfg)
    registry = load_registry(cfg)
    baseline_path = paths["stage31_tables"] / "stage31_baseline_CONTROL_source_audit.csv"
    if not baseline_path.exists():
        raise FileNotFoundError("Run prepare_stage31.py first.")
    baseline = pd.read_csv(baseline_path, low_memory=False)
    crossfit_path = paths["stage31_tables"] / "stage31_crossfit_CONTROL_accepted.csv"
    crossfit = pd.read_csv(crossfit_path, low_memory=False) if crossfit_path.exists() and crossfit_path.stat().st_size > 1 else pd.DataFrame()
    pool = pd.concat([baseline, crossfit], ignore_index=True, sort=False).drop_duplicates("configuration_id")
    parents = _select_parents(pool, cfg)
    if profile == "pilot":
        parents = parents[pd.to_numeric(parents["current_na"], errors="coerce").eq(cfg.operator_pilot_current_na)]
        parents = parents.head(min(3, len(parents)))
    if limit_parents is not None:
        parents = parents.head(int(limit_parents))
    parents.to_csv(paths["stage31_tables"] / f"stage31_enrichment_parents_{profile}.csv", index=False)

    families = list(active_families(cfg))
    if limit_families is not None:
        families = families[: int(limit_families)]
    family_registry(cfg).to_csv(paths["stage31_tables"] / "stage31_synthesis_family_registry.csv", index=False)
    n_points = cfg.enrichment_sobol_points_pilot if profile == "pilot" else cfg.enrichment_sobol_points_full
    points_by_family = {family.name: synthesis_points(cfg, family, n_points) for family in families}
    pd.concat(points_by_family.values(), ignore_index=True).to_csv(
        paths["stage31_tables"] / f"stage31_synthesis_points_{profile}.csv", index=False
    )

    checkpoint_dir = paths["stage31_checkpoints"] / "enrichment"
    checkpoint_dir.mkdir(parents=True, exist_ok=True)
    total_jobs = len(parents) * len(families)
    completed = 0
    new_failures = 0
    for parent_number, (_, parent) in enumerate(parents.iterrows(), 1):
        for family_number, family in enumerate(families, 1):
            checkpoint = checkpoint_dir / _checkpoint_name(profile, str(parent["configuration_id"]), family.name)
            if resume and checkpoint.exists():
                completed += 1
                continue
            frame = pd.DataFrame(
                [_simulate_candidate(parent, point, cfg, registry) for _, point in points_by_family[family.name].iterrows()]
            )
            frame["run_profile"] = profile
            frame.to_pickle(checkpoint, compression="gzip")
            failures = int((~frame["simulation_ok"].fillna(False)).sum())
            new_failures += failures
            completed += 1
            print(
                f"enrichment {profile}: job {completed}/{total_jobs} | parent {parent_number}/{len(parents)} | "
                f"family {family_number}/{len(families)} {family.name} | rows={len(frame)} | "
                f"accepted={int(frame['pooled_accepted'].fillna(False).sum())} | failed={failures}",
                flush=True,
            )

    frames = []
    manifest = []
    requested_ids = set(parents["configuration_id"].astype(str))
    family_names = {family.name for family in families}
    for checkpoint in sorted(checkpoint_dir.glob("enrichment_*.pkl.gz")):
        frame = pd.read_pickle(checkpoint, compression="gzip")
        if frame.empty:
            continue
        if str(frame.iloc[0].get("source_parent_configuration_id", "")) not in requested_ids:
            continue
        if str(frame.iloc[0].get("synthesis_family", "")) not in family_names:
            continue
        if str(frame.iloc[0].get("run_profile", "")) != profile:
            continue
        frames.append(frame)
        manifest.append(
            {
                "checkpoint_path": str(checkpoint),
                "source_parent_configuration_id": str(frame.iloc[0]["source_parent_configuration_id"]),
                "synthesis_family": str(frame.iloc[0]["synthesis_family"]),
                "n_rows": int(len(frame)),
                "n_accepted": int(frame["pooled_accepted"].fillna(False).sum()),
                "n_failed": int((~frame["simulation_ok"].fillna(False)).sum()),
            }
        )
    predictions = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
    if not predictions.empty:
        predictions = predictions.drop_duplicates("configuration_id").reset_index(drop=True)
        predictions = add_source_phenotype_scores(
            predictions,
            source_paths(cfg)["stage3_phenotype_registry"],
            vh_fraction_threshold=cfg.source_vh_fraction_threshold,
            dh_fraction_threshold=cfg.source_dh_fraction_threshold,
            spatial_readiness_threshold=cfg.source_spatial_readiness_threshold,
            vh_proximal_threshold=cfg.source_vh_proximal_threshold,
            recruitment_quantile=cfg.source_recruitment_quantile,
        )
    predictions.to_csv(
        paths["stage31_tables"] / f"stage31_enrichment_predictions_{profile}.csv.gz",
        index=False,
        compression="gzip",
    )
    shortlist = _shortlist(predictions, cfg) if not predictions.empty else pd.DataFrame()
    shortlist.to_csv(paths["stage31_tables"] / f"stage31_enrichment_structural_shortlist_{profile}.csv", index=False)
    pd.DataFrame(manifest).to_csv(paths["stage31_tables"] / f"stage31_enrichment_checkpoint_manifest_{profile}.csv", index=False)

    summary = {
        "pipeline_version": "3.1.0-source-phenotype-completion",
        "stage": "enrichment",
        "run_profile": profile,
        "runtime_seconds": time.time() - start,
        "n_parents": int(len(parents)),
        "n_families": int(len(families)),
        "n_prediction_rows": int(len(predictions)),
        "n_CONTROL_accepted": int(predictions.get("pooled_accepted", pd.Series(dtype=bool)).fillna(False).sum()),
        "n_structural_shortlist": int(len(shortlist)),
        "n_new_simulation_failures": int(new_failures),
        "shortlist_phenotype_counts": {
            str(key): int(value)
            for key, value in shortlist.get("baseline_source_phenotype", pd.Series(dtype=object)).value_counts(dropna=False).items()
        },
    }
    write_summary(paths["stage31_root"] / f"stage31_enrichment_{profile}_summary.json", summary)
    return summary
