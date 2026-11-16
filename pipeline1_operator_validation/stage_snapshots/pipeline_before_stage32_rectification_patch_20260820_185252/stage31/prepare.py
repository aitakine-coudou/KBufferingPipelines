from __future__ import annotations

import json
import time

import pandas as pd

from .config import Stage31Config
from .io import ensure_output_tree, load_stage3_ensemble, source_paths, write_source_hashes, write_summary
from .phenotype import add_source_phenotype_scores


def prepare_stage31(cfg: Stage31Config) -> dict:
    start = time.time()
    paths = ensure_output_tree(cfg)
    write_source_hashes(cfg, paths["stage31_tables"] / "stage31_source_hashes.csv")

    ensemble = load_stage3_ensemble(cfg)
    phenotype_registry = source_paths(cfg)["stage3_phenotype_registry"]
    control = ensemble[ensemble["experiment"].astype(str).str.upper().eq("CONTROL")].copy()
    control = add_source_phenotype_scores(
        control,
        phenotype_registry,
        vh_fraction_threshold=cfg.source_vh_fraction_threshold,
        dh_fraction_threshold=cfg.source_dh_fraction_threshold,
        spatial_readiness_threshold=cfg.source_spatial_readiness_threshold,
        vh_proximal_threshold=cfg.source_vh_proximal_threshold,
        recruitment_quantile=cfg.source_recruitment_quantile,
    )
    control["source_origin"] = "current_robust_CONTROL_ensemble"
    control["source_parent_configuration_id"] = control["configuration_id"]
    if "kir_rectification_slope_mV" in control.columns:
        control["kir_rectification_slope_mV"] = pd.to_numeric(
            control["kir_rectification_slope_mV"], errors="coerce"
        ).fillna(19.2)
    else:
        control["kir_rectification_slope_mV"] = 19.2
    if "kir_rectification_shift_mV" in control.columns:
        control["kir_rectification_shift_mV"] = pd.to_numeric(
            control["kir_rectification_shift_mV"], errors="coerce"
        ).fillna(0.0)
    else:
        control["kir_rectification_shift_mV"] = 0.0

    output = paths["stage31_tables"] / "stage31_baseline_CONTROL_source_audit.csv"
    control.to_csv(output, index=False)

    summary_table = (
        control.groupby(["current_na", "baseline_source_phenotype", "baseline_mechanistic_mode"], as_index=False)
        .agg(
            n_configurations=("configuration_id", "nunique"),
            median_control_normalized_distance=("pooled_normalized_distance", "median"),
            median_spatial_readiness=("baseline_spatial_readiness_score", "median"),
            median_VH_directional_fraction=("baseline_VH_directional_fraction", "median"),
            median_DH_directional_fraction=("baseline_DH_directional_fraction", "median"),
            recruitment_active_fraction=("baseline_recruitment_active", "mean"),
        )
        .sort_values(["current_na", "baseline_source_phenotype", "baseline_mechanistic_mode"])
    )
    summary_table.to_csv(paths["stage31_tables"] / "stage31_baseline_source_audit_summary.csv", index=False)

    summary = {
        "pipeline_version": "3.1.0-source-phenotype-completion",
        "stage": "prepare",
        "runtime_seconds": time.time() - start,
        "n_stage3_configurations": int(len(ensemble)),
        "n_robust_CONTROL_configurations": int(len(control)),
        "n_unique_CONTROL_configurations": int(control["configuration_id"].nunique()),
        "source_phenotype_counts": {
            str(key): int(value)
            for key, value in control["baseline_source_phenotype"].value_counts(dropna=False).items()
        },
        "mechanistic_mode_counts": {
            str(key): int(value)
            for key, value in control["baseline_mechanistic_mode"].value_counts(dropna=False).items()
        },
        "stage1_stage2_stage3_read_only": True,
        "baseline_phenotype_is_defined_before_perturbation": True,
    }
    write_summary(paths["stage31_root"] / "stage31_prepare_summary.json", summary)
    return summary
