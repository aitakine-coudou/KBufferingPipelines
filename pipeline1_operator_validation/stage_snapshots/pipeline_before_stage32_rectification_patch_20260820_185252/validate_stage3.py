#!/usr/bin/env python3
from __future__ import annotations

import argparse
from pathlib import Path
import json

import numpy as np
import pandas as pd

from stage3.config import Stage3Config
from stage3.io import ensure_output_tree


def as_bool(series: pd.Series) -> pd.Series:
    return series.astype(str).str.strip().str.lower().isin(["true", "1", "1.0", "yes"])


def validate_prepare(tables: Path):
    ensemble = pd.read_csv(tables / "stage3_configuration_ensemble.csv")
    scopes = pd.read_csv(tables / "stage3_scope_manifest.csv")
    assert len(ensemble) == 3077
    assert ensemble["configuration_id"].nunique() == 3077
    assert ensemble["experiment"].eq("CONTROL").sum() == 1323
    assert len(scopes) == 4610
    print("PREPARE: PASS")


def validate_pairwise(tables: Path):
    pairs = pd.read_csv(tables / "pairwise_degeneracy_augmented_stage3.csv", usecols=[
        "configuration_a", "configuration_b", "dP_effective", "parameter_relation", "degeneracy_category"
    ])
    membership = pd.read_csv(tables / "configuration_category_membership.csv")
    prototype = pd.read_csv(tables / "prototype_counts_vs_parameter_radius.csv")
    assert len(pairs) == 577633
    assert not pairs["configuration_a"].eq(pairs["configuration_b"]).any()
    assert np.isfinite(pd.to_numeric(pairs["dP_effective"], errors="coerce")).all()
    assert not membership.empty and not prototype.empty
    print("PAIRWISE: PASS")


def validate_identifiability(tables: Path, require_complete: bool):
    sources = pd.read_csv(tables / "stage3_identifiability_source_manifest.csv")
    status = pd.read_csv(tables / "stage3_identifiability_status.csv")
    comparison = pd.read_csv(tables / "FIM_basis_comparison.csv")
    latent = pd.read_csv(tables / "mechanistic_sensitivities_all_coordinates.csv")
    observable = pd.read_csv(tables / "observable_sensitivities_all_coordinates.csv")
    full_fim = pd.read_csv(tables / "FIM_full11_eigenspectra.csv")
    scopes = pd.read_csv(tables / "stage3_scope_manifest.csv")

    assert status["status"].eq("success").all()
    assert (pd.to_numeric(comparison["rank_gt_1e-12"], errors="coerce") <= 7).all()
    assert not latent.empty and not observable.empty and not full_fim.empty

    completed_ids = set(status["configuration_id"].astype(str))
    expected_scopes = scopes[scopes["configuration_id"].astype(str).isin(completed_ids)]
    observed_scope_keys = full_fim[["configuration_id", "acceptance_scope"]].drop_duplicates()
    assert len(observed_scope_keys) == len(expected_scopes)

    if require_complete:
        assert status["configuration_id"].nunique() == sources["configuration_id"].nunique()
        source_ids = set(sources["configuration_id"].astype(str))
        expected_all_scopes = scopes[scopes["configuration_id"].astype(str).isin(source_ids)]
        assert len(observed_scope_keys) == len(expected_all_scopes)
        assert len(comparison) == 4 * len(expected_all_scopes)

    print(
        "IDENTIFIABILITY: PASS | "
        f"configurations={status['configuration_id'].nunique()} | "
        f"scope-specific FIMs={len(observed_scope_keys)}"
    )


def validate_sources(tables: Path):
    sources = pd.read_csv(tables / "operator_source_manifest_hierarchical_300.csv")
    assert len(sources) == 300
    assert sources["configuration_id"].nunique() == 300
    assert (sources.groupby("current_na").size() == 50).all()
    assert (sources.groupby(["current_na", "mechanism_neighbourhood"]).size() == 10).all()
    print("SOURCES: PASS")


def validate_operators(tables: Path, profile: str, phase: str):
    manifest = pd.read_csv(tables / f"operator_checkpoint_manifest_{profile}_{phase}.csv")
    prediction_path = tables / f"extended_operator_predictions_{profile}_{phase}.csv.gz"
    assert not manifest.empty
    assert manifest["n_rows"].gt(0).all()
    assert prediction_path.exists()

    predictions = pd.read_csv(prediction_path)
    assert len(predictions) == int(manifest["n_rows"].sum())
    key_columns = ["configuration_id", "operator_family", "operator_point_id"]
    assert not predictions.duplicated(key_columns).any()
    simulation_ok = as_bool(predictions["simulation_ok"])
    errors = predictions.get("error", pd.Series("", index=predictions.index)).fillna("").astype(str).str.strip()
    if profile == "pilot":
        assert simulation_ok.all()
        assert errors.eq("").all()
    print(
        f"OPERATORS {profile}/{phase}: PASS | rows={len(predictions)} | "
        f"failures={int((~simulation_ok).sum())}"
    )


def validate_final(tables: Path, profile: str):
    shared = pd.read_csv(tables / f"extended_operator_global_shared_best_{profile}_final.csv")
    cv = pd.read_csv(tables / "generalized_operator_cross_validation.csv")
    preferred = pd.read_csv(tables / "generalized_operator_preferred_families.csv")
    handoff = pd.read_csv(tables / "pipeline2_forward_model_manifest.csv")
    assert not shared.empty
    assert not cv.empty
    assert not preferred.empty
    assert not handoff.empty
    assert handoff["predicted_region"].isin(["DH", "VH"]).all()
    print("FINAL POSTPROCESS/HANDOFF: PASS")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", required=True)
    parser.add_argument("--stage", choices=["prepare", "pairwise", "identifiability", "sources", "operators", "final", "all"], default="all")
    parser.add_argument("--profile", choices=["pilot", "full"], default="pilot")
    parser.add_argument("--phase", choices=["screen", "refine"], default="screen")
    parser.add_argument("--require-complete", action="store_true")
    args = parser.parse_args()
    cfg = Stage3Config.load(args.config)
    tables = ensure_output_tree(cfg)["tables"]

    stages = ["prepare", "pairwise", "identifiability", "sources"] if args.stage == "all" else [args.stage]
    for stage in stages:
        if stage == "prepare": validate_prepare(tables)
        elif stage == "pairwise": validate_pairwise(tables)
        elif stage == "identifiability": validate_identifiability(tables, args.require_complete)
        elif stage == "sources": validate_sources(tables)
        elif stage == "operators": validate_operators(tables, args.profile, args.phase)
        elif stage == "final": validate_final(tables, args.profile)

    summary = {"stage": args.stage, "profile": args.profile, "status": "PASS"}
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
