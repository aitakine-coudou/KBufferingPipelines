#!/usr/bin/env python3
from __future__ import annotations

import argparse
from pathlib import Path
import json

import numpy as np
import pandas as pd

from stage31.config import Stage31Config
from stage31.io import ensure_output_tree


def _boolean(series: pd.Series) -> pd.Series:
    return series.astype(str).str.strip().str.lower().isin(["true", "1", "1.0", "yes"])


def validate_prepare(cfg: Stage31Config) -> dict:
    paths = ensure_output_tree(cfg)
    path = paths["stage31_tables"] / "stage31_baseline_CONTROL_source_audit.csv"
    if not path.exists():
        raise FileNotFoundError(path)
    frame = pd.read_csv(path, low_memory=False)
    required = {
        "configuration_id",
        "experiment",
        "current_na",
        "baseline_source_phenotype",
        "baseline_expected_region",
        "baseline_spatial_readiness_score",
        "baseline_DH_directional_fraction",
        "baseline_VH_directional_fraction",
    }
    missing = required - set(frame.columns)
    assert not missing, f"Missing baseline-audit columns: {sorted(missing)}"
    assert frame["configuration_id"].nunique() == len(frame)
    assert frame["experiment"].astype(str).str.upper().eq("CONTROL").all()
    assert sorted(frame["current_na"].astype(int).unique().tolist()) == [50, 75, 100, 125, 150, 175]
    result = {
        "stage": "prepare",
        "n_rows": int(len(frame)),
        "n_unique": int(frame["configuration_id"].nunique()),
        "phenotype_counts": frame["baseline_source_phenotype"].value_counts(dropna=False).to_dict(),
    }
    print(f"PREPARE: PASS | rows={len(frame)}")
    return result


def validate_crossfit(cfg: Stage31Config) -> dict:
    paths = ensure_output_tree(cfg)
    path = paths["stage31_tables"] / "stage31_crossfit_predictions.csv.gz"
    if not path.exists():
        raise FileNotFoundError(path)
    frame = pd.read_csv(path, low_memory=False)
    assert frame["configuration_id"].nunique() == len(frame)
    assert frame["experiment"].astype(str).str.upper().eq("CONTROL").all()
    failures = int((~_boolean(frame["simulation_ok"])).sum())
    accepted = int(_boolean(frame["pooled_accepted"]).sum())
    assert "baseline_source_phenotype" in frame.columns
    print(f"CROSSFIT: PASS | rows={len(frame)} | accepted={accepted} | failures={failures}")
    return {"stage": "crossfit", "n_rows": len(frame), "n_accepted": accepted, "n_failures": failures}


def validate_enrichment(cfg: Stage31Config, profile: str) -> dict:
    paths = ensure_output_tree(cfg)
    path = paths["stage31_tables"] / f"stage31_enrichment_predictions_{profile}.csv.gz"
    shortlist_path = paths["stage31_tables"] / f"stage31_enrichment_structural_shortlist_{profile}.csv"
    if not path.exists():
        raise FileNotFoundError(path)
    frame = pd.read_csv(path, low_memory=False)
    assert frame["configuration_id"].nunique() == len(frame)
    assert frame["experiment"].astype(str).str.upper().eq("CONTROL").all()
    required = {
        "synthesis_family",
        "source_parent_configuration_id",
        "pooled_normalized_distance",
        "baseline_spatial_readiness_score",
        "baseline_source_phenotype",
        "kir_rectification_slope_mV",
        "kir_rectification_shift_mV",
    }
    missing = required - set(frame.columns)
    assert not missing, f"Missing enrichment columns: {sorted(missing)}"
    rect = frame[frame["synthesis_family"].astype(str).str.contains("rectification", case=False, na=False)]
    if not rect.empty:
        assert np.allclose(
            pd.to_numeric(rect["gki"], errors="coerce"),
            pd.to_numeric(rect["base_gki"], errors="coerce"),
            equal_nan=False,
        ), "Rectification synthesis must hold gki fixed."
    if not shortlist_path.exists():
        raise FileNotFoundError(shortlist_path)
    shortlist = pd.read_csv(shortlist_path, low_memory=False)
    failures = int((~_boolean(frame["simulation_ok"])).sum())
    accepted = int(_boolean(frame["pooled_accepted"]).sum())
    print(
        f"ENRICHMENT {profile}: PASS | rows={len(frame)} | accepted={accepted} | "
        f"shortlist={len(shortlist)} | failures={failures}"
    )
    return {
        "stage": "enrichment",
        "profile": profile,
        "n_rows": len(frame),
        "n_accepted": accepted,
        "n_shortlist": len(shortlist),
        "n_failures": failures,
    }


def validate_structural(cfg: Stage31Config, profile: str, require_zero_errors: bool = False) -> dict:
    paths = ensure_output_tree(cfg)
    path = paths["stage31_tables"] / f"stage31_structural_validation_{profile}.csv"
    robust_path = paths["stage31_tables"] / f"stage31_structurally_robust_new_candidates_{profile}.csv"
    if not path.exists():
        raise FileNotFoundError(path)
    frame = pd.read_csv(path, low_memory=False)
    assert frame["configuration_id"].nunique() == len(frame)
    errors = frame.get("error", pd.Series("", index=frame.index)).fillna("").astype(str).str.strip().ne("")
    if require_zero_errors:
        assert errors.sum() == 0, frame.loc[errors, ["configuration_id", "error"]].to_string(index=False)
    if not robust_path.exists():
        raise FileNotFoundError(robust_path)
    robust = pd.read_csv(robust_path, low_memory=False)
    assert robust["configuration_id"].nunique() == len(robust)
    assert _boolean(robust["stage31_structural_robust"]).all()
    print(f"STRUCTURAL {profile}: PASS | rows={len(frame)} | robust={len(robust)} | errors={int(errors.sum())}")
    return {
        "stage": "structural",
        "profile": profile,
        "n_rows": len(frame),
        "n_robust": len(robust),
        "n_errors": int(errors.sum()),
    }


def validate_sources(cfg: Stage31Config) -> dict:
    paths = ensure_output_tree(cfg)
    path = paths["stage31_tables"] / "stage31_source_library.csv"
    coverage_path = paths["stage31_tables"] / "stage31_source_library_coverage.csv"
    if not path.exists():
        raise FileNotFoundError(path)
    frame = pd.read_csv(path, low_memory=False)
    assert frame["configuration_id"].nunique() == len(frame)
    assert set(frame["baseline_expected_region"]) == {"DH", "VH"}
    assert frame["experiment"].astype(str).str.upper().eq("CONTROL").all()
    assert frame["baseline_source_phenotype"].ne("AMBIGUOUS").all()
    if not coverage_path.exists():
        raise FileNotFoundError(coverage_path)
    coverage = pd.read_csv(coverage_path)
    shortages = int((coverage["shortage"] > 0).sum())
    print(
        f"SOURCES: PASS | rows={len(frame)} | DH={int(frame['baseline_expected_region'].eq('DH').sum())} | "
        f"VH={int(frame['baseline_expected_region'].eq('VH').sum())} | shortage-groups={shortages}"
    )
    return {
        "stage": "sources",
        "n_rows": len(frame),
        "n_DH": int(frame["baseline_expected_region"].eq("DH").sum()),
        "n_VH": int(frame["baseline_expected_region"].eq("VH").sum()),
        "n_shortage_groups": shortages,
    }


def validate_operators(cfg: Stage31Config, profile: str, phase: str) -> dict:
    paths = ensure_output_tree(cfg)
    path = paths["stage32_tables"] / f"stage32_shared_operator_predictions_{profile}_{phase}.csv.gz"
    if not path.exists():
        raise FileNotFoundError(path)
    header = pd.read_csv(path, nrows=0).columns.tolist()
    required = {
        "configuration_id",
        "baseline_expected_region",
        "target_condition",
        "operator_family",
        "operator_hypothesis_class",
        "operator_exploratory",
        "operator_phase",
        "operator_point_id",
        "expected_region_accepted",
        "regional_specificity_class",
        "simulation_ok",
    }
    missing = required - set(header)
    assert not missing, f"Missing operator columns: {sorted(missing)}"
    rows = 0
    failures = 0
    duplicates = 0
    seen = set()
    expected_regions = set()
    for chunk in pd.read_csv(path, chunksize=100000, low_memory=False):
        rows += len(chunk)
        failures += int((~_boolean(chunk["simulation_ok"])).sum())
        expected_regions.update(chunk["baseline_expected_region"].dropna().astype(str).unique())
        for key in zip(
            chunk["configuration_id"].astype(str),
            chunk["operator_family"].astype(str),
            chunk["operator_phase"].astype(str),
            chunk["operator_point_id"].astype(str),
        ):
            if key in seen:
                duplicates += 1
            else:
                seen.add(key)
    assert duplicates == 0, f"Duplicate source/family/phase/point rows: {duplicates}"
    assert expected_regions >= {"DH", "VH"}
    print(f"OPERATORS {profile}/{phase}: PASS | rows={rows} | failures={failures}")
    return {"stage": "operators", "profile": profile, "phase": phase, "n_rows": rows, "n_failures": failures}


def validate_final(cfg: Stage31Config, profile: str) -> dict:
    paths = ensure_output_tree(cfg)
    preferred_path = paths["stage32_tables"] / f"stage32_preferred_shared_operator_{profile}_final.csv"
    hypothesis_path = paths["stage32_tables"] / f"stage32_preferred_shared_operator_by_hypothesis_{profile}_final.csv"
    paired_path = paths["stage32_tables"] / "stage32_best_shared_operator_source_results.csv"
    handoff_path = paths["stage32_tables"] / "pipeline2_forward_model_manifest_stage32.csv"
    for path in (preferred_path, hypothesis_path, paired_path, handoff_path):
        if not path.exists():
            raise FileNotFoundError(path)
    preferred = pd.read_csv(preferred_path)
    assert set(preferred["target_condition"]) == {"MFA", "BARIUM"}
    assert len(preferred) == 2
    hypothesis = pd.read_csv(hypothesis_path, low_memory=False)
    required_hypotheses = {
        "mfa_shared_spatial_primary",
        "barium_rectification_required_test",
        "barium_gki_reduction_test",
        "barium_gki_plus_rectification_test",
    }
    assert required_hypotheses.issubset(set(hypothesis["operator_hypothesis_class"])), (
        "Missing operator hypothesis classes: "
        + str(sorted(required_hypotheses - set(hypothesis["operator_hypothesis_class"])))
    )
    registry_path = paths["stage32_tables"] / "stage32_shared_operator_family_registry.csv"
    if not registry_path.exists():
        raise FileNotFoundError(registry_path)
    operator_registry = pd.read_csv(registry_path, low_memory=False)
    assert len(operator_registry) == 20, f"Expected 20 Stage-3.2 operator families; found {len(operator_registry)}"
    assert not operator_registry["operator_hypothesis_class"].astype(str).eq("barium_spatial_only_null").any(), \
        "Obsolete BARIUM spatial-only null family is still present."
    rect_required = operator_registry["operator_hypothesis_class"].astype(str).eq("barium_rectification_required_test")
    assert int(rect_required.sum()) == 6, f"Expected 6 rectification-required BARIUM families; found {int(rect_required.sum())}"
    assert operator_registry.loc[rect_required, "kir_rectification_is_changed"].fillna(False).astype(bool).all()
    assert (~operator_registry.loc[rect_required, "gki_is_changed"].fillna(False).astype(bool)).all()
    combined = operator_registry["operator_hypothesis_class"].astype(str).eq("barium_gki_plus_rectification_test")
    assert int(combined.sum()) == 2, f"Expected 2 combined gki+rectification families; found {int(combined.sum())}"
    assert operator_registry.loc[combined, "kir_rectification_is_changed"].fillna(False).astype(bool).all()
    assert operator_registry.loc[combined, "gki_is_changed"].fillna(False).astype(bool).all()

    paired = pd.read_csv(paired_path, low_memory=False)
    assert set(paired["baseline_expected_region"]) == {"DH", "VH"}
    assert "regional_specificity_class" in paired
    handoff = pd.read_csv(handoff_path, low_memory=False)
    if not handoff.empty:
        assert _boolean(handoff["expected_region_accepted"]).all()
    print(
        f"FINAL {profile}: PASS | preferred={len(preferred)} | hypotheses={len(hypothesis)} | "
        f"source-results={len(paired)} | handoff={len(handoff)}"
    )
    return {
        "stage": "final",
        "profile": profile,
        "n_preferred": len(preferred),
        "n_hypothesis_best": len(hypothesis),
        "n_source_results": len(paired),
        "n_handoff": len(handoff),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Validate Stage 3.1/3.2 outputs.")
    parser.add_argument("--config", required=True)
    parser.add_argument(
        "--stage",
        choices=["prepare", "crossfit", "enrichment", "structural", "sources", "operators", "final", "all"],
        required=True,
    )
    parser.add_argument("--profile", choices=["pilot", "full"], default="full")
    parser.add_argument("--phase", choices=["screen", "refine"], default="screen")
    parser.add_argument("--require-zero-structural-errors", action="store_true")
    args = parser.parse_args()
    cfg = Stage31Config.load(args.config)
    results = []
    if args.stage in {"prepare", "all"}:
        results.append(validate_prepare(cfg))
    if args.stage in {"crossfit", "all"}:
        results.append(validate_crossfit(cfg))
    if args.stage in {"enrichment", "all"}:
        results.append(validate_enrichment(cfg, args.profile))
    if args.stage in {"structural", "all"}:
        results.append(validate_structural(cfg, args.profile, args.require_zero_structural_errors))
    if args.stage in {"sources", "all"}:
        results.append(validate_sources(cfg))
    if args.stage == "operators":
        results.append(validate_operators(cfg, args.profile, args.phase))
    if args.stage == "final":
        results.append(validate_final(cfg, args.profile))
    print(json.dumps(results, indent=2, default=str))


if __name__ == "__main__":
    main()
