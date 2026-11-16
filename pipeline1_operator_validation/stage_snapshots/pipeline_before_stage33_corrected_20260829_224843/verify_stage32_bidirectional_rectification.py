#!/usr/bin/env python3
from __future__ import annotations

import argparse
from collections import Counter

import numpy as np
import pandas as pd

from stage31.config import Stage31Config
from stage31.io import ensure_output_tree
from stage32.operators import (
    FAMILIES,
    family_registry,
    kir_rectification_probe_ratio,
    operator_points_screen,
)


EXPECTED_COUNTS = {
    "mfa_shared_spatial_primary": 6,
    "barium_rectification_required_test": 6,
    "barium_gki_reduction_test": 6,
    "barium_gki_plus_rectification_test": 2,
}


def main() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "Verify the Stage-3.2 bidirectional Kir-rectification operator patch "
            "before a publication-scale run."
        )
    )
    parser.add_argument("--config", required=True)
    args = parser.parse_args()

    cfg = Stage31Config.load(args.config)
    registry = family_registry(cfg)
    counts = Counter(registry["operator_hypothesis_class"].astype(str))

    assert len(FAMILIES) == 20, f"Expected 20 families; found {len(FAMILIES)}"
    assert dict(counts) == EXPECTED_COUNTS, f"Unexpected hypothesis counts: {dict(counts)}"
    assert not registry["operator_hypothesis_class"].eq("barium_spatial_only_null").any()

    rect = registry[registry["operator_hypothesis_class"].eq("barium_rectification_required_test")]
    assert len(rect) == 6
    assert rect["kir_rectification_is_changed"].astype(bool).all()
    assert (~rect["gki_is_changed"].astype(bool)).all()

    combined = registry[
        registry["operator_hypothesis_class"].eq("barium_gki_plus_rectification_test")
    ]
    assert len(combined) == 2
    assert combined["kir_rectification_is_changed"].astype(bool).all()
    assert combined["gki_is_changed"].astype(bool).all()

    assert cfg.operator_kir_rectification_slope_factor_bounds == (0.50, 2.00)
    assert cfg.operator_kir_rectification_shift_bounds_mV == (-30.0, 30.0)
    assert cfg.anchor_kir_rectification_slope_factor == 1.50
    assert cfg.anchor_kir_rectification_shift_mV == 15.0

    nominal_ratio = kir_rectification_probe_ratio(19.2, 0.0)
    anchor_ratio = kir_rectification_probe_ratio(
        19.2 * cfg.anchor_kir_rectification_slope_factor,
        cfg.anchor_kir_rectification_shift_mV,
    )
    assert anchor_ratio < nominal_ratio, (
        "The configured exploratory anchor should reduce inward rectification "
        "at the fixed ±20 mV probe."
    )

    family_audits = []
    for family in FAMILIES:
        if "rectification" not in family.hypothesis_class:
            continue
        points = operator_points_screen(cfg, family, 64)
        sobol = points[points["operator_point_type"].eq("sobol")].copy()

        assert sobol["kir_rectification_slope_factor"].min() < 1.0, family.name
        assert sobol["kir_rectification_slope_factor"].max() > 1.0, family.name
        assert sobol["kir_rectification_shift_mV"].min() < 0.0, family.name
        assert sobol["kir_rectification_shift_mV"].max() > 0.0, family.name

        ratios = np.asarray(
            [
                kir_rectification_probe_ratio(
                    19.2 * float(row.kir_rectification_slope_factor),
                    float(row.kir_rectification_shift_mV),
                )
                for row in sobol.itertuples(index=False)
            ],
            dtype=float,
        )
        assert np.nanmin(ratios) < nominal_ratio, family.name
        assert np.nanmax(ratios) > nominal_ratio, family.name

        family_audits.append(
            {
                "operator_family": family.name,
                "minimum_probe_ratio": float(np.nanmin(ratios)),
                "nominal_probe_ratio": float(nominal_ratio),
                "maximum_probe_ratio": float(np.nanmax(ratios)),
                "n_reduced_inward_rectification_points": int(np.sum(ratios < nominal_ratio)),
                "n_strengthened_inward_rectification_points": int(np.sum(ratios > nominal_ratio)),
            }
        )

    paths = ensure_output_tree(cfg)
    audit = pd.DataFrame(family_audits)
    audit_path = paths["stage32_tables"] / "stage32_bidirectional_rectification_design_audit.csv"
    audit.to_csv(audit_path, index=False)

    source_library = paths["stage31_tables"] / "stage31_source_library.csv"
    if source_library.exists():
        n_sources = len(pd.read_csv(source_library, usecols=["configuration_id"]))
        screen_rows = n_sources * 20 * (cfg.operator_sobol_points_full + 2)
        refine_rows = n_sources * 20 * cfg.operator_local_refine_points
    else:
        n_sources = None
        screen_rows = None
        refine_rows = None

    print("STAGE-3.2 BIDIRECTIONAL RECTIFICATION PATCH: PASS")
    print("Hypothesis counts:")
    for key, value in EXPECTED_COUNTS.items():
        print(f"  {key}: {value}")
    print("Bidirectional rectification bounds:")
    print(f"  slope factor: {cfg.operator_kir_rectification_slope_factor_bounds}")
    print(f"  shift (mV): {cfg.operator_kir_rectification_shift_bounds_mV}")
    print("Exploratory reduced-inward-rectification anchor:")
    print(f"  slope factor: {cfg.anchor_kir_rectification_slope_factor}")
    print(f"  shift (mV): {cfg.anchor_kir_rectification_shift_mV}")
    print(f"Nominal ±20 mV probe ratio: {nominal_ratio:.6g}")
    print(f"Anchor ±20 mV probe ratio: {anchor_ratio:.6g}")
    print(f"Design audit: {audit_path}")
    if n_sources is not None:
        print(f"Stage-3.1 source-library rows: {n_sources}")
        print(f"Expected full screen rows: {screen_rows}")
        print(f"Maximum full refinement rows: {refine_rows}")


if __name__ == "__main__":
    main()
