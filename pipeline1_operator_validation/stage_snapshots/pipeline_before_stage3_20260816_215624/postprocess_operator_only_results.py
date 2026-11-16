#!/usr/bin/env python3
"""Postprocess completed MFA and MFA+Ba operator grids only."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd

from astrodeg.operator_postprocess import (
    load_registry,
    rescore_grid,
    shared_operator_point_table,
    operator_anchor_summary,
    leave_one_configuration_out_operator,
)
from astrodeg.operators import summarize_operator_scan


def main() -> None:
    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--results",
        required=True,
        help="Complete-data Stage 2 results directory.",
    )

    args = parser.parse_args()

    output = Path(args.results)
    tables = output / "tables"

    required_paths = {
        "registry":
            tables / "complete_uncertainty_registry.pkl",
        "MFA grid":
            tables / "MFA_operator_grid_full.csv",
        "MFA+Ba grid":
            tables / "MFA_Ba_operator_grid_full.csv",
    }

    missing = [
        f"{label}: {path}"
        for label, path in required_paths.items()
        if not path.exists()
    ]

    if missing:
        raise FileNotFoundError(
            "Required operator inputs are missing:\n"
            + "\n".join(missing)
        )

    registry = load_registry(
        required_paths["registry"]
    )

    # Recalculate all regional scores using the current complete-data
    # covariance registry and remove any stale score columns first.
    mfa = rescore_grid(
        pd.read_csv(required_paths["MFA grid"]),
        registry,
        condition_col="target_condition",
        current_col="target_current_na",
    )

    barium = rescore_grid(
        pd.read_csv(required_paths["MFA+Ba grid"]),
        registry,
        condition_col="target_condition",
        current_col="target_current_na",
    )

    mfa.to_csv(
        required_paths["MFA grid"],
        index=False,
    )

    barium.to_csv(
        required_paths["MFA+Ba grid"],
        index=False,
    )

    # Combined convenience table corresponding to the earlier generic
    # name "operator_grid_results.csv".
    operators = pd.concat(
        [mfa, barium],
        ignore_index=True,
    )

    operators.to_csv(
        tables / "operator_grid_results.csv",
        index=False,
    )

    # Existing in-sample summaries.
    grid_summary, configuration_best = (
        summarize_operator_scan(operators)
    )

    grid_summary.to_csv(
        tables / "operator_grid_summary.csv",
        index=False,
    )

    configuration_best.to_csv(
        tables
        / "operator_best_per_configuration_region.csv",
        index=False,
    )

    # One common operator point evaluated across all source
    # configurations in each condition/family/region stratum.
    shared_all, shared_best = (
        shared_operator_point_table(operators)
    )

    shared_all.to_csv(
        tables / "operator_shared_point_all_scores.csv",
        index=False,
    )

    shared_best.to_csv(
        tables / "operator_global_shared_best.csv",
        index=False,
    )

    # Compatibility alias matching the earlier workflow terminology.
    shared_best.to_csv(
        tables / "operator_global_shared_summary.csv",
        index=False,
    )

    # Fixed, non-selected reference operator.
    anchor = operator_anchor_summary(operators)

    anchor.to_csv(
        tables / "operator_biological_anchor_summary.csv",
        index=False,
    )

    # Out-of-sample generalization across source configurations.
    leave_one_out_detail, leave_one_out_summary = (
        leave_one_configuration_out_operator(operators)
    )

    leave_one_out_detail.to_csv(
        tables
        / "operator_leave_one_configuration_out.csv",
        index=False,
    )

    leave_one_out_summary.to_csv(
        tables / "operator_leave_one_out_summary.csv",
        index=False,
    )

    summary = {
        "pipeline_version":
            "2.3.0-operator-only-postprocess",
        "n_MFA_grid_rows": int(len(mfa)),
        "n_MFA_Ba_grid_rows": int(len(barium)),
        "n_combined_operator_grid_rows":
            int(len(operators)),
        "n_unique_source_configurations":
            int(operators["configuration_id"].nunique()),
        "n_source_currents":
            int(operators["source_current_na"].nunique()),
        "n_global_shared_strata":
            int(len(shared_best)),
        "n_biological_anchor_strata":
            int(len(anchor)),
        "n_leave_one_out_detail_rows":
            int(len(leave_one_out_detail)),
        "n_leave_one_out_summary_rows":
            int(len(leave_one_out_summary)),
        "leave_one_out_unit":
            "configuration, not entire current",
    }

    (
        output / "operator_postprocess_summary.json"
    ).write_text(
        json.dumps(
            summary,
            indent=2,
        )
    )

    print(json.dumps(summary, indent=2))

    print("\nSaved:")
    for name in [
        "operator_grid_results.csv",
        "operator_grid_summary.csv",
        "operator_best_per_configuration_region.csv",
        "operator_shared_point_all_scores.csv",
        "operator_global_shared_best.csv",
        "operator_global_shared_summary.csv",
        "operator_biological_anchor_summary.csv",
        "operator_leave_one_configuration_out.csv",
        "operator_leave_one_out_summary.csv",
    ]:
        print(tables / name)


if __name__ == "__main__":
    main()
