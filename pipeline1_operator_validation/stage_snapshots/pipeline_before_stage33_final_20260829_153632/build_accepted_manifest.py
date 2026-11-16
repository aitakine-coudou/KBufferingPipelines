#!/usr/bin/env python3
"""Build the unique downstream accepted manifest from complete-data rescoring."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd


TABLE_DIR = Path(
    "/Users/tng/Documents/GPT_iNTRO_REVISIONS/1st_article_review/"
    "Results_figures/final_pipeline/test_pipline/results/"
    "complete_data_top300_stage2/tables"
)

INPUT_PATH = (
    TABLE_DIR
    / "evaluation_ensemble_complete_data_rescore.csv"
)

STAGE1_RAW_PATH = Path(
    "/Users/tng/Documents/GPT_iNTRO_REVISIONS/1st_article_review/"
    "Results_figures/final_pipeline/test_pipline/results/"
    "base_results_top300_stage1_raw/tables/"
    "screen_worker_raw_results.csv"
)

OUTPUT_PATH = (
    TABLE_DIR
    / "accepted_unique_top300_manifest.csv"
)

SUMMARY_PATH = (
    TABLE_DIR
    / "accepted_unique_top300_manifest_summary.csv"
)


def as_bool(series: pd.Series) -> pd.Series:
    """Normalize CSV boolean values safely."""
    return (
        series.astype(str)
        .str.strip()
        .str.lower()
        .isin(["true", "1", "1.0", "yes"])
    )


def add_physical_sanity(df: pd.DataFrame) -> pd.DataFrame:
    """Attach Stage 1 physical-sanity status to the rescore table."""

    direct_candidates = [
        "physical_sanity_pass",
        "feature__physical_sanity_pass",
    ]

    direct_column = next(
        (
            column
            for column in direct_candidates
            if column in df.columns
        ),
        None,
    )

    if direct_column is not None:
        out = df.copy()
        out["physical_sanity_for_downstream"] = as_bool(
            out[direct_column]
        )
        print(
            f"Using physical sanity from rescore column: "
            f"{direct_column}",
            flush=True,
        )
        return out

    if not STAGE1_RAW_PATH.exists():
        raise FileNotFoundError(
            "Stage 1 raw screen was not found:\n"
            f"{STAGE1_RAW_PATH}"
        )

    raw = pd.read_csv(STAGE1_RAW_PATH)

    required_raw = {
        "db_file",
        "trial_number",
        "physical_sanity_pass",
    }

    missing_raw = required_raw - set(raw.columns)

    if missing_raw:
        raise RuntimeError(
            "Stage 1 raw screen is missing columns: "
            f"{sorted(missing_raw)}"
        )

    if raw.duplicated(
        ["db_file", "trial_number"]
    ).any():
        raise RuntimeError(
            "Stage 1 raw screen contains duplicate "
            "db_file/trial_number rows."
        )

    raw_physical = raw[
        [
            "db_file",
            "trial_number",
            "physical_sanity_pass",
        ]
    ].copy()

    raw_physical[
        "physical_sanity_for_downstream"
    ] = as_bool(
        raw_physical["physical_sanity_pass"]
    )

    raw_physical = raw_physical.drop(
        columns=["physical_sanity_pass"]
    )

    rows_before = len(df)

    out = df.merge(
        raw_physical,
        on=["db_file", "trial_number"],
        how="left",
        validate="one_to_one",
    )

    if len(out) != rows_before:
        raise RuntimeError(
            "Physical-sanity merge changed the row count from "
            f"{rows_before} to {len(out)}."
        )

    missing_match = out[
        "physical_sanity_for_downstream"
    ].isna()

    if missing_match.any():
        columns = [
            "db_file",
            "trial_number",
            "configuration_id",
        ]

        raise RuntimeError(
            "Some rescored configurations could not be matched "
            "to Stage 1 physical-sanity records:\n"
            + out.loc[
                missing_match,
                columns,
            ].head(20).to_string(index=False)
        )

    print(
        "Merged physical-sanity status from Stage 1 raw screen.",
        flush=True,
    )

    return out


def relevant_minimum_distance(
    row: pd.Series,
    pooled_columns: list[str],
    dh_columns: list[str],
    vh_columns: list[str],
) -> float:
    """Return the smallest Mahalanobis distance in accepted scopes."""

    columns: list[str] = []

    if row["experiment"] == "CONTROL":
        columns.extend(pooled_columns)

    else:
        if row["DH_accepted"]:
            columns.extend(dh_columns)

        if row["VH_accepted"]:
            columns.extend(vh_columns)

    columns = list(dict.fromkeys(columns))

    if not columns:
        return np.nan

    values = pd.to_numeric(
        row[columns],
        errors="coerce",
    ).replace(
        [np.inf, -np.inf],
        np.nan,
    ).dropna()

    return float(values.min()) if not values.empty else np.nan


def main() -> None:
    if not INPUT_PATH.exists():
        raise FileNotFoundError(
            "Complete-data rescore table was not found:\n"
            f"{INPUT_PATH}"
        )

    df = pd.read_csv(INPUT_PATH)

    required = {
        "db_file",
        "trial_number",
        "configuration_id",
        "experiment",
        "current_na",
        "pooled_accepted",
        "DH_accepted",
        "VH_accepted",
        "complete_data_acceptance_class",
    }

    missing = required - set(df.columns)

    if missing:
        raise RuntimeError(
            "Rescore table is missing required columns: "
            f"{sorted(missing)}"
        )

    if len(df) != 5400:
        raise RuntimeError(
            f"Expected 5400 rescored rows; found {len(df)}."
        )

    if df["configuration_id"].nunique() != 5400:
        raise RuntimeError(
            "Expected 5400 unique configurations; found "
            f"{df['configuration_id'].nunique()}."
        )

    if df.duplicated(
        ["db_file", "trial_number"]
    ).any():
        raise RuntimeError(
            "Duplicate db_file/trial_number rows were found."
        )

    df["experiment"] = (
        df["experiment"]
        .astype(str)
        .str.strip()
        .str.upper()
    )

    unexpected = (
        set(df["experiment"])
        - {"CONTROL", "MFA", "BARIUM"}
    )

    if unexpected:
        raise RuntimeError(
            f"Unexpected experiment labels: {sorted(unexpected)}"
        )

    for column in [
        "pooled_accepted",
        "DH_accepted",
        "VH_accepted",
    ]:
        df[column] = as_bool(df[column])

    # Attach model-derived physical-sanity status.
    df = add_physical_sanity(df)

    is_control = df["experiment"].eq("CONTROL")
    is_perturbation = df["experiment"].isin(
        ["MFA", "BARIUM"]
    )

    # CONTROL uses pooled covariance.
    # MFA and BARIUM use acceptance in at least one region.
    df["covariance_accepted_for_downstream"] = False

    df.loc[
        is_control,
        "covariance_accepted_for_downstream",
    ] = df.loc[
        is_control,
        "pooled_accepted",
    ]

    df.loc[
        is_perturbation,
        "covariance_accepted_for_downstream",
    ] = (
        df.loc[is_perturbation, "DH_accepted"]
        | df.loc[is_perturbation, "VH_accepted"]
    )

    df["accepted_regions"] = ""

    df.loc[
        is_control & df["pooled_accepted"],
        "accepted_regions",
    ] = "POOLED"

    perturbation_both = (
        is_perturbation
        & df["DH_accepted"]
        & df["VH_accepted"]
    )

    perturbation_dh = (
        is_perturbation
        & df["DH_accepted"]
        & ~df["VH_accepted"]
    )

    perturbation_vh = (
        is_perturbation
        & ~df["DH_accepted"]
        & df["VH_accepted"]
    )

    df.loc[
        perturbation_both,
        "accepted_regions",
    ] = "DH,VH"

    df.loc[
        perturbation_dh,
        "accepted_regions",
    ] = "DH"

    df.loc[
        perturbation_vh,
        "accepted_regions",
    ] = "VH"

    df["accepted_scopes"] = ""

    df.loc[
        is_control & df["pooled_accepted"],
        "accepted_scopes",
    ] = "CONTROL_POOLED"

    for experiment in ["MFA", "BARIUM"]:
        exp_mask = df["experiment"].eq(experiment)

        df.loc[
            exp_mask
            & df["DH_accepted"]
            & df["VH_accepted"],
            "accepted_scopes",
        ] = f"{experiment}_DH,{experiment}_VH"

        df.loc[
            exp_mask
            & df["DH_accepted"]
            & ~df["VH_accepted"],
            "accepted_scopes",
        ] = f"{experiment}_DH"

        df.loc[
            exp_mask
            & ~df["DH_accepted"]
            & df["VH_accepted"],
            "accepted_scopes",
        ] = f"{experiment}_VH"

    distance_columns = [
        column
        for column in df.columns
        if "mahal" in column.lower()
    ]

    pooled_distance_columns = [
        column
        for column in distance_columns
        if "pooled" in column.lower()
    ]

    dh_distance_columns = [
        column
        for column in distance_columns
        if "dh" in column.lower()
    ]

    vh_distance_columns = [
        column
        for column in distance_columns
        if "vh" in column.lower()
    ]

    df["minimum_mahalanobis_distance"] = df.apply(
        relevant_minimum_distance,
        axis=1,
        pooled_columns=pooled_distance_columns,
        dh_columns=dh_distance_columns,
        vh_columns=vh_distance_columns,
    )

    covariance_accepted_count = int(
        df["covariance_accepted_for_downstream"].sum()
    )

    physical_failures = int(
        (
            df["covariance_accepted_for_downstream"]
            & ~df["physical_sanity_for_downstream"]
        ).sum()
    )

    accepted = df.loc[
        df["covariance_accepted_for_downstream"]
        & df["physical_sanity_for_downstream"]
    ].copy()

    accepted = accepted.sort_values(
        [
            "experiment",
            "current_na",
            "db_file",
            "trial_number",
        ]
    ).reset_index(drop=True)

    if accepted.empty:
        raise RuntimeError(
            "No configurations remained after covariance and "
            "physical-sanity filtering."
        )

    if accepted["configuration_id"].duplicated().any():
        raise RuntimeError(
            "The accepted manifest contains duplicate "
            "configuration IDs."
        )

    if accepted["accepted_regions"].eq("").any():
        raise RuntimeError(
            "An accepted configuration has no accepted region."
        )

    OUTPUT_PATH.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    accepted.to_csv(
        OUTPUT_PATH,
        index=False,
    )

    summary = (
        accepted.groupby(
            ["experiment", "current_na"],
            as_index=False,
        )
        .agg(
            n_unique_accepted=(
                "configuration_id",
                "nunique",
            ),
            n_pooled_accepted=(
                "pooled_accepted",
                "sum",
            ),
            n_DH_accepted=(
                "DH_accepted",
                "sum",
            ),
            n_VH_accepted=(
                "VH_accepted",
                "sum",
            ),
        )
    )

    summary.to_csv(
        SUMMARY_PATH,
        index=False,
    )

    print(f"Input rows: {len(df)}")
    print(
        "Covariance accepted before physical sanity:",
        covariance_accepted_count,
    )
    print(
        "Physical-sanity failures among covariance accepted:",
        physical_failures,
    )
    print(
        "Final unique downstream configurations:",
        len(accepted),
    )

    print("\nAccepted configurations by experiment/current:")
    print(summary.to_string(index=False))

    print("\nAccepted-region distribution:")
    print(
        accepted["accepted_regions"]
        .value_counts()
        .to_string()
    )

    print("\nDetected Mahalanobis columns:")
    print(distance_columns)

    print("\nSaved:")
    print(OUTPUT_PATH)
    print(SUMMARY_PATH)


if __name__ == "__main__":
    main()
