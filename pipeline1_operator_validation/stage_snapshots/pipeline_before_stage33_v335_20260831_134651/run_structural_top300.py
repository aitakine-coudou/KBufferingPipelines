#!/usr/bin/env python3
"""Run structural robustness and NESS analysis on corrected accepted candidates."""

from __future__ import annotations

import argparse
import json
import pickle
import re
import time
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from astrodeg.config import PipelineConfig
from astrodeg.pipeline import cid, structural_worker


def as_bool_value(value: Any) -> bool:
    return str(value).strip().lower() in {
        "true",
        "1",
        "1.0",
        "yes",
    }


def normalize_token(value: Any) -> str:
    return (
        str(value)
        .strip()
        .upper()
        .replace("+", "_")
        .replace("-", "_")
        .replace(" ", "_")
    )


def key_parts(key: Any) -> list[str]:
    if isinstance(key, (tuple, list)):
        return [normalize_token(value) for value in key]

    return [
        normalize_token(value)
        for value in re.split(
            r"[|,:;/\s]+",
            str(key),
        )
        if str(value).strip()
    ]


def condition_aliases(condition: str) -> set[str]:
    condition = normalize_token(condition)

    if condition == "BARIUM":
        return {
            "BARIUM",
            "MFA_BA",
            "MFABA",
            "MFA_BARIUM",
        }

    if condition == "CONTROL":
        return {"CONTROL"}

    if condition == "MFA":
        return {"MFA"}

    return {condition}


def scope_aliases(scope: str) -> set[str]:
    scope = normalize_token(scope)

    if scope == "POOLED":
        return {
            "POOLED",
            "POOL",
            "ALL",
            "GLOBAL",
        }

    return {scope}


def find_registry_entry(
    registry: dict,
    condition: str,
    current_na: int,
    scope: str,
) -> dict:
    aliases_condition = condition_aliases(condition)
    aliases_scope = scope_aliases(scope)
    current_token = str(int(current_na))

    matches = []

    for key, value in registry.items():
        parts = set(key_parts(key))

        condition_match = bool(
            aliases_condition.intersection(parts)
        )

        current_match = current_token in parts

        scope_match = bool(
            aliases_scope.intersection(parts)
        )

        if condition_match and current_match and scope_match:
            matches.append((key, value))

    if len(matches) != 1:
        available = "\n".join(
            repr(key)
            for key in registry.keys()
        )

        raise RuntimeError(
            "Could not uniquely resolve uncertainty entry for "
            f"{condition}, {current_na} nA, {scope}.\n"
            f"Number of matches: {len(matches)}\n"
            f"Available registry keys:\n{available}"
        )

    key, value = matches[0]

    if not isinstance(value, dict):
        raise RuntimeError(
            f"Registry entry {key!r} is not a dictionary."
        )

    covariance_key = next(
        (
            name
            for name in [
                "cov",
                "covariance",
                "covariance_matrix",
            ]
            if name in value
        ),
        None,
    )

    threshold_key = next(
    (
        name
        for name in [
            "acceptance_threshold_primary",
            "threshold",
            "acceptance_threshold",
        ]
        if name in value
    ),
    None,
)

    if covariance_key is None or threshold_key is None:
        raise RuntimeError(
            f"Registry entry {key!r} does not contain the required "
            "covariance and primary-threshold fields.\n"
            f"Covariance key resolved as: {covariance_key!r}\n"
            f"Threshold key resolved as: {threshold_key!r}\n"
            f"Available fields: {list(value.keys())}"
        )

    covariance = np.asarray(
        value[covariance_key],
        dtype=float,
    )

    threshold = float(
        value[threshold_key]
    )
    raw_feature_names = value.get("feature_names")

    if raw_feature_names is None:
        raise RuntimeError(
            f"Registry entry {key!r} has no feature_names field."
        )

    feature_names = [
        str(name).strip()
        for name in raw_feature_names
    ]

    if not feature_names:
        raise RuntimeError(
            f"Registry entry {key!r} has an empty feature list."
        )

    expected_shape = (
        len(feature_names),
        len(feature_names),
    )

    if covariance.shape != expected_shape:
        raise RuntimeError(
            f"Registry feature/covariance mismatch for {key!r}.\n"
            f"feature_names: {feature_names}\n"
            f"expected covariance shape: {expected_shape}\n"
            f"actual covariance shape: {covariance.shape}"
        )

    if not np.isfinite(covariance).all():
        raise RuntimeError(
            f"Non-finite covariance values for {key!r}."
        )

    if not np.isfinite(threshold):
        raise RuntimeError(
            f"Non-finite threshold for {key!r}."
        )

    return {
        "cov": covariance,
        "threshold": threshold,
        "threshold_field": threshold_key,
        "feature_names": feature_names,
        "registry_key": repr(key),
    }


def accepted_scopes(row: pd.Series) -> list[str]:
    experiment = normalize_token(row["experiment"])

    if experiment == "CONTROL":
        return ["POOLED"]

    text = str(row["accepted_regions"])

    scopes = [
        normalize_token(value)
        for value in text.split(",")
        if str(value).strip()
    ]

    unexpected = set(scopes) - {"DH", "VH"}

    if unexpected:
        raise RuntimeError(
            f"Unexpected accepted regions for "
            f"{row['configuration_id']}: {scopes}"
        )

    if not scopes:
        raise RuntimeError(
            f"No accepted scope for {row['configuration_id']}."
        )

    return scopes


def load_selected_parameters(
    manifest_path: Path,
    parameters_path: Path,
) -> pd.DataFrame:
    manifest = pd.read_csv(manifest_path)
    parameters = pd.read_csv(parameters_path)

    keys = [
        "db_file",
        "trial_number",
    ]

    if manifest.duplicated(keys).any():
        raise RuntimeError(
            "Accepted manifest contains duplicate database/trial rows."
        )

    if parameters.duplicated(keys).any():
        raise RuntimeError(
            "Stage 1 parameter table contains duplicate "
            "database/trial rows."
        )

    missing_parameter_columns = [
        column
        for column in parameters.columns
        if column not in manifest.columns
    ]

    selected = manifest.merge(
        parameters[
            keys + missing_parameter_columns
        ],
        on=keys,
        how="left",
        validate="one_to_one",
    )

    parameter_match_columns = [
        column
        for column in [
            "experiment",
            "current_na",
            "objective",
        ]
        if column in selected.columns
    ]

    if selected[parameter_match_columns].isna().any().any():
        raise RuntimeError(
            "Some accepted configurations did not match the "
            "Stage 1 parameter table."
        )

    generated_ids = selected.apply(
        lambda row: cid(row),
        axis=1,
    )

    mismatch = (
        generated_ids.astype(str)
        != selected["configuration_id"].astype(str)
    )

    if mismatch.any():
        bad = selected.loc[
            mismatch,
            [
                "configuration_id",
                "db_file",
                "trial_number",
                "experiment",
                "current_na",
            ],
        ]

        raise RuntimeError(
            "Configuration IDs do not match the structural worker's "
            "ID convention:\n"
            + bad.head(20).to_string(index=False)
        )

    return selected


def write_checkpoint(
    records: list[dict],
    output_path: Path,
) -> None:
    output_path.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    frame = pd.DataFrame(records)

    if not frame.empty:
        frame = (
            frame
            .drop_duplicates(
                ["configuration_id", "acceptance_scope"],
                keep="last",
            )
            .sort_values(
                [
                    "experiment",
                    "current_na",
                    "db_file",
                    "trial_number",
                    "acceptance_scope",
                ]
            )
        )

    frame.to_csv(
        output_path,
        index=False,
    )


def aggregate_unique(
    scope_results: pd.DataFrame,
    manifest: pd.DataFrame,
    output_path: Path,
) -> pd.DataFrame:
    boolean_columns = [
        "Y_transform_pass",
        "lambda_voltage_pass",
        "v0_output_stability_pass",
        "alternative_recruitment_pass",
        "robust_mechanism_pass",
        "structural_robust_all_five",
        "equilibrium_root_success",
        "equilibrium_stable",
    ]

    rows = []

    for configuration_id, group in scope_results.groupby(
        "configuration_id",
        sort=False,
    ):
        first = group.iloc[0]

        errors = (
            group.get(
                "error",
                pd.Series("", index=group.index),
            )
            .fillna("")
            .astype(str)
        )

        row = {
            "configuration_id": configuration_id,
            "db_file": first["db_file"],
            "trial_number": first["trial_number"],
            "experiment": first["experiment"],
            "current_na": first["current_na"],
            "n_structural_scope_rows": len(group),
            "structural_scopes_tested": ",".join(
                sorted(
                    set(
                        group[
                            "acceptance_scope"
                        ].astype(str)
                    )
                )
            ),
            "n_structural_errors": int(
                errors.ne("").sum()
            ),
            "structural_scope_success_all": bool(
                errors.eq("").all()
            ),
        }

        for column in boolean_columns:
            if column not in group.columns:
                row[f"{column}_all_scopes"] = False
                continue

            values = group[column].map(
                as_bool_value
            )

            row[f"{column}_all_scopes"] = bool(
                errors.eq("").all()
                and values.all()
            )

        for column in [
            "equilibrium_type",
            "equilibrium_residual_norm",
            "equilibrium_throughput_abs",
            "equilibrium_Ko_mM",
            "equilibrium_Ka_mM",
            "equilibrium_Va_mV",
            "equilibrium_max_real_eigenvalue_native",
            "base_mode",
        ]:
            if column in group.columns:
                row[column] = first[column]

        rows.append(row)

    summary = pd.DataFrame(rows)

    result = manifest.merge(
        summary,
        on=[
            "configuration_id",
            "db_file",
            "trial_number",
            "experiment",
            "current_na",
        ],
        how="left",
        validate="one_to_one",
    )

    result.to_csv(
        output_path,
        index=False,
    )

    return result


def main() -> None:
    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--config",
        required=True,
    )

    parser.add_argument(
        "--limit",
        type=int,
        default=None,
        help="Run only the first N scope jobs for a smoke test.",
    )

    parser.add_argument(
        "--resume",
        action="store_true",
        help="Resume from an existing scope-results checkpoint.",
    )

    args = parser.parse_args()

    settings = json.loads(
        Path(args.config).read_text()
    )

    model_config = PipelineConfig.load(
        settings["model_config"]
    )

    manifest_path = Path(
        settings["accepted_manifest"]
    )

    parameters_path = Path(
        settings["stage1_parameters"]
    )

    registry_path = Path(
        settings["uncertainty_registry"]
    )

    output_dir = Path(
        settings["output_dir"]
    )

    output_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    scope_output = (
        output_dir
        / "structural_robustness_and_NESS_by_scope.csv"
    )

    unique_output = (
        output_dir
        / "structural_robustness_and_NESS_unique.csv"
    )

    selected = load_selected_parameters(
        manifest_path,
        parameters_path,
    )

    with registry_path.open("rb") as handle:
        registry = pickle.load(handle)

    jobs = []

    for _, row in selected.iterrows():
        for scope in accepted_scopes(row):
            uncertainty = find_registry_entry(
                registry,
                row["experiment"],
                int(row["current_na"]),
                scope,
            )

            jobs.append(
                {
                    "row": row,
                    "scope": scope,
                    "uncertainty": uncertainty,
                    "job_id": (
                        f"{row['configuration_id']}::{scope}"
                    ),
                }
            )

    if args.limit is not None:
        jobs = jobs[: args.limit]

    records: list[dict] = []
    completed_jobs: set[str] = set()

    if args.resume and scope_output.exists():
        previous = pd.read_csv(scope_output)

        records = previous.to_dict(
            orient="records"
        )

        completed_jobs = set(
            previous["structural_job_id"]
            .dropna()
            .astype(str)
        )

        print(
            f"Resuming with {len(completed_jobs)} completed jobs.",
            flush=True,
        )

    pending = [
        job
        for job in jobs
        if job["job_id"] not in completed_jobs
    ]

    print(
        f"Accepted configurations: {len(selected)}",
        flush=True,
    )

    print(
        f"Total scope jobs selected: {len(jobs)}",
        flush=True,
    )

    print(
        f"Pending scope jobs: {len(pending)}",
        flush=True,
    )

    simulation_dt_ms = float(
        settings.get(
            "simulation_dt_ms",
            model_config.simulation_dt_ms,
        )
    )

    sustained_duration_s = float(
        settings.get(
            "sustained_bath_duration_s",
            model_config.sustained_bath_duration_s,
        )
    )

    sustained_dt_ms = float(
        settings.get(
            "sustained_dt_ms",
            model_config.sustained_dt_ms,
        )
    )

    checkpoint_every = int(
        settings.get(
            "checkpoint_every",
            10,
        )
    )

    started = time.time()

    for index, job in enumerate(
        pending,
        start=1,
    ):
        row = job["row"]

        payload = (
            row.to_dict(),
            {
                "cov": job["uncertainty"]["cov"],
                "threshold":
                    job["uncertainty"]["threshold"],
                "feature_names":
                    job["uncertainty"]["feature_names"],
            },
            simulation_dt_ms,
            model_config.lambda_s_timescales_s,
            model_config.residual_r0_values,
            model_config.v0_q_values_mM,
            model_config.alternative_recruitment,
            sustained_duration_s,
            sustained_dt_ms,
        )

        item_started = time.time()

        result = structural_worker(payload)

        result["configuration_id"] = row[
            "configuration_id"
        ]

        result["acceptance_scope"] = job["scope"]

        result["structural_job_id"] = job["job_id"]

        result["uncertainty_registry_key"] = (
            job["uncertainty"]["registry_key"]
        )

        result["structural_feature_names"] = ",".join(
            job["uncertainty"]["feature_names"]
        )

        result["structural_n_features"] = len(
            job["uncertainty"]["feature_names"]
        )

        result["structural_threshold_field"] = (
            job["uncertainty"]["threshold_field"]
        )

        result["accepted_regions"] = row[
            "accepted_regions"
        ]

        records.append(result)

        elapsed = time.time() - started
        mean_seconds = elapsed / index
        remaining = mean_seconds * (
            len(pending) - index
        )

        print(
            f"structural: {index}/{len(pending)} | "
            f"scope={job['scope']} | "
            f"last={time.time() - item_started:.2f}s | "
            f"mean={mean_seconds:.2f}s/job | "
            f"ETA={remaining / 3600:.2f}h",
            flush=True,
        )

        if (
            index % checkpoint_every == 0
            or index == len(pending)
        ):
            write_checkpoint(
                records,
                scope_output,
            )

    write_checkpoint(
        records,
        scope_output,
    )

    scope_results = pd.read_csv(
        scope_output
    )

    unique_results = aggregate_unique(
        scope_results,
        selected,
        unique_output,
    )

    summary = {
        "n_accepted_configurations": int(
            len(selected)
        ),
        "n_scope_jobs_in_output": int(
            len(scope_results)
        ),
        "n_unique_configurations_in_output": int(
            scope_results[
                "configuration_id"
            ].nunique()
        ),
        "n_scope_errors": int(
            scope_results.get(
                "error",
                pd.Series(
                    "",
                    index=scope_results.index,
                ),
            )
            .fillna("")
            .astype(str)
            .ne("")
            .sum()
        ),
        "n_structurally_robust_all_scopes": int(
            unique_results.get(
                "structural_robust_all_five_all_scopes",
                pd.Series(
                    False,
                    index=unique_results.index,
                ),
            )
            .fillna(False)
            .map(as_bool_value)
            .sum()
        ),
    }

    (
        output_dir
        / "structural_run_summary.json"
    ).write_text(
        json.dumps(
            summary,
            indent=2,
        )
    )

    print(
        json.dumps(
            summary,
            indent=2,
        ),
        flush=True,
    )

    print("\nSaved:")
    print(scope_output)
    print(unique_output)


if __name__ == "__main__":
    main()
