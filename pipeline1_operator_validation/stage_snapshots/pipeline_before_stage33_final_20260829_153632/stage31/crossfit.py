from __future__ import annotations

from pathlib import Path
import hashlib
import time

import numpy as np
import pandas as pd

from astrodeg.metrics import trajectory_metrics
from astrodeg.operators import score_regions, simulation_timeout, trace_features

from .config import Stage31Config
from .io import ensure_output_tree, load_registry, load_stage1_decoded, source_paths, write_summary
from .model_variant import options_from_row, simulate_variant, simulate_variant_safe
from .phenotype import add_source_phenotype_scores


def _crossfit_id(row: pd.Series) -> str:
    base = f"{row['db_file']}|{int(row['trial_number'])}|CONTROL|{int(row['current_na'])}"
    token = hashlib.sha256(base.encode()).hexdigest()[:14]
    return f"CROSSFIT_{row['experiment']}_{int(row['current_na'])}nA_trial{int(row['trial_number'])}_{token}"


def _simulate_row(row: pd.Series, cfg: Stage31Config, registry) -> dict:
    source = row.to_dict()
    current = int(row["current_na"])
    record = {
        **source,
        "source_db_condition": str(row["experiment"]).upper(),
        "source_origin": f"current_{str(row['experiment']).upper()}_database_crossfit",
        "source_parent_configuration_id": str(row.get("configuration_id", "")),
        "configuration_id": _crossfit_id(row),
        "crossfit_target_condition": "CONTROL",
        "experiment": "CONTROL",
        "current_na": current,
        "kir_rectification_slope_mV": 19.2,
        "kir_rectification_shift_mV": 0.0,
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


def _checkpoint_name(db_file: str) -> str:
    token = hashlib.sha256(str(db_file).encode()).hexdigest()[:20]
    return f"crossfit_{token}.pkl.gz"


def run_crossfit(
    cfg: Stage31Config,
    resume: bool = False,
    limit_rows: int | None = None,
) -> dict:
    start = time.time()
    paths = ensure_output_tree(cfg)
    registry = load_registry(cfg)
    decoded = load_stage1_decoded(cfg)
    allowed = {str(value).upper() for value in cfg.crossfit_source_conditions}
    candidates = decoded[decoded["experiment"].astype(str).str.upper().isin(allowed)].copy()
    candidates = candidates.sort_values(["db_file", "objective", "trial_number"])
    candidates = candidates.groupby("db_file", group_keys=False).head(cfg.crossfit_top_n_per_db)
    if cfg.crossfit_profile_limit_per_db is not None:
        candidates = candidates.groupby("db_file", group_keys=False).head(int(cfg.crossfit_profile_limit_per_db))
    if limit_rows is not None:
        candidates = candidates.head(int(limit_rows))

    checkpoint_dir = paths["stage31_checkpoints"] / "crossfit"
    checkpoint_dir.mkdir(parents=True, exist_ok=True)
    completed_dbs = 0
    new_failures = 0

    for db_number, (db_file, group) in enumerate(candidates.groupby("db_file", sort=True), 1):
        checkpoint = checkpoint_dir / _checkpoint_name(str(db_file))
        if resume and checkpoint.exists():
            completed_dbs += 1
            continue
        rows = [_simulate_row(row, cfg, registry) for _, row in group.iterrows()]
        frame = pd.DataFrame(rows)
        frame.to_pickle(checkpoint, compression="gzip")
        failures = int((~frame["simulation_ok"].fillna(False)).sum())
        new_failures += failures
        completed_dbs += 1
        print(
            f"crossfit: db {db_number}/{candidates['db_file'].nunique()} {db_file} | "
            f"rows={len(frame)} | accepted={int(frame.get('pooled_accepted', False).fillna(False).sum())} | failed={failures}",
            flush=True,
        )

    checkpoint_frames = []
    manifest_rows = []
    for checkpoint in sorted(checkpoint_dir.glob("crossfit_*.pkl.gz")):
        frame = pd.read_pickle(checkpoint, compression="gzip")
        if frame.empty:
            continue
        # Only include DBs present in the current requested candidate set.
        if str(frame.iloc[0].get("db_file", "")) not in set(candidates["db_file"].astype(str)):
            continue
        checkpoint_frames.append(frame)
        manifest_rows.append(
            {
                "checkpoint_path": str(checkpoint),
                "db_file": str(frame.iloc[0].get("db_file", "")),
                "n_rows": int(len(frame)),
                "n_accepted": int(frame.get("pooled_accepted", False).fillna(False).sum()),
                "n_failed": int((~frame["simulation_ok"].fillna(False)).sum()),
            }
        )
    predictions = pd.concat(checkpoint_frames, ignore_index=True) if checkpoint_frames else pd.DataFrame()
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
    output = paths["stage31_tables"] / "stage31_crossfit_predictions.csv.gz"
    predictions.to_csv(output, index=False, compression="gzip")
    accepted = predictions[
        predictions.get("pooled_accepted", False).fillna(False)
        & predictions.get("physical_sanity_pass", False).fillna(False)
        & predictions.get("simulation_ok", False).fillna(False)
    ].copy() if not predictions.empty else pd.DataFrame()
    accepted.to_csv(paths["stage31_tables"] / "stage31_crossfit_CONTROL_accepted.csv", index=False)
    pd.DataFrame(manifest_rows).to_csv(paths["stage31_tables"] / "stage31_crossfit_checkpoint_manifest.csv", index=False)

    summary = {
        "pipeline_version": "3.1.0-source-phenotype-completion",
        "stage": "crossfit",
        "runtime_seconds": time.time() - start,
        "source_conditions": sorted(allowed),
        "n_requested_rows": int(len(candidates)),
        "n_prediction_rows": int(len(predictions)),
        "n_CONTROL_accepted": int(len(accepted)),
        "n_new_simulation_failures": int(new_failures),
        "accepted_source_phenotype_counts": {
            str(key): int(value)
            for key, value in accepted.get("baseline_source_phenotype", pd.Series(dtype=object)).value_counts(dropna=False).items()
        },
    }
    write_summary(paths["stage31_root"] / "stage31_crossfit_summary.json", summary)
    return summary
