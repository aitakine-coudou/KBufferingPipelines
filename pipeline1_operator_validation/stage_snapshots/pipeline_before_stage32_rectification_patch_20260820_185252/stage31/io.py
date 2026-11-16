from __future__ import annotations

from pathlib import Path
from typing import Iterable
import hashlib
import json
import pickle

import pandas as pd

from .config import Stage31Config


def ensure_output_tree(cfg: Stage31Config) -> dict[str, Path]:
    root = cfg.out
    paths: dict[str, Path] = {"root": root}
    for stage in ("stage31", "stage32"):
        stage_root = root / stage
        paths[f"{stage}_root"] = stage_root
        for name in ("tables", "figures", "logs", "checkpoints", "report"):
            path = stage_root / name
            paths[f"{stage}_{name}"] = path
            path.mkdir(parents=True, exist_ok=True)
    cfg.save(root / "resolved_stage31_32_config.json")
    return paths


def sha256(path: Path, chunk_size: int = 1024 * 1024) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while True:
            chunk = handle.read(chunk_size)
            if not chunk:
                break
            digest.update(chunk)
    return digest.hexdigest()


def source_paths(cfg: Stage31Config) -> dict[str, Path]:
    return {
        "stage1_decoded": cfg.stage1 / "tables" / "screened_trial_parameters_decoded.csv",
        "stage1_raw_screen": cfg.stage1 / "tables" / "screen_worker_raw_results.csv",
        "stage2_registry": cfg.stage2 / "tables" / "complete_uncertainty_registry.pkl",
        "stage2_accepted_manifest": cfg.stage2 / "tables" / "accepted_unique_top300_manifest.csv",
        "stage2_structural_unique": cfg.stage2 / "structural" / "structural_robustness_and_NESS_unique_final.csv",
        "stage3_ensemble": cfg.stage3 / "tables" / "stage3_configuration_ensemble.csv",
        "stage3_phenotype_registry": cfg.stage3 / "tables" / "stage3_phenotype_direction_registry.csv",
        "stage3_source_manifest_300": cfg.stage3 / "tables" / "operator_source_manifest_hierarchical_300.csv",
    }


def validate_sources(cfg: Stage31Config, required: Iterable[str] | None = None) -> dict[str, Path]:
    paths = source_paths(cfg)
    names = list(required) if required is not None else list(paths)
    missing = [f"{name}: {paths[name]}" for name in names if not paths[name].exists()]
    if missing:
        raise FileNotFoundError("Missing Stage 3.1/3.2 source files:\n" + "\n".join(missing))
    return paths


def write_source_hashes(cfg: Stage31Config, output: Path) -> pd.DataFrame:
    rows = []
    for name, path in source_paths(cfg).items():
        if path.exists():
            rows.append(
                {
                    "source_name": name,
                    "path": str(path),
                    "sha256": sha256(path),
                    "size_bytes": int(path.stat().st_size),
                }
            )
    frame = pd.DataFrame(rows)
    frame.to_csv(output, index=False)
    return frame


def load_registry(cfg: Stage31Config):
    path = validate_sources(cfg, ["stage2_registry"])["stage2_registry"]
    with path.open("rb") as handle:
        return pickle.load(handle)


def load_stage3_ensemble(cfg: Stage31Config) -> pd.DataFrame:
    path = validate_sources(cfg, ["stage3_ensemble"])["stage3_ensemble"]
    frame = pd.read_csv(path, low_memory=False)
    if frame.empty:
        raise RuntimeError(f"Empty Stage-3 ensemble: {path}")
    if frame["configuration_id"].duplicated().any():
        raise RuntimeError("Stage-3 ensemble contains duplicate configuration IDs.")
    return frame


def load_stage1_decoded(cfg: Stage31Config) -> pd.DataFrame:
    path = validate_sources(cfg, ["stage1_decoded"])["stage1_decoded"]
    frame = pd.read_csv(path, low_memory=False)
    required = {"db_file", "experiment", "current_na", "trial_number", "objective"}
    missing = required - set(frame.columns)
    if missing:
        raise RuntimeError(f"Decoded Stage-1 table is missing columns: {sorted(missing)}")
    return frame


def write_summary(path: Path, payload: dict) -> None:
    path.write_text(json.dumps(payload, indent=2, default=str, sort_keys=True))
