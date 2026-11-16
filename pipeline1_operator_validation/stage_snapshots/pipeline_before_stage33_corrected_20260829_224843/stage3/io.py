from __future__ import annotations

from pathlib import Path
from typing import Iterable
import hashlib
import json
import pickle

import pandas as pd

from .config import Stage3Config


def ensure_output_tree(cfg: Stage3Config) -> dict[str, Path]:
    root = cfg.out
    paths = {
        "root": root,
        "tables": root / "tables",
        "figures": root / "figures",
        "logs": root / "logs",
        "checkpoints": root / "checkpoints",
        "report": root / "report",
    }
    for path in paths.values():
        path.mkdir(parents=True, exist_ok=True)
    cfg.save(root / "resolved_stage3_config.json")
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


def source_paths(cfg: Stage3Config) -> dict[str, Path]:
    s2 = cfg.stage2
    return {
        "ensemble": s2 / "corrected_legacy_reanalysis" / "tables" / "corrected_downstream_ensemble.csv",
        "scope_manifest": s2 / "corrected_legacy_reanalysis" / "tables" / "corrected_downstream_scope_manifest.csv",
        "pairwise": s2 / "corrected_legacy_reanalysis" / "tables" / "pairwise_degeneracy_classification_corrected.csv",
        "pairwise_summary": s2 / "corrected_legacy_reanalysis" / "tables" / "pairwise_group_summary_corrected.csv",
        "registry": s2 / "tables" / "complete_uncertainty_registry.pkl",
        "operator_sources_30": s2 / "tables" / "operator_source_manifest.csv",
        "operator_anchor": s2 / "tables" / "operator_biological_anchor_summary.csv",
        "operator_global": s2 / "tables" / "operator_global_shared_best.csv",
        "operator_loo": s2 / "tables" / "operator_leave_one_out_summary.csv",
        "kiani_thresholds": s2 / "corrected_legacy_reanalysis" / "tables" / "kiani_qualitative_classifier_thresholds_corrected.csv",
    }


def validate_sources(cfg: Stage3Config, required: Iterable[str] | None = None) -> dict[str, Path]:
    paths = source_paths(cfg)
    names = list(required) if required is not None else list(paths)
    missing = [f"{name}: {paths[name]}" for name in names if not paths[name].exists()]
    if missing:
        raise FileNotFoundError("Missing Stage 3 source files:\n" + "\n".join(missing))
    return paths


def write_source_hashes(cfg: Stage3Config, output: Path) -> pd.DataFrame:
    paths = validate_sources(cfg)
    rows = []
    for name, path in paths.items():
        if path.exists():
            rows.append({"source_name": name, "path": str(path), "sha256": sha256(path), "size_bytes": path.stat().st_size})
    frame = pd.DataFrame(rows)
    frame.to_csv(output, index=False)
    return frame


def load_ensemble(cfg: Stage3Config) -> pd.DataFrame:
    path = validate_sources(cfg, ["ensemble"])["ensemble"]
    frame = pd.read_csv(path)
    if frame.empty:
        raise RuntimeError(f"Empty corrected ensemble: {path}")
    if frame["configuration_id"].duplicated().any():
        raise RuntimeError("Corrected ensemble contains duplicate configuration IDs.")
    return frame


def load_scope_manifest(cfg: Stage3Config) -> pd.DataFrame:
    path = validate_sources(cfg, ["scope_manifest"])["scope_manifest"]
    frame = pd.read_csv(path)
    required = {"configuration_id", "experiment", "current_na", "acceptance_scope"}
    missing = required - set(frame.columns)
    if missing:
        raise RuntimeError(f"Scope manifest missing columns: {sorted(missing)}")
    return frame


def load_registry(cfg: Stage3Config):
    path = validate_sources(cfg, ["registry"])["registry"]
    with path.open("rb") as handle:
        return pickle.load(handle)


def write_summary(path: Path, payload: dict) -> None:
    path.write_text(json.dumps(payload, indent=2, default=str, sort_keys=True))
