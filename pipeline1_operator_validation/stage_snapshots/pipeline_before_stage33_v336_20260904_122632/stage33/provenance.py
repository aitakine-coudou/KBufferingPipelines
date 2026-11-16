from __future__ import annotations

from dataclasses import asdict
from pathlib import Path
import hashlib
import inspect
import json

from .config import Stage33Config
from .io import file_hash_table, find_file, atomic_to_csv, atomic_write_json


def implementation_paths() -> list[Path]:
    package = Path(__file__).resolve().parent
    pipeline = package.parent
    package_files = list(package.glob("*.py"))
    entry_patterns = (
        "prepare_stage33.py", "run_stage33*.py", "select_stage33*.py",
        "freeze_stage33*.py", "calibrate_stage33*.py", "build_stage33*.py",
        "plot_stage33.py", "validate_stage33.py", "verify_stage33*.py",
        "configure_stage33_final.py", "configure_stage33_realized_core.py",
        "adopt_stage33_realized_core.py", "plot_stage33_realized_core.py",
        "validate_stage33_realized_core.py",
    )
    top = []
    for pattern in entry_patterns:
        top.extend(pipeline.glob(pattern))
    return sorted(set(package_files + top))


def design_signature(cfg: Stage33Config, extra_files=()) -> str:
    h = hashlib.sha256()
    h.update(cfg.digest().encode())
    for p in list(implementation_paths()) + [Path(x) for x in extra_files]:
        if p.exists():
            h.update(p.name.encode())
            h.update(p.read_bytes())
    return h.hexdigest()


def prepare_provenance(cfg: Stage33Config) -> dict:
    paths = cfg.ensure_dirs()
    source_files = []
    candidates = [
        (cfg.stage2, ["complete_uncertainty_registry.pkl"]),
        (cfg.stage2, ["complete_kpump_features_by_cell_sweep.csv"]),
        (cfg.stage2, ["structurally_robust_resolved_manifest_enriched.csv"]),
        (cfg.stage3, ["FIM_intrinsic_effective6_mode_loadings.csv", "FIM_full11_mode_loadings.csv"]),
        (cfg.stage3, ["FIM_intrinsic_effective6_eigenspectra.csv"]),
        (cfg.stage31_32, ["stage31_source_library.csv"]),
        (cfg.stage31_32, ["stage31_structurally_robust_new_candidates_full.csv"]),
        (cfg.stage31_32, ["stage32_shared_operator_predictions_full_screen.csv.gz"]),
        (cfg.stage31_32, ["stage32_shared_operator_predictions_full_refine.csv.gz"]),
    ]
    for root, names in candidates:
        p = find_file(root, names, required=False)
        if p is not None:
            source_files.append(p)
    hashes = file_hash_table(source_files + implementation_paths())
    atomic_to_csv(hashes, paths["tables"] / "stage33_source_and_implementation_hashes.csv")
    cfg.save_resolved()
    payload = {
        "pipeline_version": "3.3.5-realized-core-crossvalidated",
        "stage2_read_only": True,
        "stage3_read_only": True,
        "stage31_32_read_only": True,
        "config_digest": cfg.digest(),
        "implementation_signature": design_signature(cfg, source_files),
        "n_hashed_files": int(len(hashes)),
    }
    atomic_write_json(payload, cfg.out / "stage33_prepare_summary.json")
    return payload
