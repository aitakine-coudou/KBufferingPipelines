from __future__ import annotations

from pathlib import Path
import hashlib

from .config import Stage33Config
from .io import file_hash_table, find_file, atomic_to_csv, atomic_write_json

try:
    from ._differential_sensitivity_version import STAGE33_DIFFERENTIAL_SENSITIVITY_VERSION
except Exception:  # pragma: no cover - defensive compatibility
    STAGE33_DIFFERENTIAL_SENSITIVITY_VERSION = "3.3.6-differential-sensitivity-profile-audit"


def implementation_paths() -> list[Path]:
    package = Path(__file__).resolve().parent
    pipeline = package.parent
    package_files = list(package.glob("*.py"))
    entry_patterns = (
        "prepare_stage33.py",
        "run_stage33*.py",
        "select_stage33*.py",
        "freeze_stage33*.py",
        "calibrate_stage33*.py",
        "build_stage33*.py",
        "plot_stage33*.py",
        "validate_stage33*.py",
        "verify_stage33*.py",
        "configure_stage33*.py",
        "adopt_stage33*.py",
    )
    top: list[Path] = []
    for pattern in entry_patterns:
        top.extend(pipeline.glob(pattern))
    return sorted(set(package_files + top))


def design_signature(cfg: Stage33Config, extra_files=()) -> str:
    digest = hashlib.sha256()
    digest.update(cfg.digest().encode())
    for path in list(implementation_paths()) + [Path(x) for x in extra_files]:
        if path.exists():
            digest.update(path.name.encode())
            digest.update(path.read_bytes())
    return digest.hexdigest()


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
        path = find_file(root, names, required=False)
        if path is not None:
            source_files.append(path)
    hashes = file_hash_table(source_files + implementation_paths())
    atomic_to_csv(hashes, paths["tables"] / "stage33_source_and_implementation_hashes.csv")
    cfg.save_resolved()
    payload = {
        "pipeline_version": STAGE33_DIFFERENTIAL_SENSITIVITY_VERSION,
        "stage2_read_only": True,
        "stage3_read_only": True,
        "stage31_32_read_only": True,
        "config_digest": cfg.digest(),
        "implementation_signature": design_signature(cfg, source_files),
        "n_hashed_files": int(len(hashes)),
    }
    atomic_write_json(payload, cfg.out / "stage33_prepare_summary.json")
    return payload
