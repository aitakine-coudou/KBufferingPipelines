from __future__ import annotations

import pandas as pd

from .config import Stage3Config
from .coordinates import add_effective_coordinates, coordinate_registry
from .io import ensure_output_tree, load_ensemble, load_scope_manifest, source_paths, write_source_hashes, write_summary
from .outputs import latent_output_registry
from .phenotypes import build_phenotype_direction_registry


def prepare_stage3(cfg: Stage3Config) -> dict:
    paths = ensure_output_tree(cfg)
    write_source_hashes(cfg, paths["tables"] / "stage3_source_hashes.csv")

    ensemble = add_effective_coordinates(load_ensemble(cfg))
    scopes = load_scope_manifest(cfg)

    required = {
        "configuration_id", "db_file", "experiment", "current_na", "trial_number",
        "objective", "structural_analysis_resolved", "structural_robust_resolved",
    }
    missing = required - set(ensemble.columns)
    if missing:
        raise RuntimeError(f"Corrected ensemble is missing columns: {sorted(missing)}")

    if len(ensemble) != 3077:
        raise RuntimeError(f"Expected 3077 corrected robust configurations; found {len(ensemble)}.")
    if ensemble["configuration_id"].nunique() != len(ensemble):
        raise RuntimeError("Configuration IDs are not unique in the Stage 3 ensemble.")

    robust = (
        ensemble["structural_analysis_resolved"].astype(str).str.lower().isin(["true", "1", "1.0"])
        & ensemble["structural_robust_resolved"].astype(str).str.lower().isin(["true", "1", "1.0"])
    )
    if not robust.all():
        raise RuntimeError(f"Stage 3 ensemble contains {(~robust).sum()} unresolved/non-robust rows.")

    scope_ids = set(scopes["configuration_id"])
    missing_scope = set(ensemble["configuration_id"]) - scope_ids
    if missing_scope:
        raise RuntimeError(f"{len(missing_scope)} Stage 3 configurations have no scope rows.")

    control = ensemble[ensemble["experiment"].astype(str).str.upper().eq("CONTROL")]
    if len(control) != 1323:
        raise RuntimeError(f"Expected 1323 robust CONTROL configurations; found {len(control)}.")

    ensemble.to_csv(paths["tables"] / "stage3_configuration_ensemble.csv", index=False)
    scopes.to_csv(paths["tables"] / "stage3_scope_manifest.csv", index=False)
    coordinate_registry().to_csv(paths["tables"] / "stage3_parameter_coordinate_registry.csv", index=False)
    latent_output_registry().to_csv(paths["tables"] / "stage3_latent_output_registry.csv", index=False)
    phenotype_registry = build_phenotype_direction_registry(
        ensemble,
        source_paths(cfg)["kiani_thresholds"],
    )
    phenotype_registry.to_csv(
        paths["tables"] / "stage3_phenotype_direction_registry.csv",
        index=False,
    )

    summary = {
        "pipeline_version": "3.0.0",
        "config_digest": cfg.digest(),
        "n_configurations": int(len(ensemble)),
        "n_control_configurations": int(len(control)),
        "n_scope_rows": int(len(scopes)),
        "scope_counts": {str(k): int(v) for k, v in scopes["acceptance_scope"].value_counts().items()},
        "experiment_counts": {str(k): int(v) for k, v in ensemble["experiment"].value_counts().items()},
        "gate_family_counts": {str(k): int(v) for k, v in ensemble["gate_family"].value_counts(dropna=False).items()},
        "n_phenotype_direction_rules": int(len(phenotype_registry)),
        "stage2_results": str(cfg.stage2),
        "output_dir": str(cfg.out),
        "stage2_read_only": True,
    }
    write_summary(paths["root"] / "stage3_prepare_summary.json", summary)
    return summary
