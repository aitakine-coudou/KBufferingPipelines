from __future__ import annotations

from copy import deepcopy
from pathlib import Path
import hashlib
import pickle

import numpy as np
import pandas as pd
from scipy.stats import qmc

from .config import Stage33Config
from .io import atomic_to_csv, atomic_write_json, find_file, read_csv
from .loaders import load_stage2_registry
from .operators import FAMILIES, load_frozen_sources_and_profiles, simulate_operator_point, score_operator_points, rank_operator_scores
from .runtime import apply_effective_operator, set_stimulation, simulate_metrics, score_metrics, registry_entry, feature_vector
from .classifier import classify_feature_vector_from_bootstrap
from stage3.coordinates import coordinate_value, set_coordinate, coordinate_transform
from .structural import structural_one


def _preferred_points(cfg: Stage33Config, profile: str = "full") -> pd.DataFrame:
    """Load the operator frozen *after* the basin audit.

    Confirmation must never silently fall back to an isolated discovery optimum.
    Targets without a basin-supported point remain explicit negative outcomes.
    """
    paths = cfg.ensure_dirs()
    registry_path = paths["tables"] / "stage33_confirmatory_operator_registry.csv"
    if not registry_path.exists():
        raise RuntimeError(
            "Missing stage33_confirmatory_operator_registry.csv. Run the operator-basin "
            "stage before locked confirmation."
        )
    registry = read_csv(registry_path)
    if "confirmation_eligible" not in registry:
        raise RuntimeError("Confirmatory operator registry lacks confirmation_eligible.")
    return registry.loc[registry["confirmation_eligible"].fillna(False)].copy()


def _control_points(point: dict) -> list[dict]:
    identity = {k: point.get(k, 1.0 if k != "gate_midpoint_shift_mM" else 0.0) for k in ["Pkgap_factor", "alpha_s_factor", "rho_alpha_factor", "gate_midpoint_shift_mM", "gate_slope_factor", "gki_factor"]}
    identity.update({"Pkgap_factor": 1.0, "alpha_s_factor": 1.0, "rho_alpha_factor": 1.0, "gate_midpoint_shift_mM": 0.0, "gate_slope_factor": 1.0, "gki_factor": 1.0, "control_type": "identity"})
    reverse = {}
    for k in ["Pkgap_factor", "alpha_s_factor", "rho_alpha_factor", "gate_slope_factor", "gki_factor"]:
        v = max(float(point.get(k, 1.0)), 1e-12); reverse[k] = min(10.0, 1.0 / v)
    reverse["gate_midpoint_shift_mM"] = -float(point.get("gate_midpoint_shift_mM", 0.0))
    reverse["control_type"] = "operator_reversal"
    return [identity, reverse]


def _swap_expected_other(frame: pd.DataFrame, swap_mask: pd.Series) -> pd.DataFrame:
    out = frame.copy()
    mask = swap_mask.reindex(out.index, fill_value=False).astype(bool)
    if not mask.any():
        return out
    for a, b in [
        ("expected_region_accepted", "other_region_accepted"),
        ("expected_region_normalized_distance", "other_region_normalized_distance"),
        ("expected_region", "other_region"),
    ]:
        if a in out and b in out:
            tmp = out.loc[mask, a].copy()
            out.loc[mask, a] = out.loc[mask, b].to_numpy()
            out.loc[mask, b] = tmp.to_numpy()
    if "regional_closeness_margin" in out:
        out.loc[mask, "regional_closeness_margin"] = -pd.to_numeric(out.loc[mask, "regional_closeness_margin"], errors="coerce")
    if "expected_region_accepted" in out and "other_region_accepted" in out:
        ea = out["expected_region_accepted"].fillna(False).astype(bool)
        oa = out["other_region_accepted"].fillna(False).astype(bool)
        out["joint_accepted"] = ea & oa
        out["expected_region_specific"] = ea & ~oa
        out["wrong_region_only"] = oa & ~ea
    return out


def _parent_lineage_permutation_null(cfg: Stage33Config, frozen: pd.DataFrame) -> pd.DataFrame:
    """Permutation control at the parent-lineage level, without resimulation.

    All source children from one parent receive the same permuted phenotype label.
    This preserves the prediction table and lineage sizes while breaking the
    association between source lineage and regional phenotype.
    """
    if frozen.empty or cfg.confirmation_parent_permutation_reps <= 0:
        return pd.DataFrame()
    rng = np.random.default_rng(cfg.random_seed + 91000)
    outputs = []
    for target, target_frame in frozen.groupby("target_condition"):
        parent_labels = (
            target_frame[["parent_configuration_id", "expected_phenotype"]]
            .drop_duplicates("parent_configuration_id")
            .sort_values("parent_configuration_id")
        )
        parents = parent_labels["parent_configuration_id"].astype(str).to_numpy()
        labels = parent_labels["expected_phenotype"].astype(str).str.upper().to_numpy()
        if len(parents) < 2 or len(set(labels)) < 2:
            continue
        original_map = dict(zip(parents, labels))
        for rep in range(int(cfg.confirmation_parent_permutation_reps)):
            permuted_labels = rng.permutation(labels)
            mapping = dict(zip(parents, permuted_labels))
            g = target_frame.copy()
            new_labels = g["parent_configuration_id"].astype(str).map(mapping).fillna(g["expected_phenotype"].astype(str)).str.upper()
            old_labels = g["expected_phenotype"].astype(str).str.upper()
            swap = new_labels.ne(old_labels)
            g = _swap_expected_other(g, swap)
            g["expected_phenotype"] = new_labels
            g["confirmation_control"] = "parent_lineage_label_permutation"
            scores = score_operator_points(g)
            if len(scores):
                scores["permutation_rep"] = rep
                scores["confirmation_control"] = "parent_lineage_label_permutation"
                scores["target_condition"] = target
                scores["n_permuted_parent_lineages"] = int(sum(mapping[p] != original_map[p] for p in parents))
                outputs.append(scores)
    return pd.concat(outputs, ignore_index=True) if outputs else pd.DataFrame()


def run_locked_confirmation(cfg: Stage33Config, profile: str = "full") -> dict:
    paths = cfg.ensure_dirs()
    preferred = _preferred_points(cfg, profile)
    registry_all = read_csv(paths["tables"] / "stage33_confirmatory_operator_registry.csv")
    sources, profiles = load_frozen_sources_and_profiles(cfg, "confirmation")
    source_lookup = {str(r.source_configuration_id): r.to_dict() for _, r in sources.iterrows()}
    registry = load_stage2_registry(cfg)
    family_lookup = {f.name: f for f in FAMILIES}
    rows = []
    for _, selected in preferred.iterrows():
        family = family_lookup[selected.operator_family]
        point = selected.to_dict()
        point["operator_point_id"] = selected.operator_point_id
        point["confirmation_control"] = "frozen_operator"
        variants = [point]
        for control in _control_points(point):
            variants.append({
                **point,
                **control,
                "operator_point_id": f"{selected.operator_point_id}:{control['control_type']}",
                "confirmation_control": control["control_type"],
            })
        for sid, source_profiles in profiles.groupby("source_configuration_id"):
            source = source_lookup[sid]
            for variant in variants:
                for _, stim in source_profiles.iterrows():
                    result = simulate_operator_point(cfg, family, variant, source, stim.to_dict(), registry)
                    result["confirmation_control"] = variant["confirmation_control"]
                    result["basin_robust_fraction"] = selected.get("basin_robust_fraction", np.nan)
                    rows.append(result)
    detail = pd.DataFrame(rows)

    # Experimental-cell bootstrap regional probabilities for the frozen operator and controls.
    bootstrap_path = paths["tables"] / "stage33_experimental_classifier_bootstrap.pkl"
    if bootstrap_path.exists() and len(detail):
        with open(bootstrap_path, "rb") as handle:
            classifier_registry = pickle.load(handle)
        feature_names = classifier_registry.get("feature_names", cfg.feature_names)
        bootstrap_rows = []
        for _, row in detail.iterrows():
            vector = feature_vector(row.to_dict(), feature_names)
            bootstrap_rows.append(classify_feature_vector_from_bootstrap(
                vector, row.target_condition, int(row.target_current_na), row.expected_phenotype,
                classifier_registry, "LDA",
            ))
        detail = pd.concat([detail.reset_index(drop=True), pd.DataFrame(bootstrap_rows)], axis=1)

    # Row-level phenotype-label permutation: deterministic swap of expected versus other.
    frozen_rows = detail.loc[detail.get("confirmation_control", pd.Series("", index=detail.index)).eq("frozen_operator")].copy() if len(detail) else pd.DataFrame()
    if len(frozen_rows):
        permuted = frozen_rows.copy()
        permuted["expected_phenotype"] = permuted.expected_phenotype.map({"DH": "VH", "VH": "DH"})
        permuted = _swap_expected_other(permuted, pd.Series(True, index=permuted.index))
        permuted["confirmation_control"] = "phenotype_label_permutation"
        detail = pd.concat([detail, permuted], ignore_index=True)

    detail.to_csv(paths["tables"] / "stage33_locked_confirmation_predictions.csv.gz", index=False, compression="gzip")
    scores = []
    if len(detail):
        for control, group in detail.groupby("confirmation_control"):
            sc = score_operator_points(group)
            sc["confirmation_control"] = control
            scores.append(sc)
    score_df = pd.concat(scores, ignore_index=True) if scores else pd.DataFrame()
    atomic_to_csv(score_df, paths["tables"] / "stage33_locked_confirmation_scores.csv")

    parent_perm = _parent_lineage_permutation_null(cfg, frozen_rows)
    atomic_to_csv(parent_perm, paths["tables"] / "stage33_parent_lineage_permutation_scores.csv")
    parent_summary_rows = []
    if len(parent_perm):
        for target, group in parent_perm.groupby("target_condition"):
            vals = pd.to_numeric(group["balanced_expected_pass_fraction"], errors="coerce").dropna()
            parent_summary_rows.append({
                "target_condition": target,
                "n_permutation_scores": int(len(vals)),
                "balanced_pass_null_median": float(vals.median()) if len(vals) else np.nan,
                "balanced_pass_null_q95": float(vals.quantile(0.95)) if len(vals) else np.nan,
                "balanced_pass_null_max": float(vals.max()) if len(vals) else np.nan,
            })
    parent_summary = pd.DataFrame(parent_summary_rows)
    atomic_to_csv(parent_summary, paths["tables"] / "stage33_parent_lineage_permutation_summary.csv")

    missing_targets = registry_all.loc[~registry_all["confirmation_eligible"].fillna(False), "target_condition"].astype(str).tolist()
    summary = {
        "stage": "locked_confirmation",
        "n_confirmation_sources": int(sources.source_configuration_id.nunique()),
        "n_predictions": int(len(detail)),
        "n_controls": int(detail.confirmation_control.nunique()) if len(detail) else 0,
        "n_failures": int((~detail.simulation_ok.fillna(False)).sum()) if len(detail) and "simulation_ok" in detail else 0,
        "n_basin_supported_targets": int(preferred.target_condition.nunique()) if len(preferred) else 0,
        "targets_without_basin_supported_operator": missing_targets,
        "parent_lineage_permutation_reps": int(cfg.confirmation_parent_permutation_reps),
        "n_parent_lineage_permutation_scores": int(len(parent_perm)),
    }
    atomic_write_json(summary, cfg.out / "stage33_locked_confirmation_summary.json")
    return summary


FIM_EFFECTIVE_COORDS = [
    "gki", "Pkgap", "alpha_s", "rho_alpha", "gate_midpoint_mM", "gate_midpoint_slope_per_mM"
]


def _fim_tables(cfg: Stage33Config):
    loadings_path = find_file(cfg.stage3, ["FIM_intrinsic_effective6_mode_loadings.csv"], required=False)
    eig_path = find_file(cfg.stage3, ["FIM_intrinsic_effective6_eigenspectra.csv"], required=False)
    manifest_path = find_file(cfg.stage3, ["stage3_identifiability_source_manifest.csv"], required=False)
    scales_path = find_file(cfg.stage3, ["stage3_coordinate_linear_scales.csv"], required=False)
    if not all([loadings_path, eig_path, manifest_path]):
        return pd.DataFrame(), pd.DataFrame(), pd.DataFrame(), pd.DataFrame()
    return read_csv(loadings_path), read_csv(eig_path), read_csv(manifest_path), (read_csv(scales_path) if scales_path else pd.DataFrame())


def _effective_vector(row: dict | pd.Series) -> np.ndarray:
    return np.asarray([coordinate_value(row, c) for c in FIM_EFFECTIVE_COORDS], dtype=float)


def _nearest_fim_references(source: dict, manifest: pd.DataFrame, n: int = 3) -> pd.DataFrame:
    refs = manifest.copy()
    if "experiment" in refs:
        refs = refs.loc[refs["experiment"].astype(str).str.upper().eq("CONTROL")].copy()
    if refs.empty:
        return refs
    matrix = np.vstack([_effective_vector(r) for _, r in refs.iterrows()])
    x = _effective_vector(source)
    # Robust scaling on the FIM reference population. Log-positive coordinates are compared in log space.
    transformed = matrix.copy(); xt = x.copy()
    for j, c in enumerate(FIM_EFFECTIVE_COORDS):
        if coordinate_transform(c) == "log_positive":
            transformed[:, j] = np.log(np.maximum(transformed[:, j], 1e-15))
            xt[j] = np.log(max(xt[j], 1e-15))
    med = np.nanmedian(transformed, axis=0)
    q25 = np.nanquantile(transformed, .25, axis=0); q75 = np.nanquantile(transformed, .75, axis=0)
    scale = np.where((q75-q25) > 1e-12, q75-q25, 1.0)
    d = np.sqrt(np.nanmean(((transformed-med)/scale - (xt-med)/scale) ** 2, axis=1))
    refs = refs.assign(stage33_fim_reference_distance=d).sort_values("stage33_fim_reference_distance")
    return refs.head(min(n, len(refs)))


def _weak_subspace(source: dict, loadings: pd.DataFrame, eig: pd.DataFrame, manifest: pd.DataFrame) -> tuple[np.ndarray, list[str]]:
    refs = _nearest_fim_references(source, manifest, 3)
    vectors = []
    ref_ids = []
    for _, ref in refs.iterrows():
        cid = str(ref["configuration_id"])
        eg = eig.loc[eig["configuration_id"].astype(str).eq(cid)].copy()
        lg = loadings.loc[loadings["configuration_id"].astype(str).eq(cid)].copy()
        if eg.empty or lg.empty:
            continue
        eg["eigenvalue"] = pd.to_numeric(eg["eigenvalue"], errors="coerce")
        eg = eg.dropna(subset=["eigenvalue"]).sort_values("eigenvalue")
        if eg.empty:
            continue
        maxeig = max(float(eg["eigenvalue"].max()), 1e-300)
        weak_modes = eg.loc[eg["eigenvalue"] <= maxeig * 1e-6, "mode"].tolist()
        # Always retain at least the two weakest modes; cap at three per reference.
        for m in eg["mode"].tolist()[:2]:
            if m not in weak_modes:
                weak_modes.append(m)
        weak_modes = weak_modes[:3]
        for mode in weak_modes:
            mg = lg.loc[lg["mode"].eq(mode)]
            vec = np.zeros(len(FIM_EFFECTIVE_COORDS), dtype=float)
            for j, coordinate in enumerate(FIM_EFFECTIVE_COORDS):
                vals = pd.to_numeric(mg.loc[mg["coordinate"].eq(coordinate), "loading"], errors="coerce").dropna()
                if len(vals): vec[j] = float(vals.iloc[0])
            norm = np.linalg.norm(vec)
            if norm > 1e-12:
                vectors.append(vec/norm); ref_ids.append(f"{cid}:mode{mode}")
    if not vectors:
        return np.empty((len(FIM_EFFECTIVE_COORDS), 0)), []
    # Orthonormal basis for the union of nearby weak/null eigenspaces.
    U, svals, _ = np.linalg.svd(np.column_stack(vectors), full_matrices=False)
    rank = int(np.sum(svals > 1e-8))
    return U[:, :max(rank, 1)], ref_ids


def _apply_fim_subspace_perturbation(source: dict, direction: np.ndarray, amplitude: float, midpoint_scale: float) -> dict:
    out = dict(source)
    for j, coordinate in enumerate(FIM_EFFECTIVE_COORDS):
        base = float(coordinate_value(out, coordinate))
        delta = float(amplitude * direction[j])
        if coordinate_transform(coordinate) == "log_positive":
            value = max(base * np.exp(delta), 1e-15)
        else:
            value = base + delta * midpoint_scale
        out = set_coordinate(out, coordinate, value)
    return out


def run_fim_null_robustness(cfg: Stage33Config, limit_sources: int | None = None, panel: str = "confirmation") -> dict:
    paths = cfg.ensure_dirs()
    sources, profiles = load_frozen_sources_and_profiles(cfg, panel)
    if limit_sources:
        sources = sources.head(limit_sources)
        profiles = profiles.loc[profiles.source_configuration_id.isin(set(sources.source_configuration_id))]
    preferred = _preferred_points(cfg, "full")
    family_lookup = {f.name: f for f in FAMILIES}
    registry = load_stage2_registry(cfg)
    loadings, eig, manifest, scales = _fim_tables(cfg)
    if loadings.empty or eig.empty or manifest.empty:
        raise RuntimeError("Effective-6 FIM tables are required for Stage-3.3 FIM-null robustness.")
    midpoint_scale = 5.0
    if not scales.empty:
        vals = pd.to_numeric(scales.loc[scales["coordinate"].eq("gate_midpoint_mM"), "scale"], errors="coerce").dropna()
        if len(vals): midpoint_scale = max(float(vals.median()), 1.0)
    rng = np.random.default_rng(cfg.random_seed + 7007)
    rows = []
    source_lookup = {str(r.source_configuration_id): r.to_dict() for _, r in sources.iterrows()}
    for _, selected in preferred.iterrows():
        family = family_lookup[selected.operator_family]
        for sid, source_profiles in profiles.groupby("source_configuration_id"):
            source = source_lookup[sid]
            basis, ref_ids = _weak_subspace(source, loadings, eig, manifest)
            if basis.shape[1] == 0:
                rows.append({"source_configuration_id": sid, "operator_family": family.name, "CONTROL_equivalent": False, "operator_tested": False, "fim_error": "no weak/null basis"})
                continue
            for perturbation in range(cfg.confirmation_fim_null_perturbations):
                coeff = rng.normal(size=basis.shape[1]); coeff /= max(np.linalg.norm(coeff), 1e-12)
                amplitude = float(rng.uniform(0.03, 0.10))
                direction = basis @ coeff
                alternative = _apply_fim_subspace_perturbation(source, direction, amplitude, midpoint_scale)
                # Require all-six CONTROL validity.
                control_ok = True
                for _, stim in source_profiles.iterrows():
                    params = set_stimulation(alternative, stim.Kbath_middle_mM, stim.epsilon_effective_stim)
                    try:
                        _, metrics = simulate_metrics(params, "CONTROL", int(stim.target_current_na), cfg.simulation_dt_ms)
                        sc = score_metrics(metrics, registry_entry(registry, "CONTROL", int(stim.target_current_na), "POOLED"), cfg.feature_names)
                        if not sc["accepted"]:
                            control_ok = False; break
                    except Exception:
                        control_ok = False; break
                if not control_ok:
                    rows.append({"source_configuration_id": sid, "operator_family": family.name, "perturbation_index": perturbation, "CONTROL_equivalent": False, "structural_robust_all_six": False, "operator_tested": False, "fim_reference_modes": ";".join(ref_ids)})
                    continue
                # Require structural robustness at all frozen stimulation points before testing the operator.
                structural_ok = True
                for _, stim in source_profiles.iterrows():
                    params = set_stimulation(alternative, stim.Kbath_middle_mM, stim.epsilon_effective_stim)
                    params["configuration_id"] = f"{sid}:fimnull:{perturbation}"
                    sr = structural_one(cfg, params, int(stim.target_current_na))
                    if not bool(sr.get("structural_robust_all_five", False)):
                        structural_ok = False; break
                if not structural_ok:
                    rows.append({"source_configuration_id": sid, "operator_family": family.name, "perturbation_index": perturbation, "CONTROL_equivalent": True, "structural_robust_all_six": False, "operator_tested": False, "fim_reference_modes": ";".join(ref_ids)})
                    continue
                for _, stim in source_profiles.iterrows():
                    result = simulate_operator_point(cfg, family, selected.to_dict(), alternative, stim.to_dict(), registry)
                    result.update({"perturbation_index": perturbation, "CONTROL_equivalent": True, "structural_robust_all_six": True, "operator_tested": True, "fim_reference_modes": ";".join(ref_ids)})
                    rows.append(result)
    detail = pd.DataFrame(rows)
    detail.to_csv(paths["tables"] / "stage33_FIM_null_robustness_predictions.csv.gz", index=False, compression="gzip")
    tested = detail.loc[detail.get("operator_tested", pd.Series(False, index=detail.index)).fillna(False)] if len(detail) else detail
    scores = score_operator_points(tested) if len(tested) else pd.DataFrame()
    atomic_to_csv(scores, paths["tables"] / "stage33_FIM_null_robustness_scores.csv")
    summary = {
        "stage": "FIM_null_robustness",
        "panel": panel,
        "n_rows": int(len(detail)),
        "n_CONTROL_equivalent_records": int(detail.get("CONTROL_equivalent", pd.Series(False, index=detail.index)).fillna(False).sum()) if len(detail) else 0,
        "n_structurally_robust_records": int(detail.get("structural_robust_all_six", pd.Series(False, index=detail.index)).fillna(False).sum()) if len(detail) else 0,
        "n_operator_test_rows": int(len(tested)),
    }
    atomic_write_json(summary, cfg.out / "stage33_FIM_null_robustness_summary.json")
    return summary

