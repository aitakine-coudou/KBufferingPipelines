from __future__ import annotations

from pathlib import Path
import json
import math
import numpy as np
import pandas as pd
from sklearn.preprocessing import RobustScaler
from scipy.spatial.distance import pdist, squareform

from .config import Stage33Config
from .io import atomic_to_csv, atomic_write_json, read_csv
from .runtime import effective_coordinates, set_stimulation, simulate_metrics, registry_entry, feature_vector, uncertainty_arrays
from .loaders import load_stage2_registry
from .stimulation import assemble_candidate_pool


PRIMARY_ROLE = "PRIMARY_STRICT_CORE"
BACKUP_ROLE = "COVERAGE_CORE_BACKUP"


def _bool(frame: pd.DataFrame, column: str, default: bool = False) -> pd.Series:
    if column not in frame:
        return pd.Series(default, index=frame.index, dtype=bool)
    return frame[column].fillna(default).astype(bool)


def _merge_qualification(cfg: Stage33Config, profile: str = "full") -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    paths = cfg.ensure_dirs()
    q = read_csv(paths["tables"] / f"stage33_source_multicurrent_qualification_{profile}.csv")
    structural_path = paths["tables"] / f"stage33_source_multicurrent_structural_qualification_{profile}.csv"
    s = read_csv(structural_path) if structural_path.exists() else pd.DataFrame()
    pool = assemble_candidate_pool(cfg, profile)

    if "source_configuration_id" not in q:
        raise RuntimeError("Multicurrent qualification table lacks source_configuration_id")
    q = q.drop_duplicates("source_configuration_id").copy()

    structural_cols = [
        c for c in [
            "source_configuration_id", "profile_structural_pass_count",
            "profile_structural_all_six", "profile_structural_error_count",
            "profile_equilibrium_types",
        ] if c in s
    ]
    if structural_cols:
        q = q.merge(s[structural_cols].drop_duplicates("source_configuration_id"), on="source_configuration_id", how="left", suffixes=("", "__struct"))
    if "profile_structural_all_six" not in q:
        q["profile_structural_all_six"] = False
    if "profile_structural_pass_count" not in q:
        q["profile_structural_pass_count"] = 0
    if "profile_structural_error_count" not in q:
        q["profile_structural_error_count"] = 0

    join_cols = [c for c in ["source_configuration_id"] if c in pool and c in q]
    if not join_cols:
        raise RuntimeError("Candidate pool and qualification tables cannot be joined by source_configuration_id")
    merged = pool.merge(q, on=join_cols, how="inner", suffixes=("", "__qual"))
    # Prefer qualification phenotype if merge produced aliases.
    for c in ["expected_phenotype", "intrinsic_parameter_hash", "parent_configuration_id", "source_origin"]:
        qc = f"{c}__qual"
        if qc in merged:
            if c not in merged:
                merged[c] = merged[qc]
            else:
                merged[c] = merged[c].where(merged[c].notna(), merged[qc])
    return merged, q, s


def strict_primary_mask(frame: pd.DataFrame) -> pd.Series:
    return (
        frame["coverage_tier"].astype(str).eq("CORE_6_OF_6")
        & _bool(frame, "physical_pass_all_currents")
        & _bool(frame, "profile_gate_policy_pass")
        & _bool(frame, "profile_mechanism_consistent")
        & _bool(frame, "profile_structural_all_six")
    )


def coverage_core_mask(frame: pd.DataFrame) -> pd.Series:
    return frame["coverage_tier"].astype(str).eq("CORE_6_OF_6") & _bool(frame, "physical_pass_all_currents")


def _backup_reason(row: pd.Series) -> str:
    reasons = []
    if not bool(row.get("profile_gate_policy_pass", False)):
        reasons.append("gate_policy_fail")
    if not bool(row.get("profile_mechanism_consistent", False)):
        reasons.append("mechanism_consistency_fail")
    if pd.isna(row.get("profile_structural_all_six", np.nan)):
        reasons.append("structural_not_tested")
    elif not bool(row.get("profile_structural_all_six", False)):
        # Sources failing the pre-structural gate were intentionally never audited.
        if int(row.get("profile_structural_pass_count", 0) or 0) == 0 and int(row.get("profile_structural_error_count", 0) or 0) == 0:
            reasons.append("structural_not_tested")
        else:
            reasons.append("structural_fail")
    return ";".join(reasons) if reasons else "not_primary_for_unspecified_reason"


def _robust_pairwise(frame: pd.DataFrame, cols: list[str], prefix: str) -> pd.DataFrame:
    if len(frame) < 2 or not cols:
        return pd.DataFrame(columns=["source_i", "source_j", f"{prefix}_distance"])
    x = frame[cols].apply(pd.to_numeric, errors="coerce")
    good = [c for c in cols if x[c].notna().all()]
    if not good:
        return pd.DataFrame(columns=["source_i", "source_j", f"{prefix}_distance"])
    z = RobustScaler().fit_transform(x[good])
    d = squareform(pdist(z, metric="euclidean")) / math.sqrt(max(len(good), 1))
    ids = frame["source_configuration_id"].astype(str).tolist()
    rows = []
    for i in range(len(ids)):
        for j in range(i + 1, len(ids)):
            rows.append({"source_i": ids[i], "source_j": ids[j], f"{prefix}_distance": float(d[i, j])})
    return pd.DataFrame(rows)


def build_diversity_audit(cfg: Stage33Config, primary: pd.DataFrame, profile: str = "full") -> dict:
    paths = cfg.ensure_dirs()
    eff_rows = []
    for _, row in primary.iterrows():
        eff_rows.append({"source_configuration_id": row["source_configuration_id"], "expected_phenotype": row["expected_phenotype"], **effective_coordinates(row)})
    eff = pd.DataFrame(eff_rows)
    atomic_to_csv(eff, paths["tables"] / "stage33_realized_core_effective_coordinates.csv")

    regularized = read_csv(paths["tables"] / f"stage33_stimulation_regularized_path_{profile}.csv")
    regularized = regularized.loc[regularized.source_configuration_id.isin(set(primary.source_configuration_id))].copy()
    mech_cols = [c for c in ["D_F", "D_I", "activation", "gate_end"] if c in regularized]
    agg = regularized.groupby(["source_configuration_id", "expected_phenotype"], as_index=False)[mech_cols].mean() if mech_cols else regularized[["source_configuration_id", "expected_phenotype"]].drop_duplicates()
    atomic_to_csv(agg, paths["tables"] / "stage33_realized_core_multicurrent_mechanism_summary.csv")

    pair_frames = []
    for phenotype in ["DH", "VH"]:
        e = eff.loc[eff.expected_phenotype.astype(str).str.upper().eq(phenotype)].copy()
        ep = _robust_pairwise(e, [c for c in eff.columns if c.startswith("effective_")], "effective_parameter")
        if len(ep):
            ep["phenotype"] = phenotype
        m = agg.loc[agg.expected_phenotype.astype(str).str.upper().eq(phenotype)].copy()
        mp = _robust_pairwise(m, mech_cols, "multicurrent_mechanism")
        if len(mp):
            mp["phenotype"] = phenotype
        if len(ep) and len(mp):
            pair = ep.merge(mp, on=["source_i", "source_j", "phenotype"], how="outer")
        else:
            pair = ep if len(ep) else mp
        if len(pair): pair_frames.append(pair)
    pairs = pd.concat(pair_frames, ignore_index=True) if pair_frames else pd.DataFrame()
    atomic_to_csv(pairs, paths["tables"] / "stage33_realized_core_within_phenotype_pairwise_diversity.csv")

    summary = {
        "stage": "realized_core_diversity_audit",
        "n_primary": int(primary.source_configuration_id.nunique()),
        "n_DH": int(primary.expected_phenotype.astype(str).str.upper().eq("DH").sum()),
        "n_VH": int(primary.expected_phenotype.astype(str).str.upper().eq("VH").sum()),
        "n_parent_lineages": int(primary.parent_configuration_id.astype(str).nunique()) if "parent_configuration_id" in primary else 0,
        "distance_policy": "descriptive_only_no_hard_threshold",
        "lineage_policy": "metadata_and_sensitivity_only_no_hard_source_exclusion",
    }
    if len(pairs):
        for c in ["effective_parameter_distance", "multicurrent_mechanism_distance"]:
            if c in pairs:
                vals = pd.to_numeric(pairs[c], errors="coerce").dropna()
                if len(vals):
                    summary[f"{c}_median"] = float(vals.median())
                    summary[f"{c}_min"] = float(vals.min())
                    summary[f"{c}_max"] = float(vals.max())
    atomic_write_json(summary, cfg.out / "stage33_realized_core_diversity_summary.json")
    return summary


def adopt_realized_core(cfg: Stage33Config, profile: str = "full") -> dict:
    paths = cfg.ensure_dirs()
    merged, q, _ = _merge_qualification(cfg, profile)
    primary = merged.loc[strict_primary_mask(merged)].drop_duplicates("intrinsic_parameter_hash").copy()
    primary["analysis_panel"] = str(cfg.realized_core_primary_panel)
    primary["source_role"] = PRIMARY_ROLE
    primary["lineage_hard_gate_applied"] = False
    primary["distance_hard_gate_applied"] = False
    primary["operator_primary_weight"] = 1.0

    counts = primary.expected_phenotype.astype(str).str.upper().value_counts().to_dict()
    if counts.get("DH", 0) < int(cfg.realized_core_min_primary_DH) or counts.get("VH", 0) < int(cfg.realized_core_min_primary_VH):
        raise RuntimeError(f"Realized strict Core panel lacks a required phenotype: counts={counts}")

    # Coverage-Core backups are deliberately not promoted to the primary panel.  They
    # are kept for a predeclared post-freeze challenge/sensitivity layer only.
    backup = merged.loc[coverage_core_mask(merged) & ~strict_primary_mask(merged)].drop_duplicates("intrinsic_parameter_hash").copy()
    backup["analysis_panel"] = "backup"
    backup["source_role"] = BACKUP_ROLE
    backup["backup_exclusion_reason"] = backup.apply(_backup_reason, axis=1)
    backup["backup_use_policy"] = str(cfg.realized_core_backup_policy)

    atomic_to_csv(primary, paths["tables"] / "stage33_realized_core_source_manifest.csv")
    atomic_to_csv(backup, paths["tables"] / "stage33_realized_core_backup_manifest.csv")

    # Compatibility files consumed by the existing simulation engine.  In v3.3.5
    # analysis_panel='primary' means the full strict Core ensemble; no discovery/
    # confirmation source split is claimed.
    atomic_to_csv(primary, paths["tables"] / "stage33_frozen_source_manifest.csv")
    regularized = read_csv(paths["tables"] / f"stage33_stimulation_regularized_path_{profile}.csv")
    primary_profiles = regularized.loc[regularized.source_configuration_id.isin(set(primary.source_configuration_id))].copy()
    primary_profiles["analysis_panel"] = str(cfg.realized_core_primary_panel)
    atomic_to_csv(primary_profiles, paths["tables"] / "stage33_frozen_source_current_profiles.csv")

    lineage = primary[[c for c in ["source_configuration_id", "intrinsic_parameter_hash", "parent_configuration_id", "source_origin", "expected_phenotype", "analysis_panel"] if c in primary]].copy()
    lineage["lineage_role"] = "sensitivity_metadata_only"
    atomic_to_csv(lineage, paths["tables"] / "stage33_realized_core_lineage_registry.csv")

    coverage = []
    for phenotype in ["DH", "VH"]:
        strict_n = int(primary.expected_phenotype.astype(str).str.upper().eq(phenotype).sum())
        backup_n = int(backup.expected_phenotype.astype(str).str.upper().eq(phenotype).sum())
        coverage.append({"phenotype": phenotype, "n_strict_primary": strict_n, "n_coverage_core_backup": backup_n})
    coverage_df = pd.DataFrame(coverage)
    atomic_to_csv(coverage_df, paths["tables"] / "stage33_realized_core_coverage.csv")

    # Pipeline-2 source handoff is allowed for the strict primary sources; operator
    # fields are populated later without redefining source eligibility.
    p2_cols = [c for c in primary.columns if c not in {"analysis_panel"}]
    p2 = primary[p2_cols].copy()
    p2["pipeline2_source_status"] = "ELIGIBLE_STRICT_MULTICURRENT_CORE"
    p2["operator_status"] = "NOT_YET_EVALUATED"
    atomic_to_csv(p2, paths["tables"] / "pipeline2_realized_core_source_manifest.csv")

    diversity = build_diversity_audit(cfg, primary, profile)
    summary = {
        "stage": "adopt_realized_core",
        "status": "PASS",
        "n_primary_sources": int(primary.source_configuration_id.nunique()),
        "n_DH_primary": int(primary.expected_phenotype.astype(str).str.upper().eq("DH").sum()),
        "n_VH_primary": int(primary.expected_phenotype.astype(str).str.upper().eq("VH").sum()),
        "n_backup_sources": int(backup.source_configuration_id.nunique()),
        "n_DH_backup": int(backup.expected_phenotype.astype(str).str.upper().eq("DH").sum()),
        "n_VH_backup": int(backup.expected_phenotype.astype(str).str.upper().eq("VH").sum()),
        "n_primary_parent_lineages": int(primary.parent_configuration_id.astype(str).nunique()) if "parent_configuration_id" in primary else 0,
        "hard_lineage_gate": False,
        "hard_within_phenotype_distance_gate": False,
        "primary_panel": str(cfg.realized_core_primary_panel),
        "backup_policy": str(cfg.realized_core_backup_policy),
        "diversity_summary": diversity,
    }
    atomic_write_json(summary, cfg.out / "stage33_realized_core_adoption_summary.json")
    return summary


def build_source_atlas_data(cfg: Stage33Config, dt_ms: float | None = None) -> dict:
    paths = cfg.ensure_dirs()
    primary = read_csv(paths["tables"] / "stage33_realized_core_source_manifest.csv")
    profiles = read_csv(paths["tables"] / "stage33_frozen_source_current_profiles.csv")
    lookup = {str(r.source_configuration_id): r.to_dict() for _, r in primary.iterrows()}
    rows = []
    metric_rows = []
    residual_rows = []
    registry = load_stage2_registry(cfg)
    dt = float(dt_ms if dt_ms is not None else max(cfg.stimulation_dt_ms, 50.0))
    for sid, pg in profiles.groupby("source_configuration_id"):
        if sid not in lookup: continue
        source = lookup[sid]
        for _, stim in pg.iterrows():
            current = int(stim.target_current_na)
            params = set_stimulation(source, float(stim.Kbath_middle_mM), float(stim.epsilon_effective_stim))
            details, metrics = simulate_metrics(params, "CONTROL", current, dt)
            d = details["details"]
            for i in range(len(d["t_s"])):
                rows.append({
                    "source_configuration_id": sid,
                    "expected_phenotype": source.get("expected_phenotype"),
                    "parent_configuration_id": source.get("parent_configuration_id", sid),
                    "target_current_na": current,
                    "t_s": float(d["t_s"][i]),
                    "V_mV": float(d["V"][i]),
                    "Ko_mM": float(d["Ko"][i]),
                    "IKir": float(d["IKir"][i]),
                    "Igap": float(d["Igap"][i]),
                    "gate": float(d["gate"][i]),
                })
            mr = {
                "source_configuration_id": sid,
                "expected_phenotype": source.get("expected_phenotype"),
                "target_current_na": current,
                "Kbath_middle_mM": float(stim.Kbath_middle_mM),
                "epsilon_effective_stim": float(stim.epsilon_effective_stim),
                "CONTROL_normalized_distance": float(stim.get("normalized_distance", np.nan)),
                "CONTROL_accepted": bool(stim.get("accepted", False)),
            }
            for k, v in metrics.items():
                if np.isscalar(v) and not isinstance(v, (str, bytes)):
                    mr[k] = v
            metric_rows.append(mr)
            try:
                entry = registry_entry(registry, "CONTROL", current, "POOLED")
                center, cov, _ = uncertainty_arrays(entry)
                vec = feature_vector(metrics, cfg.feature_names)
                sd = np.sqrt(np.maximum(np.diag(cov), 1e-15))
                for fname, value, mu, sigma in zip(cfg.feature_names, vec, center, sd):
                    residual_rows.append({
                        "source_configuration_id": sid, "expected_phenotype": source.get("expected_phenotype"),
                        "target_current_na": current, "feature": fname, "simulated_value": float(value),
                        "experimental_center": float(mu), "experimental_sd_shrinkage": float(sigma),
                        "standardized_residual": float((value-mu)/sigma) if np.isfinite(value) else np.nan,
                    })
            except Exception:
                pass
    traj = pd.DataFrame(rows)
    metrics = pd.DataFrame(metric_rows)
    residuals = pd.DataFrame(residual_rows)
    traj.to_csv(paths["tables"] / "stage33_realized_core_CONTROL_trajectories.csv.gz", index=False, compression="gzip")
    atomic_to_csv(metrics, paths["tables"] / "stage33_realized_core_CONTROL_metrics.csv")
    atomic_to_csv(residuals, paths["tables"] / "stage33_realized_core_CONTROL_feature_residuals.csv")
    summary = {"stage": "realized_core_source_atlas_data", "n_sources": int(primary.source_configuration_id.nunique()), "n_source_current_rows": int(len(metrics)), "n_trajectory_rows": int(len(traj)), "n_feature_residual_rows": int(len(residuals)), "dt_ms": dt}
    atomic_write_json(summary, cfg.out / "stage33_realized_core_source_atlas_summary.json")
    return summary
