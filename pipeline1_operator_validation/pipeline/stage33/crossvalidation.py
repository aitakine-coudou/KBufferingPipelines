from __future__ import annotations

import numpy as np
import pandas as pd

from .config import Stage33Config
from .io import atomic_to_csv, atomic_write_json, read_csv
from .operators import score_operator_points, rank_operator_scores


def _prediction_path(cfg: Stage33Config, profile: str, panel: str):
    return cfg.ensure_dirs()["tables"] / f"stage33_operator_predictions_{profile}_{panel}_final.csv.gz"


def _training_phenotype_counts(frame: pd.DataFrame) -> dict[str, int]:
    if frame.empty: return {"DH": 0, "VH": 0}
    unique = frame[["source_configuration_id", "expected_phenotype"]].drop_duplicates()
    return {p: int(unique.expected_phenotype.astype(str).str.upper().eq(p).sum()) for p in ["DH", "VH"]}


def _select_points(training: pd.DataFrame, min_per_phenotype: int) -> pd.DataFrame:
    counts = _training_phenotype_counts(training)
    if min(counts.values()) < int(min_per_phenotype):
        return pd.DataFrame()
    scores = score_operator_points(training)
    if scores.empty: return scores
    ranked = rank_operator_scores(scores)
    return ranked.groupby("target_condition", group_keys=False).head(1).copy()


def _heldout_for_selected(heldout: pd.DataFrame, selected: pd.DataFrame, cv_type: str, fold_id: str, counts: dict) -> pd.DataFrame:
    rows = []
    for _, point in selected.iterrows():
        g = heldout.loc[
            heldout.operator_family.astype(str).eq(str(point.operator_family))
            & heldout.operator_point_id.astype(str).eq(str(point.operator_point_id))
            & heldout.target_condition.astype(str).eq(str(point.target_condition))
        ].copy()
        if g.empty: continue
        g["cv_type"] = cv_type
        g["fold_id"] = str(fold_id)
        g["selected_operator_family"] = str(point.operator_family)
        g["selected_operator_point_id"] = str(point.operator_point_id)
        g["training_current_coverage_count"] = point.get("current_coverage_count", np.nan)
        g["training_current_balanced_mean"] = point.get("current_balanced_mean", np.nan)
        g["training_balanced_expected_pass_fraction"] = point.get("balanced_expected_pass_fraction", np.nan)
        g["training_DH_sources"] = counts.get("DH", 0)
        g["training_VH_sources"] = counts.get("VH", 0)
        rows.append(g)
    return pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()


def _identity_rows(predictions: pd.DataFrame, heldout_mask: pd.Series, cv_type: str, fold_id: str) -> pd.DataFrame:
    h = predictions.loc[heldout_mask].copy()
    identity = h.loc[h.get("operator_point_type", pd.Series("", index=h.index)).astype(str).eq("identity")].copy()
    if identity.empty:
        # Identity is numerically duplicated across families. Keep one family per target.
        return identity
    identity = identity.sort_values(["target_condition", "operator_family", "operator_point_id"])
    keys = identity[["target_condition", "operator_family", "operator_point_id"]].drop_duplicates().groupby("target_condition", as_index=False).head(1)
    parts = []
    for _, k in keys.iterrows():
        g = identity.loc[
            identity.target_condition.eq(k.target_condition)
            & identity.operator_family.eq(k.operator_family)
            & identity.operator_point_id.eq(k.operator_point_id)
        ].copy()
        g["cv_type"] = cv_type
        g["fold_id"] = str(fold_id)
        g["control"] = "identity"
        parts.append(g)
    return pd.concat(parts, ignore_index=True) if parts else pd.DataFrame()


def _summarize_heldout(detail: pd.DataFrame) -> pd.DataFrame:
    if detail.empty: return pd.DataFrame()
    rows = []
    for (cv_type, target), g in detail.groupby(["cv_type", "target_condition"]):
        rates = {}
        for phenotype in ["DH", "VH"]:
            pg = g.loc[g.expected_phenotype.astype(str).str.upper().eq(phenotype)].copy()
            if len(pg):
                # Average within source first so each source is one unit even for current folds.
                sr = pg.groupby("source_configuration_id")["expected_region_accepted"].mean()
                rates[phenotype] = float(sr.mean())
            else:
                rates[phenotype] = np.nan
        finite = [v for v in rates.values() if np.isfinite(v)]
        rows.append({
            "cv_type": cv_type,
            "target_condition": target,
            "DH_heldout_expected_pass_fraction": rates["DH"],
            "VH_heldout_expected_pass_fraction": rates["VH"],
            "balanced_heldout_expected_pass_fraction": min(finite) if len(finite)==2 else np.nan,
            "overall_heldout_expected_pass_fraction": float(g.expected_region_accepted.fillna(False).mean()),
            "mean_heldout_regional_margin": float(pd.to_numeric(g.regional_closeness_margin, errors="coerce").mean()),
            "wrong_region_only_fraction": float(g.wrong_region_only.fillna(False).mean()),
            "simulation_success_fraction": float(g.simulation_ok.fillna(False).mean()),
            "n_heldout_sources": int(g.source_configuration_id.nunique()),
            "n_folds": int(g.fold_id.nunique()),
        })
    return pd.DataFrame(rows)


def run_crossvalidated_operator_selection(cfg: Stage33Config, profile: str = "full", panel: str | None = None) -> dict:
    panel = panel or str(cfg.realized_core_primary_panel)
    paths = cfg.ensure_dirs()
    predictions = pd.read_csv(_prediction_path(cfg, profile, panel), low_memory=False)
    if predictions.empty: raise RuntimeError("No final operator predictions available for cross-validation")
    details = []
    identities = []
    selections = []

    # Primary: leave one intrinsic source out. Family AND point are selected inside each training fold.
    if cfg.operator_source_loo:
        for sid in sorted(predictions.source_configuration_id.astype(str).unique()):
            test_mask = predictions.source_configuration_id.astype(str).eq(sid)
            training = predictions.loc[~test_mask].copy(); heldout = predictions.loc[test_mask].copy()
            counts = _training_phenotype_counts(training)
            selected = _select_points(training, cfg.operator_cv_min_training_per_phenotype)
            if selected.empty: continue
            selected = selected.copy(); selected["cv_type"]="leave_one_source_out"; selected["fold_id"]=sid
            selections.append(selected)
            d = _heldout_for_selected(heldout, selected, "leave_one_source_out", sid, counts)
            if len(d): details.append(d)
            ident = _identity_rows(predictions, test_mask, "leave_one_source_out", sid)
            if len(ident): identities.append(ident)

    # Primary complementary test: leave one current out and select across all families/points on the other five currents.
    if cfg.operator_current_loo:
        for current in sorted(pd.to_numeric(predictions.target_current_na, errors="coerce").dropna().astype(int).unique()):
            test_mask = pd.to_numeric(predictions.target_current_na, errors="coerce").eq(current)
            training = predictions.loc[~test_mask].copy(); heldout = predictions.loc[test_mask].copy()
            counts = _training_phenotype_counts(training)
            selected = _select_points(training, cfg.operator_cv_min_training_per_phenotype)
            if selected.empty: continue
            selected = selected.copy(); selected["cv_type"]="leave_one_current_out"; selected["fold_id"]=str(current)
            selections.append(selected)
            d = _heldout_for_selected(heldout, selected, "leave_one_current_out", str(current), counts)
            if len(d): details.append(d)
            ident = _identity_rows(predictions, test_mask, "leave_one_current_out", str(current))
            if len(ident): identities.append(ident)

    # Secondary sensitivity only: parent lineage is not a biological source gate.
    if cfg.operator_lineage_loo_sensitivity and "parent_configuration_id" in predictions:
        for parent in sorted(predictions.parent_configuration_id.astype(str).unique()):
            test_mask = predictions.parent_configuration_id.astype(str).eq(parent)
            training = predictions.loc[~test_mask].copy(); heldout = predictions.loc[test_mask].copy()
            counts = _training_phenotype_counts(training)
            selected = _select_points(training, cfg.operator_cv_min_training_per_phenotype)
            if selected.empty: continue
            selected = selected.copy(); selected["cv_type"]="leave_one_parent_lineage_out_sensitivity"; selected["fold_id"]=parent
            selections.append(selected)
            d = _heldout_for_selected(heldout, selected, "leave_one_parent_lineage_out_sensitivity", parent, counts)
            if len(d): details.append(d)

    detail = pd.concat(details, ignore_index=True) if details else pd.DataFrame()
    selection = pd.concat(selections, ignore_index=True) if selections else pd.DataFrame()
    identity = pd.concat(identities, ignore_index=True) if identities else pd.DataFrame()
    summary = _summarize_heldout(detail)

    atomic_to_csv(selection, paths["tables"] / "stage33_crossvalidated_operator_selections.csv")
    detail.to_csv(paths["tables"] / "stage33_crossvalidated_operator_heldout_predictions.csv.gz", index=False, compression="gzip")
    identity.to_csv(paths["tables"] / "stage33_crossvalidated_identity_heldout_predictions.csv.gz", index=False, compression="gzip")
    atomic_to_csv(summary, paths["tables"] / "stage33_crossvalidated_operator_summary.csv")

    stability_rows = []
    if len(selection):
        for (cv_type, target), g in selection.groupby(["cv_type","target_condition"]):
            freq = g.operator_family.astype(str).value_counts(normalize=True)
            stability_rows.append({
                "cv_type":cv_type,"target_condition":target,"n_folds":int(g.fold_id.nunique()),
                "modal_operator_family":str(freq.index[0]) if len(freq) else "",
                "modal_family_fraction":float(freq.iloc[0]) if len(freq) else np.nan,
                "n_distinct_selected_families":int(g.operator_family.nunique()),
                "n_distinct_selected_points":int(g.operator_point_id.nunique()),
            })
    stability = pd.DataFrame(stability_rows)
    atomic_to_csv(stability, paths["tables"] / "stage33_crossvalidated_operator_stability.csv")

    run_summary = {
        "stage":"crossvalidated_operator_selection",
        "panel":panel,
        "primary_generalization_unit":"intrinsic_source",
        "lineage_role":"secondary_sensitivity_only",
        "n_primary_sources":int(predictions.source_configuration_id.nunique()),
        "n_source_loo_folds":int(detail.loc[detail.cv_type.eq("leave_one_source_out"),"fold_id"].nunique()) if len(detail) else 0,
        "n_current_loo_folds":int(detail.loc[detail.cv_type.eq("leave_one_current_out"),"fold_id"].nunique()) if len(detail) else 0,
        "n_lineage_sensitivity_folds":int(detail.loc[detail.cv_type.eq("leave_one_parent_lineage_out_sensitivity"),"fold_id"].nunique()) if len(detail) else 0,
    }
    atomic_write_json(run_summary, cfg.out / "stage33_crossvalidated_operator_run_summary.json")
    return run_summary
