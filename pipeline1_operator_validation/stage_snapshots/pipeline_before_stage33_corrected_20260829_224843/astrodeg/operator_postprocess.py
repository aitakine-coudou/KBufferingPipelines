from __future__ import annotations

from pathlib import Path
from typing import Iterable, Mapping
import pickle

import numpy as np
import pandas as pd

from .config import NOMINAL_KBATH
from .experimental_complete import CORE_COVARIANCE_FEATURES, score_feature_vector

SCORE_SUFFIXES = (
    "mahalanobis_distance", "normalized_distance", "accepted", "n_features",
    "threshold", "threshold_method",
)


def load_registry(path: str | Path):
    with open(path, "rb") as fh:
        return pickle.load(fh)


def _drop_score_columns(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    drop = []
    for c in out.columns:
        if c in {"regional_acceptance_class", "regional_acceptance_class.1", "complete_data_acceptance_class"}:
            drop.append(c)
            continue
        if any(c == f"{scope}_{suffix}" for scope in ("pooled", "DH", "VH") for suffix in SCORE_SUFFIXES):
            drop.append(c)
    return out.drop(columns=drop, errors="ignore")


def feature_dict_from_row(row: Mapping) -> dict[str, float]:
    return {name: row.get(f"feature__{name}", np.nan) for name in CORE_COVARIANCE_FEATURES}


def rescore_grid(df: pd.DataFrame, registry, *, condition_col: str, current_col: str) -> pd.DataFrame:
    """Re-score an already simulated grid from saved feature columns.

    This function intentionally removes all prior covariance scores first. It avoids
    carrying stale CV-based acceptance flags when the primary threshold definition
    changes to the regularized chi-square Mahalanobis threshold.
    """
    d = _drop_score_columns(df)
    rows = []
    for rec in d.to_dict("records"):
        cond = str(rec[condition_col]).upper()
        cur = int(rec[current_col])
        feat = feature_dict_from_row(rec)
        scopes = ("pooled",) if cond == "CONTROL" else ("DH", "VH")
        for scope in scopes:
            model = registry.get((cond, cur, scope))
            if model is None:
                continue
            score = score_feature_vector(feat, model)
            rec.update({f"{scope}_{k}": v for k, v in score.items()})
        if cond == "CONTROL":
            rec["regional_acceptance_class"] = "pooled_control" if bool(rec.get("pooled_accepted", False)) else "neither"
        else:
            dh = bool(rec.get("DH_accepted", False))
            vh = bool(rec.get("VH_accepted", False))
            rec["regional_acceptance_class"] = "both" if dh and vh else ("DH_only" if dh else ("VH_only" if vh else "neither"))
            if np.isfinite(rec.get("DH_normalized_distance", np.nan)) and np.isfinite(rec.get("VH_normalized_distance", np.nan)):
                rec["joint_normalized_distance"] = max(float(rec["DH_normalized_distance"]), float(rec["VH_normalized_distance"]))
                rec["joint_accepted"] = bool(dh and vh)
        rows.append(rec)
    return pd.DataFrame(rows)


def rescore_evaluation(df: pd.DataFrame, registry) -> pd.DataFrame:
    d = rescore_grid(df, registry, condition_col="experiment", current_col="current_na")
    cls = []
    for r in d.to_dict("records"):
        cond = str(r["experiment"]).upper()
        if cond == "CONTROL":
            cls.append("pooled_control" if bool(r.get("pooled_accepted", False)) else "neither")
        else:
            dh, vh = bool(r.get("DH_accepted", False)), bool(r.get("VH_accepted", False))
            cls.append("both" if dh and vh else ("DH_only" if dh else ("VH_only" if vh else "neither")))
    d["complete_data_acceptance_class"] = cls
    return d


def _operator_point_columns(family: str) -> list[str]:
    x = "gs_over_gt_factor" if str(family).startswith("gsOverGt") else "gs_factor"
    return [x, "Pkgap_factor", "gkir_factor"]


def _scope_columns(region: str) -> tuple[str, str]:
    if region == "joint":
        return "joint_normalized_distance", "joint_accepted"
    return f"{region}_normalized_distance", f"{region}_accepted"


def _operator_anchor_distance(g: pd.DataFrame, target: str, family: str) -> np.ndarray:
    xcol = "gs_over_gt_factor" if str(family).startswith("gsOverGt") else "gs_factor"
    gkir_anchor = 1.0 if target == "MFA" else 0.1
    # Absolute factor-space distance is used only as a final deterministic tie-break.
    return (
        (pd.to_numeric(g[xcol], errors="coerce") - 0.30) ** 2
        + (pd.to_numeric(g["Pkgap_factor"], errors="coerce") - 0.30) ** 2
        + (pd.to_numeric(g["gkir_factor"], errors="coerce") - gkir_anchor) ** 2
    ).to_numpy(float)


def shared_operator_point_table(df: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Score each operator point as one operator shared across source configurations."""
    rows = []
    best = []
    for (target, family), g0 in df.groupby(["target_condition", "operator_family"], dropna=False):
        pcols = _operator_point_columns(str(family))
        for region in ("DH", "VH", "joint"):
            dcol, acol = _scope_columns(region)
            if dcol not in g0.columns:
                continue
            for keys, g in g0.groupby(pcols, dropna=False):
                if not isinstance(keys, tuple):
                    keys = (keys,)
                rec = {"target_condition": target, "operator_family": family, "region": region}
                rec.update(dict(zip(pcols, keys)))
                vals = pd.to_numeric(g[dcol], errors="coerce")
                acc = g[acol].fillna(False).astype(bool)
                rec.update({
                    "n_configurations": int(g.configuration_id.nunique()),
                    "n_source_currents": int(g.source_current_na.nunique()),
                    "pass_fraction": float(acc.mean()),
                    "median_normalized_distance": float(vals.median()),
                    "mean_normalized_distance": float(vals.mean()),
                    "max_normalized_distance": float(vals.max()),
                })
                rows.append(rec)
            s = pd.DataFrame([r for r in rows if r["target_condition"] == target and r["operator_family"] == family and r["region"] == region])
            if not s.empty:
                s = s.copy()
                s["anchor_distance"] = _operator_anchor_distance(s, str(target), str(family))
                q = s.sort_values(["pass_fraction", "median_normalized_distance", "anchor_distance"], ascending=[False, True, True]).iloc[0]
                best.append(q.to_dict())
    return pd.DataFrame(rows), pd.DataFrame(best)


def operator_anchor_summary(df: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for (target, family), g in df.groupby(["target_condition", "operator_family"]):
        xcol = "gs_over_gt_factor" if str(family).startswith("gsOverGt") else "gs_factor"
        gkir = 1.0 if target == "MFA" else 0.1
        q = g[
            np.isclose(pd.to_numeric(g[xcol], errors="coerce"), 0.30)
            & np.isclose(pd.to_numeric(g["Pkgap_factor"], errors="coerce"), 0.30)
            & np.isclose(pd.to_numeric(g["gkir_factor"], errors="coerce"), gkir)
        ]
        if q.empty:
            continue
        for region in ("DH", "VH", "joint"):
            dcol, acol = _scope_columns(region)
            if dcol not in q:
                continue
            rows.append({
                "target_condition": target,
                "operator_family": family,
                "region": region,
                xcol: 0.30,
                "Pkgap_factor": 0.30,
                "gkir_factor": gkir,
                "n_configurations": int(q.configuration_id.nunique()),
                "pass_fraction": float(q[acol].fillna(False).mean()),
                "median_normalized_distance": float(pd.to_numeric(q[dcol], errors="coerce").median()),
                "max_normalized_distance": float(pd.to_numeric(q[dcol], errors="coerce").max()),
            })
    return pd.DataFrame(rows)


def leave_one_configuration_out_operator(df: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    rows = []
    for (target, family), g0 in df.groupby(["target_condition", "operator_family"]):
        pcols = _operator_point_columns(str(family))
        for region in ("DH", "VH", "joint"):
            dcol, acol = _scope_columns(region)
            if dcol not in g0:
                continue
            for heldout in sorted(g0.configuration_id.unique()):
                train = g0[g0.configuration_id != heldout]
                test = g0[g0.configuration_id == heldout]
                agg = train.groupby(pcols, dropna=False).agg(
                    train_pass_fraction=(acol, lambda x: pd.Series(x).fillna(False).astype(bool).mean()),
                    train_median_normalized_distance=(dcol, "median"),
                    train_mean_normalized_distance=(dcol, "mean"),
                ).reset_index()
                if agg.empty:
                    continue
                agg["anchor_distance"] = _operator_anchor_distance(agg, str(target), str(family))
                choice = agg.sort_values(["train_pass_fraction", "train_median_normalized_distance", "anchor_distance"], ascending=[False, True, True]).iloc[0]
                mask = np.ones(len(test), dtype=bool)
                for c in pcols:
                    mask &= np.isclose(pd.to_numeric(test[c], errors="coerce"), float(choice[c]), equal_nan=True)
                hit = test.loc[mask]
                if hit.empty:
                    continue
                z = hit.iloc[0]
                rec = {
                    "heldout_configuration_id": heldout,
                    "heldout_source_current_na": int(z.source_current_na),
                    "target_condition": target,
                    "operator_family": family,
                    "region": region,
                    "heldout_normalized_distance": float(z[dcol]),
                    "heldout_accepted": bool(z[acol]),
                    "train_pass_fraction": float(choice.train_pass_fraction),
                    "train_median_normalized_distance": float(choice.train_median_normalized_distance),
                }
                for c in pcols:
                    rec[c] = float(choice[c])
                rows.append(rec)
    cv = pd.DataFrame(rows)
    if cv.empty:
        return cv, pd.DataFrame()
    summary = cv.groupby(["target_condition", "operator_family", "region"], as_index=False).agg(
        n_heldout=("heldout_configuration_id", "nunique"),
        heldout_pass_fraction=("heldout_accepted", "mean"),
        heldout_median_normalized_distance=("heldout_normalized_distance", "median"),
        heldout_max_normalized_distance=("heldout_normalized_distance", "max"),
    )
    return cv, summary


def _stim_point_cols() -> list[str]:
    return ["Kbath_middle_mM", "epsilon_effective_stim"]


def shared_stimulation_points(df: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    rows, best = [], []
    pcols = _stim_point_cols()
    for cond, target, region, g0 in _iter_stim_scopes(df):
        dcol, acol = _scope_columns(region if region != "pooled" else "pooled")
        for keys, g in g0.groupby(pcols):
            rec = {"condition": cond, "target_current_na": int(target), "region": region, **dict(zip(pcols, keys))}
            vals = pd.to_numeric(g[dcol], errors="coerce")
            rec.update({
                "n_configurations": int(g.configuration_id.nunique()),
                "pass_fraction": float(g[acol].fillna(False).mean()),
                "median_normalized_distance": float(vals.median()),
                "mean_normalized_distance": float(vals.mean()),
                "max_normalized_distance": float(vals.max()),
            })
            rows.append(rec)
        s = pd.DataFrame([r for r in rows if r["condition"] == cond and r["target_current_na"] == int(target) and r["region"] == region])
        if not s.empty:
            center = float(NOMINAL_KBATH[int(target)])
            s["nominal_distance"] = np.abs(s.Kbath_middle_mM - center) + np.abs(np.log(np.maximum(s.epsilon_effective_stim, 1e-30) / np.median(s.epsilon_effective_stim)))
            best.append(s.sort_values(["pass_fraction", "median_normalized_distance", "nominal_distance"], ascending=[False, True, True]).iloc[0].to_dict())
    return pd.DataFrame(rows), pd.DataFrame(best)


def _iter_stim_scopes(df: pd.DataFrame):
    for (cond, target), g in df.groupby(["condition", "target_current_na"]):
        scopes = ("pooled",) if str(cond).upper() == "CONTROL" else ("DH", "VH", "joint")
        for region in scopes:
            dcol, _ = _scope_columns(region)
            if dcol in g:
                yield str(cond).upper(), int(target), region, g


def leave_one_configuration_out_stimulation(df: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    rows = []
    pcols = _stim_point_cols()
    for cond, target, region, g0 in _iter_stim_scopes(df):
        dcol, acol = _scope_columns(region)
        for heldout in sorted(g0.configuration_id.unique()):
            train, test = g0[g0.configuration_id != heldout], g0[g0.configuration_id == heldout]
            agg = train.groupby(pcols).agg(
                train_pass_fraction=(acol, lambda x: pd.Series(x).fillna(False).astype(bool).mean()),
                train_median_normalized_distance=(dcol, "median"),
            ).reset_index()
            if agg.empty:
                continue
            center = float(NOMINAL_KBATH[int(target)])
            agg["nominal_distance"] = np.abs(agg.Kbath_middle_mM - center) + np.abs(np.log(np.maximum(agg.epsilon_effective_stim, 1e-30) / np.median(agg.epsilon_effective_stim)))
            choice = agg.sort_values(["train_pass_fraction", "train_median_normalized_distance", "nominal_distance"], ascending=[False, True, True]).iloc[0]
            hit = test[np.isclose(test.Kbath_middle_mM, choice.Kbath_middle_mM) & np.isclose(test.epsilon_effective_stim, choice.epsilon_effective_stim)]
            if hit.empty:
                continue
            z = hit.iloc[0]
            rows.append({
                "heldout_configuration_id": heldout,
                "heldout_source_current_na": int(z.source_current_na),
                "condition": cond,
                "target_current_na": int(target),
                "region": region,
                "selected_Kbath_middle_mM": float(choice.Kbath_middle_mM),
                "selected_epsilon_effective_stim": float(choice.epsilon_effective_stim),
                "train_pass_fraction": float(choice.train_pass_fraction),
                "train_median_normalized_distance": float(choice.train_median_normalized_distance),
                "heldout_normalized_distance": float(z[dcol]),
                "heldout_accepted": bool(z[acol]),
            })
    cv = pd.DataFrame(rows)
    if cv.empty:
        return cv, pd.DataFrame()
    per_config = cv.groupby(["heldout_configuration_id", "condition", "region"], as_index=False).agg(
        n_target_currents_accepted=("heldout_accepted", "sum"),
        fraction_currents_accepted=("heldout_accepted", "mean"),
        all_six_currents_accepted=("heldout_accepted", "all"),
        median_normalized_distance=("heldout_normalized_distance", "median"),
    )
    return cv, per_config


def stimulation_anchor_summary(df: pd.DataFrame, epsilon_table: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    med = epsilon_table.groupby(["condition", "current_na"])["median"].first().to_dict()
    rows = []
    for cond, target, region, g0 in _iter_stim_scopes(df):
        eps = med.get((cond, int(target)), np.nan)
        if not np.isfinite(eps):
            continue
        kb = float(NOMINAL_KBATH[int(target)])
        q = g0.iloc[(np.abs(g0.Kbath_middle_mM - kb) + np.abs(np.log(np.maximum(g0.epsilon_effective_stim, 1e-30) / eps))).argsort()[:g0.configuration_id.nunique()]]
        # Select one nearest point for each configuration.
        selected = []
        for _, h in g0.groupby("configuration_id"):
            ix = (np.abs(h.Kbath_middle_mM - kb) + np.abs(np.log(np.maximum(h.epsilon_effective_stim, 1e-30) / eps))).idxmin()
            selected.append(g0.loc[ix])
        q = pd.DataFrame(selected)
        dcol, acol = _scope_columns(region)
        for _, z in q.iterrows():
            rows.append({
                "configuration_id": z.configuration_id,
                "condition": cond,
                "target_current_na": int(target),
                "region": region,
                "Kbath_middle_mM": float(z.Kbath_middle_mM),
                "epsilon_effective_stim": float(z.epsilon_effective_stim),
                "normalized_distance": float(z[dcol]),
                "accepted": bool(z[acol]),
            })
    detail = pd.DataFrame(rows)
    if detail.empty:
        return detail, pd.DataFrame()
    coverage = detail.groupby(["configuration_id", "condition", "region"], as_index=False).agg(
        n_target_currents_accepted=("accepted", "sum"),
        fraction_currents_accepted=("accepted", "mean"),
        all_six_currents_accepted=("accepted", "all"),
        median_normalized_distance=("normalized_distance", "median"),
    )
    return detail, coverage


def parameter_prior_tables(db_trials: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    d = db_trials.copy()
    d["Pkgap"] = pd.to_numeric(d["pk"], errors="coerce") * pd.to_numeric(d["d"], errors="coerce")
    d["gs_over_gt"] = pd.to_numeric(d["gs"], errors="coerce") / pd.to_numeric(d["gt"], errors="coerce")
    d["epsilon_effective_stim"] = pd.to_numeric(d["eps"], errors="coerce") * pd.to_numeric(d.get("eps_middle", 1.0), errors="coerce")
    params = ["pk", "d", "Pkgap", "gs", "gs_over_gt", "gki", "epsilon_effective_stim", "K_bath_value_middle"]
    rows = []
    for (cond, cur), g in d.groupby(["experiment", "current_na"]):
        for p in params:
            x = pd.to_numeric(g[p], errors="coerce").replace([np.inf, -np.inf], np.nan).dropna()
            if x.empty:
                continue
            rows.append({
                "condition": cond, "current_na": int(cur), "parameter": p, "n": int(len(x)),
                "q05": float(x.quantile(.05)), "q10": float(x.quantile(.10)), "q25": float(x.quantile(.25)),
                "median": float(x.median()), "q75": float(x.quantile(.75)), "q90": float(x.quantile(.90)),
                "q95": float(x.quantile(.95)), "min": float(x.min()), "max": float(x.max()),
            })
    summary = pd.DataFrame(rows)
    wide = summary.pivot_table(index=["current_na", "parameter"], columns="condition", values="median", aggfunc="first").reset_index()
    for cond in ("MFA", "BARIUM"):
        if cond in wide and "CONTROL" in wide:
            wide[f"{cond}_median_over_CONTROL_median"] = wide[cond] / wide["CONTROL"].replace(0, np.nan)
    return summary, wide
