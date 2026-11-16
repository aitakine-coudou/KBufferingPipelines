#!/usr/bin/env python3
"""Generate a comprehensive single-panel figure suite for Stages 3, 3.1 and 3.2.

The script reads completed result tables only. It does not rerun any ODE simulation.
It can reconstruct Stage-3.2 final shared-point scores from the full screen score table
and full refinement prediction table when the final postprocessor tables are absent.

Example
-------
python -u plot_stage3_stage31_stage32_complete.py \
  --stage3-results /path/to/complete_data_top300_stage3_generalized_operator \
  --stage31-32-results /path/to/complete_data_top300_stage31_32_source_completion
"""
from __future__ import annotations

import argparse
import json
import math
import re
import textwrap
from collections import Counter
from pathlib import Path
from typing import Iterable, Sequence

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


IDENTITY_POINT = {
    "Pkgap_factor": 1.0,
    "alpha_s_factor": 1.0,
    "rho_alpha_factor": 1.0,
    "gate_midpoint_shift_mM": 0.0,
    "gate_slope_factor": 1.0,
    "gki_factor": 1.0,
    "kir_rectification_slope_factor": 1.0,
    "kir_rectification_shift_mV": 0.0,
}

CATEGORY_SHORT = {
    "different_observable_function": "different voltage",
    "observational_equivalence_hidden_Ko_prediction_divergence": "hidden Ko divergence",
    "model_internal_functional_degeneracy_candidate_not_cell_level_validated": "functional-degeneracy candidate",
    "parameter_redundancy_or_practical_nonidentifiability": "redundancy / non-identifiability",
}

HYPOTHESIS_SHORT = {
    "mfa_shared_spatial_primary": "MFA spatial/gate",
    "barium_rectification_required_test": "Ba rectification, gki fixed",
    "barium_gki_reduction_test": "Ba gki reduction",
    "barium_gki_plus_rectification_test": "Ba gki + rectification",
}

PHENOTYPE_ORDER = ["DH_LIKE", "VH_LIKE_RECRUITED", "VH_PROXIMAL", "AMBIGUOUS"]
REGION_ORDER = ["DH", "VH"]
CURRENT_ORDER = [50, 75, 100, 125, 150, 175]


class FigureRegistry:
    def __init__(self, root: Path, resume: bool = False):
        self.root = root
        self.resume = bool(resume)
        self.rows: list[dict] = []

    def save(
        self,
        fig: plt.Figure,
        relative: str,
        *,
        category: str,
        title: str,
        source_tables: str,
        note: str = "",
    ) -> Path:
        path = self.root / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        if self.resume and path.exists() and path.stat().st_size > 0:
            plt.close(fig)
        else:
            fig.tight_layout()
            fig.savefig(path, dpi=220, bbox_inches="tight")
            plt.close(fig)
        self.rows.append(
            {
                "category": category,
                "figure": str(path.relative_to(self.root)),
                "title": title,
                "source_tables": source_tables,
                "note": note,
            }
        )
        return path

    def write(self) -> None:
        frame = pd.DataFrame(self.rows)
        old_path = self.root / "figure_manifest.csv"
        if old_path.exists() and old_path.stat().st_size > 1:
            old = pd.read_csv(old_path)
            frame = pd.concat([old, frame], ignore_index=True).drop_duplicates("figure", keep="last")
        frame = frame.sort_values(["category", "figure"]).reset_index(drop=True) if len(frame) else frame
        frame.to_csv(old_path, index=False)
        counts = frame.groupby("category").size().sort_index().to_dict() if len(frame) else {}
        summary = {
            "n_figures": int(len(frame)),
            "figures_by_category": {str(k): int(v) for k, v in counts.items()},
        }
        (self.root / "figure_suite_summary.json").write_text(json.dumps(summary, indent=2))


def read_csv(path: Path, **kwargs) -> pd.DataFrame:
    if not path.exists() or path.stat().st_size <= 1:
        return pd.DataFrame()
    return pd.read_csv(path, low_memory=False, **kwargs)


def as_bool(series: pd.Series) -> pd.Series:
    if series.dtype == bool:
        return series.fillna(False)
    return series.astype(str).str.strip().str.lower().isin(["true", "1", "1.0", "yes"])


def numeric(series: pd.Series) -> pd.Series:
    return pd.to_numeric(series, errors="coerce")


def short_label(value: object, width: int = 34) -> str:
    s = str(value)
    s = CATEGORY_SHORT.get(s, HYPOTHESIS_SHORT.get(s, s))
    return "\n".join(textwrap.wrap(s.replace("_", " "), width=width))


def finite_values(series: pd.Series) -> np.ndarray:
    x = numeric(series).replace([np.inf, -np.inf], np.nan).dropna().to_numpy(dtype=float)
    return x


def boxplot_by_group(
    registry: FigureRegistry,
    frame: pd.DataFrame,
    value: str,
    group: str,
    relative: str,
    *,
    category: str,
    title: str,
    ylabel: str,
    source_tables: str,
    order: Sequence | None = None,
    log_y: bool = False,
    note: str = "",
) -> None:
    if frame.empty or value not in frame or group not in frame:
        return
    work = frame[[group, value]].copy()
    work[value] = numeric(work[value])
    work = work.replace([np.inf, -np.inf], np.nan).dropna()
    if work.empty:
        return
    groups = list(order) if order is not None else sorted(work[group].astype(str).unique())
    data, labels = [], []
    for g in groups:
        vals = finite_values(work.loc[work[group].astype(str).eq(str(g)), value])
        if len(vals):
            data.append(vals)
            labels.append(short_label(g, 22))
    if not data:
        return
    fig, ax = plt.subplots(figsize=(max(7.2, 1.15 * len(data)), 5.2))
    ax.boxplot(data, tick_labels=labels, showfliers=False)
    ax.set_ylabel(ylabel)
    ax.set_xlabel(group.replace("_", " "))
    ax.set_title(title)
    if log_y:
        positive = np.concatenate([v[v > 0] for v in data if np.any(v > 0)]) if any(np.any(v > 0) for v in data) else np.array([])
        if len(positive):
            ax.set_yscale("log")
    ax.tick_params(axis="x", rotation=35)
    registry.save(fig, relative, category=category, title=title, source_tables=source_tables, note=note)


def bar_series(
    registry: FigureRegistry,
    series: pd.Series,
    relative: str,
    *,
    category: str,
    title: str,
    ylabel: str,
    xlabel: str,
    source_tables: str,
    horizontal: bool = False,
    ylim: tuple[float, float] | None = None,
    note: str = "",
) -> None:
    s = series.dropna()
    if s.empty:
        return
    fig, ax = plt.subplots(figsize=(max(7.5, 0.55 * len(s) + 4), max(4.8, 0.32 * len(s) + 3) if horizontal else 5.2))
    labels = [short_label(v, 28) for v in s.index]
    if horizontal:
        ax.barh(labels, s.to_numpy(dtype=float))
        ax.set_xlabel(ylabel)
        ax.set_ylabel(xlabel)
    else:
        ax.bar(labels, s.to_numpy(dtype=float))
        ax.set_ylabel(ylabel)
        ax.set_xlabel(xlabel)
        ax.tick_params(axis="x", rotation=35)
    ax.set_title(title)
    if ylim is not None:
        if horizontal:
            ax.set_xlim(*ylim)
        else:
            ax.set_ylim(*ylim)
    registry.save(fig, relative, category=category, title=title, source_tables=source_tables, note=note)


def grouped_bar(
    registry: FigureRegistry,
    pivot: pd.DataFrame,
    relative: str,
    *,
    category: str,
    title: str,
    ylabel: str,
    xlabel: str,
    source_tables: str,
    stacked: bool = False,
    ylim: tuple[float, float] | None = None,
    note: str = "",
) -> None:
    if pivot.empty:
        return
    p = pivot.copy()
    p.index = [short_label(v, 24) for v in p.index]
    p.columns = [short_label(v, 24) for v in p.columns]
    fig, ax = plt.subplots(figsize=(max(8, 0.8 * len(p) + 4), 5.4))
    p.plot(kind="bar", stacked=stacked, ax=ax)
    ax.set_ylabel(ylabel)
    ax.set_xlabel(xlabel)
    ax.set_title(title)
    ax.tick_params(axis="x", rotation=35)
    if ylim is not None:
        ax.set_ylim(*ylim)
    ax.legend(loc="best", fontsize=8)
    registry.save(fig, relative, category=category, title=title, source_tables=source_tables, note=note)


def heatmap(
    registry: FigureRegistry,
    matrix: pd.DataFrame,
    relative: str,
    *,
    category: str,
    title: str,
    source_tables: str,
    colorbar_label: str,
    note: str = "",
) -> None:
    if matrix.empty:
        return
    m = matrix.copy()
    fig, ax = plt.subplots(figsize=(max(8, 0.65 * len(m.columns) + 4), max(5.5, 0.35 * len(m.index) + 3)))
    im = ax.imshow(m.to_numpy(dtype=float), aspect="auto")
    ax.set_xticks(range(len(m.columns)), [short_label(c, 18) for c in m.columns], rotation=45, ha="right")
    ax.set_yticks(range(len(m.index)), [short_label(i, 28) for i in m.index])
    ax.set_title(title)
    fig.colorbar(im, ax=ax, label=colorbar_label)
    registry.save(fig, relative, category=category, title=title, source_tables=source_tables, note=note)


def scatter_plot(
    registry: FigureRegistry,
    frame: pd.DataFrame,
    x: str,
    y: str,
    relative: str,
    *,
    category: str,
    title: str,
    xlabel: str,
    ylabel: str,
    source_tables: str,
    hue: str | None = None,
    size: str | None = None,
    xlog: bool = False,
    ylog: bool = False,
    xline: float | None = None,
    yline: float | None = None,
    note: str = "",
    alpha: float = 0.55,
) -> None:
    cols = [x, y] + ([hue] if hue else []) + ([size] if size else [])
    if frame.empty or any(c not in frame for c in cols):
        return
    work = frame[cols].copy()
    work[x] = numeric(work[x])
    work[y] = numeric(work[y])
    work = work.replace([np.inf, -np.inf], np.nan).dropna(subset=[x, y])
    if work.empty:
        return
    fig, ax = plt.subplots(figsize=(8, 5.5))
    if hue is None:
        s = 18
        if size:
            sv = numeric(work[size]).fillna(0)
            s = 12 + 35 * (sv - sv.min()) / (sv.max() - sv.min() + 1e-12)
        ax.scatter(work[x], work[y], s=s, alpha=alpha)
    else:
        for label, group in work.groupby(hue, dropna=False):
            s = 18
            if size:
                sv = numeric(group[size]).fillna(0)
                s = 12 + 35 * (sv - sv.min()) / (sv.max() - sv.min() + 1e-12)
            ax.scatter(group[x], group[y], s=s, alpha=alpha, label=short_label(label, 24))
        ax.legend(loc="best", fontsize=7)
    if xlog and np.all(work[x] > 0):
        ax.set_xscale("log")
    if ylog and np.all(work[y] > 0):
        ax.set_yscale("log")
    if xline is not None:
        ax.axvline(xline, linestyle="--", linewidth=1)
    if yline is not None:
        ax.axhline(yline, linestyle="--", linewidth=1)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.set_title(title)
    registry.save(fig, relative, category=category, title=title, source_tables=source_tables, note=note)


def line_by_group(
    registry: FigureRegistry,
    frame: pd.DataFrame,
    x: str,
    y: str,
    group: str,
    relative: str,
    *,
    category: str,
    title: str,
    xlabel: str,
    ylabel: str,
    source_tables: str,
    ylog: bool = False,
    note: str = "",
) -> None:
    if frame.empty or any(c not in frame for c in [x, y, group]):
        return
    fig, ax = plt.subplots(figsize=(8.5, 5.4))
    plotted = False
    for label, g in frame.groupby(group, dropna=False):
        gg = g[[x, y]].copy()
        gg[x] = numeric(gg[x]); gg[y] = numeric(gg[y])
        gg = gg.replace([np.inf, -np.inf], np.nan).dropna().sort_values(x)
        if len(gg):
            ax.plot(gg[x], gg[y], marker="o", linewidth=1.5, label=short_label(label, 26))
            plotted = True
    if not plotted:
        plt.close(fig); return
    if ylog:
        ax.set_yscale("log")
    ax.set_xlabel(xlabel); ax.set_ylabel(ylabel); ax.set_title(title)
    ax.legend(loc="best", fontsize=7)
    registry.save(fig, relative, category=category, title=title, source_tables=source_tables, note=note)


def operator_complexity(row: pd.Series | dict) -> float:
    values = []
    for name in (
        "Pkgap_factor", "alpha_s_factor", "rho_alpha_factor",
        "gate_slope_factor", "gki_factor", "kir_rectification_slope_factor",
    ):
        value = float(row.get(name, 1.0))
        values.append(math.log(max(value, 1e-12)) ** 2)
    values.append((float(row.get("gate_midpoint_shift_mM", 0.0)) / 50.0) ** 2)
    values.append((float(row.get("kir_rectification_shift_mV", 0.0)) / 30.0) ** 2)
    return float(math.sqrt(sum(values)))


def aggregate_stage32_refine(refine_path: Path) -> pd.DataFrame:
    cols = [
        "configuration_id", "baseline_expected_region", "target_condition",
        "operator_family", "operator_hypothesis_class", "operator_exploratory",
        "operator_phase", "operator_point_id", "operator_point_type",
        "expected_region_accepted", "other_region_accepted", "joint_accepted",
        "expected_region_normalized_distance", "other_region_normalized_distance",
        "regional_specificity_class", "regional_closeness_margin",
        "post_operator_direction_fraction", "simulation_ok", "error",
        *IDENTITY_POINT.keys(),
    ]
    df = pd.read_csv(refine_path, usecols=lambda c: c in cols, low_memory=False)
    for c in ["expected_region_accepted", "other_region_accepted", "joint_accepted", "simulation_ok"]:
        if c in df:
            df[c] = as_bool(df[c].fillna(False))
    group_cols = [
        "target_condition", "operator_family", "operator_hypothesis_class",
        "operator_exploratory", "operator_phase", "operator_point_id", "operator_point_type",
    ]
    rows = []
    for keys, g in df.groupby(group_cols, dropna=False, sort=False):
        rec = dict(zip(group_cols, keys))
        valid = g[g["simulation_ok"]].copy()
        dh = valid[valid["baseline_expected_region"].eq("DH")]
        vh = valid[valid["baseline_expected_region"].eq("VH")]
        dhp = dh["expected_region_accepted"].mean() if len(dh) else np.nan
        vhp = vh["expected_region_accepted"].mean() if len(vh) else np.nan
        rec.update({
            "n_configurations": int(valid["configuration_id"].nunique()),
            "n_DH_like_sources": int(dh["configuration_id"].nunique()),
            "n_VH_like_sources": int(vh["configuration_id"].nunique()),
            "simulation_success_fraction": len(valid) / len(g) if len(g) else np.nan,
            "DH_expected_pass_fraction": dhp,
            "VH_expected_pass_fraction": vhp,
            "overall_expected_pass_fraction": valid["expected_region_accepted"].mean() if len(valid) else np.nan,
            "balanced_expected_pass_fraction": min(dhp, vhp) if np.isfinite(dhp) and np.isfinite(vhp) else np.nan,
            "harmonic_expected_pass_fraction": 2 * dhp * vhp / (dhp + vhp + 1e-12) if np.isfinite(dhp) and np.isfinite(vhp) else np.nan,
            "expected_region_specific_fraction": valid["regional_specificity_class"].eq("expected_region_specific").mean() if len(valid) else np.nan,
            "joint_expected_region_closer_fraction": valid["regional_specificity_class"].eq("joint_accepted_expected_region_closer").mean() if len(valid) else np.nan,
            "joint_overlap_fraction": valid["joint_accepted"].mean() if len(valid) else np.nan,
            "wrong_region_only_fraction": valid["regional_specificity_class"].eq("wrong_region_only").mean() if len(valid) else np.nan,
            "median_expected_region_normalized_distance": numeric(valid["expected_region_normalized_distance"]).median(),
            "median_other_region_normalized_distance": numeric(valid["other_region_normalized_distance"]).median(),
            "median_regional_closeness_margin": numeric(valid["regional_closeness_margin"]).median(),
            "median_post_operator_direction_fraction": numeric(valid["post_operator_direction_fraction"]).median(),
        })
        for c, default in IDENTITY_POINT.items():
            rec[c] = float(g.iloc[0].get(c, default))
        rec["operator_complexity"] = operator_complexity(rec)
        rows.append(rec)
    return pd.DataFrame(rows)


def reconstruct_stage32_tables(stage32_tables: Path, output_tables: Path) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    output_tables.mkdir(parents=True, exist_ok=True)
    existing_names = [
        "stage32_shared_operator_scores_full_final_reconstructed.csv",
        "stage32_best_shared_point_per_family_full_final_reconstructed.csv",
        "stage32_preferred_shared_operator_full_final_reconstructed.csv",
        "stage32_preferred_shared_operator_by_hypothesis_full_final_reconstructed.csv",
    ]
    existing_paths = [stage32_tables / name for name in existing_names]
    if all(path.exists() and path.stat().st_size > 1 for path in existing_paths):
        frames = [read_csv(path) for path in existing_paths]
        for path, frame in zip(existing_paths, frames):
            frame.to_csv(output_tables / path.name, index=False)
        return frames[0], frames[1], frames[2], frames[3]
    screen_scores = read_csv(stage32_tables / "stage32_shared_operator_scores_full_screen.csv")
    refine_path = stage32_tables / "stage32_shared_operator_predictions_full_refine.csv.gz"
    if screen_scores.empty or not refine_path.exists():
        return pd.DataFrame(), pd.DataFrame(), pd.DataFrame(), pd.DataFrame()
    refine_scores = aggregate_stage32_refine(refine_path)
    all_scores = pd.concat([screen_scores, refine_scores], ignore_index=True, sort=False)
    rank_cols = [
        "balanced_expected_pass_fraction", "overall_expected_pass_fraction",
        "median_post_operator_direction_fraction", "median_expected_region_normalized_distance",
        "operator_complexity", "operator_point_id",
    ]
    ranked = all_scores.sort_values(rank_cols, ascending=[False, False, False, True, True, True], kind="stable")
    family = ranked.groupby(["target_condition", "operator_family"], group_keys=False).head(1).reset_index(drop=True)
    target = ranked.groupby("target_condition", group_keys=False).head(1).reset_index(drop=True)
    hypothesis = ranked.groupby(["target_condition", "operator_hypothesis_class"], group_keys=False).head(1).reset_index(drop=True)
    refine_scores.to_csv(output_tables / "stage32_shared_operator_scores_full_refine_reconstructed.csv", index=False)
    all_scores.to_csv(output_tables / "stage32_shared_operator_scores_full_final_reconstructed.csv", index=False)
    family.to_csv(output_tables / "stage32_best_shared_point_per_family_full_final_reconstructed.csv", index=False)
    target.to_csv(output_tables / "stage32_preferred_shared_operator_full_final_reconstructed.csv", index=False)
    hypothesis.to_csv(output_tables / "stage32_preferred_shared_operator_by_hypothesis_full_final_reconstructed.csv", index=False)
    return all_scores, family, target, hypothesis


def extract_winner_source_rows(stage32_tables: Path, winners: pd.DataFrame, output_tables: Path) -> pd.DataFrame:
    existing = stage32_tables / "stage32_best_shared_operator_source_results_full_reconstructed.csv"
    if existing.exists() and existing.stat().st_size > 1:
        out = read_csv(existing)
        out.to_csv(output_tables / existing.name, index=False)
        return out
    if winners.empty:
        return pd.DataFrame()
    files = {
        "refine": stage32_tables / "stage32_shared_operator_predictions_full_refine.csv.gz",
        "screen": stage32_tables / "stage32_shared_operator_predictions_full_screen.csv.gz",
    }
    pieces = []
    for _, row in winners.iterrows():
        phase = str(row["operator_phase"])
        p = files.get(phase)
        if p is None or not p.exists():
            continue
        point = str(row["operator_point_id"])
        target = str(row["target_condition"])
        for chunk in pd.read_csv(p, chunksize=20000, low_memory=False):
            mask = chunk["operator_point_id"].astype(str).eq(point) & chunk["target_condition"].astype(str).eq(target)
            if mask.any():
                pieces.append(chunk.loc[mask].copy())
    out = pd.concat(pieces, ignore_index=True, sort=False) if pieces else pd.DataFrame()
    if not out.empty:
        out.to_csv(output_tables / "stage32_best_shared_operator_source_results_full_reconstructed.csv", index=False)
        accepted = out[as_bool(out["expected_region_accepted"])].copy()
        accepted.to_csv(output_tables / "stage32_expected_region_accepted_source_transform_pairs_full_reconstructed.csv", index=False)
    return out


def make_stage3_identifiability(reg: FigureRegistry, s3: Path) -> dict:
    category = "01_stage3_identifiability"
    basis = read_csv(s3 / "FIM_basis_comparison.csv")
    subset = read_csv(s3 / "FIM_parameter_subset_selection.csv")
    outputs = {}
    if not basis.empty:
        basis_order = ["full11", "intrinsic_raw7", "intrinsic_effective6", "consensus_subset"]
        boxplot_by_group(reg, basis, "rank_gt_1e-12", "basis", f"{category}/fim_rank_by_basis.png", category=category,
                         title="Stage 3: local FIM numerical rank by coordinate basis", ylabel="Rank above 1e-12", source_tables="FIM_basis_comparison.csv", order=basis_order)
        boxplot_by_group(reg, basis, "condition_number_positive", "basis", f"{category}/fim_condition_number_by_basis.png", category=category,
                         title="Stage 3: positive FIM condition number by coordinate basis", ylabel="Positive condition number", source_tables="FIM_basis_comparison.csv", order=basis_order, log_y=True)
        boxplot_by_group(reg, basis, "log10_eigenvalue_span_positive", "basis", f"{category}/fim_eigenspan_by_basis.png", category=category,
                         title="Stage 3: positive FIM eigenspectrum width", ylabel="log10 eigenvalue span", source_tables="FIM_basis_comparison.csv", order=basis_order)
        boxplot_by_group(reg, basis, "smallest_nonzero_eigenvalue", "basis", f"{category}/fim_smallest_eigenvalue_by_basis.png", category=category,
                         title="Stage 3: smallest nonzero FIM eigenvalue", ylabel="Smallest nonzero eigenvalue", source_tables="FIM_basis_comparison.csv", order=basis_order, log_y=True)
        p = basis.groupby(["experiment", "basis"])["rank_gt_1e-12"].median().unstack()
        grouped_bar(reg, p, f"{category}/fim_median_rank_by_experiment.png", category=category,
                    title="Median FIM rank by condition and coordinate basis", ylabel="Median rank", xlabel="Condition", source_tables="FIM_basis_comparison.csv")
        summary = basis.groupby("basis").agg(median_rank=("rank_gt_1e-12", "median"), median_condition=("condition_number_positive", "median"), median_span=("log10_eigenvalue_span_positive", "median")).reset_index()
        outputs["fim_basis_summary"] = summary
    if not subset.empty:
        n_scope = subset[["configuration_id", "acceptance_scope"]].drop_duplicates().shape[0]
        freq = subset["coordinate"].value_counts().sort_values()
        bar_series(reg, freq / n_scope, f"{category}/consensus_coordinate_selection_frequency.png", category=category,
                   title="Consensus FIM coordinate-selection frequency", ylabel="Fraction of scope-specific FIMs", xlabel="Coordinate", source_tables="FIM_parameter_subset_selection.csv", horizontal=True, ylim=(0, 1))
        med_rank = subset.groupby("coordinate")["selection_rank"].median().sort_values(ascending=False)
        bar_series(reg, med_rank, f"{category}/consensus_coordinate_median_selection_rank.png", category=category,
                   title="Median selection rank when a coordinate enters the consensus FIM", ylabel="Median selection rank", xlabel="Coordinate", source_tables="FIM_parameter_subset_selection.csv", horizontal=True)
        outputs["consensus_frequency"] = (freq / n_scope).rename("fraction").reset_index().rename(columns={"index": "coordinate"})
    for basis_name in ["effective", "raw"]:
        obs = read_csv(s3 / f"observable_sensitivities_{basis_name}.csv", usecols=["coordinate", "output", "derivative"])
        mech = read_csv(s3 / f"mechanistic_sensitivities_{basis_name}.csv", usecols=["coordinate", "output", "derivative"])
        if not obs.empty:
            obs["abs_derivative"] = numeric(obs["derivative"]).abs()
            m = obs.pivot_table(index="output", columns="coordinate", values="abs_derivative", aggfunc="median")
            heatmap(reg, np.log10(m + 1e-12), f"{category}/observable_sensitivity_{basis_name}_heatmap.png", category=category,
                    title=f"Observable voltage sensitivities: {basis_name} coordinates", source_tables=f"observable_sensitivities_{basis_name}.csv", colorbar_label="log10 median |derivative|",
                    note="Seven voltage features used by the experimental covariance.")
        if not mech.empty:
            mech["abs_derivative"] = numeric(mech["derivative"]).abs()
            m = mech.pivot_table(index="output", columns="coordinate", values="abs_derivative", aggfunc="median")
            heatmap(reg, np.log10(m + 1e-12), f"{category}/mechanistic_sensitivity_{basis_name}_heatmap.png", category=category,
                    title=f"Latent-mechanism sensitivities: {basis_name} coordinates", source_tables=f"mechanistic_sensitivities_{basis_name}.csv", colorbar_label="log10 median |scaled derivative|",
                    note="Latent-output Gram analysis, not an experimental FIM.")
            active = mech.assign(active=mech["abs_derivative"] > 1e-8).groupby("coordinate")["active"].mean().sort_values()
            bar_series(reg, active, f"{category}/mechanistic_sensitivity_{basis_name}_active_fraction.png", category=category,
                       title=f"Fraction of non-negligible latent sensitivities: {basis_name} basis", ylabel="Fraction |derivative| > 1e-8", xlabel="Coordinate", source_tables=f"mechanistic_sensitivities_{basis_name}.csv", horizontal=True, ylim=(0, 1))
        if not obs.empty and not mech.empty:
            o = obs.groupby("coordinate")["abs_derivative"].median().rename("observable")
            mm = mech.groupby("coordinate")["abs_derivative"].median().rename("mechanistic")
            comp = pd.concat([o, mm], axis=1).dropna().reset_index()
            scatter_plot(reg, comp, "observable", "mechanistic", f"{category}/observable_vs_mechanistic_sensitivity_{basis_name}.png", category=category,
                         title=f"Voltage versus latent-mechanism sensitivity: {basis_name} coordinates", xlabel="Median |voltage derivative|", ylabel="Median |latent derivative|", source_tables=f"observable_sensitivities_{basis_name}.csv; mechanistic_sensitivities_{basis_name}.csv", hue="coordinate", xlog=True, ylog=True)
    # median eigenvalue profiles
    eig_files = {
        "full11": "FIM_full11_eigenspectra.csv",
        "intrinsic_raw7": "FIM_intrinsic_raw7_eigenspectra.csv",
        "intrinsic_effective6": "FIM_intrinsic_effective6_eigenspectra.csv",
        "consensus_subset": "FIM_consensus_subset_eigenspectra.csv",
    }
    eig_rows = []
    for label, fn in eig_files.items():
        d = read_csv(s3 / fn, usecols=["mode", "eigenvalue"])
        if not d.empty:
            med = d.groupby("mode")["eigenvalue"].median().reset_index(); med["basis"] = label; eig_rows.append(med)
    if eig_rows:
        e = pd.concat(eig_rows, ignore_index=True)
        e["eigenvalue"] = numeric(e["eigenvalue"]).clip(lower=1e-300)
        line_by_group(reg, e, "mode", "eigenvalue", "basis", f"{category}/fim_median_eigenspectra.png", category=category,
                      title="Median local FIM eigenspectra by coordinate basis", xlabel="Mode rank", ylabel="Median eigenvalue", source_tables="FIM_*_eigenspectra.csv", ylog=True)
    gram = read_csv(s3 / "mechanistic_Gram_eigenspectra.csv", usecols=["mode", "eigenvalue", "basis"])
    if not gram.empty:
        gm = gram.groupby(["basis", "mode"])["eigenvalue"].median().reset_index(); gm["eigenvalue"] = numeric(gm["eigenvalue"]).clip(lower=1e-300)
        line_by_group(reg, gm, "mode", "eigenvalue", "basis", f"{category}/mechanistic_gram_median_eigenspectra.png", category=category,
                      title="Median latent-mechanism sensitivity Gram eigenspectra", xlabel="Mode rank", ylabel="Median Gram eigenvalue", source_tables="mechanistic_Gram_eigenspectra.csv", ylog=True,
                      note="This is not covariance-weighted experimental Fisher information.")
    return outputs


def make_stage3_degeneracy(reg: FigureRegistry, s3: Path, ensemble: pd.DataFrame) -> dict:
    category = "02_stage3_degeneracy_parameter_distance"
    thresholds = read_csv(s3 / "parameter_distance_thresholds_stage3.csv")
    membership = read_csv(s3 / "control_configuration_category_membership.csv")
    prototypes = read_csv(s3 / "prototype_counts_vs_parameter_radius.csv")
    reps = read_csv(s3 / "category_Ko_representatives.csv")
    outputs = {}
    if not thresholds.empty:
        c = thresholds[thresholds["experiment"].astype(str).eq("CONTROL")].copy()
        if not c.empty:
            long = c.melt(id_vars=["current_na"], value_vars=["parameter_near_threshold", "parameter_far_threshold"], var_name="threshold", value_name="distance")
            line_by_group(reg, long, "current_na", "distance", "threshold", f"{category}/control_parameter_distance_thresholds.png", category=category,
                          title="CONTROL effective-parameter distance thresholds by current", xlabel="Current (nA)", ylabel="Effective parameter distance", source_tables="parameter_distance_thresholds_stage3.csv")
    if not membership.empty:
        membership["category_short"] = membership["degeneracy_category"].map(CATEGORY_SHORT).fillna(membership["degeneracy_category"])
        counts = membership.groupby(["current_na", "category_short"])["configuration_id"].nunique().unstack(fill_value=0)
        grouped_bar(reg, counts, f"{category}/control_unique_configuration_membership.png", category=category,
                    title="CONTROL configurations participating in each pairwise category", ylabel="Unique configurations", xlabel="Current (nA)", source_tables="control_configuration_category_membership.csv", stacked=False,
                    note="Membership categories overlap; a configuration may participate in several relationship types.")
        if not ensemble.empty:
            totals = ensemble[ensemble["experiment"].astype(str).eq("CONTROL")].groupby("current_na")["configuration_id"].nunique()
            frac = counts.div(totals, axis=0)
            grouped_bar(reg, frac, f"{category}/control_configuration_membership_fraction.png", category=category,
                        title="Fraction of robust CONTROL configurations participating in each category", ylabel="Fraction of configurations", xlabel="Current (nA)", source_tables="control_configuration_category_membership.csv; stage3_configuration_ensemble.csv", ylim=(0, 1))
        for value, title, ylabel, fn in [
            ("n_partners_in_category", "Median number of pairwise partners per CONTROL configuration", "Median partners", "control_median_partners.png"),
            ("median_dP_effective", "Median effective-parameter distance of category partners", "Median effective-parameter distance", "control_median_parameter_distance.png"),
            ("median_dM", "Median robust-mechanism distance of category partners", "Median robust-mechanism distance", "control_median_mechanism_distance.png"),
            ("median_dKo", "Median hidden-Ko distance of category partners", "Median hidden-Ko distance", "control_median_Ko_distance.png"),
        ]:
            p = membership.groupby(["current_na", "category_short"])[value].median().unstack()
            grouped_bar(reg, p, f"{category}/{fn}", category=category, title=title, ylabel=ylabel, xlabel="Current (nA)", source_tables="control_configuration_category_membership.csv")
        relation = pd.crosstab(membership["category_short"], membership["dominant_parameter_relation"], normalize="index")
        grouped_bar(reg, relation, f"{category}/control_parameter_relation_composition.png", category=category,
                    title="Dominant effective-parameter relation within each CONTROL category", ylabel="Fraction of configuration memberships", xlabel="Pairwise category", source_tables="control_configuration_category_membership.csv", stacked=True, ylim=(0, 1))
        outputs["membership_counts"] = counts.reset_index()
    if not prototypes.empty:
        pc = prototypes[(prototypes["experiment"].astype(str).eq("CONTROL")) & (prototypes["acceptance_scope"].astype(str).eq("POOLED"))].copy()
        pc["category_short"] = pc["degeneracy_category"].map(CATEGORY_SHORT).fillna(pc["degeneracy_category"])
        for cat, g in pc.groupby("category_short"):
            line_by_group(reg, g, "parameter_radius", "n_parameter_prototypes", "current_na", f"{category}/prototype_curve_{re.sub('[^A-Za-z0-9]+','_',str(cat)).strip('_')}.png", category=category,
                          title=f"Parameter-space prototype count: {cat}", xlabel="Effective-parameter cover radius", ylabel="Number of prototypes", source_tables="prototype_counts_vs_parameter_radius.csv")
        r1 = pc[np.isclose(numeric(pc["parameter_radius"]), 1.0)].copy()
        if not r1.empty:
            p = r1.pivot_table(index="current_na", columns="category_short", values="n_parameter_prototypes", aggfunc="first")
            grouped_bar(reg, p, f"{category}/control_prototypes_radius_1.png", category=category,
                        title="CONTROL parameter prototypes at effective radius 1.0", ylabel="Number of prototypes", xlabel="Current (nA)", source_tables="prototype_counts_vs_parameter_radius.csv")
            r1["prototype_fraction"] = numeric(r1["n_parameter_prototypes"]) / numeric(r1["n_configurations"])
            p = r1.pivot_table(index="current_na", columns="category_short", values="prototype_fraction", aggfunc="first")
            grouped_bar(reg, p, f"{category}/control_prototype_fraction_radius_1.png", category=category,
                        title="Fraction of category configurations retained as prototypes at radius 1.0", ylabel="Prototype fraction", xlabel="Current (nA)", source_tables="prototype_counts_vs_parameter_radius.csv", ylim=(0, 1))
    if not reps.empty:
        rc = reps[reps["experiment"].astype(str).eq("CONTROL")].copy()
        rc["category_short"] = rc["degeneracy_category"].map(CATEGORY_SHORT).fillna(rc["degeneracy_category"])
        scatter_plot(reg, rc, "dP_effective", "dM_robust", f"{category}/representative_parameter_vs_mechanism_distance.png", category=category,
                     title="Representative CONTROL pairs: effective-parameter versus mechanism distance", xlabel="Effective parameter distance", ylabel="Robust mechanism distance", source_tables="category_Ko_representatives.csv", hue="category_short")
        scatter_plot(reg, rc, "dP_effective", "dKo_model_internal", f"{category}/representative_parameter_vs_Ko_distance.png", category=category,
                     title="Representative CONTROL pairs: effective-parameter versus hidden-Ko distance", xlabel="Effective parameter distance", ylabel="Hidden-Ko distance", source_tables="category_Ko_representatives.csv", hue="category_short")
        if "same_gate_family" in rc:
            gate = pd.crosstab(rc["category_short"], as_bool(rc["same_gate_family"]), normalize="index")
            gate.columns = ["different gate family" if not c else "same gate family" for c in gate.columns]
            grouped_bar(reg, gate, f"{category}/representative_gate_family_relation.png", category=category,
                        title="Gate-family relation among representative CONTROL pairs", ylabel="Fraction", xlabel="Pairwise category", source_tables="category_Ko_representatives.csv", stacked=True, ylim=(0, 1))
    return outputs


def make_stage3_operator_baseline(reg: FigureRegistry, s3: Path) -> None:
    category = "03_stage3_hierarchical_panel_and_operator_baseline"
    summary = read_csv(s3 / "operator_source_selection_summary_stage3.csv")
    manifest = read_csv(s3 / "operator_source_manifest_hierarchical_300.csv")
    if not summary.empty:
        p = summary.pivot(index="current_na", columns="mechanism_neighbourhood", values="assigned_population_size")
        grouped_bar(reg, p, f"{category}/hierarchical_neighbourhood_population.png", category=category,
                    title="Assigned robust CONTROL population by mechanism neighbourhood", ylabel="Assigned configurations", xlabel="Current (nA)", source_tables="operator_source_selection_summary_stage3.csv", stacked=True)
        for value, title, fn in [
            ("maximum_selected_parameter_distance_to_anchor", "Maximum selected effective-parameter distance to anchor", "hierarchical_max_parameter_distance.png"),
            ("maximum_selected_Ko_distance_to_anchor", "Maximum selected hidden-Ko distance to anchor", "hierarchical_max_Ko_distance.png"),
            ("maximum_selected_mechanism_distance_to_anchor", "Maximum selected mechanism distance to anchor", "hierarchical_max_mechanism_distance.png"),
        ]:
            p = summary.pivot(index="current_na", columns="mechanism_neighbourhood", values=value)
            grouped_bar(reg, p, f"{category}/{fn}", category=category, title=title, ylabel=value.replace("_", " "), xlabel="Current (nA)", source_tables="operator_source_selection_summary_stage3.csv")
    if not manifest.empty:
        roles = pd.crosstab(manifest["current_na"], manifest["source_selection_reason_stage3"])
        grouped_bar(reg, roles, f"{category}/hierarchical_source_roles.png", category=category,
                    title="Hierarchical Stage-3 source-selection roles", ylabel="Selected sources", xlabel="Current (nA)", source_tables="operator_source_manifest_hierarchical_300.csv", stacked=True)
        eq = pd.crosstab(manifest["current_na"], manifest["equilibrium_type"])
        grouped_bar(reg, eq, f"{category}/hierarchical_source_equilibrium_classes.png", category=category,
                    title="Equilibrium classes in the 300-source hierarchical panel", ylabel="Sources", xlabel="Current (nA)", source_tables="operator_source_manifest_hierarchical_300.csv", stacked=True)
    model = read_csv(s3 / "generalized_operator_model_comparison.csv")
    if not model.empty:
        best = model.sort_values(["model_level", "target_condition", "region", "pass_fraction"], ascending=[True, True, True, False]).groupby(["model_level", "target_condition", "region"], as_index=False).head(1)
        best["label"] = best["target_condition"].astype(str) + "/" + best["region"].astype(str)
        p = best.pivot_table(index="model_level", columns="label", values="pass_fraction", aggfunc="max")
        grouped_bar(reg, p, f"{category}/stage3_operator_model_levels_pass.png", category=category,
                    title="Stage-3 operator performance across model-complexity levels", ylabel="Best pass fraction", xlabel="Operator model level", source_tables="generalized_operator_model_comparison.csv", ylim=(0, 1))
        p = best.pivot_table(index="model_level", columns="label", values="median_normalized_distance", aggfunc="min")
        grouped_bar(reg, p, f"{category}/stage3_operator_model_levels_distance.png", category=category,
                    title="Stage-3 operator normalized distance across model levels", ylabel="Median normalized distance", xlabel="Operator model level", source_tables="generalized_operator_model_comparison.csv")
    tables = {
        "global_shared": "extended_operator_global_shared_best_full_final.csv",
        "biological_anchor": "extended_operator_biological_anchors_full_final.csv",
        "leave_one_configuration": "extended_operator_leave_one_configuration_out_summary.csv",
        "leave_one_neighbourhood": "extended_operator_leave_one_neighbourhood_out_summary.csv",
        "leave_one_current": "extended_operator_leave_one_current_out_summary.csv",
    }
    for label, fn in tables.items():
        d = read_csv(s3 / fn)
        if d.empty:
            continue
        pass_col = "pass_fraction" if "pass_fraction" in d else "heldout_pass_fraction"
        dist_col = "median_normalized_distance" if "median_normalized_distance" in d else "heldout_median_normalized_distance"
        d["label"] = d["target_condition"].astype(str) + "/" + d["region"].astype(str) + "/" + d["operator_family"].astype(str)
        best = d.sort_values(pass_col, ascending=False).groupby(["target_condition", "region"], as_index=False).head(1)
        s = best.set_index(best["target_condition"].astype(str) + "/" + best["region"].astype(str))[pass_col].sort_values()
        bar_series(reg, s, f"{category}/stage3_{label}_best_pass.png", category=category,
                   title=f"Stage-3 {label.replace('_',' ')}: best pass fraction", ylabel="Pass fraction", xlabel="Target / region", source_tables=fn, horizontal=True, ylim=(0, 1))
        sd = best.set_index(best["target_condition"].astype(str) + "/" + best["region"].astype(str))[dist_col].sort_values(ascending=False)
        bar_series(reg, sd, f"{category}/stage3_{label}_best_distance.png", category=category,
                   title=f"Stage-3 {label.replace('_',' ')}: median normalized distance", ylabel="Median normalized distance", xlabel="Target / region", source_tables=fn, horizontal=True)
    pareto = read_csv(s3 / "extended_operator_Pareto_front_full_final.csv")
    if not pareto.empty:
        for target in sorted(pareto["target_condition"].unique()):
            g = pareto[pareto["target_condition"].eq(target)].copy()
            scatter_plot(reg, g, "operator_complexity", "pass_fraction", f"{category}/stage3_pareto_{str(target).lower()}.png", category=category,
                         title=f"Stage-3 Pareto front: {target}", xlabel="Operator complexity", ylabel="Pass fraction", source_tables="extended_operator_Pareto_front_full_final.csv", hue="region")
    cv = read_csv(s3 / "generalized_operator_cross_validation.csv")
    if not cv.empty:
        cv["heldout_accepted"] = as_bool(cv["heldout_accepted"])
        s = cv.groupby(["target_condition", "region", "heldout_unit_type"])["heldout_accepted"].mean().unstack()
        grouped_bar(reg, s, f"{category}/stage3_generalized_operator_CV_pass.png", category=category,
                    title="Stage-3 state-dependent generalized-operator cross-validation", ylabel="Held-out pass fraction", xlabel="Target / region", source_tables="generalized_operator_cross_validation.csv", ylim=(0, 1))
        d = cv.groupby(["target_condition", "region", "heldout_unit_type"])["heldout_normalized_distance"].median().unstack()
        grouped_bar(reg, d, f"{category}/stage3_generalized_operator_CV_distance.png", category=category,
                    title="Stage-3 state-dependent generalized-operator held-out distance", ylabel="Median normalized distance", xlabel="Target / region", source_tables="generalized_operator_cross_validation.csv")


def make_stage31(reg: FigureRegistry, s31: Path) -> dict:
    category = "04_stage31_source_phenotype_completion"
    baseline = read_csv(s31 / "stage31_baseline_CONTROL_source_audit.csv")
    crossfit = read_csv(s31 / "stage31_crossfit_predictions.csv.gz", usecols=lambda c: c in ["configuration_id", "current_na", "pooled_accepted"])
    crossfit_acc = read_csv(s31 / "stage31_crossfit_CONTROL_accepted.csv", usecols=lambda c: c in ["current_na", "baseline_source_phenotype", "pooled_normalized_distance"])
    enrichment = read_csv(s31 / "stage31_enrichment_predictions_full.csv.gz", usecols=lambda c: c in ["simulation_ok", "physical_sanity_pass", "pooled_accepted", "synthesis_family", "baseline_source_phenotype", "baseline_spatial_readiness_score"])
    shortlist = read_csv(s31 / "stage31_enrichment_structural_shortlist_full.csv", usecols=lambda c: c in ["pooled_normalized_distance", "baseline_spatial_readiness_score", "baseline_source_phenotype", "gki", "Pkgap", "gate_midpoint_mM"])
    robust_new = read_csv(s31 / "stage31_structurally_robust_new_candidates_full.csv", usecols=lambda c: c in ["synthesis_family", "baseline_source_phenotype", "equilibrium_type__struct", "equilibrium_type"])
    library = read_csv(s31 / "stage31_source_library.csv")
    coverage = read_csv(s31 / "stage31_source_library_coverage.csv")
    outputs = {}
    if not baseline.empty:
        counts = pd.crosstab(baseline["current_na"], baseline["baseline_source_phenotype"])
        grouped_bar(reg, counts, f"{category}/baseline_CONTROL_phenotype_counts.png", category=category,
                    title="Baseline phenotype inventory in all robust CONTROL configurations", ylabel="Configurations", xlabel="Current (nA)", source_tables="stage31_baseline_CONTROL_source_audit.csv", stacked=True)
        frac = pd.crosstab(baseline["current_na"], baseline["baseline_source_phenotype"], normalize="index")
        grouped_bar(reg, frac, f"{category}/baseline_CONTROL_phenotype_fractions.png", category=category,
                    title="Baseline phenotype fractions in robust CONTROL configurations", ylabel="Fraction", xlabel="Current (nA)", source_tables="stage31_baseline_CONTROL_source_audit.csv", stacked=True, ylim=(0, 1))
        scatter_plot(reg, baseline, "stim_log10_local_uptake_over_spatial_export", "stim_current_log10_kir_over_gap", f"{category}/baseline_CONTROL_mechanism_plane.png", category=category,
                     title="Robust CONTROL source-phenotype plane", xlabel="log10 local uptake / spatial export", ylabel="log10 Kir / gap current", source_tables="stage31_baseline_CONTROL_source_audit.csv", hue="baseline_source_phenotype", xline=np.log10(1.2), yline=np.log10(1.2), alpha=0.45)
        for val, label, fn, log in [
            ("baseline_spatial_readiness_score", "Spatial-readiness score", "baseline_readiness_by_phenotype.png", False),
            ("stim_gate_end", "Gate activation at stimulation end", "baseline_gate_end_by_phenotype.png", False),
            ("stim_dKs_activation_score", "Current-weighted spatial recruitment", "baseline_dKs_activation_by_phenotype.png", False),
            ("stim_log10_local_uptake_over_spatial_export", "log10 local uptake / spatial export", "baseline_local_spatial_ratio_by_phenotype.png", False),
            ("stim_current_log10_kir_over_gap", "log10 Kir / gap current", "baseline_Kir_gap_ratio_by_phenotype.png", False),
            ("Pkgap", "Effective gap permeability", "baseline_Pkgap_by_phenotype.png", True),
            ("gki", "Kir conductance parameter", "baseline_gki_by_phenotype.png", True),
        ]:
            boxplot_by_group(reg, baseline, val, "baseline_source_phenotype", f"{category}/{fn}", category=category, title=f"Robust CONTROL {label} by baseline phenotype", ylabel=label, source_tables="stage31_baseline_CONTROL_source_audit.csv", order=PHENOTYPE_ORDER, log_y=log)
    if not crossfit.empty:
        crossfit["pooled_accepted"] = as_bool(crossfit["pooled_accepted"])
        x = crossfit.groupby("current_na")["pooled_accepted"].mean().reindex(CURRENT_ORDER)
        bar_series(reg, x, f"{category}/MFA_to_CONTROL_crossfit_acceptance_fraction.png", category=category,
                   title="MFA-database configurations resimulated and accepted as CONTROL", ylabel="Pooled CONTROL acceptance fraction", xlabel="Current (nA)", source_tables="stage31_crossfit_predictions.csv.gz", ylim=(0, 1))
    if not crossfit_acc.empty:
        p = pd.crosstab(crossfit_acc["current_na"], crossfit_acc["baseline_source_phenotype"])
        grouped_bar(reg, p, f"{category}/crossfit_accepted_phenotype_counts.png", category=category,
                    title="Phenotypes among MFA-origin configurations newly accepted as CONTROL", ylabel="Accepted configurations", xlabel="Current (nA)", source_tables="stage31_crossfit_CONTROL_accepted.csv", stacked=True)
        boxplot_by_group(reg, crossfit_acc, "pooled_normalized_distance", "baseline_source_phenotype", f"{category}/crossfit_CONTROL_distance_by_phenotype.png", category=category,
                         title="CONTROL normalized distance of accepted MFA-origin configurations", ylabel="Pooled normalized distance", source_tables="stage31_crossfit_CONTROL_accepted.csv", order=PHENOTYPE_ORDER)
    if not enrichment.empty:
        enrichment["simulation_ok"] = as_bool(enrichment.get("simulation_ok", pd.Series(False, index=enrichment.index)))
        enrichment["physical_sanity_pass"] = as_bool(enrichment.get("physical_sanity_pass", pd.Series(False, index=enrichment.index)))
        enrichment["pooled_accepted"] = as_bool(enrichment.get("pooled_accepted", pd.Series(False, index=enrichment.index)))
        enrichment["valid"] = enrichment["simulation_ok"] & enrichment["physical_sanity_pass"]
        accepted = enrichment[enrichment["valid"] & enrichment["pooled_accepted"]].copy()
        f = enrichment.groupby("synthesis_family")["pooled_accepted"].mean().sort_values()
        bar_series(reg, f, f"{category}/enrichment_CONTROL_acceptance_fraction_by_family.png", category=category,
                   title="CONTROL acceptance fraction of synthesized candidates", ylabel="Pooled CONTROL acceptance fraction", xlabel="Synthesis family", source_tables="stage31_enrichment_predictions_full.csv.gz", horizontal=True, ylim=(0, 1))
        if not accepted.empty:
            p = pd.crosstab(accepted["synthesis_family"], accepted["baseline_source_phenotype"])
            grouped_bar(reg, p, f"{category}/enrichment_accepted_phenotypes_by_family.png", category=category,
                        title="CONTROL-accepted synthesized phenotypes by synthesis family", ylabel="Accepted synthesized configurations", xlabel="Synthesis family", source_tables="stage31_enrichment_predictions_full.csv.gz", stacked=True)
            boxplot_by_group(reg, accepted, "baseline_spatial_readiness_score", "synthesis_family", f"{category}/enrichment_readiness_by_family.png", category=category,
                             title="Spatial readiness among CONTROL-accepted synthesized candidates", ylabel="Spatial-readiness score", source_tables="stage31_enrichment_predictions_full.csv.gz")
    if not shortlist.empty:
        scatter_plot(reg, shortlist, "pooled_normalized_distance", "baseline_spatial_readiness_score", f"{category}/enrichment_CONTROL_distance_vs_readiness.png", category=category,
                     title="Mechanism-directed enrichment: CONTROL fit versus spatial readiness", xlabel="Pooled CONTROL normalized distance", ylabel="Spatial-readiness score", source_tables="stage31_enrichment_structural_shortlist_full.csv", hue="baseline_source_phenotype", xline=1.0)
        for x, title, fn, xlog in [
            ("gki", "Kir conductance versus spatial readiness", "enrichment_gki_vs_readiness.png", True),
            ("Pkgap", "Effective gap permeability versus spatial readiness", "enrichment_Pkgap_vs_readiness.png", True),
            ("gate_midpoint_mM", "Recruitment midpoint versus spatial readiness", "enrichment_gate_midpoint_vs_readiness.png", False),
        ]:
            scatter_plot(reg, shortlist, x, "baseline_spatial_readiness_score", f"{category}/{fn}", category=category, title=title, xlabel=x.replace("_", " "), ylabel="Spatial-readiness score", source_tables="stage31_enrichment_structural_shortlist_full.csv", hue="baseline_source_phenotype", xlog=xlog)
    if not robust_new.empty:
        p = pd.crosstab(robust_new["synthesis_family"], robust_new["baseline_source_phenotype"])
        grouped_bar(reg, p, f"{category}/robust_new_candidate_phenotypes_by_family.png", category=category,
                    title="Structurally robust new source phenotypes by synthesis family", ylabel="Robust new candidates", xlabel="Synthesis family", source_tables="stage31_structurally_robust_new_candidates_full.csv", stacked=True)
        eq_col = "equilibrium_type__struct" if "equilibrium_type__struct" in robust_new else "equilibrium_type"
        if eq_col in robust_new:
            p = pd.crosstab(robust_new["synthesis_family"], robust_new[eq_col])
            grouped_bar(reg, p, f"{category}/robust_new_candidate_equilibrium_by_family.png", category=category,
                        title="Equilibrium classes of structurally robust new candidates", ylabel="Robust new candidates", xlabel="Synthesis family", source_tables="stage31_structurally_robust_new_candidates_full.csv", stacked=True)
    if not coverage.empty:
        cov = coverage.copy(); cov["label"] = cov["current_na"].astype(str) + " / " + cov["baseline_expected_region"].astype(str)
        p = cov.set_index("label")[["n_selected", "target"]]
        grouped_bar(reg, p, f"{category}/source_library_selected_vs_target.png", category=category,
                    title="Stage-3.1 source-library coverage", ylabel="Configurations", xlabel="Current / expected region", source_tables="stage31_source_library_coverage.csv")
        bar_series(reg, cov.set_index("label")["shortage"], f"{category}/source_library_shortage.png", category=category,
                   title="Stage-3.1 source-library shortage relative to target", ylabel="Missing configurations", xlabel="Current / expected region", source_tables="stage31_source_library_coverage.csv", horizontal=True)
    if not library.empty:
        p = pd.crosstab(library["baseline_expected_region"], library["source_origin"])
        grouped_bar(reg, p, f"{category}/source_library_origin_by_region.png", category=category,
                    title="Origin of selected DH-like and VH-like source libraries", ylabel="Selected sources", xlabel="Expected region", source_tables="stage31_source_library.csv", stacked=True)
        library["current_region"] = library["current_na"].astype(str) + "/" + library["baseline_expected_region"].astype(str)
        p = pd.crosstab(library["current_region"], library["source_origin"])
        grouped_bar(reg, p, f"{category}/source_library_origin_by_current_region.png", category=category,
                    title="Source origin by current and expected region", ylabel="Selected sources", xlabel="Current / expected region", source_tables="stage31_source_library.csv", stacked=True)
        p = pd.crosstab(library["current_region"], library["baseline_source_phenotype"])
        grouped_bar(reg, p, f"{category}/source_library_phenotypes_by_current.png", category=category,
                    title="Selected source phenotype composition by current", ylabel="Selected sources", xlabel="Current / expected region", source_tables="stage31_source_library.csv", stacked=True)
        p = pd.crosstab(library["baseline_expected_region"], library["baseline_mechanistic_mode"])
        grouped_bar(reg, p, f"{category}/source_library_modes_by_region.png", category=category,
                    title="Mechanistic modes of the completed DH/VH source library", ylabel="Selected sources", xlabel="Expected region", source_tables="stage31_source_library.csv", stacked=True)
        if "equilibrium_type__struct" in library and "equilibrium_type" in library:
            library["equilibrium_type_combined"] = library["equilibrium_type__struct"].combine_first(library["equilibrium_type"])
            eq_col = "equilibrium_type_combined"
        else:
            eq_col = "equilibrium_type__struct" if "equilibrium_type__struct" in library else "equilibrium_type"
        p = pd.crosstab(library["baseline_expected_region"], library[eq_col])
        grouped_bar(reg, p, f"{category}/source_library_equilibrium_by_region.png", category=category,
                    title="Equilibrium classes of the completed DH/VH source library", ylabel="Selected sources", xlabel="Expected region", source_tables="stage31_source_library.csv", stacked=True)
        metric_specs = [
            ("baseline_spatial_readiness_score", "Spatial-readiness score", "source_library_spatial_readiness.png", False),
            ("stim_dKs_activation_score", "Current-weighted spatial recruitment", "source_library_dKs_activation.png", False),
            ("stim_gate_end", "Gate activation at stimulation end", "source_library_gate_end.png", False),
            ("stim_log10_local_uptake_over_spatial_export", "log10 local uptake / spatial export", "source_library_local_spatial_ratio.png", False),
            ("stim_current_log10_kir_over_gap", "log10 Kir / gap current", "source_library_Kir_gap_ratio.png", False),
            ("Pkgap", "Effective gap permeability", "source_library_Pkgap.png", True),
            ("gki", "Kir conductance parameter", "source_library_gki.png", True),
            ("alpha_s", "Absolute spatial conversion alpha_s", "source_library_alpha_s.png", True),
            ("rho_alpha", "Relative spatial conversion rho_alpha", "source_library_rho_alpha.png", True),
            ("Ko_pred_peak_depolarization_mV", "Predicted Ko peak elevation", "source_library_Ko_peak.png", False),
            ("Ko_pred_rise_slope_mV_per_s", "Predicted Ko rise slope", "source_library_Ko_rise_slope.png", False),
            ("pooled_normalized_distance", "Pooled CONTROL normalized distance", "source_library_CONTROL_distance.png", False),
        ]
        for val, label, fn, log in metric_specs:
            if val in library:
                boxplot_by_group(reg, library, val, "baseline_expected_region", f"{category}/{fn}", category=category,
                                 title=f"Completed source library: {label}", ylabel=label, source_tables="stage31_source_library.csv", order=REGION_ORDER, log_y=log)
        scatter_plot(reg, library, "stim_log10_local_uptake_over_spatial_export", "stim_current_log10_kir_over_gap", f"{category}/source_library_mechanism_plane.png", category=category,
                     title="Completed DH/VH source library in the local-spatial mechanism plane", xlabel="log10 local uptake / spatial export", ylabel="log10 Kir / gap current", source_tables="stage31_source_library.csv", hue="baseline_expected_region", xline=np.log10(1.2), yline=np.log10(1.2))
        outputs["source_library"] = library
    return outputs


def make_stage32(reg: FigureRegistry, s32: Path, reconstructed: Path) -> dict:
    category = "05_stage32_shared_regional_operators"
    registry_df = read_csv(s32 / "stage32_shared_operator_family_registry.csv")
    all_scores, family_best, winners, hyp_best = reconstruct_stage32_tables(s32, reconstructed)
    if all_scores.empty:
        all_scores = read_csv(s32 / "stage32_shared_operator_scores_full_final_reconstructed.csv")
    if family_best.empty:
        family_best = read_csv(s32 / "stage32_best_shared_point_per_family_full_final_reconstructed.csv")
    if winners.empty:
        winners = read_csv(s32 / "stage32_preferred_shared_operator_full_final_reconstructed.csv")
    if hyp_best.empty:
        hyp_best = read_csv(s32 / "stage32_preferred_shared_operator_by_hypothesis_full_final_reconstructed.csv")
    source_rows = extract_winner_source_rows(s32, winners, reconstructed)
    outputs = {"scores": all_scores, "family_best": family_best, "winners": winners, "hypothesis_best": hyp_best, "source_rows": source_rows}
    if not registry_df.empty:
        counts = registry_df["operator_hypothesis_class"].map(HYPOTHESIS_SHORT).fillna(registry_df["operator_hypothesis_class"]).value_counts().sort_values()
        bar_series(reg, counts, f"{category}/operator_family_counts_by_hypothesis.png", category=category,
                   title="Stage-3.2 shared-operator family catalogue", ylabel="Number of operator families", xlabel="Hypothesis class", source_tables="stage32_shared_operator_family_registry.csv", horizontal=True)
    screen = read_csv(s32 / "stage32_shared_operator_scores_full_screen.csv")
    if not screen.empty:
        screen_family = screen.sort_values("balanced_expected_pass_fraction", ascending=False).groupby(["target_condition", "operator_family"], as_index=False).head(1)
        for target in sorted(screen_family["target_condition"].unique()):
            g = screen_family[screen_family["target_condition"].eq(target)].set_index("operator_family")["balanced_expected_pass_fraction"].sort_values()
            bar_series(reg, g, f"{category}/{str(target).lower()}_full_screen_best_balanced_by_family.png", category=category,
                       title=f"{target}: best balanced pass fraction in the global screen", ylabel="Balanced DH/VH pass fraction", xlabel="Operator family", source_tables="stage32_shared_operator_scores_full_screen.csv", horizontal=True, ylim=(0, 1))
        for target in sorted(screen["target_condition"].unique()):
            g = screen[screen["target_condition"].eq(target)].copy()
            scatter_plot(reg, g, "median_expected_region_normalized_distance", "balanced_expected_pass_fraction", f"{category}/{str(target).lower()}_screen_landscape_distance.png", category=category,
                         title=f"{target}: global operator landscape", xlabel="Median expected-region normalized distance", ylabel="Balanced expected pass fraction", source_tables="stage32_shared_operator_scores_full_screen.csv", hue="operator_hypothesis_class", xline=1.0)
            scatter_plot(reg, g, "operator_complexity", "balanced_expected_pass_fraction", f"{category}/{str(target).lower()}_screen_landscape_complexity.png", category=category,
                         title=f"{target}: shared performance versus operator complexity", xlabel="Operator complexity", ylabel="Balanced expected pass fraction", source_tables="stage32_shared_operator_scores_full_screen.csv", hue="operator_hypothesis_class")
    if not family_best.empty:
        for target in sorted(family_best["target_condition"].unique()):
            g = family_best[family_best["target_condition"].eq(target)].copy()
            s = g.set_index("operator_family")["balanced_expected_pass_fraction"].sort_values()
            bar_series(reg, s, f"{category}/{str(target).lower()}_final_best_balanced_by_family.png", category=category,
                       title=f"{target}: best shared point after screen and refinement", ylabel="Balanced DH/VH pass fraction", xlabel="Operator family", source_tables="stage32_best_shared_point_per_family_full_final_reconstructed.csv", horizontal=True, ylim=(0, 1))
            scatter_plot(reg, g, "DH_expected_pass_fraction", "VH_expected_pass_fraction", f"{category}/{str(target).lower()}_family_DH_vs_VH_pass.png", category=category,
                         title=f"{target}: DH-like versus VH-like pass fraction by family", xlabel="DH-like sources accepted by DH envelope", ylabel="VH-like sources accepted by VH envelope", source_tables="stage32_best_shared_point_per_family_full_final_reconstructed.csv", hue="operator_hypothesis_class", xline=0, yline=0)
    if not hyp_best.empty:
        h = hyp_best.copy(); h["hypothesis"] = h["operator_hypothesis_class"].map(HYPOTHESIS_SHORT).fillna(h["operator_hypothesis_class"])
        p = h.set_index("hypothesis")[["DH_expected_pass_fraction", "VH_expected_pass_fraction", "balanced_expected_pass_fraction", "overall_expected_pass_fraction"]]
        grouped_bar(reg, p, f"{category}/best_operator_by_hypothesis.png", category=category,
                    title="Best Stage-3.2 shared operator within each hypothesis class", ylabel="Pass fraction", xlabel="Hypothesis class", source_tables="stage32_preferred_shared_operator_by_hypothesis_full_final_reconstructed.csv", ylim=(0, 1))
    anchors = read_csv(s32 / "stage32_biological_anchor_summary_full_screen.csv")
    anchor_best = pd.DataFrame()
    if not anchors.empty:
        anchor_best = anchors.sort_values("balanced_expected_pass_fraction", ascending=False).groupby(["target_condition", "operator_hypothesis_class"], as_index=False).head(1)
        anchor_best["hypothesis"] = anchor_best["operator_hypothesis_class"].map(HYPOTHESIS_SHORT).fillna(anchor_best["operator_hypothesis_class"])
        p = anchor_best.set_index("hypothesis")[["DH_expected_pass_fraction", "VH_expected_pass_fraction", "balanced_expected_pass_fraction", "overall_expected_pass_fraction"]]
        grouped_bar(reg, p, f"{category}/biological_anchor_by_hypothesis.png", category=category,
                    title="Stage-3.2 biological-anchor performance by hypothesis", ylabel="Pass fraction", xlabel="Hypothesis class", source_tables="stage32_biological_anchor_summary_full_screen.csv", ylim=(0, 1))
        if not hyp_best.empty:
            m = hyp_best.merge(anchor_best[["target_condition", "operator_hypothesis_class", "balanced_expected_pass_fraction"]], on=["target_condition", "operator_hypothesis_class"], suffixes=("_optimized", "_anchor"))
            m["improvement"] = m["balanced_expected_pass_fraction_optimized"] - m["balanced_expected_pass_fraction_anchor"]
            m["hypothesis"] = m["operator_hypothesis_class"].map(HYPOTHESIS_SHORT).fillna(m["operator_hypothesis_class"])
            bar_series(reg, m.set_index("hypothesis")["improvement"].sort_values(), f"{category}/optimized_minus_anchor_balanced_pass.png", category=category,
                       title="Improvement over the biological anchor", ylabel="Change in balanced pass fraction", xlabel="Hypothesis class", source_tables="stage32_preferred_shared_operator_by_hypothesis_full_final_reconstructed.csv; stage32_biological_anchor_summary_full_screen.csv", horizontal=True)
    if not winners.empty:
        coord_cols = [c for c in IDENTITY_POINT if c in winners]
        matrix = winners.set_index("target_condition")[coord_cols].copy()
        heatmap(reg, matrix, f"{category}/preferred_operator_coordinates.png", category=category,
                title="Coordinates of the preferred shared operators", source_tables="stage32_preferred_shared_operator_full_final_reconstructed.csv", colorbar_label="Factor or shift",
                note="Factors equal to one and shifts equal to zero are unchanged coordinates.")
        metrics = winners.set_index("target_condition")[["DH_expected_pass_fraction", "VH_expected_pass_fraction", "balanced_expected_pass_fraction", "overall_expected_pass_fraction", "expected_region_specific_fraction", "joint_expected_region_closer_fraction", "joint_overlap_fraction", "wrong_region_only_fraction"]]
        grouped_bar(reg, metrics, f"{category}/preferred_operator_summary_metrics.png", category=category,
                    title="Preferred Stage-3.2 shared-operator outcome fractions", ylabel="Fraction of source library", xlabel="Target condition", source_tables="stage32_preferred_shared_operator_full_final_reconstructed.csv", ylim=(0, 1))
    if not all_scores.empty:
        all_scores["hypothesis_short"] = all_scores["operator_hypothesis_class"].map(HYPOTHESIS_SHORT).fillna(all_scores["operator_hypothesis_class"])
        boxplot_by_group(reg, all_scores, "balanced_expected_pass_fraction", "hypothesis_short", f"{category}/all_operator_point_balanced_pass_by_hypothesis.png", category=category,
                         title="Distribution of balanced pass fractions across all tested operator points", ylabel="Balanced pass fraction", source_tables="stage32_shared_operator_scores_full_screen.csv; stage32_shared_operator_predictions_full_refine.csv.gz")
    if not source_rows.empty:
        source_rows["expected_region_accepted"] = as_bool(source_rows["expected_region_accepted"])
        source_rows["joint_accepted"] = as_bool(source_rows["joint_accepted"])
        source_rows["source_current_region"] = source_rows["source_current_na"].astype(str) + "/" + source_rows["baseline_expected_region"].astype(str)
        for target in sorted(source_rows["target_condition"].unique()):
            g = source_rows[source_rows["target_condition"].eq(target)].copy()
            p = g.groupby(["source_current_na", "baseline_expected_region"])["expected_region_accepted"].mean().unstack()
            grouped_bar(reg, p, f"{category}/{str(target).lower()}_acceptance_by_current_region.png", category=category,
                        title=f"{target}: expected-region acceptance by source current", ylabel="Acceptance fraction", xlabel="Source current (nA)", source_tables="stage32_best_shared_operator_source_results_full_reconstructed.csv", ylim=(0, 1))
            sp = pd.crosstab(g["baseline_expected_region"], g["regional_specificity_class"])
            grouped_bar(reg, sp, f"{category}/{str(target).lower()}_regional_specificity_counts.png", category=category,
                        title=f"{target}: regional specificity of the preferred shared operator", ylabel="Source configurations", xlabel="Baseline expected region", source_tables="stage32_best_shared_operator_source_results_full_reconstructed.csv", stacked=True)
            boxplot_by_group(reg, g, "expected_region_normalized_distance", "baseline_expected_region", f"{category}/{str(target).lower()}_expected_distance_by_region.png", category=category,
                             title=f"{target}: expected-region normalized-distance distribution", ylabel="Expected-region normalized distance", source_tables="stage32_best_shared_operator_source_results_full_reconstructed.csv", order=REGION_ORDER)
            scatter_plot(reg, g, "expected_region_normalized_distance", "other_region_normalized_distance", f"{category}/{str(target).lower()}_expected_vs_other_distance.png", category=category,
                         title=f"{target}: expected versus other-region distance", xlabel="Expected-region normalized distance", ylabel="Other-region normalized distance", source_tables="stage32_best_shared_operator_source_results_full_reconstructed.csv", hue="baseline_expected_region", xline=1.0, yline=1.0)
            for factor, label, fn in [
                ("source_origin", "source origin", "acceptance_by_origin"),
                ("baseline_source_phenotype", "baseline phenotype", "acceptance_by_phenotype"),
                ("base_mechanistic_mode", "baseline mechanism mode", "acceptance_by_mechanism_mode"),
            ]:
                if factor in g:
                    acc = g.groupby(factor)["expected_region_accepted"].agg(["mean", "count"]).sort_values("mean")
                    bar_series(reg, acc["mean"], f"{category}/{str(target).lower()}_{fn}.png", category=category,
                               title=f"{target}: expected-region acceptance by {label}", ylabel="Acceptance fraction", xlabel=label, source_tables="stage32_best_shared_operator_source_results_full_reconstructed.csv", horizontal=True, ylim=(0, 1))
            for val, label, fn, log in [
                ("base_spatial_readiness_score", "Baseline spatial-readiness score", "readiness_by_acceptance", False),
                ("base_Pkgap", "Baseline effective gap permeability", "Pkgap_by_acceptance", True),
                ("base_gki", "Baseline Kir conductance", "gki_by_acceptance", True),
            ]:
                if val in g:
                    gg = g.copy(); gg["acceptance_label"] = np.where(gg["expected_region_accepted"], "accepted", "not accepted")
                    boxplot_by_group(reg, gg, val, "acceptance_label", f"{category}/{str(target).lower()}_{fn}.png", category=category,
                                     title=f"{target}: {label} of accepted and rejected sources", ylabel=label, source_tables="stage32_best_shared_operator_source_results_full_reconstructed.csv", order=["accepted", "not accepted"], log_y=log)
            delta_cols = [c for c in ["delta__Pkgap", "delta__alpha_s", "delta__stim_log10_Q_gap_electrical", "delta__stim_voltage_coupling_fraction", "delta__stim_dKs_activation_score", "delta__stim_gate_end", "delta__stim_lag_dKs_vs_Igap_s", "delta__stim_log10_Q_Kir", "delta__stim_kir_current_fraction"] if c in g]
            if delta_cols:
                med = g[delta_cols].apply(pd.to_numeric, errors="coerce").median().sort_values()
                bar_series(reg, med, f"{category}/{str(target).lower()}_median_mechanistic_deltas.png", category=category,
                           title=f"{target}: median post-operator mechanistic changes", ylabel="Median transformed minus baseline", xlabel="Mechanistic quantity", source_tables="stage32_best_shared_operator_source_results_full_reconstructed.csv", horizontal=True)
            if "Ko_pred_peak_depolarization_mV" in g:
                gg = g.copy(); gg["acceptance_label"] = np.where(gg["expected_region_accepted"], "accepted", "not accepted")
                boxplot_by_group(reg, gg, "Ko_pred_peak_depolarization_mV", "acceptance_label", f"{category}/{str(target).lower()}_Ko_peak_by_acceptance.png", category=category,
                                 title=f"{target}: latent predicted Ko peak after the preferred operator", ylabel="Predicted Ko peak elevation", source_tables="stage32_best_shared_operator_source_results_full_reconstructed.csv", order=["accepted", "not accepted"], note="Latent model prediction, not matched cell-level Ko validation.")
        # One cross-target regional-specificity summary
        sp = pd.crosstab(source_rows["target_condition"], source_rows["regional_specificity_class"], normalize="index")
        grouped_bar(reg, sp, f"{category}/preferred_operator_specific_joint_wrong_fraction.png", category=category,
                    title="Regional specificity, overlap and wrong-region outcomes", ylabel="Fraction of source library", xlabel="Target condition", source_tables="stage32_best_shared_operator_source_results_full_reconstructed.csv", stacked=True, ylim=(0, 1))
    # Rectification design and preferred-winner audit without loading the very large full-screen file.
    audit = read_csv(s32 / "stage32_bidirectional_rectification_design_audit.csv")
    if not audit.empty:
        p = audit.set_index("operator_family")[["n_reduced_inward_rectification_points", "n_strengthened_inward_rectification_points"]]
        grouped_bar(reg, p, f"{category}/barium_rectification_design_direction_counts.png", category=category,
                    title="Bidirectional Kir-rectification points by BARIUM operator family", ylabel="Designed operator points", xlabel="BARIUM operator family", source_tables="stage32_bidirectional_rectification_design_audit.csv", stacked=True)
        ratios = audit.set_index("operator_family")[["minimum_probe_ratio", "nominal_probe_ratio", "maximum_probe_ratio"]]
        grouped_bar(reg, ratios, f"{category}/barium_rectification_design_probe_ratios.png", category=category,
                    title="Range of Kir inward/outward rectification probe ratios", ylabel="Probe ratio R(-20 mV) / R(+20 mV)", xlabel="BARIUM operator family", source_tables="stage32_bidirectional_rectification_design_audit.csv")
    if not source_rows.empty and "kir_rectification_probe_direction" in source_rows:
        br = source_rows[source_rows["target_condition"].astype(str).eq("BARIUM")].copy()
        if not br.empty:
            br["acceptance_label"] = np.where(as_bool(br["expected_region_accepted"]), "accepted", "not accepted")
            p = pd.crosstab(br["acceptance_label"], br["kir_rectification_probe_direction"], normalize="index")
            grouped_bar(reg, p, f"{category}/barium_winner_rectification_direction_by_acceptance.png", category=category,
                        title="Preferred BARIUM operator rectification direction in accepted and rejected sources", ylabel="Fraction", xlabel="Expected-region outcome", source_tables="stage32_best_shared_operator_source_results_full_reconstructed.csv", stacked=True, ylim=(0, 1))
    return outputs


def write_key_results(output_root: Path, s3_outputs: dict, s31_outputs: dict, s32_outputs: dict) -> None:
    rows = []
    fim = s3_outputs.get("fim_basis_summary")
    if isinstance(fim, pd.DataFrame):
        for _, r in fim.iterrows():
            rows.append({"layer": "Stage3_identifiability", "metric": f"{r['basis']}_median_rank", "value": r["median_rank"], "interpretation": "Median local voltage-FIM rank"})
            rows.append({"layer": "Stage3_identifiability", "metric": f"{r['basis']}_median_condition_number", "value": r["median_condition"], "interpretation": "Median positive FIM condition number"})
    library = s31_outputs.get("source_library")
    if isinstance(library, pd.DataFrame) and not library.empty:
        rows += [
            {"layer": "Stage31", "metric": "source_library_total", "value": len(library), "interpretation": "Structurally robust CONTROL-valid DH/VH source configurations"},
            {"layer": "Stage31", "metric": "DH_like_sources", "value": int(library["baseline_expected_region"].eq("DH").sum()), "interpretation": "Selected DH-like sources"},
            {"layer": "Stage31", "metric": "VH_like_sources", "value": int(library["baseline_expected_region"].eq("VH").sum()), "interpretation": "Selected VH-like/proximal sources"},
        ]
    winners = s32_outputs.get("winners")
    if isinstance(winners, pd.DataFrame) and not winners.empty:
        for _, r in winners.iterrows():
            target = str(r["target_condition"])
            for metric in ["DH_expected_pass_fraction", "VH_expected_pass_fraction", "balanced_expected_pass_fraction", "overall_expected_pass_fraction", "median_expected_region_normalized_distance"]:
                rows.append({"layer": "Stage32", "metric": f"{target}_{metric}", "value": r[metric], "interpretation": f"Preferred {target} shared operator"})
            rows.append({"layer": "Stage32", "metric": f"{target}_preferred_family", "value": r["operator_family"], "interpretation": f"Preferred {target} shared operator family"})
    pd.DataFrame(rows).to_csv(output_root / "KEY_RESULTS_STAGE3_TO_STAGE32.csv", index=False)


def write_readme(output_root: Path, nfig: int) -> None:
    text = f"""# Stage 3 to Stage 3.2 complete figure suite

This directory contains **{nfig} single-panel figures** reconstructed from the completed
Stage-3, Stage-3.1 and Stage-3.2 result tables. The plotting script does not rerun the ODE
model. It reads completed CSV/GZIP result products and, when required, reconstructs final
Stage-3.2 shared-point summaries from the full screen score table plus the full refinement
prediction table.

## Evidence boundary

- Stage-2 voltage covariance remains the direct cell-level experimental constraint.
- Hidden `Ko`, flux, recruitment and mechanism quantities remain model-internal outputs.
- Stage-3.1 source phenotypes are directional baseline classifications, not matched regional
  single-cell potassium measurements.
- Stage-3.2 applies one shared numerical operator point to DH-like and VH-like sources.

## Missing heavy-file boundary

The omitted `stage32_shared_operator_predictions_full_screen.csv.gz` is **not needed** for
this suite's final target-winner figures because the preferred MFA and BARIUM operators are
refinement points and the full refinement prediction file is present. It would be needed for:

1. configuration-level inspection of any hypothesis winner selected from the screen rather
   than the refinement (notably the best `gki`-only BARIUM hypothesis in this run);
2. exact full screen source-level response maps for every one of the 3,880 global points;
3. recomputing full leave-one-current/source-origin validation across combined screen and
   refinement points.

The checkpoint folder is not required when the corresponding full prediction CSV is present.

See `figure_manifest.csv` for the exact source table and interpretation note for every plot.
"""
    (output_root / "README_FIGURE_SUITE.md").write_text(text)


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser()
    p.add_argument("--stage3-results", required=True, help="Stage-3 result root or its tables directory")
    p.add_argument("--stage31-32-results", required=True, help="Stage-3.1/3.2 result root")
    p.add_argument("--output-dir", default=None)
    p.add_argument("--sections", nargs="*", choices=["stage3-identifiability", "stage3-degeneracy", "stage3-operators", "stage31", "stage32"], default=None, help="Generate selected figure sections; default is all.")
    p.add_argument("--resume", action="store_true", help="Skip PNGs that already exist and merge them into the manifest.")
    return p.parse_args()


def main() -> None:
    args = parse_args()
    s3root = Path(args.stage3_results)
    s3 = s3root if s3root.name == "tables" else s3root / "tables"
    root = Path(args.stage31_32_results)
    s31 = root / "stage31" / "tables"
    s32 = root / "stage32" / "tables"
    out = Path(args.output_dir) if args.output_dir else root / "figures_stage3_to_stage32_complete"
    out.mkdir(parents=True, exist_ok=True)
    rec = out / "tables_reconstructed"
    rec.mkdir(parents=True, exist_ok=True)
    required = [s3 / "FIM_basis_comparison.csv", s31 / "stage31_source_library.csv", s32 / "stage32_shared_operator_scores_full_screen.csv", s32 / "stage32_shared_operator_predictions_full_refine.csv.gz"]
    missing = [str(p) for p in required if not p.exists()]
    if missing:
        raise FileNotFoundError("Missing required inputs:\n" + "\n".join(missing))
    registry = FigureRegistry(out, resume=args.resume)
    selected = set(args.sections or ["stage3-identifiability", "stage3-degeneracy", "stage3-operators", "stage31", "stage32"])
    ensemble = read_csv(s3 / "stage3_configuration_ensemble.csv", usecols=lambda c: c in ["configuration_id", "experiment", "current_na"])
    s3_outputs = make_stage3_identifiability(registry, s3) if "stage3-identifiability" in selected else {}
    if "stage3-degeneracy" in selected:
        make_stage3_degeneracy(registry, s3, ensemble)
    if "stage3-operators" in selected:
        make_stage3_operator_baseline(registry, s3)
    s31_outputs = make_stage31(registry, s31) if "stage31" in selected else {}
    s32_outputs = make_stage32(registry, s32, rec) if "stage32" in selected else {}
    registry.write()
    write_key_results(out, s3_outputs, s31_outputs, s32_outputs)
    manifest_now = pd.read_csv(out / "figure_manifest.csv")
    write_readme(out, len(manifest_now))
    print(json.dumps({
        "output_dir": str(out),
        "n_figures": int(len(manifest_now)),
        "figures_by_category": manifest_now.groupby("category").size().to_dict(),
    }, indent=2))


if __name__ == "__main__":
    main()
