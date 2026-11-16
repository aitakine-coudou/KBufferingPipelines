#!/usr/bin/env python3
"""Generate a corrected figure suite from the final complete-data top-300 results.

This script intentionally does not read or reuse figures/tables from the invalid
Stage-1 experimental/acceptance layer. It reads only the corrected Stage-2
complete-data, structural, operator, stimulation, and database-prior outputs.
"""
from __future__ import annotations

import argparse
import json
import math
import shutil
from pathlib import Path
from typing import Iterable

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

CURRENTS = [50, 75, 100, 125, 150, 175]
CONDITIONS = ["CONTROL", "MFA", "BARIUM"]
REGIONS = ["DH", "VH"]
FEATURES = [
    "peak_depolarization_mV",
    "rise_slope_mV_per_s",
    "rise_tau_s",
    "plateau_slope_mV_per_s",
    "decay_slope_mV_per_s",
    "decay_tau_s",
    "undershoot_magnitude_mV",
]
MECHANISM_COLUMNS = [
    "stim_log10_Q_Kir",
    "stim_log10_Q_gap_electrical",
    "stim_current_log10_kir_over_gap",
    "stim_mean_Va_minus_EK",
    "stim_voltage_coupling_fraction",
    "stim_kir_current_fraction",
]


def truthy(series: pd.Series) -> pd.Series:
    return series.astype(str).str.strip().str.lower().isin(["true", "1", "1.0", "yes"])


def safe_read(path: Path, required: bool = True) -> pd.DataFrame:
    if not path.exists():
        if required:
            raise FileNotFoundError(path)
        return pd.DataFrame()
    return pd.read_csv(path)


def label_text(text: str) -> str:
    return str(text).replace("_", " ")


def finite_numeric(series: pd.Series) -> pd.Series:
    return pd.to_numeric(series, errors="coerce").replace([np.inf, -np.inf], np.nan)


def draw_heatmap(
    matrix: pd.DataFrame,
    title: str,
    xlabel: str,
    ylabel: str,
    path: Path,
    cbar_label: str,
    vmin: float | None = None,
    vmax: float | None = None,
    fmt: str = ".2f",
    cmap: str | None = None,
) -> None:
    if matrix.empty:
        return
    values = matrix.to_numpy(dtype=float)
    fig, ax = plt.subplots(figsize=(max(6, 0.9 * len(matrix.columns)), max(4, 0.55 * len(matrix.index))))
    kwargs = {"aspect": "auto", "origin": "upper"}
    if vmin is not None:
        kwargs["vmin"] = vmin
    if vmax is not None:
        kwargs["vmax"] = vmax
    if cmap is not None:
        kwargs["cmap"] = cmap
    im = ax.imshow(values, **kwargs)
    ax.set_xticks(range(len(matrix.columns)))
    ax.set_xticklabels(matrix.columns, rotation=45, ha="right")
    ax.set_yticks(range(len(matrix.index)))
    ax.set_yticklabels(matrix.index)
    for i in range(matrix.shape[0]):
        for j in range(matrix.shape[1]):
            value = matrix.iloc[i, j]
            if np.isfinite(value):
                ax.text(j, i, format(value, fmt), ha="center", va="center", fontsize=7)
    ax.set_title(title)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    fig.colorbar(im, ax=ax, label=cbar_label)
    fig.tight_layout()
    fig.savefig(path, dpi=220, bbox_inches="tight")
    plt.close(fig)


class FigureSuite:
    def __init__(self, root: Path, out: Path):
        self.root = root
        self.tables = root / "tables"
        self.structural = root / "structural"
        self.out = out
        self.out.mkdir(parents=True, exist_ok=True)
        self.manifest: list[dict] = []

    def subdir(self, name: str) -> Path:
        path = self.out / name
        path.mkdir(parents=True, exist_ok=True)
        return path

    def record(self, path: Path, category: str, title: str, sources: Iterable[str], note: str = "") -> None:
        self.manifest.append({
            "category": category,
            "figure": str(path.relative_to(self.out)),
            "title": title,
            "source_tables": " | ".join(sources),
            "note": note,
        })

    def plot_experimental_traces(self) -> None:
        traces = safe_read(self.tables / "complete_kpump_downsampled_traces.csv.gz")
        traces["condition"] = traces["condition"].astype(str).str.upper()
        traces["region"] = traces["region"].astype(str).str.upper()
        feature_baselines = safe_read(
            self.tables / "complete_kpump_features_by_cell_sweep.csv"
        )[["file", "sweep", "baseline_mV"]].drop_duplicates(["file", "sweep"])
        traces = traces.merge(
            feature_baselines,
            on=["file", "sweep"],
            how="left",
            validate="many_to_one",
        )
        if traces["baseline_mV"].isna().any():
            raise RuntimeError("Some downsampled traces have no matching feature baseline.")
        traces["Vm_relative_mV"] = traces["Vm_mV"] - traces["baseline_mV"]
        out = self.subdir("01_experimental")
        for condition in CONDITIONS:
            for region in REGIONS:
                subset = traces[(traces.condition == condition) & (traces.region == region)]
                if subset.empty:
                    continue
                summary = subset.groupby(["current_na", "t_s"])["Vm_relative_mV"].agg(["mean", "std"]).reset_index()
                fig, ax = plt.subplots(figsize=(9, 5.5))
                for current, group in summary.groupby("current_na"):
                    group = group.sort_values("t_s")
                    ax.plot(group.t_s, group["mean"], label=f"{int(current)} nA")
                    ax.fill_between(group.t_s, group["mean"] - group["std"].fillna(0), group["mean"] + group["std"].fillna(0), alpha=0.12)
                ax.set_title(f"Experimental mean traces: {condition}, {region}")
                ax.set_xlabel("Time (s)")
                ax.set_ylabel("Baseline-relative membrane potential (mV)")
                ax.grid(alpha=0.2)
                ax.legend(ncol=2, fontsize=8)
                fig.tight_layout()
                path = out / f"experimental_mean_traces_{condition}_{region}.png"
                fig.savefig(path, dpi=220, bbox_inches="tight")
                plt.close(fig)
                self.record(path, "experimental", f"Experimental mean traces: {condition}, {region}", ["complete_kpump_downsampled_traces.csv.gz"], "Mean ± SD across independent cells.")

    def plot_experimental_features(self) -> None:
        df = safe_read(self.tables / "complete_kpump_features_by_cell_sweep.csv")
        df["condition"] = df["condition"].astype(str).str.upper()
        df["region"] = df["region"].astype(str).str.upper()
        out = self.subdir("01_experimental")
        for feature in FEATURES:
            fig, ax = plt.subplots(figsize=(9, 5.5))
            for (condition, region), group in df.groupby(["condition", "region"]):
                summary = group.groupby("current_na")[feature].agg(["mean", "std", "count"]).reset_index()
                sem = summary["std"] / np.sqrt(summary["count"].clip(lower=1))
                ax.errorbar(summary.current_na, summary["mean"], yerr=sem, marker="o", capsize=3, label=f"{condition}-{region}")
            ax.set_title(f"Experimental feature by current: {label_text(feature)}")
            ax.set_xlabel("K-pump current (nA)")
            ax.set_ylabel(label_text(feature))
            ax.set_xticks(CURRENTS)
            ax.grid(alpha=0.2)
            ax.legend(fontsize=8, ncol=2)
            fig.tight_layout()
            path = out / f"experimental_feature_{feature}.png"
            fig.savefig(path, dpi=220, bbox_inches="tight")
            plt.close(fig)
            self.record(path, "experimental", f"Experimental {feature}", ["complete_kpump_features_by_cell_sweep.csv"], "Mean ± SEM across independent cells.")

        ledger = safe_read(self.tables / "complete_kpump_file_ledger.csv")
        ledger["group"] = ledger["condition"].astype(str).str.upper() + "-" + ledger["region"].astype(str).str.upper()
        groups = [g for g in sorted(ledger.group.unique())]
        values = [finite_numeric(ledger.loc[ledger.group == g, "artifact_fraction_mean"]).dropna().to_numpy() for g in groups]
        fig, ax = plt.subplots(figsize=(10, 5))
        ax.boxplot(values, tick_labels=groups, showfliers=True)
        ax.set_title("Experimental preprocessing artifact fraction by group")
        ax.set_ylabel("Mean fraction of corrected points")
        ax.tick_params(axis="x", rotation=35)
        ax.grid(axis="y", alpha=0.2)
        fig.tight_layout()
        path = out / "experimental_artifact_fraction_by_group.png"
        fig.savefig(path, dpi=220, bbox_inches="tight")
        plt.close(fig)
        self.record(path, "experimental", "Preprocessing artifact fraction", ["complete_kpump_file_ledger.csv"])

    def plot_regional_statistics(self) -> None:
        mixed = safe_read(self.tables / "regional_mixed_model_terms.csv")
        per = safe_read(self.tables / "regional_multivariate_permutation_by_current.csv")
        out = self.subdir("01_experimental")
        main = mixed[mixed.term == "C(region)[T.VH]"].copy()
        if not main.empty:
            matrix = main.pivot(index="condition", columns="feature", values="qvalue_bh")
            transformed = -np.log10(matrix.clip(lower=1e-12))
            path = out / "regional_mixed_model_q_heatmap.png"
            draw_heatmap(transformed, "Regional main-effect evidence", "Feature", "Condition", path, "-log10(BH q)", fmt=".1f")
            self.record(path, "experimental", "Regional mixed-model evidence", ["regional_mixed_model_terms.csv"])
        fig, ax = plt.subplots(figsize=(8.5, 5))
        for condition, group in per.groupby("condition"):
            group = group.sort_values("current_na")
            ax.plot(group.current_na, group.mahalanobis_region_mean_difference, marker="o", label=condition)
            significant = truthy(group.reject_bh_0p05)
            ax.scatter(group.loc[significant, "current_na"], group.loc[significant, "mahalanobis_region_mean_difference"], s=60, facecolors="none", edgecolors="black")
        ax.set_title("Regional multivariate separation by current")
        ax.set_xlabel("K-pump current (nA)")
        ax.set_ylabel("DH–VH mean separation (Mahalanobis)")
        ax.set_xticks(CURRENTS)
        ax.grid(alpha=0.2)
        ax.legend()
        fig.tight_layout()
        path = out / "regional_multivariate_separation.png"
        fig.savefig(path, dpi=220, bbox_inches="tight")
        plt.close(fig)
        self.record(path, "experimental", "Regional multivariate separation", ["regional_multivariate_permutation_by_current.csv"], "Open circles mark BH-significant currents.")

        registry = safe_read(self.tables / "complete_uncertainty_registry.csv")
        registry["condition_scope"] = registry.condition.astype(str) + "-" + registry.scope.astype(str)
        fig, ax = plt.subplots(figsize=(10, 5.5))
        for name, group in registry.groupby("condition_scope"):
            group = group.sort_values("current_na")
            style = "-" if truthy(group.primary_for_acceptance).any() else "--"
            ax.plot(group.current_na, group.acceptance_threshold_primary, marker="o", linestyle=style, label=name)
        ax.set_title("Complete-data acceptance thresholds")
        ax.set_xlabel("K-pump current (nA)")
        ax.set_ylabel("Primary Mahalanobis threshold")
        ax.set_xticks(CURRENTS)
        ax.grid(alpha=0.2)
        ax.legend(fontsize=7, ncol=3)
        fig.tight_layout()
        path = out / "uncertainty_primary_thresholds.png"
        fig.savefig(path, dpi=220, bbox_inches="tight")
        plt.close(fig)
        self.record(path, "experimental", "Complete-data covariance thresholds", ["complete_uncertainty_registry.csv"], "Solid lines are primary acceptance scopes.")

    def plot_acceptance(self) -> None:
        df = safe_read(self.tables / "evaluation_ensemble_complete_data_rescore.csv")
        out = self.subdir("02_acceptance")
        rows = []
        for (experiment, current), group in df.groupby(["experiment", "current_na"]):
            if experiment == "CONTROL":
                rows.append({"scope": "CONTROL pooled", "current_na": current, "fraction": truthy(group.pooled_accepted).mean(), "count": truthy(group.pooled_accepted).sum()})
            else:
                for scope in REGIONS:
                    accepted = truthy(group[f"{scope}_accepted"])
                    rows.append({"scope": f"{experiment} {scope}", "current_na": current, "fraction": accepted.mean(), "count": accepted.sum()})
        primary = pd.DataFrame(rows)
        matrix = primary.pivot(index="scope", columns="current_na", values="fraction").reindex(columns=CURRENTS)
        path = out / "primary_acceptance_fraction_heatmap.png"
        draw_heatmap(matrix, "Corrected complete-data acceptance fractions", "Current (nA)", "Acceptance scope", path, "Accepted fraction", vmin=0, vmax=1)
        self.record(path, "acceptance", "Corrected complete-data acceptance fractions", ["evaluation_ensemble_complete_data_rescore.csv"])

        class_counts = df.groupby(["experiment", "current_na", "complete_data_acceptance_class"]).size().unstack(fill_value=0)
        fig, ax = plt.subplots(figsize=(12, 6))
        xlabels = [f"{idx[0]}\n{idx[1]}" for idx in class_counts.index]
        bottom = np.zeros(len(class_counts))
        for column in class_counts.columns:
            ax.bar(range(len(class_counts)), class_counts[column].to_numpy(), bottom=bottom, label=column)
            bottom += class_counts[column].to_numpy()
        ax.set_xticks(range(len(class_counts)))
        ax.set_xticklabels(xlabels, rotation=45, ha="right")
        ax.set_ylabel("Configurations")
        ax.set_title("Complete-data acceptance classes across all 5,400 configurations")
        ax.legend(fontsize=7, ncol=2)
        fig.tight_layout()
        path = out / "acceptance_class_counts.png"
        fig.savefig(path, dpi=220, bbox_inches="tight")
        plt.close(fig)
        self.record(path, "acceptance", "Acceptance class counts", ["evaluation_ensemble_complete_data_rescore.csv"])

        for experiment in CONDITIONS:
            group = df[df.experiment == experiment].copy()
            if experiment == "CONTROL":
                distance = finite_numeric(group.pooled_normalized_distance)
                scope_note = "pooled"
            else:
                distance = pd.concat([finite_numeric(group.DH_normalized_distance), finite_numeric(group.VH_normalized_distance)], axis=1).min(axis=1)
                scope_note = "minimum regional"
            fig, ax = plt.subplots(figsize=(8, 5))
            ax.hist(distance.dropna(), bins=40, alpha=0.8)
            ax.axvline(1.0, linestyle="--", linewidth=1.2)
            ax.set_title(f"Normalized acceptance distance: {experiment}")
            ax.set_xlabel(f"{scope_note} normalized Mahalanobis distance")
            ax.set_ylabel("Configurations")
            ax.grid(axis="y", alpha=0.2)
            fig.tight_layout()
            path = out / f"normalized_distance_{experiment}.png"
            fig.savefig(path, dpi=220, bbox_inches="tight")
            plt.close(fig)
            self.record(path, "acceptance", f"Normalized acceptance distance: {experiment}", ["evaluation_ensemble_complete_data_rescore.csv"], "Dashed line marks the acceptance boundary.")

        manifest = safe_read(self.tables / "accepted_unique_top300_manifest.csv")
        unique = safe_read(self.structural / "structural_robustness_and_NESS_unique_final.csv")
        counts = [len(df), len(manifest), int(truthy(unique.structural_analysis_resolved).sum()), int(truthy(unique.structural_robust_resolved).sum())]
        labels = ["Screened", "Covariance accepted + physical", "Structural resolved", "Structural robust"]
        fig, ax = plt.subplots(figsize=(8, 5))
        ax.bar(labels, counts)
        for i, value in enumerate(counts):
            ax.text(i, value, str(value), ha="center", va="bottom")
        ax.set_title("Top-300 analysis flow")
        ax.set_ylabel("Unique configurations")
        ax.tick_params(axis="x", rotation=25)
        fig.tight_layout()
        path = out / "analysis_flow_counts.png"
        fig.savefig(path, dpi=220, bbox_inches="tight")
        plt.close(fig)
        self.record(path, "acceptance", "Top-300 analysis flow", ["evaluation_ensemble_complete_data_rescore.csv", "accepted_unique_top300_manifest.csv", "structural_robustness_and_NESS_unique_final.csv"])

    def plot_structural(self) -> None:
        df = safe_read(self.structural / "structural_robustness_and_NESS_unique_final.csv")
        out = self.subdir("03_structural_ness")
        pass_columns = [
            "Y_transform_pass_all_scopes",
            "lambda_voltage_pass_all_scopes",
            "v0_output_stability_pass_all_scopes",
            "alternative_recruitment_pass_all_scopes",
            "robust_mechanism_pass_all_scopes",
            "structural_robust_all_five_all_scopes",
        ]
        rows = []
        for (experiment, current), group in df.groupby(["experiment", "current_na"]):
            for column in pass_columns:
                rows.append({"test": label_text(column.replace("_all_scopes", "")), "condition_current": f"{experiment} {int(current)}", "fraction": truthy(group[column]).mean()})
        matrix = pd.DataFrame(rows).pivot(index="test", columns="condition_current", values="fraction")
        ordered_cols = [f"{condition} {current}" for condition in CONDITIONS for current in CURRENTS if f"{condition} {current}" in matrix.columns]
        matrix = matrix.reindex(columns=ordered_cols)
        path = out / "structural_pass_fraction_heatmap.png"
        draw_heatmap(matrix, "Structural robustness pass fractions", "Condition and current", "Structural test", path, "Pass fraction", vmin=0, vmax=1)
        self.record(path, "structural", "Structural robustness pass fractions", ["structural_robustness_and_NESS_unique_final.csv"])

        fig, ax = plt.subplots(figsize=(9, 5.5))
        for experiment, group in df.groupby("experiment"):
            summary = group.groupby("current_na")["structural_robust_resolved"].apply(lambda x: truthy(x).mean()).reset_index(name="fraction")
            ax.plot(summary.current_na, summary.fraction, marker="o", label=experiment)
        ax.set_title("Structurally robust fraction by current")
        ax.set_xlabel("Current (nA)")
        ax.set_ylabel("Resolved configurations passing all five checks")
        ax.set_ylim(0, 1.05)
        ax.set_xticks(CURRENTS)
        ax.grid(alpha=0.2)
        ax.legend()
        fig.tight_layout()
        path = out / "structural_robust_fraction_by_current.png"
        fig.savefig(path, dpi=220, bbox_inches="tight")
        plt.close(fig)
        self.record(path, "structural", "Structurally robust fraction by current", ["structural_robustness_and_NESS_unique_final.csv"])

        eq = df.groupby(["experiment", "current_na", "equilibrium_type"]).size().unstack(fill_value=0)
        fig, ax = plt.subplots(figsize=(12, 6))
        xlabels = [f"{idx[0]}\n{idx[1]}" for idx in eq.index]
        bottom = np.zeros(len(eq))
        for column in eq.columns:
            ax.bar(range(len(eq)), eq[column].to_numpy(), bottom=bottom, label=column)
            bottom += eq[column].to_numpy()
        ax.set_xticks(range(len(eq)))
        ax.set_xticklabels(xlabels, rotation=45, ha="right")
        ax.set_title("Equilibrium/NESS classifications")
        ax.set_ylabel("Accepted configurations")
        ax.legend(fontsize=7)
        fig.tight_layout()
        path = out / "equilibrium_type_by_condition_current.png"
        fig.savefig(path, dpi=220, bbox_inches="tight")
        plt.close(fig)
        self.record(path, "structural", "Equilibrium and NESS classifications", ["structural_robustness_and_NESS_unique_final.csv"])

        eq_types = [x for x in df.equilibrium_type.dropna().unique()]
        values = [finite_numeric(df.loc[df.equilibrium_type == kind, "equilibrium_throughput_abs"]).dropna().to_numpy() for kind in eq_types]
        fig, ax = plt.subplots(figsize=(10, 5))
        ax.boxplot(values, tick_labels=eq_types, showfliers=False)
        ax.set_yscale("symlog", linthresh=1e-10)
        ax.set_title("Equilibrium throughput by classification")
        ax.set_ylabel("Absolute equilibrium throughput")
        ax.tick_params(axis="x", rotation=25)
        fig.tight_layout()
        path = out / "equilibrium_throughput_by_type.png"
        fig.savefig(path, dpi=220, bbox_inches="tight")
        plt.close(fig)
        self.record(path, "structural", "Equilibrium throughput by class", ["structural_robustness_and_NESS_unique_final.csv"])

        fig, ax = plt.subplots(figsize=(8, 5))
        for kind, group in df.groupby("equilibrium_type", dropna=True):
            ax.hist(finite_numeric(group.equilibrium_max_real_eigenvalue_native).dropna(), bins=35, alpha=0.45, label=kind)
        ax.axvline(0, linestyle="--", linewidth=1.2)
        ax.set_title("Equilibrium stability margin")
        ax.set_xlabel("Maximum real eigenvalue")
        ax.set_ylabel("Configurations")
        ax.legend(fontsize=7)
        fig.tight_layout()
        path = out / "equilibrium_stability_margin.png"
        fig.savefig(path, dpi=220, bbox_inches="tight")
        plt.close(fig)
        self.record(path, "structural", "Equilibrium stability margin", ["structural_robustness_and_NESS_unique_final.csv"])

        modes = df.groupby(["experiment", "current_na", "base_mode"]).size().unstack(fill_value=0)
        fig, ax = plt.subplots(figsize=(12, 6))
        xlabels = [f"{idx[0]}\n{idx[1]}" for idx in modes.index]
        bottom = np.zeros(len(modes))
        for column in modes.columns:
            ax.bar(range(len(modes)), modes[column].to_numpy(), bottom=bottom, label=column)
            bottom += modes[column].to_numpy()
        ax.set_xticks(range(len(modes)))
        ax.set_xticklabels(xlabels, rotation=45, ha="right")
        ax.set_title("Robust mechanistic modes")
        ax.set_ylabel("Configurations")
        ax.legend(fontsize=6, ncol=2)
        fig.tight_layout()
        path = out / "mechanism_mode_by_condition_current.png"
        fig.savefig(path, dpi=220, bbox_inches="tight")
        plt.close(fig)
        self.record(path, "structural", "Robust mechanistic modes", ["structural_robustness_and_NESS_unique_final.csv"])

        enriched = safe_read(self.structural / "structurally_robust_resolved_manifest_enriched.csv")
        for experiment in CONDITIONS:
            group = enriched[enriched.experiment == experiment]
            if group.empty:
                continue
            fig, ax = plt.subplots(figsize=(7, 5.5))
            sc = ax.scatter(group.stim_log10_Q_gap_electrical, group.stim_log10_Q_Kir, c=group.current_na, s=14, alpha=0.55)
            lo = min(group.stim_log10_Q_gap_electrical.min(), group.stim_log10_Q_Kir.min())
            hi = max(group.stim_log10_Q_gap_electrical.max(), group.stim_log10_Q_Kir.max())
            ax.plot([lo, hi], [lo, hi], linestyle="--", linewidth=1)
            ax.set_title(f"Robust mechanism plane: {experiment}")
            ax.set_xlabel("log10 integrated gap electrical contribution")
            ax.set_ylabel("log10 integrated Kir contribution")
            fig.colorbar(sc, ax=ax, label="Current (nA)")
            fig.tight_layout()
            path = out / f"mechanism_plane_integrated_{experiment}.png"
            fig.savefig(path, dpi=220, bbox_inches="tight")
            plt.close(fig)
            self.record(path, "structural", f"Robust mechanism plane: {experiment}", ["structurally_robust_resolved_manifest_enriched.csv"])

            fig, ax = plt.subplots(figsize=(7, 5.5))
            sc = ax.scatter(group.stim_current_log10_kir_over_gap, group.stim_voltage_coupling_fraction, c=group.current_na, s=14, alpha=0.55)
            ax.axvline(0, linestyle="--", linewidth=1)
            ax.set_title(f"Electrical mechanism balance: {experiment}")
            ax.set_xlabel("log10 |Kir| / |gap electrical current|")
            ax.set_ylabel("Gap voltage-coupling fraction")
            fig.colorbar(sc, ax=ax, label="Current (nA)")
            fig.tight_layout()
            path = out / f"mechanism_plane_current_balance_{experiment}.png"
            fig.savefig(path, dpi=220, bbox_inches="tight")
            plt.close(fig)
            self.record(path, "structural", f"Electrical mechanism balance: {experiment}", ["structurally_robust_resolved_manifest_enriched.csv"])

    def plot_operator_sources(self) -> None:
        sources = safe_read(self.tables / "operator_source_manifest.csv")
        pairwise = safe_read(self.tables / "operator_source_pairwise_distances.csv")
        out = self.subdir("04_operator_sources")
        zcols = [c for c in sources.columns if c.startswith("M_z__")]
        ordered = sources.sort_values(["current_na", "selection_rank_within_current"]).reset_index(drop=True)
        matrix = ordered[zcols].copy()
        matrix.index = [f"{int(r.current_na)}-{int(r.selection_rank_within_current)}" for _, r in ordered.iterrows()]
        matrix.columns = [c.replace("M_z__stim_", "") for c in matrix.columns]
        path = out / "selected_source_mechanism_z_heatmap.png"
        draw_heatmap(matrix, "Selected source mechanism coordinates", "Standardized mechanism coordinate", "Current-rank", path, "Clipped z", vmin=-6, vmax=6, fmt=".1f", cmap="coolwarm")
        self.record(path, "operator sources", "Selected source mechanism coordinates", ["operator_source_manifest.csv"], "Coordinates used for diversity selection, clipped to ±6.")

        fig, ax = plt.subplots(figsize=(8, 5.5))
        for reason, group in sources.groupby("selection_reason"):
            ax.scatter(group.local_spatial_axis_score, group.mechanism_center_distance, s=45, alpha=0.8, label=reason)
        ax.set_title("Mechanism-diverse CONTROL source panel")
        ax.set_xlabel("Local–spatial axis score")
        ax.set_ylabel("Mechanism-center distance")
        ax.legend(fontsize=7)
        ax.grid(alpha=0.2)
        fig.tight_layout()
        path = out / "operator_source_reason_plane.png"
        fig.savefig(path, dpi=220, bbox_inches="tight")
        plt.close(fig)
        self.record(path, "operator sources", "Mechanism-diverse source selection", ["operator_source_manifest.csv"])

        groups = [pairwise.loc[pairwise.current_na == current, "robust_scaled_mechanism_distance"].to_numpy() for current in CURRENTS]
        fig, ax = plt.subplots(figsize=(9, 5))
        ax.boxplot(groups, tick_labels=CURRENTS, showfliers=True)
        ax.set_title("Pairwise mechanism distance among selected sources")
        ax.set_xlabel("Source current (nA)")
        ax.set_ylabel("Robust scaled mechanism distance")
        ax.grid(axis="y", alpha=0.2)
        fig.tight_layout()
        path = out / "operator_source_pairwise_distance.png"
        fig.savefig(path, dpi=220, bbox_inches="tight")
        plt.close(fig)
        self.record(path, "operator sources", "Pairwise distance among selected sources", ["operator_source_pairwise_distances.csv"])

        eq = sources.groupby(["current_na", "equilibrium_type"]).size().unstack(fill_value=0).reindex(CURRENTS, fill_value=0)
        fig, ax = plt.subplots(figsize=(9, 5))
        bottom = np.zeros(len(eq))
        for column in eq.columns:
            ax.bar(eq.index.astype(str), eq[column], bottom=bottom, label=column)
            bottom += eq[column].to_numpy()
        ax.set_title("Equilibrium metadata of the 30 operator sources")
        ax.set_xlabel("Source current (nA)")
        ax.set_ylabel("Selected sources")
        ax.legend(fontsize=7)
        fig.tight_layout()
        path = out / "operator_source_equilibrium_types.png"
        fig.savefig(path, dpi=220, bbox_inches="tight")
        plt.close(fig)
        self.record(path, "operator sources", "Equilibrium metadata of selected sources", ["operator_source_manifest.csv"], "Equilibrium stability was not used as a finite-pulse selection filter.")

    def plot_operator_grids(self) -> None:
        summary = safe_read(self.tables / "operator_grid_summary.csv")
        out = self.subdir("05_pharmacology")
        for target in ["MFA", "BARIUM"]:
            for family, group in summary[summary.target_condition == target].groupby("operator_family"):
                if target == "BARIUM":
                    grouped = group.groupby(["target_current_na", "gs_factor", "gs_over_gt_factor", "Pkgap_factor"], as_index=False).agg(
                        DH_pass_fraction=("DH_pass_fraction", "max"),
                        VH_pass_fraction=("VH_pass_fraction", "max"),
                    )
                else:
                    grouped = group.copy()
                xcol = "gs_over_gt_factor" if family.startswith("gsOverGt") else "gs_factor"
                for region in REGIONS:
                    matrix = grouped.groupby([xcol, "Pkgap_factor"])[f"{region}_pass_fraction"].mean().unstack("Pkgap_factor").sort_index()
                    path = out / f"operator_{target}_{family}_{region}_pass_fraction.png"
                    draw_heatmap(matrix, f"{target} {family}: {region} pass fraction", "Pkgap remaining factor", label_text(xcol), path, "Pass fraction", vmin=0, vmax=1)
                    self.record(path, "pharmacology", f"{target} {family} {region} pass fraction", ["operator_grid_summary.csv"], "Averaged over target currents; BARIUM maximized over gKir factor.")
                dh = grouped.groupby([xcol, "Pkgap_factor"])["DH_pass_fraction"].mean().unstack("Pkgap_factor").sort_index()
                vh = grouped.groupby([xcol, "Pkgap_factor"])["VH_pass_fraction"].mean().unstack("Pkgap_factor").sort_index()
                diff = dh - vh
                limit = max(float(np.nanmax(np.abs(diff.to_numpy()))), 0.05)
                path = out / f"operator_{target}_{family}_regional_contrast.png"
                draw_heatmap(diff, f"{target} {family}: DH minus VH pass fraction", "Pkgap remaining factor", label_text(xcol), path, "DH − VH", vmin=-limit, vmax=limit, cmap="coolwarm")
                self.record(path, "pharmacology", f"{target} {family} regional contrast", ["operator_grid_summary.csv"])

        shared = safe_read(self.tables / "operator_global_shared_best.csv")
        anchor = safe_read(self.tables / "operator_biological_anchor_summary.csv")
        loo = safe_read(self.tables / "operator_leave_one_out_summary.csv")
        keys = ["target_condition", "operator_family", "region"]
        comparison = shared[keys + ["pass_fraction", "median_normalized_distance"]].rename(columns={"pass_fraction": "global shared", "median_normalized_distance": "global distance"})
        comparison = comparison.merge(anchor[keys + ["pass_fraction", "median_normalized_distance"]].rename(columns={"pass_fraction": "biological anchor", "median_normalized_distance": "anchor distance"}), on=keys)
        comparison = comparison.merge(loo[keys + ["heldout_pass_fraction", "heldout_median_normalized_distance"]].rename(columns={"heldout_pass_fraction": "leave-one-out", "heldout_median_normalized_distance": "LOO distance"}), on=keys)
        comparison["stratum"] = comparison.target_condition + " | " + comparison.operator_family + " | " + comparison.region
        fig, ax = plt.subplots(figsize=(13, 6))
        x = np.arange(len(comparison))
        width = 0.25
        for offset, column in zip([-width, 0, width], ["biological anchor", "leave-one-out", "global shared"]):
            ax.bar(x + offset, comparison[column], width=width, label=column)
        ax.set_xticks(x)
        ax.set_xticklabels(comparison.stratum, rotation=55, ha="right", fontsize=7)
        ax.set_ylim(0, 1.05)
        ax.set_ylabel("Pass fraction")
        ax.set_title("Pharmacology evidence hierarchy")
        ax.legend()
        fig.tight_layout()
        path = out / "operator_evidence_pass_fraction_comparison.png"
        fig.savefig(path, dpi=220, bbox_inches="tight")
        plt.close(fig)
        self.record(path, "pharmacology", "Pharmacology evidence hierarchy", ["operator_global_shared_best.csv", "operator_biological_anchor_summary.csv", "operator_leave_one_out_summary.csv"])

        fig, ax = plt.subplots(figsize=(13, 6))
        for offset, column in zip([-width, 0, width], ["anchor distance", "LOO distance", "global distance"]):
            ax.bar(x + offset, comparison[column], width=width, label=column)
        ax.axhline(1.0, linestyle="--", linewidth=1.2)
        ax.set_xticks(x)
        ax.set_xticklabels(comparison.stratum, rotation=55, ha="right", fontsize=7)
        ax.set_ylabel("Median normalized distance")
        ax.set_title("Pharmacology normalized-distance comparison")
        ax.legend()
        fig.tight_layout()
        path = out / "operator_evidence_distance_comparison.png"
        fig.savefig(path, dpi=220, bbox_inches="tight")
        plt.close(fig)
        self.record(path, "pharmacology", "Pharmacology normalized distances", ["operator_global_shared_best.csv", "operator_biological_anchor_summary.csv", "operator_leave_one_out_summary.csv"], "Dashed line marks the acceptance boundary.")

    def plot_stimulation(self) -> None:
        out = self.subdir("06_stimulation")
        shared = safe_read(self.tables / "stimulation_global_shared_best_by_current.csv")
        best = safe_read(self.tables / "stimulation_vector_best_per_current.csv")
        upper = safe_read(self.tables / "stimulation_cross_current_coverage.csv")
        loo_detail = safe_read(self.tables / "stimulation_leave_one_configuration_out.csv")
        loo_cov = safe_read(self.tables / "stimulation_leave_one_out_coverage.csv")
        anchor_detail = safe_read(self.tables / "stimulation_nominal_anchor_detail.csv")
        anchor_cov = safe_read(self.tables / "stimulation_nominal_anchor_coverage.csv")
        sources = safe_read(self.tables / "operator_source_manifest.csv")

        fig, ax = plt.subplots(figsize=(8.5, 5))
        ax.plot(shared.target_current_na, shared.pass_fraction, marker="o")
        ax.set_ylim(0, 1.05)
        ax.set_xticks(CURRENTS)
        ax.set_xlabel("Target current (nA)")
        ax.set_ylabel("Pass fraction across 30 sources")
        ax.set_title("Globally shared stimulation-vector performance")
        ax.grid(alpha=0.2)
        fig.tight_layout()
        path = out / "stimulation_global_shared_pass_fraction.png"
        fig.savefig(path, dpi=220, bbox_inches="tight")
        plt.close(fig)
        self.record(path, "stimulation", "Globally shared stimulation-vector performance", ["stimulation_global_shared_best_by_current.csv"])

        fig, ax = plt.subplots(figsize=(8.5, 5))
        ax.plot(shared.target_current_na, shared.Kbath_middle_mM, marker="o", label="Kbath middle (mM)")
        ax.set_xticks(CURRENTS)
        ax.set_xlabel("Target current (nA)")
        ax.set_ylabel("Selected Kbath middle (mM)")
        ax.set_title("Globally shared stimulation Kbath")
        ax.grid(alpha=0.2)
        fig.tight_layout()
        path = out / "stimulation_global_shared_Kbath.png"
        fig.savefig(path, dpi=220, bbox_inches="tight")
        plt.close(fig)
        self.record(path, "stimulation", "Globally shared stimulation Kbath", ["stimulation_global_shared_best_by_current.csv"])

        fig, ax = plt.subplots(figsize=(8.5, 5))
        ax.plot(shared.target_current_na, shared.epsilon_effective_stim, marker="o")
        ax.set_xticks(CURRENTS)
        ax.set_xlabel("Target current (nA)")
        ax.set_ylabel("Selected effective epsilon")
        ax.set_title("Globally shared stimulation epsilon")
        ax.grid(alpha=0.2)
        fig.tight_layout()
        path = out / "stimulation_global_shared_epsilon.png"
        fig.savefig(path, dpi=220, bbox_inches="tight")
        plt.close(fig)
        self.record(path, "stimulation", "Globally shared stimulation epsilon", ["stimulation_global_shared_best_by_current.csv"])

        evidence = pd.DataFrame({
            "configuration-specific best": finite_numeric(upper.fraction_currents_accepted),
            "leave-one-out": finite_numeric(loo_cov.fraction_currents_accepted),
            "nominal anchor": finite_numeric(anchor_cov.fraction_currents_accepted),
        })
        fig, ax = plt.subplots(figsize=(8, 5))
        ax.boxplot([evidence[c].dropna().to_numpy() for c in evidence.columns], tick_labels=evidence.columns, showfliers=True)
        ax.set_ylim(0, 1.05)
        ax.set_ylabel("Fraction of six target currents accepted")
        ax.set_title("Stimulation evidence hierarchy across sources")
        ax.tick_params(axis="x", rotation=20)
        ax.grid(axis="y", alpha=0.2)
        fig.tight_layout()
        path = out / "stimulation_evidence_coverage_distribution.png"
        fig.savefig(path, dpi=220, bbox_inches="tight")
        plt.close(fig)
        self.record(path, "stimulation", "Stimulation evidence hierarchy", ["stimulation_cross_current_coverage.csv", "stimulation_leave_one_out_coverage.csv", "stimulation_nominal_anchor_coverage.csv"])

        source_current = sources[["configuration_id", "current_na"]].rename(columns={"current_na": "source_current_na"})
        upper2 = upper.merge(source_current, on="configuration_id", how="left")
        loo2 = loo_cov.merge(source_current.rename(columns={"configuration_id": "heldout_configuration_id"}), on="heldout_configuration_id", how="left")
        anchor2 = anchor_cov.merge(source_current, on="configuration_id", how="left")
        rows = []
        for label, frame in [("best", upper2), ("leave-one-out", loo2), ("nominal anchor", anchor2)]:
            rows.extend({"evidence": label, "source_current_na": current, "mean_fraction": group.fraction_currents_accepted.mean()} for current, group in frame.groupby("source_current_na"))
        means = pd.DataFrame(rows)
        fig, ax = plt.subplots(figsize=(9, 5))
        for evidence_name, group in means.groupby("evidence"):
            ax.plot(group.source_current_na, group.mean_fraction, marker="o", label=evidence_name)
        ax.set_ylim(0, 1.05)
        ax.set_xticks(CURRENTS)
        ax.set_xlabel("Source current (nA)")
        ax.set_ylabel("Mean fraction of target currents accepted")
        ax.set_title("Stimulation generalization by source current")
        ax.grid(alpha=0.2)
        ax.legend()
        fig.tight_layout()
        path = out / "stimulation_coverage_by_source_current.png"
        fig.savefig(path, dpi=220, bbox_inches="tight")
        plt.close(fig)
        self.record(path, "stimulation", "Stimulation generalization by source current", ["operator_source_manifest.csv", "stimulation_cross_current_coverage.csv", "stimulation_leave_one_out_coverage.csv", "stimulation_nominal_anchor_coverage.csv"])

        for label, frame, id_col, accepted_col in [
            ("configuration_best", best, "configuration_id", "accepted"),
            ("leave_one_out", loo_detail, "heldout_configuration_id", "heldout_accepted"),
            ("nominal_anchor", anchor_detail, "configuration_id", "accepted"),
        ]:
            matrix = frame.pivot_table(index=id_col, columns="target_current_na", values=accepted_col, aggfunc="first")
            matrix = matrix.reindex(columns=CURRENTS)
            path = out / f"stimulation_{label}_acceptance_matrix.png"
            draw_heatmap(matrix.astype(float), f"Stimulation {label.replace('_', ' ')} acceptance", "Target current (nA)", "Source configuration", path, "Accepted", vmin=0, vmax=1, fmt=".0f")
            self.record(path, "stimulation", f"Stimulation {label} acceptance matrix", [f"stimulation_{'vector_best_per_current' if label == 'configuration_best' else ('leave_one_configuration_out' if label == 'leave_one_out' else 'nominal_anchor_detail')}.csv"])

    def plot_priors(self) -> None:
        out = self.subdir("07_parameter_priors")
        fold = safe_read(self.tables / "db_median_fold_vs_control.csv")
        for comparison in ["MFA_median_over_CONTROL_median", "BARIUM_median_over_CONTROL_median"]:
            matrix = fold.pivot(index="parameter", columns="current_na", values=comparison).reindex(columns=CURRENTS)
            path = out / f"parameter_{comparison}_heatmap.png"
            draw_heatmap(np.log10(matrix.clip(lower=1e-12)), f"log10 {comparison.replace('_', ' ')}", "Current (nA)", "Parameter", path, "log10 fold", fmt=".2f", cmap="coolwarm")
            self.record(path, "parameter priors", comparison, ["db_median_fold_vs_control.csv"])

        priors = safe_read(self.tables / "db_condition_parameter_prior_summary.csv")
        selected_params = [p for p in ["gki", "Pkgap", "gs", "gt", "epsilon_effective_stim", "K_bath_value_middle", "d", "pk"] if p in priors.parameter.unique()]
        med = priors[priors.parameter.isin(selected_params)].copy()
        med["condition_current"] = med.condition.astype(str) + " " + med.current_na.astype(int).astype(str)
        matrix = med.pivot(index="parameter", columns="condition_current", values="median")
        path = out / "parameter_prior_medians_heatmap.png"
        draw_heatmap(np.log10(matrix.clip(lower=1e-12)), "Full-database parameter-prior medians", "Condition and current", "Parameter", path, "log10 median", fmt=".2f")
        self.record(path, "parameter priors", "Full-database parameter-prior medians", ["db_condition_parameter_prior_summary.csv"])


    def integrate_corrected_legacy_figures(self) -> None:
        """Copy and register corrected legacy-reanalysis figures when available."""
        source_root = self.root / "corrected_legacy_reanalysis" / "figures"
        if not source_root.exists():
            print(
                "Corrected legacy reanalysis figures not found; "
                "core Stage-2 figure suite will still be generated."
            )
            return

        destination_root = self.subdir("08_corrected_legacy_reanalysis")
        table_root = self.root / "corrected_legacy_reanalysis" / "tables"

        metadata = {
            "kiani_qualitative": (
                "corrected Kiani qualitative classification",
                [
                    "kiani_qualitative_tags_corrected.csv",
                    "kiani_qualitative_classifier_thresholds_corrected.csv",
                ],
            ),
            "pairwise_corrected": (
                "corrected pairwise degeneracy",
                [
                    "pairwise_degeneracy_classification_corrected.csv",
                    "pairwise_group_summary_corrected.csv",
                ],
            ),
            "selected_pairs_corrected": (
                "corrected selected-pair trajectories",
                ["selected_degeneracy_pairs_corrected.csv"],
            ),
            "identifiability_corrected": (
                "corrected identifiability/FIM",
                [
                    "identifiability_source_manifest_corrected.csv",
                    "identifiability_status_corrected.csv",
                    "local_feature_sensitivities_corrected.csv",
                    "FIM_eigenspectra_corrected.csv",
                    "FIM_mode_loadings_corrected.csv",
                    "profile_constraint_strength_corrected.csv",
                ],
            ),
            "corrected_replacements": (
                "corrected replacement validation",
                [
                    "corrected_no_refit_replacement_summary.csv",
                    "corrected_cross_current_leave_one_out_matrix.csv",
                    "corrected_cross_current_nominal_anchor_matrix.csv",
                ],
            ),
        }

        copied = 0
        for source in sorted(source_root.rglob("*.png")):
            relative = source.relative_to(source_root)
            destination = destination_root / relative
            destination.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(source, destination)

            top = relative.parts[0] if len(relative.parts) > 1 else "corrected_legacy_reanalysis"
            category, table_names = metadata.get(
                top,
                ("corrected legacy reanalysis", []),
            )
            existing_sources = [
                str((table_root / name).relative_to(self.root))
                for name in table_names
                if (table_root / name).exists()
            ]
            if not existing_sources:
                existing_sources = [
                    str(source_root.relative_to(self.root))
                ]

            title = source.stem.replace("_", " ").strip()
            self.record(
                destination,
                category,
                title,
                existing_sources,
                note="Recomputed from the corrected robust/resolved ensemble.",
            )
            copied += 1

        print(f"Integrated corrected legacy figures: {copied}")

    def integrate_postprocess_diagnostics(self) -> None:
        """Copy final postprocessor diagnostic PNGs into the unified suite."""
        source_root = self.root / "figures"
        if not source_root.exists():
            return

        sources = {
            "operator_leave_one_out_pass_fraction.png": [
                "operator_leave_one_out_summary.csv",
            ],
            "stimulation_leave-one-out_coverage.png": [
                "stimulation_leave_one_out_coverage.csv",
            ],
            "stimulation_nominal-anchor_coverage.png": [
                "stimulation_nominal_anchor_coverage.csv",
            ],
        }

        destination_root = self.subdir("09_postprocess_diagnostics")
        copied = 0
        for name, table_names in sources.items():
            source = source_root / name
            if not source.exists():
                continue
            destination = destination_root / name
            shutil.copy2(source, destination)
            self.record(
                destination,
                "postprocess diagnostics",
                source.stem.replace("_", " "),
                [name for name in table_names if (self.tables / name).exists()],
                note="Diagnostic figure generated by the final Stage-2 postprocessor.",
            )
            copied += 1

        if copied:
            print(f"Integrated final postprocess diagnostics: {copied}")

    def write_outputs(self) -> None:
        manifest = pd.DataFrame(self.manifest)
        manifest.to_csv(self.out / "figure_manifest.csv", index=False)
        summary = {
            "results_root": str(self.root),
            "figure_output": str(self.out),
            "n_figures": int(len(manifest)),
            "categories": manifest.category.value_counts().to_dict() if not manifest.empty else {},
            "source_policy": "Corrected Stage-2 tables only; invalid Stage-1 acceptance/structural figures are not reused.",
        }
        (self.out / "figure_suite_summary.json").write_text(json.dumps(summary, indent=2))
        legacy_present = (
            self.root / "corrected_legacy_reanalysis" / "figures"
        ).exists()
        coverage = f"""# Corrected figure-suite coverage

This figure suite is generated from the corrected complete-data Stage-2 outputs.

## Core corrected analyses
- Complete 37-cell experimental traces, feature summaries, regional statistics, and covariance thresholds.
- Corrected reclassification of all 5,400 top-300 configurations.
- Corrected structural robustness and NESS/equilibrium results.
- Mechanism-diverse CONTROL operator-source panel.
- MFA and MFA+Ba multidimensional operator-grid results, shared operators, anchors, and leave-one-configuration-out validation.
- Stimulation-vector grids, shared points, anchors, and leave-one-configuration-out validation.
- Full-database parameter-prior summaries.

## Corrected legacy-reanalysis coverage
Corrected legacy reanalysis present: {legacy_present}.

When present, the suite also includes:
- FIM eigenspectra and local sensitivity diagnostics recomputed on the corrected robust/resolved ensemble.
- Corrected pairwise degeneracy classification and selected-pair trajectory overlays.
- Corrected Kiani-inspired qualitative phenotype tags.
- Replacement validation figures using the stronger pharmacology and stimulation anchor/shared/leave-one-out analyses rather than reproducing the obsolete legacy no-refit and two-source cross-current analyses.

The obsolete Stage-1 acceptance, structural, pairwise, FIM, no-refit, and cross-current figures are not reused.
"""
        (self.out / "FIGURE_COVERAGE.md").write_text(coverage)
        stale_gap_file = self.out / "FIGURE_GAPS.md"
        if stale_gap_file.exists():
            stale_gap_file.unlink()
        print(json.dumps(summary, indent=2))

    def run(self) -> None:
        self.plot_experimental_traces()
        self.plot_experimental_features()
        self.plot_regional_statistics()
        self.plot_acceptance()
        self.plot_structural()
        self.plot_operator_sources()
        self.plot_operator_grids()
        self.plot_stimulation()
        self.plot_priors()
        self.integrate_corrected_legacy_figures()
        self.integrate_postprocess_diagnostics()
        self.write_outputs()


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--results", required=True, help="Path to complete_data_top300_stage2")
    parser.add_argument("--out", default=None, help="Output directory; default: <results>/figures_top300_corrected")
    args = parser.parse_args()
    root = Path(args.results).expanduser().resolve()
    out = Path(args.out).expanduser().resolve() if args.out else root / "figures_top300_corrected"
    required = [root / "tables", root / "structural"]
    for path in required:
        if not path.exists():
            raise FileNotFoundError(path)
    FigureSuite(root, out).run()


if __name__ == "__main__":
    main()
