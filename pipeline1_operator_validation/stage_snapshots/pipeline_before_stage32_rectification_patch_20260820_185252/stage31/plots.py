from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from .config import Stage31Config
from .io import ensure_output_tree


def _save(fig, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.tight_layout()
    fig.savefig(path, dpi=220, bbox_inches="tight")
    plt.close(fig)


def plot_stage31(cfg: Stage31Config, profile: str = "full") -> list[str]:
    paths = ensure_output_tree(cfg)
    out = paths["stage31_figures"]
    saved: list[str] = []

    baseline_path = paths["stage31_tables"] / "stage31_baseline_CONTROL_source_audit.csv"
    if baseline_path.exists():
        frame = pd.read_csv(baseline_path, low_memory=False)
        fig, axes = plt.subplots(2, 3, figsize=(14, 8), sharex=True, sharey=True)
        for axis, current in zip(axes.ravel(), sorted(frame["current_na"].unique())):
            group = frame[frame["current_na"].eq(current)]
            for label, subset in group.groupby("baseline_source_phenotype"):
                axis.scatter(
                    subset["stim_log10_local_uptake_over_spatial_export"],
                    subset["stim_current_log10_kir_over_gap"],
                    s=12,
                    alpha=0.55,
                    label=str(label),
                )
            threshold = np.log10(1.2)
            axis.axvline(-threshold, linestyle="--", linewidth=0.8)
            axis.axvline(threshold, linestyle="--", linewidth=0.8)
            axis.axhline(-threshold, linestyle="--", linewidth=0.8)
            axis.axhline(threshold, linestyle="--", linewidth=0.8)
            axis.set_title(f"CONTROL {int(current)} nA")
        axes[1, 0].set_xlabel("log10 local uptake / spatial export")
        axes[1, 1].set_xlabel("log10 local uptake / spatial export")
        axes[1, 2].set_xlabel("log10 local uptake / spatial export")
        axes[0, 0].set_ylabel("log10 Kir / gap current")
        axes[1, 0].set_ylabel("log10 Kir / gap current")
        handles, labels = axes[0, 0].get_legend_handles_labels()
        if handles:
            fig.legend(handles, labels, loc="lower center", ncol=3)
            fig.subplots_adjust(bottom=0.16)
        path = out / "baseline_CONTROL_source_phenotype_planes.png"
        _save(fig, path)
        saved.append(str(path))

        counts = (
            frame.groupby(["current_na", "baseline_source_phenotype"]).size().unstack(fill_value=0)
        )
        fig, axis = plt.subplots(figsize=(10, 5))
        counts.plot(kind="bar", stacked=True, ax=axis)
        axis.set_ylabel("Number of robust CONTROL configurations")
        axis.set_xlabel("Current (nA)")
        axis.set_title("Baseline source-phenotype inventory")
        path = out / "baseline_source_phenotype_counts.png"
        _save(fig, path)
        saved.append(str(path))

    crossfit_path = paths["stage31_tables"] / "stage31_crossfit_predictions.csv.gz"
    if crossfit_path.exists() and crossfit_path.stat().st_size > 1:
        frame = pd.read_csv(crossfit_path, low_memory=False)
        summary = frame.groupby("current_na").agg(
            simulated=("configuration_id", "size"),
            accepted=("pooled_accepted", "sum"),
        )
        summary["accepted_fraction"] = summary["accepted"] / summary["simulated"]
        fig, axis = plt.subplots(figsize=(8, 4.5))
        axis.bar(summary.index.astype(str), summary["accepted_fraction"])
        axis.set_ylim(0, 1)
        axis.set_xlabel("Current (nA)")
        axis.set_ylabel("MFA-origin configurations accepted as CONTROL")
        axis.set_title("Cross-condition CONTROL recovery")
        path = out / "MFA_to_CONTROL_crossfit_acceptance.png"
        _save(fig, path)
        saved.append(str(path))

    shortlist_path = paths["stage31_tables"] / f"stage31_enrichment_structural_shortlist_{profile}.csv"
    if shortlist_path.exists() and shortlist_path.stat().st_size > 1:
        frame = pd.read_csv(shortlist_path, low_memory=False)
        fig, axis = plt.subplots(figsize=(8, 5))
        scatter = axis.scatter(
            frame["pooled_normalized_distance"],
            frame["baseline_spatial_readiness_score"],
            c=frame["baseline_VH_directional_fraction"],
            s=18,
            alpha=0.65,
        )
        axis.axvline(1.0, linestyle="--", linewidth=1.0)
        axis.set_xlabel("CONTROL normalized experimental distance")
        axis.set_ylabel("Baseline spatial-readiness score")
        axis.set_title("Mechanism-directed source enrichment")
        fig.colorbar(scatter, ax=axis, label="Baseline VH directional fraction")
        path = out / "enrichment_control_fit_vs_spatial_readiness.png"
        _save(fig, path)
        saved.append(str(path))

    enrichment_path = paths["stage31_tables"] / f"stage31_enrichment_predictions_{profile}.csv.gz"
    if enrichment_path.exists() and enrichment_path.stat().st_size > 1:
        enrichment = pd.read_csv(enrichment_path, low_memory=False)
        accepted = enrichment[
            enrichment.get("simulation_ok", False).fillna(False)
            & enrichment.get("physical_sanity_pass", False).fillna(False)
            & enrichment.get("pooled_accepted", False).fillna(False)
        ].copy()
        if not accepted.empty:
            counts = pd.crosstab(accepted["synthesis_family"], accepted["baseline_source_phenotype"])
            fig, axis = plt.subplots(figsize=(11, max(4.8, 0.45 * len(counts))))
            counts.plot(kind="barh", stacked=True, ax=axis)
            axis.set_xlabel("CONTROL-accepted synthesized configurations")
            axis.set_ylabel("Synthesis family")
            axis.set_title("Mechanism-directed source completion by synthesis hypothesis")
            path = out / "enrichment_source_phenotype_by_family.png"
            _save(fig, path)
            saved.append(str(path))

            rect = accepted[accepted["synthesis_family"].astype(str).str.contains("rectification", case=False, na=False)]
            if not rect.empty:
                fig, axis = plt.subplots(figsize=(8, 5))
                scatter = axis.scatter(
                    pd.to_numeric(rect["kir_rectification_shift_mV"], errors="coerce"),
                    pd.to_numeric(rect["kir_rectification_slope_mV"], errors="coerce"),
                    c=pd.to_numeric(rect["baseline_spatial_readiness_score"], errors="coerce"),
                    s=20,
                    alpha=0.65,
                )
                axis.set_xlabel("Kir rectification shift (mV)")
                axis.set_ylabel("Kir rectification slope scale (mV)")
                axis.set_title("Exploratory rectification synthesis among CONTROL-valid candidates")
                fig.colorbar(scatter, ax=axis, label="Baseline spatial-readiness score")
                path = out / "enrichment_rectification_vs_spatial_readiness.png"
                _save(fig, path)
                saved.append(str(path))

    coverage_path = paths["stage31_tables"] / "stage31_source_library_coverage.csv"
    if coverage_path.exists() and coverage_path.stat().st_size > 1:
        coverage = pd.read_csv(coverage_path)
        pivot = coverage.pivot(index="current_na", columns="baseline_expected_region", values="n_selected")
        fig, axis = plt.subplots(figsize=(8, 4.5))
        pivot.plot(kind="bar", ax=axis)
        axis.set_ylabel("Selected source configurations")
        axis.set_xlabel("Current (nA)")
        axis.set_title("Stage-3.1 DH-like and VH-like source library")
        path = out / "source_library_counts.png"
        _save(fig, path)
        saved.append(str(path))

    pd.DataFrame({"figure": saved}).to_csv(paths["stage31_tables"] / "stage31_figure_manifest.csv", index=False)
    return saved
