from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

from stage31.config import Stage31Config
from stage31.io import ensure_output_tree


def _save(fig, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.tight_layout()
    fig.savefig(path, dpi=220, bbox_inches="tight")
    plt.close(fig)


def plot_stage32(cfg: Stage31Config, profile: str = "full", phase: str = "final") -> list[str]:
    paths = ensure_output_tree(cfg)
    out = paths["stage32_figures"]
    saved: list[str] = []

    scores_path = paths["stage32_tables"] / f"stage32_best_shared_point_per_family_{profile}_{phase}.csv"
    if scores_path.exists() and scores_path.stat().st_size > 1:
        scores = pd.read_csv(scores_path)
        for target, group in scores.groupby("target_condition"):
            ordered = group.sort_values("balanced_expected_pass_fraction")
            fig, axis = plt.subplots(figsize=(10, max(4.5, 0.35 * len(ordered))))
            axis.barh(ordered["operator_family"], ordered["balanced_expected_pass_fraction"])
            axis.set_xlim(0, 1)
            axis.set_xlabel("Balanced expected-region pass fraction")
            axis.set_title(f"{target}: one shared operator applied to DH-like and VH-like sources")
            path = out / f"{str(target).lower()}_balanced_shared_operator_pass.png"
            _save(fig, path)
            saved.append(str(path))

            fig, axis = plt.subplots(figsize=(10, max(4.5, 0.35 * len(ordered))))
            axis.scatter(ordered["DH_expected_pass_fraction"], ordered["VH_expected_pass_fraction"], s=35)
            for _, row in ordered.iterrows():
                axis.annotate(str(row["operator_family"]), (row["DH_expected_pass_fraction"], row["VH_expected_pass_fraction"]), fontsize=7)
            axis.set_xlim(0, 1)
            axis.set_ylim(0, 1)
            axis.set_xlabel("DH-like sources accepted by DH envelope")
            axis.set_ylabel("VH-like sources accepted by VH envelope")
            axis.set_title(f"{target}: phenotype-stratified shared-operator performance")
            path = out / f"{str(target).lower()}_DH_vs_VH_shared_pass.png"
            _save(fig, path)
            saved.append(str(path))

    hypothesis_path = paths["stage32_tables"] / f"stage32_preferred_shared_operator_by_hypothesis_{profile}_{phase}.csv"
    if hypothesis_path.exists() and hypothesis_path.stat().st_size > 1:
        hypothesis = pd.read_csv(hypothesis_path)
        barium = hypothesis[hypothesis["target_condition"].astype(str).str.upper().eq("BARIUM")].copy()
        if not barium.empty:
            barium = barium.sort_values("balanced_expected_pass_fraction")
            labels = barium["operator_hypothesis_class"].astype(str)
            fig, axis = plt.subplots(figsize=(9, max(4.5, 0.65 * len(barium))))
            y = range(len(barium))
            axis.barh(y, barium["overall_expected_pass_fraction"], label="overall expected-region pass")
            axis.barh(y, barium["balanced_expected_pass_fraction"], label="balanced DH/VH pass")
            axis.set_yticks(list(y), labels)
            axis.set_xlim(0, 1)
            axis.set_xlabel("Pass fraction")
            axis.set_title("BARIUM hypothesis comparison: bidirectional rectification, gki reduction, and combined gki+rectification")
            axis.legend(loc="best")
            path = out / "barium_operator_hypothesis_comparison.png"
            _save(fig, path)
            saved.append(str(path))

    paired_path = paths["stage32_tables"] / "stage32_best_shared_operator_source_results.csv"
    if paired_path.exists() and paired_path.stat().st_size > 1:
        paired = pd.read_csv(paired_path, low_memory=False)
        table = pd.crosstab(
            [paired["target_condition"], paired["baseline_expected_region"]],
            paired["regional_specificity_class"],
        )
        fig, axis = plt.subplots(figsize=(11, 5))
        table.plot(kind="bar", stacked=True, ax=axis)
        axis.set_ylabel("Source configurations")
        axis.set_xlabel("Target condition / baseline phenotype")
        axis.set_title("Regional specificity of preferred shared operators")
        path = out / "preferred_operator_regional_specificity.png"
        _save(fig, path)
        saved.append(str(path))

    cv_path = paths["stage32_tables"] / "stage32_leave_one_current_out_summary.csv"
    if cv_path.exists() and cv_path.stat().st_size > 1:
        cv = pd.read_csv(cv_path)
        fig, axis = plt.subplots(figsize=(10, max(4.5, 0.35 * len(cv))))
        labels = cv["target_condition"].astype(str) + " / " + cv["operator_family"].astype(str)
        axis.barh(labels, cv["heldout_expected_pass_fraction"])
        axis.set_xlim(0, 1)
        axis.set_xlabel("Leave-one-current-out expected-region pass fraction")
        axis.set_title("Shared-operator current generalization")
        path = out / "leave_one_current_out_pass.png"
        _save(fig, path)
        saved.append(str(path))

    pd.DataFrame({"figure": saved}).to_csv(paths["stage32_tables"] / "stage32_figure_manifest.csv", index=False)
    return saved
