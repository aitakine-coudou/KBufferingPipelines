from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from .config import Stage33Config
from .io import atomic_to_csv, atomic_write_json, read_csv


def _save(fig, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.tight_layout()
    fig.savefig(path, dpi=180, bbox_inches="tight")
    plt.close(fig)


def _numeric(frame: pd.DataFrame, column: str) -> np.ndarray:
    return pd.to_numeric(frame[column], errors="coerce").to_numpy(dtype=float)


def plot_differential_sensitivity(cfg: Stage33Config) -> dict:
    paths = cfg.ensure_dirs()
    tables = paths["tables"]
    out = paths["figures"] / "differential_sensitivity_v336"
    out.mkdir(parents=True, exist_ok=True)
    manifest: list[dict[str, str]] = []

    def add(path: Path, source: str, title: str) -> None:
        manifest.append({"figure": str(path), "source": source, "title": title})

    radius_path = tables / "stage33_ds_acceptance_radius_registry.csv"
    if radius_path.exists():
        radius = read_csv(radius_path)
        fig, ax = plt.subplots(figsize=(10, 6))
        for (condition, scope), group in radius.loc[radius.condition.ne("CONTROL")].groupby(["condition", "scope"]):
            group = group.sort_values("current_na")
            ax.plot(group.current_na, group.acceptance_threshold_cv, marker="o", label=f"{condition}-{scope} LOO-CV diagnostic")
        primary = float(radius.acceptance_threshold_primary.dropna().iloc[0])
        ax.axhline(primary, label=f"fixed primary chi-square radius = {primary:.3f}")
        ax.set_xlabel("K-pump current (nA)")
        ax.set_ylabel("Mahalanobis radius")
        ax.set_title("Strict primary boundary and empirical predictive-compatibility radii")
        ax.legend()
        path = out / "01_acceptance_radius_primary_vs_cv.png"
        _save(fig, path)
        add(path, radius_path.name, "Primary and predictive acceptance radii")

    comparison_path = tables / "stage33_ds_hypothesis_comparison.csv"
    if comparison_path.exists():
        comparison = read_csv(comparison_path)
        for target, group in comparison.groupby("target_condition"):
            fig, ax = plt.subplots(figsize=(10, 5.5))
            labels = group.hypothesis.astype(str).str.replace("_", " ").tolist()
            values = _numeric(group, "balanced_profile_margin_mean")
            ax.bar(np.arange(len(values)), values)
            ax.axhline(0.0)
            ax.set_xticks(np.arange(len(values)), labels, rotation=28, ha="right")
            ax.set_ylabel("Limiting-phenotype mean whole-profile margin")
            ax.set_title(f"{target}: sampled H0-H3 whole-profile comparison")
            path = out / f"02_{str(target).lower()}_H0_H3_profile_margin.png"
            _save(fig, path)
            add(path, comparison_path.name, f"{target} H0-H3 comparison")

    h1_path = tables / "stage33_ds_H1_sampled_shared_direction_by_family.csv"
    h1_ordered_path = tables / "stage33_ds_H1_ordered_sampled_direction_by_family.csv"
    for source_path, suffix, title_suffix in [
        (h1_path, "H1", "unconstrained magnitude"),
        (h1_ordered_path, "H1_ordered", "ordered VH magnitude ≤ DH"),
    ]:
        if source_path.exists():
            frame = read_csv(source_path)
            for target, group in frame.groupby("target_condition"):
                group = group.sort_values("balanced_equal_profile_margin_mean", ascending=False)
                fig, ax = plt.subplots(figsize=(10, 5.5))
                x = np.arange(len(group))
                ax.scatter(x, _numeric(group, "VH_over_DH_magnitude"))
                ax.axhline(1.0)
                ax.set_xticks(x, group.operator_family.astype(str), rotation=30, ha="right")
                ax.set_ylabel("VH/DH normalized operator magnitude")
                ax.set_title(f"{target}: sampled shared-direction {title_suffix}")
                path = out / f"03_{str(target).lower()}_{suffix}_magnitude_ratio.png"
                _save(fig, path)
                add(path, source_path.name, f"{target} {suffix} magnitude ratio")

    phenotype_path = tables / "stage33_ds_H3_phenotype_specific_best.csv"
    if phenotype_path.exists():
        phenotype = read_csv(phenotype_path)
        for target, group in phenotype.groupby("target_condition"):
            fig, ax = plt.subplots(figsize=(8, 5))
            labels = [f"{r.expected_phenotype}: {r.operator_family}" for _, r in group.iterrows()]
            values = _numeric(group, "equal_profile_margin_mean")
            ax.bar(np.arange(len(values)), values)
            ax.axhline(0.0)
            ax.set_xticks(np.arange(len(values)), labels, rotation=20, ha="right")
            ax.set_ylabel("Mean whole-profile expected-vs-other log-likelihood margin")
            ax.set_title(f"{target}: phenotype-specific best sampled operator")
            path = out / f"04_{str(target).lower()}_phenotype_specific_best.png"
            _save(fig, path)
            add(path, phenotype_path.name, f"{target} phenotype-specific best sampled operator")

    windows_path = tables / "stage33_ds_candidate_current_windows.csv"
    ordered_pref = tables / "stage33_ds_H1_ordered_preferred_sampled_direction.csv"
    if windows_path.exists() and ordered_pref.exists():
        windows = read_csv(windows_path)
        preferred = read_csv(ordered_pref)
        for _, selected in preferred.iterrows():
            target = selected.target_condition
            family = selected.operator_family
            for phenotype, pid in [("DH", selected.DH_operator_point_id), ("VH", selected.VH_operator_point_id)]:
                group = windows.loc[
                    windows.target_condition.eq(target)
                    & windows.operator_family.eq(family)
                    & windows.operator_point_id.astype(str).eq(str(pid))
                    & windows.expected_phenotype.eq(phenotype)
                ].sort_values("target_current_na")
                if group.empty:
                    continue
                fig, ax = plt.subplots(figsize=(8, 5))
                ax.plot(group.target_current_na, group.strict_expected_pass_fraction, marker="o", label="strict chi-square")
                ax.plot(group.target_current_na, group.predictive_expected_pass_fraction, marker="o", label="LOO-CV predictive")
                ax.set_ylim(-0.03, 1.03)
                ax.set_xlabel("K-pump current (nA)")
                ax.set_ylabel("Expected-region source fraction")
                ax.set_title(f"{target} {phenotype}: ordered H1 sampled current window ({family})")
                ax.legend()
                path = out / f"05_{str(target).lower()}_{phenotype.lower()}_ordered_H1_current_window.png"
                _save(fig, path)
                add(path, windows_path.name, f"{target} {phenotype} ordered H1 current window")

    exact_current = tables / "stage33_ds_exact_old_MFA_current_phenotype.csv"
    if exact_current.exists():
        frame = read_csv(exact_current)
        fig, ax = plt.subplots(figsize=(9, 5.5))
        for (phenotype, layer), column in {
            ("DH", "strict"): "strict_expected_pass_fraction",
            ("DH", "predictive"): "predictive_expected_pass_fraction",
            ("VH", "strict"): "strict_expected_pass_fraction",
            ("VH", "predictive"): "predictive_expected_pass_fraction",
        }.items():
            group = frame.loc[frame.expected_phenotype.eq(phenotype)].sort_values("target_current_na")
            if group.empty:
                continue
            linestyle = "-" if layer == "strict" else "--"
            ax.plot(group.target_current_na, group[column], marker="o", linestyle=linestyle, label=f"{phenotype} {layer}")
        ax.set_ylim(-0.03, 1.03)
        ax.set_xlabel("K-pump current (nA)")
        ax.set_ylabel("Expected-region source fraction")
        ax.set_title("Exact saved Stage-3.2 MFA point on all realized-Core sources")
        ax.legend()
        path = out / "06_exact_old_MFA_current_windows.png"
        _save(fig, path)
        add(path, exact_current.name, "Exact old MFA current windows")

    ray_path = tables / "stage33_ds_MFA_sensitivity_ray_phenotype_scores.csv"
    if ray_path.exists():
        ray = read_csv(ray_path)
        for metric, ylabel, suffix in [
            ("equal_profile_margin_mean", "Mean whole-profile likelihood margin", "profile_margin"),
            ("predictive_ge4_source_fraction", "Fraction predictive-compatible at ≥4 currents", "predictive_ge4"),
            ("strict_ge4_source_fraction", "Fraction strict-compatible at ≥4 currents", "strict_ge4"),
        ]:
            fig, ax = plt.subplots(figsize=(8, 5))
            for phenotype, group in ray.groupby("expected_phenotype"):
                group = group.sort_values("sensitivity_lambda")
                ax.plot(group.sensitivity_lambda, group[metric], marker="o", label=phenotype)
            if "margin" in metric:
                ax.axhline(0.0)
            else:
                ax.set_ylim(-0.03, 1.03)
            ax.set_xlabel("MFA magnitude λ (0 = identity, 1 = exact Stage-3.2 endpoint)")
            ax.set_ylabel(ylabel)
            ax.set_title("MFA fixed-direction differential-sensitivity ray")
            ax.legend()
            path = out / f"07_mfa_sensitivity_ray_{suffix}.png"
            _save(fig, path)
            add(path, ray_path.name, f"MFA sensitivity ray {suffix}")

    ray_summary = tables / "stage33_ds_MFA_sensitivity_ray_H0_H1_summary.csv"
    if ray_summary.exists():
        frame = read_csv(ray_summary)
        fig, ax = plt.subplots(figsize=(8, 5))
        x = np.arange(len(frame))
        ax.scatter(x, _numeric(frame, "lambda_DH"), marker="o", label="DH")
        ax.scatter(x, _numeric(frame, "lambda_VH"), marker="s", label="VH")
        ax.set_xticks(x, frame.hypothesis.astype(str).str.replace("_", " "), rotation=25, ha="right")
        ax.set_ylim(-0.03, 1.03)
        ax.set_ylabel("Selected phenotype-level magnitude λ")
        ax.set_title("MFA H0 versus H1 magnitude selection")
        ax.legend()
        path = out / "08_mfa_H0_H1_selected_magnitudes.png"
        _save(fig, path)
        add(path, ray_summary.name, "MFA H0/H1 magnitudes")

    for cv_name, filename, metric, ylabel, suffix in [
        ("LOSO", "stage33_ds_MFA_sensitivity_ray_LOSO_summary.csv", "expected_closer_fraction", "Held-out source expected-region fraction", "loso"),
        ("LOCO", "stage33_ds_MFA_sensitivity_ray_LOCO_summary.csv", "mean_expected_closer_fraction", "Held-out current expected-region fraction", "loco"),
    ]:
        path_in = tables / filename
        if path_in.exists():
            frame = read_csv(path_in)
            labels = [f"{r.cv_hypothesis}\n{r.expected_phenotype}" for _, r in frame.iterrows()]
            values = _numeric(frame, metric)
            fig, ax = plt.subplots(figsize=(10, 5.5))
            ax.bar(np.arange(len(values)), values)
            ax.set_ylim(-0.03, 1.03)
            ax.set_xticks(np.arange(len(values)), labels, rotation=25, ha="right")
            ax.set_ylabel(ylabel)
            ax.set_title(f"MFA sensitivity ray nested {cv_name}")
            path = out / f"09_mfa_ray_{suffix}.png"
            _save(fig, path)
            add(path, path_in.name, f"MFA ray {cv_name}")

    bootstrap_ray = tables / "stage33_ds_MFA_sensitivity_ray_bootstrap_phenotype_scores.csv"
    if bootstrap_ray.exists():
        frame = read_csv(bootstrap_ray)
        view = frame.loc[(frame.classifier.eq("LDA")) & (frame.profile_weighting.eq("equal_current"))].copy()
        if len(view):
            fig, ax = plt.subplots(figsize=(9, 5.5))
            for phenotype, group in view.groupby("expected_phenotype"):
                group = group.sort_values("operator_point_id")
                # Merge lambda from deterministic ray table when available.
                design = read_csv(tables / "stage33_ds_MFA_sensitivity_ray_points.csv")
                group = group.merge(design[["operator_point_id", "sensitivity_lambda"]], on="operator_point_id", how="left")
                group = group.sort_values("sensitivity_lambda")
                ax.plot(group.sensitivity_lambda, group.mean_expected_region_probability, marker="o", label=phenotype)
            ax.axhline(0.5)
            ax.set_ylim(-0.03, 1.03)
            ax.set_xlabel("MFA magnitude λ")
            ax.set_ylabel("Mean bootstrap probability of expected region")
            ax.set_title("MFA ray: synchronized whole-cell profile bootstrap")
            ax.legend()
            path = out / "10_mfa_ray_bootstrap_expected_region_probability.png"
            _save(fig, path)
            add(path, bootstrap_ray.name, "MFA ray profile-bootstrap probability")

    barium_path = tables / "stage33_ds_BARIUM_zero_sweep_phenotype_scores.csv"
    if barium_path.exists():
        barium = read_csv(barium_path)
        for (family, role), group in barium.groupby(["operator_family", "base_role"]):
            fig, ax = plt.subplots(figsize=(8, 5))
            for phenotype, pg in group.groupby("expected_phenotype"):
                pg = pg.sort_values("gki_sweep_value")
                x = _numeric(pg, "gki_sweep_value")
                xplot = np.where(x == 0, 1e-7, x)
                ax.plot(xplot, pg.equal_profile_margin_mean, marker="o", label=phenotype)
            ax.set_xscale("log")
            ax.axhline(0.0)
            ax.set_xlabel("Effective Kir factor (zero displayed at 10⁻⁷)")
            ax.set_ylabel("Mean whole-profile likelihood margin")
            ax.set_title(f"BARIUM exact-zero audit: {family}, {role}")
            ax.legend()
            safe = str(family).replace("/", "_")
            path = out / f"11_barium_zero_sweep_{safe}_{role}.png"
            _save(fig, path)
            add(path, barium_path.name, f"BARIUM zero sweep {family} {role}")

    manifest_df = pd.DataFrame(manifest)
    atomic_to_csv(manifest_df, out / "figure_manifest.csv")
    summary = {
        "stage": "differential_sensitivity_figures",
        "status": "PASS",
        "n_figures": int(len(manifest_df)),
        "root": str(out),
    }
    atomic_write_json(summary, out / "figure_summary.json")
    return summary
