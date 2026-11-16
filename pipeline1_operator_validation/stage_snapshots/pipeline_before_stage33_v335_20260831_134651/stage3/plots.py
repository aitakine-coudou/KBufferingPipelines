from __future__ import annotations

from pathlib import Path
import math

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

CATEGORY_ORDER = [
    "parameter_redundancy_or_practical_nonidentifiability",
    "observational_equivalence_hidden_Ko_prediction_divergence",
    "model_internal_functional_degeneracy_candidate_not_cell_level_validated",
    "different_observable_function",
]

SHORT_CATEGORY = {
    "parameter_redundancy_or_practical_nonidentifiability": "redundancy / non-ID",
    "observational_equivalence_hidden_Ko_prediction_divergence": "voltage-equiv., Ko-divergent",
    "model_internal_functional_degeneracy_candidate_not_cell_level_validated": "functional-degeneracy candidate",
    "different_observable_function": "different voltage function",
}


def _save(fig, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.tight_layout()
    fig.savefig(path, dpi=220, bbox_inches="tight")
    plt.close(fig)


def _sample(group: pd.DataFrame, n: int = 15000, seed: int = 20260816) -> pd.DataFrame:
    return group if len(group) <= n else group.sample(n=n, random_state=seed)


def plot_control_pairwise_atlas(tables: Path, figures: Path) -> list[Path]:
    pair_path = tables / "pairwise_degeneracy_augmented_stage3.csv"
    if not pair_path.exists():
        raise FileNotFoundError(pair_path)
    pairs = pd.read_csv(pair_path)
    control = pairs[pairs["experiment"].eq("CONTROL")].copy()
    memberships = pd.read_csv(tables / "control_configuration_category_membership.csv")
    prototypes = pd.read_csv(tables / "prototype_counts_vs_parameter_radius.csv")
    prototypes = prototypes[prototypes["experiment"].eq("CONTROL")]
    out = figures / "control_pairwise"
    paths = []

    # A. Current-specific decision planes.
    fig, axes = plt.subplots(2, 3, figsize=(16, 10), sharex=False, sharey=False)
    for ax, (current, group) in zip(axes.ravel(), control.groupby("current_na", sort=True)):
        g = _sample(group)
        for category in CATEGORY_ORDER:
            q = g[g["degeneracy_category"].eq(category)]
            if q.empty:
                continue
            size = 6 + 6 * np.clip(pd.to_numeric(q["dKo_model_internal"], errors="coerce").fillna(0), 0, 4)
            ax.scatter(q["dF_mahalanobis"], q["dM_robust"], s=size, alpha=0.22, label=SHORT_CATEGORY[category])
        threshold = pd.to_numeric(group["dF_threshold"], errors="coerce").median()
        if np.isfinite(threshold):
            ax.axvline(threshold, linestyle="--", linewidth=1)
        ax.axhline(2.0, linestyle=":", linewidth=1)
        ax.set_title(f"CONTROL {int(current)} nA")
        ax.set_xlabel("Voltage-feature distance $d_F$")
        ax.set_ylabel("Robust mechanism distance $d_M$")
    handles, labels = axes.ravel()[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=2, fontsize=8)
    fig.suptitle("CONTROL pairwise degeneracy decision planes by current", y=1.01)
    path = out / "decision_planes_by_current.png"; _save(fig, path); paths.append(path)

    # B. Category fractions.
    fraction = control.groupby(["current_na", "degeneracy_category"]).size().unstack(fill_value=0)
    fraction = fraction.reindex(columns=CATEGORY_ORDER, fill_value=0)
    fraction = fraction.div(fraction.sum(axis=1), axis=0)
    fig, ax = plt.subplots(figsize=(10, 5))
    bottom = np.zeros(len(fraction))
    for category in CATEGORY_ORDER:
        values = fraction[category].to_numpy(float)
        ax.bar(fraction.index.astype(str), values, bottom=bottom, label=SHORT_CATEGORY[category])
        bottom += values
    ax.set_xlabel("Iontronic-pump current (nA)")
    ax.set_ylabel("Fraction of all within-current pairs")
    ax.legend(fontsize=8, loc="upper left", bbox_to_anchor=(1.01, 1))
    ax.set_title("CONTROL pairwise categories across current")
    path = out / "pair_category_fraction_by_current.png"; _save(fig, path); paths.append(path)

    # C. Unique configuration memberships (overlapping).
    count = memberships.groupby(["current_na", "degeneracy_category"])["configuration_id"].nunique().unstack(fill_value=0)
    count = count.reindex(columns=CATEGORY_ORDER, fill_value=0)
    fig, ax = plt.subplots(figsize=(11, 5))
    x = np.arange(len(count)); width = 0.18
    for index, category in enumerate(CATEGORY_ORDER):
        ax.bar(x + (index - 1.5) * width, count[category], width=width, label=SHORT_CATEGORY[category])
    ax.set_xticks(x, [str(int(v)) for v in count.index])
    ax.set_xlabel("Iontronic-pump current (nA)")
    ax.set_ylabel("Unique configurations participating")
    ax.legend(fontsize=8, loc="upper left", bbox_to_anchor=(1.01, 1))
    ax.set_title("Overlapping CONTROL configuration membership by pairwise category")
    path = out / "unique_configuration_membership.png"; _save(fig, path); paths.append(path)

    # D/E. Parameter vs mechanism/Ko, by current.
    for y, filename, ylabel in [
        ("dM_robust", "parameter_vs_mechanism_distance.png", "Mechanism distance $d_M$"),
        ("dKo_model_internal", "parameter_vs_Ko_distance.png", "Hidden-$K_o$ distance $d_{K_o}$"),
    ]:
        fig, axes = plt.subplots(2, 3, figsize=(16, 10))
        for ax, (current, group) in zip(axes.ravel(), control.groupby("current_na", sort=True)):
            g = _sample(group)
            for category in CATEGORY_ORDER:
                q = g[g["degeneracy_category"].eq(category)]
                if not q.empty:
                    ax.scatter(q["dP_effective"], q[y], s=7, alpha=0.22, label=SHORT_CATEGORY[category])
            ax.set_title(f"{int(current)} nA")
            ax.set_xlabel("Effective-parameter distance $d_{P,eff}$")
            ax.set_ylabel(ylabel)
        handles, labels = axes.ravel()[0].get_legend_handles_labels()
        fig.legend(handles, labels, loc="lower center", ncol=2, fontsize=8)
        fig.suptitle(f"CONTROL {ylabel} versus effective-parameter distance", y=1.01)
        path = out / filename; _save(fig, path); paths.append(path)

    # F. Prototype count curves.
    fig, axes = plt.subplots(2, 3, figsize=(16, 10), sharex=True)
    for ax, (current, group) in zip(axes.ravel(), prototypes.groupby("current_na", sort=True)):
        for category in CATEGORY_ORDER:
            q = group[group["degeneracy_category"].eq(category)].sort_values("parameter_radius")
            if not q.empty:
                ax.plot(q["parameter_radius"], q["n_parameter_prototypes"], marker="o", label=SHORT_CATEGORY[category])
        ax.set_title(f"CONTROL {int(current)} nA")
        ax.set_xlabel(r"Effective-parameter radius $\delta$")
        ax.set_ylabel("Number of prototypes")
    handles, labels = axes.ravel()[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=2, fontsize=8)
    fig.suptitle("Effective number of parameter-distinct CONTROL implementations", y=1.01)
    path = out / "prototype_count_vs_radius.png"; _save(fig, path); paths.append(path)

    # G. Membership-combination bars (UpSet-like without an extra dependency).
    combination_rows = []
    for (current, cid), group in memberships.groupby(["current_na", "configuration_id"]):
        cats = tuple(sorted(set(group["degeneracy_category"]), key=CATEGORY_ORDER.index))
        combination_rows.append({"current_na": current, "configuration_id": cid, "membership_combination": " + ".join(SHORT_CATEGORY[c] for c in cats)})
    combinations = pd.DataFrame(combination_rows)
    top = combinations["membership_combination"].value_counts().head(15).sort_values()
    fig, ax = plt.subplots(figsize=(11, 7))
    ax.barh(top.index, top.values)
    ax.set_xlabel("Number of CONTROL configurations")
    ax.set_title("Most frequent overlapping pair-category memberships")
    path = out / "category_membership_upset_like.png"; _save(fig, path); paths.append(path)

    # H. Parameter-distance distributions.
    fig, ax = plt.subplots(figsize=(12, 6))
    data = [pd.to_numeric(control.loc[control["degeneracy_category"].eq(c), "dP_effective"], errors="coerce").dropna().to_numpy() for c in CATEGORY_ORDER]
    ax.boxplot(data, tick_labels=[SHORT_CATEGORY[c] for c in CATEGORY_ORDER], showfliers=False)
    ax.tick_params(axis="x", rotation=20)
    ax.set_ylabel("Effective-parameter distance")
    ax.set_title("CONTROL parameter-distance distributions by pairwise category")
    path = out / "category_parameter_distributions.png"; _save(fig, path); paths.append(path)

    # I. Hidden-Ko-distance distributions.
    fig, ax = plt.subplots(figsize=(12, 6))
    data = [pd.to_numeric(control.loc[control["degeneracy_category"].eq(c), "dKo_model_internal"], errors="coerce").dropna().to_numpy() for c in CATEGORY_ORDER]
    ax.boxplot(data, tick_labels=[SHORT_CATEGORY[c] for c in CATEGORY_ORDER], showfliers=False)
    ax.tick_params(axis="x", rotation=20)
    ax.set_ylabel("Hidden-$K_o$ distance")
    ax.set_title("CONTROL hidden-$K_o$ divergence by pairwise category")
    path = out / "category_Ko_profiles.png"; _save(fig, path); paths.append(path)

    return paths


def plot_stage3_source_selection(tables: Path, figures: Path) -> list[Path]:
    manifest = pd.read_csv(tables / "operator_source_manifest_hierarchical_300.csv")
    out = figures / "source_selection_stage3"
    paths = []

    fig, axes = plt.subplots(2, 3, figsize=(16, 10))
    for ax, (current, group) in zip(axes.ravel(), manifest.groupby("current_na", sort=True)):
        for neighbourhood, q in group.groupby("mechanism_neighbourhood"):
            ax.scatter(q["stim_current_log10_kir_over_gap"], q["stim_log10_Q_gap_electrical"], s=20, alpha=0.7, label=neighbourhood)
        ax.set_title(f"CONTROL {int(current)} nA")
        ax.set_xlabel("Kir/gap current log-ratio")
        ax.set_ylabel("log10 integrated gap current")
    handles, labels = axes.ravel()[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=2, fontsize=8)
    fig.suptitle("Hierarchical Stage 3 CONTROL source panel", y=1.01)
    path = out / "hierarchical_source_mechanism_space.png"; _save(fig, path); paths.append(path)

    fig, ax = plt.subplots(figsize=(11, 6))
    data = []
    labels = []
    for neighbourhood, group in manifest.groupby("mechanism_neighbourhood"):
        data.append(pd.to_numeric(group["parameter_distance_to_anchor"], errors="coerce").dropna().to_numpy())
        labels.append(neighbourhood)
    ax.boxplot(data, tick_labels=labels, showfliers=False)
    ax.tick_params(axis="x", rotation=25)
    ax.set_ylabel("Effective-parameter distance to anchor")
    ax.set_title("Within-neighbourhood implementation diversity")
    path = out / "parameter_distance_to_anchor.png"; _save(fig, path); paths.append(path)

    fig, ax = plt.subplots(figsize=(11, 6))
    data = []
    labels = []
    for neighbourhood, group in manifest.groupby("mechanism_neighbourhood"):
        data.append(pd.to_numeric(group["Ko_distance_to_anchor"], errors="coerce").dropna().to_numpy())
        labels.append(neighbourhood)
    ax.boxplot(data, tick_labels=labels, showfliers=False)
    ax.tick_params(axis="x", rotation=25)
    ax.set_ylabel("Hidden-$K_o$ distance to anchor")
    ax.set_title("Within-neighbourhood hidden-$K_o$ diversity")
    path = out / "Ko_distance_to_anchor.png"; _save(fig, path); paths.append(path)

    return paths


def _median_abs_sensitivity(frame: pd.DataFrame) -> pd.DataFrame:
    d = frame.copy()
    d["abs_derivative"] = pd.to_numeric(d["derivative"], errors="coerce").abs()
    return d.groupby(["output", "coordinate"])["abs_derivative"].median().unstack()


def _heatmap_table(table: pd.DataFrame, title: str, path: Path, log_scale: bool = True) -> None:
    if table.empty:
        return
    values = table.to_numpy(float)
    if log_scale:
        values = np.log10(np.maximum(values, 1e-12))
    fig, ax = plt.subplots(figsize=(max(9, 0.8 * table.shape[1]), max(6, 0.42 * table.shape[0])))
    image = ax.imshow(values, aspect="auto")
    ax.set_xticks(range(table.shape[1]), table.columns, rotation=45, ha="right")
    ax.set_yticks(range(table.shape[0]), table.index)
    ax.set_title(title)
    fig.colorbar(image, ax=ax, label="log10 median |sensitivity|" if log_scale else "Median |sensitivity|")
    _save(fig, path)


def plot_stage3_identifiability(tables: Path, figures: Path) -> list[Path]:
    out = figures / "identifiability_stage3"
    paths = []
    observable = pd.read_csv(tables / "observable_sensitivities_all_coordinates.csv")
    latent = pd.read_csv(tables / "mechanistic_sensitivities_all_coordinates.csv")

    raw = observable[observable["coordinate"].isin(["gki", "d", "pk", "gs", "gt", "zth", "zs"])]
    table = _median_abs_sensitivity(raw)
    path = out / "observable_sensitivity_intrinsic_raw7.png"; _heatmap_table(table, "Observable voltage sensitivity: intrinsic raw coordinates", path); paths.append(path)

    effective = observable[observable["coordinate"].isin(["gki", "Pkgap", "alpha_s", "rho_alpha", "gate_midpoint_mM", "gate_midpoint_slope_per_mM"])]
    table = _median_abs_sensitivity(effective)
    path = out / "observable_sensitivity_intrinsic_effective6.png"; _heatmap_table(table, "Observable voltage sensitivity: intrinsic effective coordinates", path); paths.append(path)

    latent_eff = latent[latent["coordinate"].isin(["gki", "Pkgap", "alpha_s", "rho_alpha", "gate_midpoint_mM", "gate_midpoint_slope_per_mM"])]
    table = _median_abs_sensitivity(latent_eff)
    path = out / "mechanistic_sensitivity_intrinsic_effective6.png"; _heatmap_table(table, "Latent-mechanistic sensitivity: intrinsic effective coordinates", path); paths.append(path)

    comparison = pd.read_csv(tables / "FIM_basis_comparison.csv")
    if not comparison.empty:
        fig, ax = plt.subplots(figsize=(10, 5))
        bases = list(comparison["basis"].dropna().unique())
        data = [pd.to_numeric(comparison.loc[comparison["basis"].eq(b), "rank_gt_1e-12"], errors="coerce").dropna().to_numpy() for b in bases]
        ax.boxplot(data, tick_labels=bases, showfliers=False)
        ax.tick_params(axis="x", rotation=20)
        ax.set_ylabel("Local FIM rank (>1e-12)")
        ax.set_title("Identifiable rank across parameter coordinate bases")
        path = out / "FIM_rank_basis_comparison.png"; _save(fig, path); paths.append(path)

        fig, ax = plt.subplots(figsize=(10, 5))
        data = [pd.to_numeric(comparison.loc[comparison["basis"].eq(b), "log10_eigenvalue_span_positive"], errors="coerce").dropna().to_numpy() for b in bases]
        ax.boxplot(data, tick_labels=bases, showfliers=False)
        ax.tick_params(axis="x", rotation=20)
        ax.set_ylabel("log10 positive-eigenvalue span")
        ax.set_title("FIM sloppiness across coordinate bases")
        path = out / "FIM_sloppiness_basis_comparison.png"; _save(fig, path); paths.append(path)

    selection = pd.read_csv(tables / "FIM_parameter_subset_selection.csv")
    if not selection.empty:
        counts = selection["coordinate"].value_counts().sort_values()
        fig, ax = plt.subplots(figsize=(10, 6))
        ax.barh(counts.index, counts.values)
        ax.set_xlabel("Number of scope-specific FIMs selecting coordinate")
        ax.set_title("Consensus subset-selection frequency")
        path = out / "FIM_consensus_subset_frequency.png"; _save(fig, path); paths.append(path)

    gram = pd.read_csv(tables / "mechanistic_Gram_eigenspectra.csv")
    if not gram.empty:
        fig, ax = plt.subplots(figsize=(10, 6))
        for basis, group in gram.groupby("basis"):
            median = group.groupby("mode")["log10_eigenvalue"].median()
            ax.plot(median.index, median.values, marker="o", label=basis)
        ax.set_xlabel("Mode")
        ax.set_ylabel("Median log10 mechanistic-Gram eigenvalue")
        ax.set_title("Latent-output sensitivity information spectra")
        ax.legend()
        path = out / "mechanistic_Gram_eigenspectra.png"; _save(fig, path); paths.append(path)

    return paths


def plot_stage3_operator_results(tables: Path, figures: Path, profile: str = "full") -> list[Path]:
    out = figures / f"operators_stage3_{profile}"
    paths = []
    shared_path = tables / f"extended_operator_global_shared_best_{profile}_final.csv"
    if not shared_path.exists():
        return paths
    shared = pd.read_csv(shared_path)

    for target in sorted(shared["target_condition"].dropna().unique()):
        q = shared[shared["target_condition"].eq(target)]
        pivot = q.pivot_table(index="operator_family", columns="region", values="pass_fraction", aggfunc="first")
        fig, ax = plt.subplots(figsize=(11, max(5, 0.45 * len(pivot))))
        x = np.arange(len(pivot)); width = 0.25
        for i, region in enumerate([c for c in ("DH", "VH", "joint") if c in pivot]):
            ax.bar(x + (i - 1) * width, pivot[region], width=width, label=region)
        ax.set_xticks(x, pivot.index, rotation=35, ha="right")
        ax.set_ylabel("Shared-operator pass fraction")
        ax.set_title(f"{target}: globally shared Stage 3 operators")
        ax.legend()
        path = out / f"{target}_global_shared_pass_fraction.png"; _save(fig, path); paths.append(path)

    model_path = tables / "generalized_operator_model_comparison.csv"
    if model_path.exists():
        model = pd.read_csv(model_path)
        model = model[model["model_level"].str.startswith("Level", na=False)]
        if not model.empty:
            summary = model.groupby("model_level")["pass_fraction"].median().sort_values()
            fig, ax = plt.subplots(figsize=(11, 6))
            ax.barh(summary.index, summary.values)
            ax.set_xlabel("Median pass fraction across target/family/region strata")
            ax.set_title("Generalized-operator evidence hierarchy")
            path = out / "generalized_operator_model_comparison.png"; _save(fig, path); paths.append(path)

    cv_path = tables / "generalized_operator_cross_validation.csv"
    if cv_path.exists():
        cv = pd.read_csv(cv_path)
        if not cv.empty:
            summary = cv.groupby(["heldout_unit_type", "region"])["heldout_accepted"].mean().unstack(fill_value=0)
            fig, ax = plt.subplots(figsize=(10, 5))
            x = np.arange(len(summary)); width = 0.25
            for i, region in enumerate(summary.columns):
                ax.bar(x + (i - 1) * width, summary[region], width=width, label=region)
            ax.set_xticks(x, summary.index, rotation=20)
            ax.set_ylabel("Held-out pass fraction")
            ax.set_title("State-dependent generalized-operator cross-validation")
            ax.legend()
            path = out / "state_dependent_cross_validation.png"; _save(fig, path); paths.append(path)

    preferred_path = tables / "generalized_operator_preferred_families.csv"
    if preferred_path.exists():
        preferred = pd.read_csv(preferred_path)
        if not preferred.empty:
            labels = preferred["target_condition"].astype(str) + " / " + preferred["region"].astype(str) + " / " + preferred["operator_family"].astype(str)
            fig, ax = plt.subplots(figsize=(12, 6))
            ax.barh(labels, preferred["pass_fraction"])
            ax.set_xlabel("Leave-one-neighbourhood-out pass fraction")
            ax.set_title("Preferred generalized operator families")
            path = out / "preferred_operator_families.png"; _save(fig, path); paths.append(path)

    return paths
