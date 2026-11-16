from __future__ import annotations

import hashlib
import numpy as np
import pandas as pd
from sklearn.neighbors import NearestNeighbors
from sklearn.preprocessing import RobustScaler

from .config import Stage33Config
from .io import atomic_to_csv, atomic_write_json, read_csv
from .runtime import effective_coordinates, simulate_metrics, score_metrics, registry_entry, set_stimulation
from .stimulation import stimulation_grid
from .structural import structural_one
from stage3.coordinates import coordinate_value, set_coordinate, gate_family
from .loaders import load_stage2_registry, load_robust_control


def build_source_graph(cfg: Stage33Config) -> tuple[pd.DataFrame, pd.DataFrame]:
    paths = cfg.ensure_dirs()
    frozen_all = read_csv(paths["tables"] / "stage33_frozen_source_manifest.csv")
    frozen = frozen_all.copy()
    if cfg.manifold_source_panel:
        if "analysis_panel" not in frozen.columns:
            raise RuntimeError("Frozen source manifest lacks analysis_panel; cannot preserve the confirmation holdout during manifold construction.")
        frozen = frozen.loc[frozen["analysis_panel"].astype(str).eq(str(cfg.manifold_source_panel))].copy()
    robust = load_robust_control(cfg)
    # Ambiguous challenge nodes are robust CONTROL sources not already frozen. The
    # held-out confirmation panel is deliberately excluded from this pre-discovery
    # source-space audit.
    ambiguous = robust.loc[~robust["configuration_id"].isin(set(frozen_all["source_configuration_id"]))].copy()
    if "base_mode" in ambiguous:
        ambiguous = ambiguous.loc[ambiguous["base_mode"].astype(str).str.contains("BALANCED|MIXED", case=False, na=False)]
    ambiguous = ambiguous.sort_values("objective").head(120) if "objective" in ambiguous else ambiguous.head(120)
    ambiguous["source_configuration_id"] = ambiguous["configuration_id"]
    ambiguous["expected_phenotype"] = "AMBIGUOUS"
    ambiguous["analysis_panel"] = "challenge"
    nodes = pd.concat([frozen, ambiguous], ignore_index=True, sort=False).drop_duplicates("source_configuration_id")
    nodes["gate_family_stage33"] = [gate_family(r) for _, r in nodes.iterrows()]
    eff = pd.DataFrame([effective_coordinates(r) for _, r in nodes.iterrows()], index=nodes.index)
    columns = [c for c in eff if eff[c].notna().all()]
    if not columns:
        raise RuntimeError("No complete effective-coordinate columns available for source-manifold graph.")
    z = RobustScaler().fit_transform(eff[columns])
    nn = NearestNeighbors(n_neighbors=min(cfg.manifold_neighbors + 1, len(nodes))).fit(z)
    distances, indices = nn.kneighbors(z)
    edges = []
    for i in range(len(nodes)):
        for distance, j in zip(distances[i, 1:], indices[i, 1:]):
            if i >= j:
                continue
            edges.append({
                "source_a": nodes.iloc[i]["source_configuration_id"],
                "source_b": nodes.iloc[j]["source_configuration_id"],
                "phenotype_a": nodes.iloc[i]["expected_phenotype"],
                "phenotype_b": nodes.iloc[j]["expected_phenotype"],
                "effective_distance": float(distance),
                "cross_phenotype": nodes.iloc[i]["expected_phenotype"] != nodes.iloc[j]["expected_phenotype"],
                "same_gate_family": nodes.iloc[i]["gate_family_stage33"] == nodes.iloc[j]["gate_family_stage33"],
            })
    edge_df = pd.DataFrame(edges)
    if len(edge_df):
        edge_df = edge_df.sort_values(["cross_phenotype", "effective_distance"], ascending=[False, True])
    atomic_to_csv(nodes, paths["tables"] / "stage33_source_manifold_nodes.csv")
    atomic_to_csv(edge_df, paths["tables"] / "stage33_source_manifold_edges.csv")
    return nodes, edge_df


def _nominal_stimulation_by_current(cfg: Stage33Config) -> dict[int, dict]:
    """Return one common, current-specific nominal stimulation vector.

    The manifold audit must vary intrinsic coordinates only.  It therefore uses
    the same nominal external forcing at a given current for every interpolation
    point instead of inheriting source-specific forcing from either endpoint.
    """
    grid = stimulation_grid(cfg)
    out: dict[int, dict] = {}
    for current, group in grid.groupby("target_current_na"):
        g = group.copy()
        k_scale = max(float(cfg.stimulation_kbath_half_width_mM), 1e-12)
        g["_nominal_cost"] = (
            ((pd.to_numeric(g["Kbath_middle_mM"], errors="coerce") - pd.to_numeric(g["nominal_Kbath_middle_mM"], errors="coerce")) / k_scale) ** 2
            + np.log(
                np.maximum(pd.to_numeric(g["epsilon_effective_stim"], errors="coerce"), 1e-15)
                / np.maximum(pd.to_numeric(g["nominal_epsilon_effective_stim"], errors="coerce"), 1e-15)
            ) ** 2
        )
        row = g.sort_values("_nominal_cost").iloc[0]
        out[int(current)] = {
            "Kbath_middle_mM": float(row["Kbath_middle_mM"]),
            "epsilon_effective_stim": float(row["epsilon_effective_stim"]),
            "stimulation_point_id": str(row["stimulation_point_id"]),
        }
    return out


def run_edge_interpolation_audit(cfg: Stage33Config, limit_edges: int | None = None) -> dict:
    paths = cfg.ensure_dirs()
    nodes, edges = build_source_graph(cfg)
    lookup = {str(r.source_configuration_id): r.to_dict() for _, r in nodes.iterrows()}
    if edges.empty:
        detail = pd.DataFrame()
        summary_df = pd.DataFrame()
        atomic_to_csv(detail, paths["tables"] / "stage33_source_manifold_interpolation_audit.csv")
        atomic_to_csv(summary_df, paths["tables"] / "stage33_source_manifold_edge_summary.csv")
        summary = {"stage": "source_manifold", "n_edges_audited": 0, "n_simulations": 0, "n_structural_tests": 0}
        atomic_write_json(summary, cfg.out / "stage33_source_manifold_summary.json")
        return summary

    edges = edges.loc[edges["cross_phenotype"] & edges["same_gate_family"]].head(limit_edges or cfg.manifold_max_edges_to_simulate)
    registry = load_stage2_registry(cfg)
    nominal = _nominal_stimulation_by_current(cfg)
    rows = []
    structural_tests = 0

    for _, edge in edges.iterrows():
        a = lookup[str(edge.source_a)]
        b = lookup[str(edge.source_b)]
        # Interpolate only the declared independent intrinsic effective coordinates.
        # Positive coordinates are interpolated geometrically; the gate midpoint is linear.
        coords = ["gki", "Pkgap", "alpha_s", "rho_alpha", "gate_midpoint_mM", "gate_midpoint_slope_per_mM"]
        for fraction in np.linspace(0.0, 1.0, cfg.manifold_interpolation_points):
            params = dict(a)
            for c in coords:
                av = float(coordinate_value(a, c))
                bv = float(coordinate_value(b, c))
                if c == "gate_midpoint_mM":
                    value = (1 - fraction) * av + fraction * bv
                else:
                    value = float(np.exp((1 - fraction) * np.log(max(av, 1e-15)) + fraction * np.log(max(bv, 1e-15))))
                params = set_coordinate(params, c, value)
            point_id = hashlib.sha256(f"{edge.source_a}|{edge.source_b}|{fraction:.6f}".encode()).hexdigest()[:20]
            for current in cfg.manifold_currents_na:
                stim = nominal[int(current)]
                stimulated = set_stimulation(params, stim["Kbath_middle_mM"], stim["epsilon_effective_stim"])
                stimulated["configuration_id"] = f"manifold:{point_id}:c{int(current)}"
                base = {
                    "edge_source_a": edge.source_a,
                    "edge_source_b": edge.source_b,
                    "interpolation_fraction": float(fraction),
                    "interpolation_point_id": point_id,
                    "target_current_na": int(current),
                    "manifold_stimulation_point_id": stim["stimulation_point_id"],
                    "Kbath_middle_mM": stim["Kbath_middle_mM"],
                    "epsilon_effective_stim": stim["epsilon_effective_stim"],
                }
                try:
                    _, metrics = simulate_metrics(stimulated, "CONTROL", int(current), cfg.simulation_dt_ms)
                    score = score_metrics(metrics, registry_entry(registry, "CONTROL", int(current), "POOLED"), cfg.feature_names)
                    record = {**base, **score, "simulation_ok": True, "error": ""}
                    should_structural = bool(cfg.manifold_require_structural) and (
                        bool(score["accepted"]) or not bool(cfg.manifold_structural_only_for_control_valid_points)
                    )
                    if should_structural:
                        structural_tests += 1
                        sr = structural_one(cfg, stimulated, int(current))
                        record.update({
                            "structural_tested": True,
                            "structural_robust_all_five": bool(sr.get("structural_robust_all_five", False)),
                            "structural_analysis_error": str(sr.get("structural_analysis_error", "") or ""),
                            "equilibrium_class": sr.get("equilibrium_class", sr.get("sustained_equilibrium_class", np.nan)),
                        })
                    else:
                        record.update({
                            "structural_tested": False,
                            "structural_robust_all_five": False,
                            "structural_analysis_error": "",
                            "equilibrium_class": np.nan,
                        })
                    rows.append(record)
                except Exception as exc:
                    rows.append({
                        **base,
                        "accepted": False,
                        "physical_sanity_pass": False,
                        "simulation_ok": False,
                        "structural_tested": False,
                        "structural_robust_all_five": False,
                        "structural_analysis_error": "",
                        "error": f"{type(exc).__name__}: {exc}",
                    })

    detail = pd.DataFrame(rows)
    atomic_to_csv(detail, paths["tables"] / "stage33_source_manifold_interpolation_audit.csv")
    summary_rows = []
    if len(detail):
        for (a, b), group in detail.groupby(["edge_source_a", "edge_source_b"]):
            tested = group.loc[group["structural_tested"].fillna(False)] if "structural_tested" in group else pd.DataFrame()
            accepted = group["accepted"].fillna(False)
            robust = group["structural_robust_all_five"].fillna(False) if "structural_robust_all_five" in group else pd.Series(False, index=group.index)
            # A strict audited corridor requires every simulated audit-current row to
            # pass CONTROL and, when structural auditing is enabled, every accepted row
            # to pass all five structural tests.
            control_all = bool(accepted.all())
            structural_all = bool(robust.loc[accepted].all()) if accepted.any() and cfg.manifold_require_structural else True
            summary_rows.append({
                "source_a": a,
                "source_b": b,
                "n_rows": int(len(group)),
                "n_interpolation_points": int(group["interpolation_point_id"].nunique()),
                "CONTROL_accept_fraction": float(accepted.mean()),
                "simulation_success_fraction": float(group["simulation_ok"].fillna(False).mean()),
                "structural_test_fraction": float(group["structural_tested"].fillna(False).mean()),
                "structural_robust_fraction_all_rows": float(robust.mean()),
                "structural_robust_fraction_among_control_accepted": float(robust.loc[accepted].mean()) if accepted.any() else np.nan,
                "CONTROL_all_audit_rows": control_all,
                "structural_all_control_accepted_rows": structural_all,
                "audited_corridor_pass": bool(control_all and structural_all),
                "n_structural_errors": int(group.get("structural_analysis_error", pd.Series("", index=group.index)).fillna("").astype(str).str.strip().ne("").sum()),
            })
    summary_df = pd.DataFrame(summary_rows)
    atomic_to_csv(summary_df, paths["tables"] / "stage33_source_manifold_edge_summary.csv")
    summary = {
        "stage": "source_manifold",
        "n_edges_audited": int(len(summary_df)),
        "n_simulations": int(len(detail)),
        "n_structural_tests": int(structural_tests),
        "n_audited_corridors": int(summary_df.get("audited_corridor_pass", pd.Series(False, index=summary_df.index)).fillna(False).sum()) if len(summary_df) else 0,
        "median_edge_accept_fraction": float(summary_df["CONTROL_accept_fraction"].median()) if len(summary_df) else np.nan,
        "median_structural_robust_fraction": float(summary_df["structural_robust_fraction_among_control_accepted"].median()) if len(summary_df) else np.nan,
    }
    atomic_write_json(summary, cfg.out / "stage33_source_manifold_summary.json")
    return summary
