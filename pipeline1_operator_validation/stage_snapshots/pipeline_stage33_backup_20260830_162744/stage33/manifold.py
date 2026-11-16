from __future__ import annotations

import hashlib
import numpy as np
import pandas as pd
from sklearn.neighbors import NearestNeighbors
from sklearn.preprocessing import RobustScaler

from .config import Stage33Config
from .io import atomic_to_csv, atomic_write_json, read_csv
from .runtime import effective_coordinates, simulate_metrics, score_metrics, registry_entry
from stage3.coordinates import coordinate_value, set_coordinate, gate_family
from .loaders import load_stage2_registry, load_robust_control


def build_source_graph(cfg: Stage33Config) -> tuple[pd.DataFrame, pd.DataFrame]:
    paths = cfg.ensure_dirs()
    frozen = read_csv(paths["tables"] / "stage33_frozen_source_manifest.csv")
    robust = load_robust_control(cfg)
    # Ambiguous challenge nodes are robust CONTROL sources not already frozen.
    ambiguous = robust.loc[~robust["configuration_id"].isin(set(frozen["source_configuration_id"]))].copy()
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
    edge_df = pd.DataFrame(edges).sort_values(["cross_phenotype", "effective_distance"], ascending=[False, True])
    atomic_to_csv(nodes, paths["tables"] / "stage33_source_manifold_nodes.csv")
    atomic_to_csv(edge_df, paths["tables"] / "stage33_source_manifold_edges.csv")
    return nodes, edge_df


def run_edge_interpolation_audit(cfg: Stage33Config, limit_edges: int | None = None) -> dict:
    paths = cfg.ensure_dirs()
    nodes, edges = build_source_graph(cfg)
    lookup = {str(r.source_configuration_id): r.to_dict() for _, r in nodes.iterrows()}
    edges = edges.loc[edges["cross_phenotype"] & edges["same_gate_family"]].head(limit_edges or cfg.manifold_max_edges_to_simulate)
    registry = load_stage2_registry(cfg)
    rows = []
    for _, edge in edges.iterrows():
        a = lookup[str(edge.source_a)]; b = lookup[str(edge.source_b)]
        # Interpolate only the declared independent intrinsic effective coordinates.
        # Positive coordinates are interpolated geometrically; the gate midpoint is linear.
        coords = ["gki", "Pkgap", "alpha_s", "rho_alpha", "gate_midpoint_mM", "gate_midpoint_slope_per_mM"]
        for fraction in np.linspace(0.0, 1.0, cfg.manifold_interpolation_points):
            params = dict(a)
            for c in coords:
                av = float(coordinate_value(a, c)); bv = float(coordinate_value(b, c))
                if c == "gate_midpoint_mM":
                    value = (1 - fraction) * av + fraction * bv
                else:
                    value = float(np.exp((1 - fraction) * np.log(max(av, 1e-15)) + fraction * np.log(max(bv, 1e-15))))
                params = set_coordinate(params, c, value)
            point_id = hashlib.sha256(f"{edge.source_a}|{edge.source_b}|{fraction:.4f}".encode()).hexdigest()[:20]
            for current in cfg.manifold_currents_na:
                base = {"edge_source_a": edge.source_a, "edge_source_b": edge.source_b, "interpolation_fraction": fraction, "interpolation_point_id": point_id, "target_current_na": int(current)}
                try:
                    _, metrics = simulate_metrics(params, "CONTROL", int(current), cfg.simulation_dt_ms)
                    score = score_metrics(metrics, registry_entry(registry, "CONTROL", int(current), "POOLED"), cfg.feature_names)
                    rows.append({**base, **score, "simulation_ok": True, "error": ""})
                except Exception as exc:
                    rows.append({**base, "accepted": False, "simulation_ok": False, "error": f"{type(exc).__name__}: {exc}"})
    detail = pd.DataFrame(rows)
    atomic_to_csv(detail, paths["tables"] / "stage33_source_manifold_interpolation_audit.csv")
    summary_rows = []
    for (a, b), group in detail.groupby(["edge_source_a", "edge_source_b"]):
        summary_rows.append({"source_a": a, "source_b": b, "n_points": len(group), "CONTROL_accept_fraction": float(group.accepted.mean()), "simulation_success_fraction": float(group.simulation_ok.mean())})
    summary_df = pd.DataFrame(summary_rows)
    atomic_to_csv(summary_df, paths["tables"] / "stage33_source_manifold_edge_summary.csv")
    summary = {"stage": "source_manifold", "n_edges_audited": int(len(summary_df)), "n_simulations": int(len(detail)), "median_edge_accept_fraction": float(summary_df.CONTROL_accept_fraction.median()) if len(summary_df) else np.nan}
    atomic_write_json(summary, cfg.out / "stage33_source_manifold_summary.json")
    return summary
