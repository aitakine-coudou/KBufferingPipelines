from __future__ import annotations

"""Stage 3.3.7 v337.2 sidecar utilities.

This file intentionally lives OUTSIDE the stage337/ package.  The frozen
Stage-3.3.7 contract hashes stage337/ itself; keeping this as a sidecar means
we can add visual-QC/replay tooling and repair a secondary sensitivity export
without changing the implementation digest of the completed primary run.

Nothing here changes primary acceptance, operator ranking, source eligibility,
or any upstream result.  New ODE calls are allowed only in the explicit trace
QC function and are compared back to saved features.
"""

from pathlib import Path
import hashlib
import json
import warnings

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import statsmodels.api as sm
import statsmodels.formula.api as smf
from patsy import build_design_matrices, dmatrix

from stage337.common import (
    CURRENTS, FEATURES, SIGNATURES, DEFAULTS, ContractError,
    atomic_json, bools, csv, feature, read, require, resolve_columns,
    condition, region, verify_contract,
)
from stage337.inputs import source_panel, baseline
from stage337.replay import installed_runtime, simulate_one, locked_candidate, operator_maps

SIDECAR_VERSION = "3.3.7-v337.2-trace-qc-and-secondary-sensitivity-repair"


def safe_name(text: str) -> str:
    return "".join(ch if ch.isalnum() or ch in "-_." else "_" for ch in str(text))[:180]


def _trace_table(sim, metrics, sid, r, q, current, point):
    details = sim.get("details", {})
    require("t_s" in details and "V" in details, "Unexpected stage33 runtime trajectory schema")
    baseline_v = metrics.get("V_baseline_mV", metrics.get("baseline_mV", np.nan))
    onset = metrics.get("onset_s", np.nan)
    require(np.isfinite(baseline_v) and np.isfinite(onset),
            "Trace replay requires finite baseline voltage and stimulation onset")
    t = np.asarray(details["t_s"], dtype=float)
    v = np.asarray(details["V"], dtype=float)
    require(t.shape == v.shape and t.ndim == 1, "Unexpected trajectory array shape")
    return pd.DataFrame({
        "sid": str(sid), "r": str(r), "q": str(q), "current": int(current),
        "point": str(point), "t_s": t, "V_mV": v,
        "relative_t_s": t - float(onset),
        "depolarization_mV": v - float(baseline_v),
    })


def _experimental_trace_table(cfg: dict, root: Path) -> pd.DataFrame:
    """Prepare experimental traces if they are available in the frozen sidecar config."""
    path = cfg.get("experimental_traces")
    if not path or not Path(path).is_file():
        return pd.DataFrame()
    raw = read(Path(path))
    if raw.empty:
        return raw
    raw = raw.copy()
    raw["q"] = raw[resolve_columns(raw, ["condition"], "trace condition")].map(condition)
    raw["r"] = raw[resolve_columns(raw, ["region"], "trace region")].map(region)
    raw["cell"] = raw[resolve_columns(raw, ["cell_id", "file_id", "file"], "trace cell")].astype(str)
    raw["current"] = pd.to_numeric(raw[resolve_columns(raw, ["current_na"], "trace current")], errors="raise").astype(int)
    tcol = resolve_columns(raw, ["t_s", "time_s", "time"], "trace time")
    vcol = resolve_columns(raw, ["Vm_mV", "V_mV", "voltage_mV"], "experimental voltage")
    meta = read(root / "experimental_cells.csv.gz")[["q", "r", "cell", "current", "baseline_mV", "stim_onset_s"]]
    raw = raw.merge(meta, on=["q", "r", "cell", "current"], how="left", validate="many_to_one")
    require(raw[["baseline_mV", "stim_onset_s"]].notna().all().all(),
            "Cannot align experimental traces to recorded baseline/onset")
    raw["relative_t_s"] = pd.to_numeric(raw[tcol], errors="raise") - raw.stim_onset_s
    raw["depolarization_mV"] = pd.to_numeric(raw[vcol], errors="coerce") - raw.baseline_mV
    return raw[["q", "r", "cell", "current", "relative_t_s", "depolarization_mV"]]


def _plot_source_trace_qc(model: pd.DataFrame, experimental: pd.DataFrame, sid: str,
                          perturbation: str, outdir: Path) -> list[dict]:
    """Create two complementary human-QC views for one model source.

    1) 2x3 current panels: model CONTROL and transformed model on the same panel.
    2) Two-axis six-current overlay: all CONTROL currents together and all transformed
       currents together.  The second is the compact visual profile the user requested.
    """
    records = []
    source = model.loc[model.sid.astype(str).eq(str(sid))].copy()
    require(not source.empty, f"No replay rows for source {sid}")
    r = str(source.r.iloc[0])
    control = source.loc[source.q.eq("CONTROL")]
    drug = source.loc[source.q.eq(perturbation)]
    require(set(control.current.unique()) == set(CURRENTS), f"CONTROL replay incomplete for {sid}")
    require(set(drug.current.unique()) == set(CURRENTS), f"{perturbation} replay incomplete for {sid}")

    # Figure A: each current separately, source transformation directly visible.
    fig, axes = plt.subplots(2, 3, figsize=(13, 8), sharex=False, sharey=False)
    for cur, ax in zip(CURRENTS, axes.flat):
        if len(experimental):
            # Faint expected-region experimental treatment cells.  These are independent
            # observations; no before/after pairing is implied.
            exp = experimental.loc[
                experimental.q.eq(perturbation) & experimental.r.eq(r) & experimental.current.eq(cur)
            ]
            for _, cell in exp.groupby("cell"):
                ax.plot(cell.relative_t_s, cell.depolarization_mV, alpha=.16, linewidth=.7)
        c = control.loc[control.current.eq(cur)]
        d = drug.loc[drug.current.eq(cur)]
        ax.plot(c.relative_t_s, c.depolarization_mV, linestyle="--", linewidth=1.4, label="Model CONTROL")
        ax.plot(d.relative_t_s, d.depolarization_mV, linewidth=1.9, label=f"Model {perturbation}")
        ax.axvline(0.0, linewidth=.7, alpha=.5)
        ax.set_title(f"{cur} nA")
        ax.set_xlabel("Time relative to stimulation onset (s)")
        ax.set_ylabel("Baseline-relative Vm (mV)")
    axes.flat[0].legend(fontsize=8)
    fig.suptitle(
        f"{perturbation}-{r} | {sid}\nCONTROL → transformed model; faint lines are independent experimental {perturbation}-{r} cells"
    )
    path = outdir / f"{safe_name(sid)}__paired_current_panels.png"
    outdir.mkdir(parents=True, exist_ok=True)
    fig.tight_layout(); fig.savefig(path, dpi=170, bbox_inches="tight"); plt.close(fig)
    records.append({"sid": sid, "figure_type": "paired_current_panels", "path": str(path)})

    # Figure B: all six currents overlaid.  Current identity is encoded by the default
    # matplotlib cycle and retained between CONTROL and treatment panels.
    fig, axes = plt.subplots(1, 2, figsize=(14, 5), sharex=True, sharey=True)
    default_colors = plt.rcParams["axes.prop_cycle"].by_key().get("color", [])
    for j, cur in enumerate(CURRENTS):
        color = default_colors[j % len(default_colors)] if default_colors else None
        c = control.loc[control.current.eq(cur)]
        d = drug.loc[drug.current.eq(cur)]
        axes[0].plot(c.relative_t_s, c.depolarization_mV, label=f"{cur} nA", color=color)
        axes[1].plot(d.relative_t_s, d.depolarization_mV, label=f"{cur} nA", color=color)
    for ax, title in zip(axes, ["Model CONTROL", f"Model {perturbation}"]):
        ax.axvline(0.0, linewidth=.7, alpha=.5)
        ax.set_title(title)
        ax.set_xlabel("Time relative to stimulation onset (s)")
        ax.set_ylabel("Baseline-relative Vm (mV)")
        ax.legend(fontsize=8, ncol=2)
    fig.suptitle(f"Six-current membrane time-series profile | {r} | {sid}")
    path = outdir / f"{safe_name(sid)}__six_current_overlay.png"
    fig.tight_layout(); fig.savefig(path, dpi=170, bbox_inches="tight"); plt.close(fig)
    records.append({"sid": sid, "figure_type": "six_current_overlay", "path": str(path)})

    # Figure C: direct transformation overlay: same current gets same color;
    # CONTROL dashed, transformed solid.
    fig, ax = plt.subplots(figsize=(11, 6))
    for j, cur in enumerate(CURRENTS):
        color = default_colors[j % len(default_colors)] if default_colors else None
        c = control.loc[control.current.eq(cur)]
        d = drug.loc[drug.current.eq(cur)]
        ax.plot(c.relative_t_s, c.depolarization_mV, linestyle="--", linewidth=1.0,
                color=color, alpha=.75)
        ax.plot(d.relative_t_s, d.depolarization_mV, linewidth=1.8, color=color, label=f"{cur} nA")
    ax.axvline(0.0, linewidth=.7, alpha=.5)
    ax.set_xlabel("Time relative to stimulation onset (s)")
    ax.set_ylabel("Baseline-relative Vm (mV)")
    ax.set_title(f"CONTROL (dashed) → {perturbation} (solid) | {r} | {sid}")
    ax.legend(title="Current", ncol=3, fontsize=8)
    path = outdir / f"{safe_name(sid)}__control_to_perturbation_overlay.png"
    fig.tight_layout(); fig.savefig(path, dpi=170, bbox_inches="tight"); plt.close(fig)
    records.append({"sid": sid, "figure_type": "control_to_perturbation_overlay", "path": str(path)})
    return records


def replay_candidates(cfg: dict, cfg_path: Path, root: Path, candidate_ids: list[str], *,
                      resume=False, source_ids: list[str] | None = None,
                      only_qc_required=False, max_sources: int | None = None) -> dict:
    """Targeted ODE replay for visual QC; never modifies primary Stage-3.3.7 outputs."""
    verify_contract(cfg, cfg_path, root)
    require(candidate_ids, "At least one exact candidate ID is required")
    rt = installed_runtime()
    src = source_panel(Path(cfg["source_manifest"]))
    base = baseline(Path(cfg["baseline_profiles"]), src)
    current_rows = read(root / "finalist_current_rows.csv.gz")
    decisions = read(root / "visual_review_decisions.csv") if (root / "visual_review_decisions.csv").is_file() else pd.DataFrame()
    experimental = _experimental_trace_table(cfg, root)
    global_manifest = []
    summaries = []

    for candidate_id in candidate_ids:
        cand = locked_candidate(root, candidate_id)
        maps = operator_maps(cand)
        rows = current_rows.loc[current_rows.candidate_id.astype(str).eq(str(candidate_id))].copy()
        require(not rows.empty, f"Candidate {candidate_id} is absent from finalist_current_rows.csv.gz")
        perturbations = sorted(rows.q.astype(str).unique())
        require(len(perturbations) == 1, f"Candidate {candidate_id} has multiple perturbation conditions: {perturbations}")
        perturbation = perturbations[0]
        keep = sorted(rows.sid.astype(str).unique())
        if only_qc_required:
            require(not decisions.empty, "visual_review_decisions.csv is required for --only-qc-required")
            flagged = decisions.loc[
                decisions.candidate_id.astype(str).eq(str(candidate_id)) & bools(decisions.qc_required), "sid"
            ].astype(str)
            keep = sorted(set(keep) & set(flagged))
        if source_ids:
            keep = sorted(set(keep) & set(map(str, source_ids)))
        if max_sources is not None:
            require(max_sources > 0, "--max-sources must be positive")
            keep = keep[:max_sources]
        require(keep, f"No sources selected for candidate {candidate_id}")

        dest = root / "trace_overlay_v3372" / str(candidate_id)
        cache = dest / "cache"; figures = dest / "figures"
        cache.mkdir(parents=True, exist_ok=True); figures.mkdir(parents=True, exist_ok=True)
        traces = []; comparisons = []; errors = []
        for sid in keep:
            srow = src.loc[src.sid.astype(str).eq(str(sid))]
            require(len(srow) == 1, f"Source {sid} not unique in frozen panel")
            s = srow.iloc[0]
            sref = rows.loc[rows.sid.astype(str).eq(str(sid))].copy()
            require(sref.current.nunique() == 6, f"Reference candidate rows incomplete for {sid}")
            for _, stim in base.loc[base.sid.astype(str).eq(str(sid))].sort_values("current").iterrows():
                ref = sref.loc[sref.current.eq(int(stim.current))]
                require(len(ref) == 1, f"Missing or duplicate saved reference for {sid}/{stim.current}")
                for q, op in [("CONTROL", DEFAULTS), (perturbation, maps[s.r])]:
                    token = hashlib.sha256(f"{candidate_id}|{sid}|{int(stim.current)}|{q}".encode()).hexdigest()[:24]
                    tp = cache / f"{token}.csv.gz"; mp = cache / f"{token}.json"
                    try:
                        if resume and tp.is_file() and mp.is_file():
                            trace = read(tp); metrics = json.loads(mp.read_text())
                        else:
                            sim, metrics = simulate_one(rt, s.to_dict(), stim, op, q, cfg)
                            trace = _trace_table(sim, metrics, sid, s.r, q, int(stim.current), ref.point.iloc[0])
                            csv(trace, tp); atomic_json(metrics, mp)
                        traces.append(trace)
                        # Compare every standard saved kinetic feature that is available in both places.
                        mdf = pd.DataFrame([metrics])
                        for f in FEATURES:
                            replay = feature(mdf, f, required=False).iloc[0]
                            saved = stim.get(f, np.nan) if q == "CONTROL" else ref[f].iloc[0]
                            available = np.isfinite(pd.to_numeric(pd.Series([replay]), errors="coerce").iloc[0]) and np.isfinite(pd.to_numeric(pd.Series([saved]), errors="coerce").iloc[0])
                            ok = bool(np.isclose(float(replay), float(saved), rtol=1e-5, atol=1e-6)) if available else False
                            comparisons.append({
                                "candidate_id": candidate_id, "sid": sid, "r": s.r, "q": q,
                                "current": int(stim.current), "feature": f, "saved": saved,
                                "replay": replay, "available_in_both": available,
                                "absolute_difference": abs(float(replay)-float(saved)) if available else np.nan,
                                "numerically_reproduced": ok if available else np.nan,
                            })
                    except Exception as exc:
                        errors.append({"candidate_id":candidate_id,"sid":sid,"current":int(stim.current),
                                       "q":q,"error":f"{type(exc).__name__}: {exc}"})
        require(traces, f"No replay trajectories generated for {candidate_id}")
        model = pd.concat(traces, ignore_index=True)
        csv(model, dest / "model_trajectories.csv.gz")
        comp = pd.DataFrame(comparisons)
        csv(comp, dest / "replay_feature_check.csv")
        csv(pd.DataFrame(errors), dest / "simulation_errors.csv")
        figure_records = []
        for sid in keep:
            if not errors or not any(str(e["sid"]) == sid for e in errors):
                figure_records.extend(_plot_source_trace_qc(model, experimental, sid, perturbation, figures))
        manifest = pd.DataFrame(figure_records)
        if len(manifest):
            manifest["candidate_id"] = candidate_id
            manifest["sha256"] = [hashlib.sha256(Path(p).read_bytes()).hexdigest() for p in manifest.path]
            csv(manifest, dest / "trace_figure_manifest.csv")
            global_manifest.extend(manifest.to_dict("records"))
        available = comp.loc[comp.available_in_both]
        all_reproduced = bool(len(available) and available.numerically_reproduced.fillna(False).all())
        summary = {
            "sidecar_version": SIDECAR_VERSION, "candidate_id": candidate_id,
            "condition": perturbation, "n_sources": len(keep),
            "n_ode_calls_requested": len(keep)*len(CURRENTS)*2,
            "n_errors": len(errors), "n_feature_checks": len(available),
            "all_available_features_reproduced": all_reproduced,
            "primary_results_modified": False,
            "interpretation": "Human visual QC only; quantified Stage-3.3.7 acceptance/signature results remain authoritative.",
        }
        atomic_json(summary, dest / "trace_qc_summary.json")
        summaries.append(summary)

    if global_manifest:
        csv(pd.DataFrame(global_manifest), root / "trace_overlay_v3372" / "trace_figure_manifest.csv")
    atomic_json(summaries, root / "trace_overlay_v3372" / "run_summary.json")
    return {"sidecar_version": SIDECAR_VERSION, "status": "PASS_WITH_REPLAY_WARNINGS" if any(x["n_errors"] or not x["all_available_features_reproduced"] for x in summaries) else "PASS",
            "n_candidates": len(summaries), "n_sources_total": sum(x["n_sources"] for x in summaries),
            "new_ODE_calls_requested": sum(x["n_ode_calls_requested"] for x in summaries),
            "primary_results_modified": False}


def model_gee_contrast_public(rows: pd.DataFrame, base: pd.DataFrame, feature_name: str):
    """Statsmodels-0.15-safe version of the original secondary model GEE.

    Same model and contrasts as stage337.sensitivity.model_gee_contrast, but Patsy
    design metadata are built through the public dmatrix API instead of relying on
    fit.model.data.design_info (which is absent in statsmodels 0.15).
    """
    target = str(rows.q.iloc[0])
    b = base.loc[base.sid.isin(rows.sid)].copy(); b["q"] = "CONTROL"
    g = pd.concat([
        b[["sid", "r", "current", feature_name, "q"]],
        rows[["sid", "r", "current", feature_name, "q"]],
    ], ignore_index=True)
    g[feature_name] = pd.to_numeric(g[feature_name], errors="coerce")
    g["x"] = g.current.map(dict(zip(CURRENTS, np.arange(1., 7.) - 3.5)))
    expected = 2 * 6 * g.sid.nunique()
    g = g.loc[np.isfinite(g[feature_name])].copy()
    require(set(zip(g.q, g.r)) == {(q, r) for q in ["CONTROL", target] for r in ["DH", "VH"]},
            "Missing finite group in secondary model GEE")
    formula = f'Q("{feature_name}") ~ C(r) * C(q) * x'
    rhs = "C(r) * C(q) * x"
    template = dmatrix(rhs, g, return_type="dataframe")
    design_info = template.design_info
    last_error = None
    for cov in [sm.cov_struct.Exchangeable(), sm.cov_struct.Independence()]:
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                fit = smf.gee(formula, groups="sid", data=g,
                              family=sm.families.Gaussian(), cov_struct=cov).fit()
            require(getattr(fit, "converged", True), "Nonconverged GEE")
            require(np.linalg.matrix_rank(fit.model.exog) == fit.model.exog.shape[1],
                    "Rank-deficient secondary GEE")
            require(list(fit.model.exog_names) == list(template.columns),
                    "Patsy/statsmodels design-column mismatch in secondary GEE")
            vals = {}
            for q in ["CONTROL", target]:
                for r in ["DH", "VH"]:
                    nd = pd.DataFrame({"r": [r, r], "q": [q, q], "x": [0., 1.]})
                    X = np.asarray(build_design_matrices([design_info], nd)[0], dtype=float)
                    vals[q, r] = float((X[1] - X[0]) @ np.asarray(fit.params))
            dh = vals[target, "DH"] - vals["CONTROL", "DH"]
            vh = vals[target, "VH"] - vals["CONTROL", "VH"]
            return np.array([dh, vh, dh-vh]), {
                "n_rows": len(g), "expected_rows": expected, "n_sources": g.sid.nunique(),
                "working_correlation": type(cov).__name__,
                "conditional_missingness": len(g) < expected,
            }
        except Exception as exc:
            last_error = exc
    raise ContractError(f"Model secondary GEE unavailable: {last_error}")


def repair_secondary_sensitivity(cfg: dict, cfg_path: Path, root: Path) -> dict:
    """Recompute secondary-only sensitivity exports without modifying sealed primary files."""
    verify_contract(cfg, cfg_path, root)
    rows = read(root / "finalist_current_rows.csv.gz")
    base = read(root / "baseline_canonical.csv.gz")
    targets = read(root / "experimental_signature_targets.csv")
    joint = json.loads((root / "experimental_multivariate_sensitivity.json").read_text())
    records = []; mv = []
    for cand, g in rows.groupby("candidate_id"):
        q = str(g.q.iloc[0]); contrast = "CONTROL_to_" + q; dds = []
        for f in SIGNATURES:
            try:
                value, info = model_gee_contrast_public(g, base, f)
                for j, comp in enumerate(["delta_DH", "delta_VH", "delta_DH_minus_VH"]):
                    tt = targets.loc[
                        targets.contrast.eq(contrast) & targets.feature.eq(f) & targets.component.eq(comp)
                    ]
                    t = tt.iloc[0] if len(tt) else None
                    ok = bool(t is not None and t.status == "AVAILABLE" and
                              float(t.bootstrap_ci_low) <= value[j] <= float(t.bootstrap_ci_high))
                    records.append({
                        "candidate_id": cand, "contrast": contrast, "feature": f, "component": comp,
                        "model_GEE_estimate": value[j], "interval_compatible": ok,
                        "status": "AVAILABLE", "role": "sensitivity_only_no_primary_rank_change",
                        "repair_version": SIDECAR_VERSION, **info,
                    })
                if f in SIGNATURES[:3]: dds.append(value[2])
            except Exception as exc:
                if f in SIGNATURES[:3]: dds.append(np.nan)
                records.append({"candidate_id":cand,"contrast":contrast,"feature":f,
                                "status":"NOT_EVALUABLE","reason":str(exc),
                                "repair_version":SIDECAR_VERSION})
        j = joint.get(contrast, {})
        if j.get("status") == "AVAILABLE" and len(dds) == 3 and np.isfinite(dds).all():
            z = np.asarray(dds) - np.asarray(j["mean"])
            dist = float(np.sqrt(max(0, z @ np.linalg.pinv(np.asarray(j["covariance"]), rcond=1e-10) @ z)))
            mv.append({"candidate_id":cand,"status":"AVAILABLE_SENSITIVITY","distance":dist,
                       "threshold":j["bootstrap_distance_quantile"],
                       "compatible":bool(dist <= j["bootstrap_distance_quantile"]),
                       "repair_version":SIDECAR_VERSION})
        else:
            mv.append({"candidate_id":cand,"status":"NOT_EVALUABLE","compatible":False,
                       "repair_version":SIDECAR_VERSION})
    detail = pd.DataFrame(records); mult = pd.DataFrame(mv)
    out_detail = root / "finalists_secondary_original_form_GEE_v3372_repair.csv"
    out_mult = root / "finalists_multivariate_signature_sensitivity_v3372_repair.csv"
    csv(detail, out_detail); csv(mult, out_mult)
    summary = detail.groupby(["feature", "status"], dropna=False).size().reset_index(name="n_rows")
    csv(summary, root / "sensitivity_v3372_repair_summary.csv")
    receipt = {
        "sidecar_version": SIDECAR_VERSION, "status": "PASS",
        "n_candidates": int(rows.candidate_id.nunique()), "n_detail_rows": len(detail),
        "n_multivariate_rows": len(mult), "primary_ranking_changed": False,
        "old_sensitivity_outputs_overwritten": False,
        "note": "This repairs statsmodels-0.15 design-metadata access only. Missing plateau data remain honestly NOT_EVALUABLE.",
    }
    atomic_json(receipt, root / "receipts" / "sensitivity_v3372_repair.json")
    return receipt
