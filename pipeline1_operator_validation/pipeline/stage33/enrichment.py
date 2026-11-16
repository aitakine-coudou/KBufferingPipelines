from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import hashlib
import json
import math

import numpy as np
import pandas as pd
from scipy.stats import qmc
from sklearn.preprocessing import RobustScaler

from .config import Stage33Config
from .constants import CURRENTS_NA
from .io import atomic_to_csv, atomic_write_json
from .loaders import load_robust_control, load_stage2_registry, load_stage31_sources
from .phenotypes import dh_high_current_retention, vh_low_current_recruitment, current_mechanism
from .runtime import apply_effective_operator, simulate_metrics, score_metrics, registry_entry, effective_coordinates, set_stimulation
from .stimulation import nominal_stimulation_map
from .provenance import design_signature


@dataclass(frozen=True)
class SynthesisFamily:
    name: str
    phenotype: str
    active: tuple[str, ...]


DH_FAMILIES = (
    SynthesisFamily("DH_alphaS_x_Pkgap_x_gki", "DH", ("alpha_s_factor", "Pkgap_factor", "gki_factor")),
    SynthesisFamily("DH_rhoAlpha_x_Pkgap_x_gki", "DH", ("rho_alpha_factor", "Pkgap_factor", "gki_factor")),
    SynthesisFamily("DH_alphaS_x_Pkgap_x_T50_x_gki", "DH", ("alpha_s_factor", "Pkgap_factor", "gate_midpoint_shift_mM", "gki_factor")),
    SynthesisFamily("DH_alphaS_x_Pkgap_x_kappa_x_gki", "DH", ("alpha_s_factor", "Pkgap_factor", "gate_slope_factor", "gki_factor")),
    SynthesisFamily("DH_rhoAlpha_x_Pkgap_x_T50_x_gki", "DH", ("rho_alpha_factor", "Pkgap_factor", "gate_midpoint_shift_mM", "gki_factor")),
    SynthesisFamily("DH_rhoAlpha_x_Pkgap_x_kappa_x_gki", "DH", ("rho_alpha_factor", "Pkgap_factor", "gate_slope_factor", "gki_factor")),
)

VH_FAMILIES = (
    SynthesisFamily("VH_alphaS_x_Pkgap_x_gki", "VH", ("alpha_s_factor", "Pkgap_factor", "gki_factor")),
    SynthesisFamily("VH_rhoAlpha_x_Pkgap_x_gki", "VH", ("rho_alpha_factor", "Pkgap_factor", "gki_factor")),
    SynthesisFamily("VH_alphaS_x_Pkgap_x_T50_x_gki", "VH", ("alpha_s_factor", "Pkgap_factor", "gate_midpoint_shift_mM", "gki_factor")),
    SynthesisFamily("VH_rhoAlpha_x_Pkgap_x_T50_x_gki", "VH", ("rho_alpha_factor", "Pkgap_factor", "gate_midpoint_shift_mM", "gki_factor")),
)


def _bounds(cfg: Stage33Config, phenotype: str, coordinate: str) -> tuple[float, float]:
    p = phenotype.upper()
    prefix = "dh" if p == "DH" else "vh"
    mapping = {
        "Pkgap_factor": f"{prefix}_pkgap_factor_bounds",
        "alpha_s_factor": f"{prefix}_alpha_factor_bounds",
        "rho_alpha_factor": f"{prefix}_rho_factor_bounds",
        "gate_midpoint_shift_mM": f"{prefix}_gate_midpoint_shift_bounds_mM",
        "gate_slope_factor": f"{prefix}_gate_slope_factor_bounds",
        "gki_factor": f"{prefix}_gki_factor_bounds",
    }
    lo, hi = getattr(cfg, mapping[coordinate])
    return float(lo), float(hi)


def synthesis_points(cfg: Stage33Config, family: SynthesisFamily, n: int, seed: int) -> pd.DataFrame:
    dim = len(family.active)
    sampler = qmc.Sobol(d=dim, scramble=True, seed=seed)
    m = int(math.ceil(math.log2(max(1, n))))
    raw = sampler.random_base2(m=m)[:n]
    rows = []
    for i, u in enumerate(raw):
        point = {
            "Pkgap_factor": 1.0,
            "alpha_s_factor": 1.0,
            "rho_alpha_factor": 1.0,
            "gate_midpoint_shift_mM": 0.0,
            "gate_slope_factor": 1.0,
            "gki_factor": 1.0,
            "synthesis_point_type": "sobol",
            "synthesis_point_index": i,
        }
        for k, coordinate in enumerate(family.active):
            lo, hi = _bounds(cfg, family.phenotype, coordinate)
            if coordinate in {"Pkgap_factor", "alpha_s_factor", "rho_alpha_factor", "gate_slope_factor", "gki_factor"} and lo > 0:
                point[coordinate] = float(np.exp(np.log(lo) + u[k] * (np.log(hi) - np.log(lo))))
            else:
                point[coordinate] = float(lo + u[k] * (hi - lo))
        rows.append(point)
    identity = {
        "Pkgap_factor": 1.0,
        "alpha_s_factor": 1.0,
        "rho_alpha_factor": 1.0,
        "gate_midpoint_shift_mM": 0.0,
        "gate_slope_factor": 1.0,
        "gki_factor": 1.0,
        "synthesis_point_type": "identity",
        "synthesis_point_index": -1,
    }
    return pd.DataFrame([identity, *rows])


def _maximin(frame: pd.DataFrame, n: int, columns: list[str], objective: str = "objective") -> pd.DataFrame:
    if len(frame) <= n:
        return frame.copy()
    values = frame[columns].apply(pd.to_numeric, errors="coerce")
    complete = values.notna().all(axis=1)
    base = frame.loc[complete].copy()
    values = values.loc[complete]
    if len(base) <= n:
        return base
    z = RobustScaler().fit_transform(values)
    if objective in base:
        start_pos = int(np.nanargmin(pd.to_numeric(base[objective], errors="coerce").to_numpy()))
    else:
        start_pos = 0
    chosen = [start_pos]
    remaining = set(range(len(base))) - set(chosen)
    while len(chosen) < n and remaining:
        candidate = max(
            remaining,
            key=lambda i: min(float(np.linalg.norm(z[i] - z[j])) for j in chosen),
        )
        chosen.append(candidate)
        remaining.remove(candidate)
    return base.iloc[chosen].copy()


def select_dh_parents(cfg: Stage33Config, current: int) -> pd.DataFrame:
    robust = load_robust_control(cfg)
    group = robust.loc[robust["current_na"].eq(int(current))].copy()
    eff = pd.DataFrame([effective_coordinates(r) for _, r in group.iterrows()], index=group.index)
    for col in eff:
        group[col] = eff[col]
    columns = [c for c in eff.columns if group[c].notna().any()]
    return _maximin(group, cfg.dh_parent_sources_per_current, columns)


def _candidate_id(parent_id: str, family: str, point_index: int, origin_current: int) -> str:
    text = f"{parent_id}|{family}|{point_index}|{origin_current}"
    return "S33_" + hashlib.sha256(text.encode()).hexdigest()[:20]


def evaluate_synthesis_candidate(
    cfg: Stage33Config,
    registry: dict,
    parent: pd.Series,
    family: SynthesisFamily,
    point: pd.Series,
    origin_current: int,
    phenotype: str,
    nominal_stimuli: dict[int, dict] | None = None,
) -> dict:
    params = apply_effective_operator(parent, point.to_dict())
    cid = _candidate_id(str(parent["configuration_id"]), family.name, int(point["synthesis_point_index"]), origin_current)
    row = {
        **params,
        "configuration_id": cid,
        "parent_configuration_id": str(parent["configuration_id"]),
        "source_origin": f"stage33_{phenotype.lower()}_synthesis",
        "origin_current_na": int(origin_current),
        "synthesis_family": family.name,
        "synthesis_point_index": int(point["synthesis_point_index"]),
        **{k: point[k] for k in point.index},
    }
    nominal_stimuli = nominal_stimuli or nominal_stimulation_map(cfg)
    try:
        # Origin-current acceptance deliberately uses the parent's already validated
        # source forcing.  Cross-current gate challenges, however, must not inherit
        # the origin-current K-bath/exchange values; they use a common nominal
        # current-specific stimulation vector.
        _, origin_metrics = simulate_metrics(params, "CONTROL", int(origin_current), cfg.simulation_dt_ms)
        origin_score = score_metrics(origin_metrics, registry_entry(registry, "CONTROL", int(origin_current), "POOLED"), cfg.feature_names)
        origin_mech = current_mechanism(origin_metrics)
        origin = {"current_na": int(origin_current), **origin_metrics, **origin_score, **origin_mech}

        challenge_currents = list(map(int, cfg.dh_challenge_currents_na if phenotype.upper() == "DH" else cfg.vh_low_currents_na))
        challenge = []
        for current in challenge_currents:
            stim = nominal_stimuli[int(current)]
            challenge_params = set_stimulation(params, stim["Kbath_middle_mM"], stim["epsilon_effective_stim"])
            _, metrics = simulate_metrics(challenge_params, "CONTROL", int(current), cfg.simulation_dt_ms)
            score = score_metrics(metrics, registry_entry(registry, "CONTROL", int(current), "POOLED"), cfg.feature_names)
            mechanism = current_mechanism(metrics)
            challenge.append({
                "current_na": int(current), **metrics, **score, **mechanism,
                "challenge_Kbath_middle_mM": stim["Kbath_middle_mM"],
                "challenge_epsilon_effective_stim": stim["epsilon_effective_stim"],
                "challenge_stimulation_point_id": stim["stimulation_point_id"],
            })

        if phenotype.upper() == "DH":
            challenge_pass = sum(
                dh_high_current_retention(x, cfg.dh_gate_end_max_high_current, cfg.dh_activation_max_high_current)
                for x in challenge
            )
        else:
            challenge_pass = sum(
                vh_low_current_recruitment(x, cfg.vh_gate_end_min_low_current, cfg.vh_activation_min_low_current)
                for x in challenge
            )
        gate_score = challenge_pass / max(1, len(challenge_currents))
        row.update({
            "simulation_ok": True,
            "origin_current_accepted": bool(origin["accepted"]),
            "origin_normalized_distance": origin["normalized_distance"],
            "challenge_gate_pass_count": int(challenge_pass),
            "challenge_gate_score": float(gate_score),
            "challenge_currents_tested": ",".join(map(str, sorted(challenge_currents))),
            "challenge_stimulation_policy": "common_current_specific_nominal",
            "challenge_all_physical": bool(all(x["physical_sanity_pass"] for x in challenge)),
            "origin_gate_end": origin["gate_end"],
            "origin_activation": origin["activation"],
            "origin_D_F": origin["D_F"],
            "origin_D_I": origin["D_I"],
            "error": "",
        })
        for x in challenge:
            prefix = f"c{x['current_na']}__"
            for key in ["accepted", "normalized_distance", "gate_end", "activation", "D_F", "D_I", "physical_sanity_pass", "challenge_Kbath_middle_mM", "challenge_epsilon_effective_stim", "challenge_stimulation_point_id"]:
                row[prefix + key] = x.get(key, np.nan)
    except Exception as exc:
        row.update({
            "simulation_ok": False,
            "origin_current_accepted": False,
            "challenge_gate_pass_count": 0,
            "challenge_gate_score": 0.0,
            "challenge_stimulation_policy": "common_current_specific_nominal",
            "error": f"{type(exc).__name__}: {exc}",
        })
    return row


def run_dh_enrichment(cfg: Stage33Config, profile: str = "pilot", limit_parents: int | None = None, resume: bool = False) -> dict:
    paths = cfg.ensure_dirs()
    registry = load_stage2_registry(cfg)
    nominal = nominal_stimulation_map(cfg)
    n_points = cfg.dh_sobol_points_per_parent_family_pilot if profile == "pilot" else cfg.dh_sobol_points_per_parent_family_full
    parent_rows = []
    frames = []
    signature = design_signature(cfg)
    checkpoint_root = paths["checkpoints"] / f"dh_enrichment_{profile}_{signature[:16]}"
    checkpoint_root.mkdir(parents=True, exist_ok=True)
    manifest_rows = []
    for current in cfg.currents_na:
        parents = select_dh_parents(cfg, current)
        if limit_parents:
            parents = parents.head(limit_parents)
        parent_rows.append(parents.assign(origin_current_na=current))
        for pidx, (_, parent) in enumerate(parents.iterrows()):
            parent_id = str(parent["configuration_id"])
            for fidx, family in enumerate(DH_FAMILIES):
                token = hashlib.sha256(f"{profile}|{current}|{parent_id}|{family.name}|{n_points}|{signature}".encode()).hexdigest()[:24]
                checkpoint = checkpoint_root / f"job_{token}.csv.gz"
                if resume and checkpoint.exists():
                    frame = pd.read_csv(checkpoint, low_memory=False)
                    frames.append(frame)
                    manifest_rows.append({"origin_current_na":int(current),"parent_configuration_id":parent_id,"synthesis_family":family.name,"checkpoint":str(checkpoint),"resumed":True,"n_rows":len(frame)})
                    continue
                points = synthesis_points(cfg, family, n_points, cfg.random_seed + int(current) * 1000 + pidx * 50 + fidx)
                rows = [
                    evaluate_synthesis_candidate(cfg, registry, parent, family, point, int(current), "DH", nominal)
                    for _, point in points.iterrows()
                ]
                frame = pd.DataFrame(rows)
                frame.to_csv(checkpoint,index=False,compression="gzip")
                frames.append(frame)
                manifest_rows.append({"origin_current_na":int(current),"parent_configuration_id":parent_id,"synthesis_family":family.name,"checkpoint":str(checkpoint),"resumed":False,"n_rows":len(frame),"n_failures":int((~frame.simulation_ok.fillna(False)).sum()) if len(frame) else 0})
    frame = pd.concat(frames,ignore_index=True) if frames else pd.DataFrame()
    frame.to_csv(paths["tables"] / f"stage33_DH_enrichment_predictions_{profile}.csv.gz", index=False, compression="gzip")
    parents_out = pd.concat(parent_rows, ignore_index=True) if parent_rows else pd.DataFrame()
    parents_out.to_csv(paths["tables"] / f"stage33_DH_enrichment_parents_{profile}.csv", index=False)
    atomic_to_csv(pd.DataFrame(manifest_rows), paths["tables"] / f"stage33_DH_enrichment_checkpoint_manifest_{profile}.csv")
    eligible = frame.loc[
        frame["simulation_ok"].fillna(False)
        & frame["origin_current_accepted"].fillna(False)
        & frame["challenge_all_physical"].fillna(False)
        & pd.to_numeric(frame["challenge_gate_pass_count"], errors="coerce").fillna(0).ge(int(cfg.dh_gate_challenge_required_count))
    ].copy() if len(frame) else frame.copy()
    if len(eligible):
        eligible = eligible.sort_values(["origin_current_na", "challenge_gate_score", "origin_normalized_distance"], ascending=[True, False, True])
        shortlist = eligible.groupby("origin_current_na", group_keys=False).head(cfg.dh_structural_shortlist_per_current)
    else:
        shortlist = eligible
    atomic_to_csv(shortlist, paths["tables"] / f"stage33_DH_structural_shortlist_{profile}.csv")
    summary = {
        "pipeline_version": "3.3.3-publication-orchestrated",
        "stage": "DH_enrichment",
        "profile": profile,
        "n_predictions": int(len(frame)),
        "n_simulation_failures": int((~frame["simulation_ok"].fillna(False)).sum()) if len(frame) else 0,
        "n_origin_accepted": int(frame["origin_current_accepted"].fillna(False).sum()) if len(frame) else 0,
        "n_shortlist": int(len(shortlist)),
        "challenge_currents": list(cfg.dh_challenge_currents_na),
        "challenge_stimulation_policy": "common_current_specific_nominal",
        "gate_end_max": cfg.dh_gate_end_max_high_current,
        "activation_max": cfg.dh_activation_max_high_current,
        "design_signature": signature,
        "checkpoint_namespace": str(checkpoint_root),
    }
    atomic_write_json(summary, cfg.out / f"stage33_DH_enrichment_summary_{profile}.json")
    return summary


def audit_vh_low_current(cfg: Stage33Config) -> tuple[pd.DataFrame, dict]:
    paths = cfg.ensure_dirs()
    registry = load_stage2_registry(cfg)
    nominal = nominal_stimulation_map(cfg)
    sources = load_stage31_sources(cfg)
    vh = sources.loc[sources["expected_phenotype"].str.contains("VH")].drop_duplicates("configuration_id").copy()
    rows = []
    for _, source in vh.iterrows():
        for current in cfg.vh_low_currents_na:
            stim = nominal[int(current)]
            params = set_stimulation(source.to_dict(), stim["Kbath_middle_mM"], stim["epsilon_effective_stim"])
            try:
                _, metrics = simulate_metrics(params, "CONTROL", int(current), cfg.simulation_dt_ms)
                score = score_metrics(metrics, registry_entry(registry, "CONTROL", int(current), "POOLED"), cfg.feature_names)
                mech = current_mechanism(metrics)
                gate_pass = vh_low_current_recruitment(metrics, cfg.vh_gate_end_min_low_current, cfg.vh_activation_min_low_current)
                rows.append({
                    "configuration_id": source["configuration_id"],
                    "parent_configuration_id": source.get("parent_configuration_id", source["configuration_id"]),
                    "source_origin": source.get("source_origin", "stage31"),
                    "target_current_na": int(current),
                    "audit_stimulation_policy": "common_current_specific_nominal",
                    "Kbath_middle_mM": stim["Kbath_middle_mM"],
                    "epsilon_effective_stim": stim["epsilon_effective_stim"],
                    **score, **mech,
                    "vh_low_current_gate_pass": gate_pass,
                    "error": "",
                })
            except Exception as exc:
                rows.append({
                    "configuration_id": source["configuration_id"],
                    "target_current_na": int(current),
                    "audit_stimulation_policy": "common_current_specific_nominal",
                    "Kbath_middle_mM": stim["Kbath_middle_mM"],
                    "epsilon_effective_stim": stim["epsilon_effective_stim"],
                    "accepted": False,
                    "vh_low_current_gate_pass": False,
                    "error": f"{type(exc).__name__}: {exc}",
                })
    detail = pd.DataFrame(rows)
    aggregate = detail.groupby("configuration_id", as_index=False).agg(
        vh_low_current_gate_pass_count=("vh_low_current_gate_pass", "sum"),
        vh_low_current_CONTROL_accept_count=("accepted", "sum"),
        simulation_errors=("error", lambda x: sum(bool(str(v).strip()) for v in x)),
    )
    qualified = aggregate.loc[
        aggregate["vh_low_current_gate_pass_count"].ge(cfg.vh_low_current_required_count)
        & aggregate["vh_low_current_CONTROL_accept_count"].ge(len(cfg.vh_low_currents_na))
        & aggregate["simulation_errors"].eq(0)
    ]
    atomic_to_csv(detail, paths["tables"] / "stage33_VH_low_current_gate_audit.csv")
    atomic_to_csv(aggregate, paths["tables"] / "stage33_VH_low_current_gate_audit_by_source.csv")
    summary = {
        "stage": "VH_low_current_gate_audit",
        "n_vh_sources": int(aggregate["configuration_id"].nunique()),
        "n_low_current_gate_qualified": int(len(qualified)),
        "required_core_sources": int(cfg.vh_required_core_sources),
        "shortage": int(max(0, cfg.vh_required_core_sources - len(qualified))),
        "enrichment_recommended": bool(len(qualified) < cfg.vh_required_core_sources),
        "audit_stimulation_policy": "common_current_specific_nominal",
    }
    atomic_write_json(summary, cfg.out / "stage33_VH_low_current_gate_audit_summary.json")
    return detail, summary


def run_vh_low_current_enrichment(cfg: Stage33Config, profile: str = "pilot", force: bool = False, resume: bool = False) -> dict:
    paths = cfg.ensure_dirs()
    _, audit = audit_vh_low_current(cfg)
    if audit["shortage"] <= 0 and not force:
        summary = {"stage": "VH_low_current_enrichment", "profile": profile, "skipped": True, "reason": "audit already has enough low-current recruited VH sources", **audit}
        atomic_write_json(summary, cfg.out / f"stage33_VH_enrichment_summary_{profile}.json")
        return summary
    registry = load_stage2_registry(cfg)
    nominal = nominal_stimulation_map(cfg)
    sources = load_stage31_sources(cfg)
    parents = sources.loc[sources.expected_phenotype.str.contains("VH")].drop_duplicates("configuration_id").copy()
    sort_cols = [c for c in ["baseline_spatial_readiness_score", "objective"] if c in parents]
    if sort_cols:
        parents = parents.sort_values(sort_cols, ascending=[False] + [True] * (len(sort_cols) - 1))
    parents = parents.head(cfg.vh_parent_sources)
    n_points = cfg.vh_sobol_points_per_parent_family_pilot if profile == "pilot" else cfg.vh_sobol_points_per_parent_family_full
    signature = design_signature(cfg)
    checkpoint_root = paths["checkpoints"] / f"vh_enrichment_{profile}_{signature[:16]}"
    checkpoint_root.mkdir(parents=True, exist_ok=True)
    frames = []; manifest_rows=[]
    for pidx, (_, parent) in enumerate(parents.iterrows()):
        parent_id=str(parent["configuration_id"])
        for fidx, family in enumerate(VH_FAMILIES):
            token=hashlib.sha256(f"{profile}|{parent_id}|{family.name}|{n_points}|{signature}".encode()).hexdigest()[:24]
            checkpoint=checkpoint_root/f"job_{token}.csv.gz"
            if resume and checkpoint.exists():
                frame=pd.read_csv(checkpoint,low_memory=False); frames.append(frame)
                manifest_rows.append({"parent_configuration_id":parent_id,"synthesis_family":family.name,"checkpoint":str(checkpoint),"resumed":True,"n_rows":len(frame)})
                continue
            points = synthesis_points(cfg, family, n_points, cfg.random_seed + 880000 + pidx * 100 + fidx)
            rows=[evaluate_synthesis_candidate(cfg, registry, parent, family, point, 50, "VH", nominal) for _,point in points.iterrows()]
            frame=pd.DataFrame(rows); frame.to_csv(checkpoint,index=False,compression="gzip"); frames.append(frame)
            manifest_rows.append({"parent_configuration_id":parent_id,"synthesis_family":family.name,"checkpoint":str(checkpoint),"resumed":False,"n_rows":len(frame),"n_failures":int((~frame.simulation_ok.fillna(False)).sum()) if len(frame) else 0})
    frame=pd.concat(frames,ignore_index=True) if frames else pd.DataFrame()
    frame.to_csv(paths["tables"] / f"stage33_VH_enrichment_predictions_{profile}.csv.gz", index=False, compression="gzip")
    atomic_to_csv(pd.DataFrame(manifest_rows), paths["tables"] / f"stage33_VH_enrichment_checkpoint_manifest_{profile}.csv")
    if len(frame):
        eligible = frame.loc[
            frame.simulation_ok.fillna(False)
            & frame.origin_current_accepted.fillna(False)
            & frame.challenge_all_physical.fillna(False)
            & frame.challenge_gate_pass_count.ge(cfg.vh_low_current_required_count)
        ].sort_values(["challenge_gate_score", "origin_normalized_distance"], ascending=[False, True])
    else:
        eligible=frame.copy()
    shortlist = eligible.head(cfg.dh_structural_shortlist_per_current)
    atomic_to_csv(shortlist, paths["tables"] / f"stage33_VH_structural_shortlist_{profile}.csv")
    summary = {
        "stage": "VH_low_current_enrichment", "profile": profile, "skipped": False,
        "n_predictions": len(frame), "n_eligible": len(eligible), "n_shortlist": len(shortlist),
        "n_failures": int((~frame.simulation_ok.fillna(False)).sum()) if len(frame) else 0,
        "challenge_stimulation_policy": "common_current_specific_nominal",
        "design_signature": signature, "checkpoint_namespace": str(checkpoint_root),
    }
    atomic_write_json(summary, cfg.out / f"stage33_VH_enrichment_summary_{profile}.json")
    return summary

