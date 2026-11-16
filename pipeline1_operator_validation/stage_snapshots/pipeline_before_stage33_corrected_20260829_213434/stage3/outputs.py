from __future__ import annotations

from typing import Mapping
import numpy as np
import pandas as pd

from astrodeg.metrics import trajectory_metrics
from astrodeg.model import ModelOptions, find_equilibrium, simulate


OBSERVABLE_FEATURES = (
    "peak_depolarization_mV",
    "rise_slope_mV_per_s",
    "rise_tau_s",
    "plateau_slope_mV_per_s",
    "decay_slope_mV_per_s",
    "decay_tau_s",
    "undershoot_magnitude_mV",
)

LATENT_OUTPUTS = (
    "Ko_pred_peak_depolarization_mV",
    "Ko_pred_rise_slope_mV_per_s",
    "Ko_pred_rise_tau_s",
    "Ko_pred_decay_slope_mV_per_s",
    "Ko_pred_decay_tau_s",
    "Ko_pred_undershoot_magnitude_mV",
    "Ko_pred_final_mV",
    "stim_log10_Q_Kir",
    "stim_log10_Q_gap_electrical",
    "stim_current_log10_kir_over_gap",
    "stim_log10_local_uptake_over_spatial_export",
    "stim_dKs_activation_score",
    "stim_gate_mean",
    "stim_gate_end",
    "stim_local_uptake_amount",
    "stim_spatial_export_amount",
    "stim_lag_dKs_vs_Igap_s",
    "stim_voltage_coupling_fraction",
    "stim_kir_current_fraction",
    "stim_mean_Va_minus_EK",
)

SUSTAINED_OUTPUTS = (
    "equilibrium_Ko_mM",
    "equilibrium_Ka_mM",
    "equilibrium_Va_mV",
    "equilibrium_throughput_abs",
    "equilibrium_max_real_eigenvalue_native",
)


def simulate_output_record(row: Mapping, dt_ms: float) -> tuple[dict, dict]:
    base = dict(row)
    experiment = str(base["experiment"]).upper()
    current = int(base["current_na"])
    sim = simulate(base, ModelOptions(), experiment=experiment, current_na=current, dt_ms=dt_ms)
    metrics = trajectory_metrics(sim, experiment, current)
    observables = {name: float(metrics.get(f"V_{name}", np.nan)) for name in OBSERVABLE_FEATURES}
    latent = {name: float(metrics.get(name, np.nan)) for name in LATENT_OUTPUTS}
    latent["physical_sanity_pass"] = bool(metrics.get("physical_sanity_pass", False))
    latent["min_Ko_mM"] = float(metrics.get("min_Ko_mM", np.nan))
    latent["max_Ko_mM"] = float(metrics.get("max_Ko_mM", np.nan))
    return observables, latent


def sustained_output_record(row: Mapping, duration_s: float = 180.0, dt_ms: float = 100.0) -> dict:
    base = dict(row)
    kb = float(base.get("K_bath_value_middle", 9.5))
    options = ModelOptions(coordinates="Y", constant_bath_mM=kb, lambda_s_per_s=1.0 / 1800.0)
    sim = simulate(base, options, duration_ms=1000.0 * duration_s, dt_ms=dt_ms)
    eq = find_equilibrium(base, options, guess=sim["state"][-1])
    components = eq["components"]
    return {
        "equilibrium_Ko_mM": float(components["Ko"]),
        "equilibrium_Ka_mM": float(components["Ka"]),
        "equilibrium_Va_mV": float(components["V"]),
        "equilibrium_throughput_abs": abs(float(components["Jt"])),
        "equilibrium_max_real_eigenvalue_native": float(np.max(np.real(eq["eigenvalues"]))),
        "equilibrium_root_success": bool(eq["success"]),
    }


def latent_output_registry() -> pd.DataFrame:
    groups = {}
    for name in LATENT_OUTPUTS:
        if name.startswith("Ko_pred_"):
            group = "hidden_Ko_phenotype"
        elif "gate" in name or "dKs" in name or "lag" in name:
            group = "spatial_recruitment"
        elif "local_uptake" in name or "spatial_export" in name:
            group = "ionic_flux_budget"
        elif "Q_Kir" in name or "Q_gap" in name or "current_log10" in name or "fraction" in name or "Va_minus_EK" in name:
            group = "electrical_current_balance"
        else:
            group = "latent_mechanism"
        groups[name] = group
    rows = [
        {
            "output": name,
            "family": groups[name],
            "experimental_covariance_available": False,
            "used_for_mechanistic_sensitivity": True,
        }
        for name in LATENT_OUTPUTS
    ]
    rows.extend(
        {
            "output": name,
            "family": "sustained_dynamics",
            "experimental_covariance_available": False,
            "used_for_mechanistic_sensitivity": False,
        }
        for name in SUSTAINED_OUTPUTS
    )
    return pd.DataFrame(rows)
