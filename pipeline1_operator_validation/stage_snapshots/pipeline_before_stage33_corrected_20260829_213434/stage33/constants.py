from __future__ import annotations

import math

CURRENTS_NA = (50, 75, 100, 125, 150, 175)
FEATURE_NAMES = (
    "peak_depolarization_mV",
    "rise_slope_mV_per_s",
    "rise_tau_s",
    "plateau_slope_mV_per_s",
    "decay_slope_mV_per_s",
    "decay_tau_s",
    "undershoot_magnitude_mV",
)
CALIBRATED_KBATH_MIDDLE_MM = {
    50: 6.4,
    75: 7.23,
    100: 8.2,
    125: 9.5,
    150: 10.1,
    175: 10.5,
}
DOMINANCE_MARGIN = 1.2
DOMINANCE_LOG10 = math.log10(DOMINANCE_MARGIN)

RAW_INTRINSIC_ALIASES = {
    "gki": ("gki", "gkir", "g_Kir"),
    "pk": ("pk", "Pk", "p_k"),
    "d": ("d", "dgap", "d_gap"),
    "gs": ("gs", "gama_s", "gamma_s", "g_s"),
    "gt": ("gt", "gama_t", "gamma_t", "g_t"),
    "zth": ("zth", "Zt", "Z_t", "gate_midpoint"),
    "zs": ("zs", "Zs", "Z_s", "gate_slope"),
    "eps": ("eps", "epsilon"),
    "eps_middle": ("eps_middle", "epsilon_middle"),
    "kbath": ("K_bath_value_middle", "Kbath_middle_mM"),
}

STIM_METRIC_ALIASES = {
    "gate_end": ("stim_gate_end", "gate_end", "stim_gate_activation_end"),
    "gate_mean": ("stim_gate_mean", "gate_mean", "stim_gate_activation_mean"),
    "activation": ("stim_dKs_activation_score", "dKs_activation_score", "stim_gate_weighted_by_available"),
    "DF": ("stim_log10_local_uptake_over_spatial_export", "stim_D_F_log10_local_load_over_spatial_export", "D_F_log10_local_load_over_spatial_export"),
    "DI": ("stim_current_log10_kir_over_gap", "stim_D_I_elec_log10_local_current_over_gap_current", "D_I_elec_log10_local_current_over_gap_current"),
    "lag": ("stim_lag_dKs_vs_Igap_s", "lag_dKs_vs_Igap_s"),
    "Qkir": ("stim_log10_Q_Kir", "stim_I_kir_abs", "I_kir_abs"),
    "Qgap": ("stim_log10_Q_gap_electrical", "stim_I_gap_abs", "I_gap_abs"),
    "kir_fraction": ("stim_kir_current_fraction", "kir_current_fraction"),
    "gap_fraction": ("stim_voltage_coupling_fraction", "gap_current_fraction", "voltage_coupling_fraction"),
}
