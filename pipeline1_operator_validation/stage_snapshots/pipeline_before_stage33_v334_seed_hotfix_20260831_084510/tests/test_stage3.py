from __future__ import annotations

import numpy as np
import pandas as pd

from stage3.config import Stage3Config
from stage3.coordinates import (
    coordinate_value,
    gate_midpoint,
    gate_midpoint_slope,
    set_coordinate,
)
from stage3.distances import greedy_cover, nondominated_mask
from stage3.operators_extended import FAMILIES, apply_operator, family_registry, operator_points_screen
from stage3.pairwise import _combined_interpretation, _thresholds
from stage3.phenotypes import build_phenotype_direction_registry, phenotype_scores, load_phenotype_registry
from stage3.sensitivity import _fim, _select_subset


def sample_row(switch="sigmoid"):
    row = {
        "experiment": "CONTROL", "current_na": 100, "configuration_id": "x",
        "gki": 100.0, "d": 0.5, "pk": 2e-5, "gs": 8.0, "gt": 4.0,
        "w_a": 2000.0, "wo": 1000.0, "eps": 1e-3, "eps_middle": 2.0,
        "K_bath_value_middle": 8.2, "gl_a": 0.1, "Va_s": -90.0,
        "Va_l": -70.0, "ca": 400.0, "switching_function": switch,
        "zth": 20.0, "zs": 0.4, "hill_coefficient": 2.0, "K_d": 5.0,
    }
    return row


def test_effective_coordinate_roundtrips():
    row = sample_row()
    p = set_coordinate(row, "Pkgap", 3e-5)
    assert np.isclose(coordinate_value(p, "Pkgap"), 3e-5)

    a = set_coordinate(row, "alpha_s", coordinate_value(row, "alpha_s") * 0.7)
    assert np.isclose(coordinate_value(a, "alpha_s"), coordinate_value(row, "alpha_s") * 0.7)

    r = set_coordinate(row, "rho_alpha", 0.8)
    assert np.isclose(coordinate_value(r, "rho_alpha"), 0.8)
    assert np.isclose(r["gs"] * r["gt"], row["gs"] * row["gt"])


def test_gate_family_midpoint_and_slope():
    sigmoid = sample_row("sigmoid")
    assert np.isclose(gate_midpoint(sigmoid), 20.0)
    assert np.isclose(gate_midpoint_slope(sigmoid), 0.1)
    s = set_coordinate(sigmoid, "gate_midpoint_slope_per_mM", 0.2)
    assert np.isclose(gate_midpoint_slope(s), 0.2)

    tanh = sample_row("tanh")
    assert np.isclose(gate_midpoint_slope(tanh), 0.2)

    hill = sample_row("hill")
    assert np.isclose(gate_midpoint(hill), 5.0)
    assert np.isclose(gate_midpoint_slope(hill), 0.1)
    h = set_coordinate(hill, "gate_midpoint_slope_per_mM", 0.3)
    assert np.isclose(gate_midpoint_slope(h), 0.3)


def test_operator_registry_and_points(tmp_path):
    cfg = Stage3Config(stage2_results=str(tmp_path), output_dir=str(tmp_path / "out"), operator_sobol_points_pilot=8)
    registry = family_registry(cfg)
    assert len(registry) == 12
    assert registry["operator_family"].nunique() == 12
    family = FAMILIES[2]
    points = operator_points_screen(cfg, family, 8)
    assert {"no_change", "biological_anchor"}.issubset(set(points["operator_point_type"]))
    assert points["Pkgap_factor"].between(*cfg.pkgap_factor_bounds).all()
    assert points["gate_midpoint_shift_mM"].between(*cfg.gate_midpoint_shift_bounds_mM).all()


def test_apply_operator_changes_effective_coordinates():
    row = sample_row()
    point = {
        "Pkgap_factor": 0.5, "alpha_s_factor": 0.5, "rho_alpha_factor": 1.0,
        "gate_midpoint_shift_mM": 10.0, "gate_slope_factor": 0.5,
        "gkir_factor": 0.1,
    }
    out = apply_operator(row, point)
    assert np.isclose(coordinate_value(out, "Pkgap"), coordinate_value(row, "Pkgap") * 0.5)
    assert np.isclose(coordinate_value(out, "alpha_s"), coordinate_value(row, "alpha_s") * 0.5)
    assert np.isclose(coordinate_value(out, "gate_midpoint_mM"), coordinate_value(row, "gate_midpoint_mM") + 10.0)
    assert np.isclose(coordinate_value(out, "gate_midpoint_slope_per_mM"), coordinate_value(row, "gate_midpoint_slope_per_mM") * 0.5)
    assert np.isclose(out["gki"], 10.0)


def test_fim_rank_and_subset():
    rng = np.random.default_rng(1)
    matrix = pd.DataFrame(rng.normal(size=(7, 11)), index=[f"f{i}" for i in range(7)], columns=[f"p{i}" for i in range(11)])
    covariance = np.eye(7)
    eigen, loading, fim = _fim(matrix, covariance)
    assert len(eigen) == 11
    assert np.sum(eigen["eigenvalue"] > 1e-10) <= 7
    selected, rank = _select_subset(matrix, covariance, maximum=7)
    assert len(selected) <= 7
    assert rank <= 7


def test_greedy_cover_and_pareto():
    ids = ["a", "b", "c"]
    distance = np.array([[0, 0.1, 2.0], [0.1, 0, 1.9], [2.0, 1.9, 0]])
    reps, assignment = greedy_cover(ids, distance, radius=0.2)
    assert len(reps) == 2
    assert set(assignment) == set(ids)

    frame = pd.DataFrame({"gain": [1, 2, 1.5], "cost": [2, 2, 1]})
    mask = nondominated_mask(frame, maximize=["gain"], minimize=["cost"])
    assert mask.tolist() == [False, True, True]


def test_augmented_interpretation_labels():
    assert _combined_interpretation(
        "parameter_redundancy_or_practical_nonidentifiability", "parameter_far"
    ) == "parameter_compensation_same_realized_function"
    assert _combined_interpretation(
        "model_internal_functional_degeneracy_candidate_not_cell_level_validated", "parameter_far"
    ) == "strongest_model_internal_functional_degeneracy_candidate"


def test_parameter_threshold_quantiles():
    matrix = np.array([[0.0], [0.1], [1.0], [2.0]])
    near, far = _thresholds(matrix, 0.95, 0.75)
    assert np.isfinite(near) and np.isfinite(far)
    assert far >= near



def test_phenotype_registry_separates_evidence_tiers(tmp_path):
    ensemble = pd.DataFrame([
        {**sample_row(), "configuration_id": "a", "stim_dKs_activation_score": 0.1, "stim_gate_end": 0.1, "stim_lag_dKs_vs_Igap_s": 2.0, "stim_log10_Q_gap_electrical": 0.0, "stim_log10_Q_Kir": 2.0, "stim_voltage_coupling_fraction": 0.1, "stim_kir_current_fraction": 0.8},
        {**sample_row(), "configuration_id": "b", "alpha_dummy": 1, "gs": 12.0, "stim_dKs_activation_score": 0.9, "stim_gate_end": 0.9, "stim_lag_dKs_vs_Igap_s": 0.1, "stim_log10_Q_gap_electrical": 2.0, "stim_log10_Q_Kir": 0.0, "stim_voltage_coupling_fraction": 0.8, "stim_kir_current_fraction": 0.1},
        {**sample_row(), "configuration_id": "c", "gs": 10.0, "stim_dKs_activation_score": 0.5, "stim_gate_end": 0.5, "stim_lag_dKs_vs_Igap_s": 1.0, "stim_log10_Q_gap_electrical": 1.0, "stim_log10_Q_Kir": 1.0, "stim_voltage_coupling_fraction": 0.5, "stim_kir_current_fraction": 0.5},
    ])
    from stage3.coordinates import add_effective_coordinates
    ensemble = add_effective_coordinates(ensemble)
    kiani = pd.DataFrame([
        {"current_na": 100, "measure": "gki", "q33": 80.0, "q67": 120.0},
        {"current_na": 100, "measure": "Pkgap", "q33": 5e-6, "q67": 2e-5},
        {"current_na": 100, "measure": "Ko_pred_peak_depolarization_mV", "q33": 3.0, "q67": 5.0},
        {"current_na": 100, "measure": "Ko_pred_rise_slope_mV_per_s", "q33": 2.0, "q67": 4.0},
    ])
    path = tmp_path / "kiani.csv"
    kiani.to_csv(path, index=False)
    registry = build_phenotype_direction_registry(ensemble, path)
    assert set(registry["evidence_tier"]) == {
        "qualitative_kiani_inspired_direction",
        "model_internal_recruitment_hypothesis",
    }
    registry_path = tmp_path / "registry.csv"
    registry.to_csv(registry_path, index=False)
    score = phenotype_scores(100, ensemble.iloc[0].to_dict(), {
        "Ko_pred_peak_depolarization_mV": 2.0,
        "Ko_pred_rise_slope_mV_per_s": 1.0,
        **ensemble.iloc[0].to_dict(),
    }, load_phenotype_registry(registry_path))
    assert score["DH_n_external_direction_checks"] == 4
    assert score["DH_n_recruitment_hypothesis_checks"] >= 6

