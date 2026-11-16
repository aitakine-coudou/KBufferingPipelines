from __future__ import annotations

import pickle
from pathlib import Path

import numpy as np
import pandas as pd

from stage33.config import Stage33Config
from stage33.differential_sensitivity import (
    COORDINATES,
    FAMILIES,
    _find_old_mfa_point,
    _ray_point,
    _ray_selection_tables,
    acceptance_radius_table,
    aggregate_phenotype_point_scores,
    aggregate_source_profiles,
    build_hypothesis_tables,
    build_joint_profile_bootstrap_registry,
    preflight_differential_sensitivity,
    rescore_prediction_frame,
)


FEATURES = [
    "peak_depolarization_mV",
    "rise_slope_mV_per_s",
    "rise_tau_s",
    "plateau_slope_mV_per_s",
    "decay_slope_mV_per_s",
    "decay_tau_s",
    "undershoot_magnitude_mV",
]


def cfg(tmp_path: Path, **kwargs) -> Stage33Config:
    stage2 = tmp_path / "stage2"
    stage3 = tmp_path / "stage3"
    stage31 = tmp_path / "stage31_32"
    out = tmp_path / "out"
    for path in [stage2, stage3, stage31, out]:
        path.mkdir(parents=True, exist_ok=True)
    values = dict(
        stage2_results=str(stage2),
        stage3_results=str(stage3),
        stage31_32_results=str(stage31),
        output_dir=str(out),
        realized_core_mode=True,
    )
    values.update(kwargs)
    return Stage33Config(**values)


def registry_entry(center, primary=1.0, cv=2.0):
    center = np.asarray(center, dtype=float)
    return {
        "center": center,
        "cov": np.eye(len(center)),
        "median_imputation": center.copy(),
        "acceptance_threshold_primary": primary,
        "acceptance_threshold_chi": primary,
        "acceptance_threshold_cv": cv,
        "n_cells": 6,
    }


def radius_frame():
    rows = []
    for scope in ["DH", "VH"]:
        rows.append({
            "condition": "MFA",
            "current_na": 50,
            "scope": scope,
            "acceptance_threshold_primary": 1.0,
            "acceptance_threshold_chi": 1.0,
            "acceptance_threshold_cv": 2.0,
            "profile_reliability_weight": 1.0,
        })
    return pd.DataFrame(rows)


def test_rescore_keeps_strict_and_predictive_layers_separate():
    registry = {
        ("MFA", 50, "DH"): registry_entry(np.zeros(7), primary=1.0, cv=2.0),
        ("MFA", 50, "VH"): registry_entry(np.full(7, 5.0), primary=1.0, cv=2.0),
    }
    frame = pd.DataFrame([{
        "target_condition": "MFA",
        "target_current_na": 50,
        "expected_phenotype": "DH",
        "source_configuration_id": "s1",
        "operator_family": "alphaS_x_Pkgap",
        "operator_point_id": "p1",
        "simulation_ok": True,
        "physical_sanity_pass": True,
        **{f"V_{name}": (1.5 if i == 0 else 0.0) for i, name in enumerate(FEATURES)},
    }])
    out = rescore_prediction_frame(frame, registry, radius_frame(), FEATURES)
    assert not bool(out.strict_expected_accepted.iloc[0])
    assert bool(out.predictive_expected_accepted.iloc[0])
    assert bool(out.predictive_expected_specific.iloc[0])
    assert out.registry_loglike_margin.iloc[0] > 0


def test_profile_aggregation_uses_six_current_composite_not_42d_covariance():
    rows = []
    for current in [50, 75, 100, 125, 150, 175]:
        rows.append({
            "operator_family": "alphaS_x_Pkgap",
            "operator_point_id": "p1",
            "target_condition": "MFA",
            "scramble": 0,
            "source_configuration_id": "s1",
            "expected_phenotype": "DH",
            "target_current_na": current,
            "valid_for_profile_score": True,
            "profile_reliability_weight": 1 / 6,
            "registry_loglike_margin": current / 100.0,
            "expected_registry_loglike": -1.0,
            "other_registry_loglike": -2.0,
            "strict_expected_accepted": current <= 125,
            "predictive_expected_accepted": True,
            "strict_expected_specific": current <= 125,
            "predictive_expected_specific": True,
            "strict_wrong_region_only": False,
            "predictive_wrong_region_only": False,
            "strict_joint_accepted": False,
            "predictive_joint_accepted": False,
            "strict_expected_normalized_distance": 0.8,
            "predictive_expected_normalized_distance": 0.4,
        })
    profile = aggregate_source_profiles(pd.DataFrame(rows)).iloc[0]
    assert profile.profile_complete_six_currents
    assert profile.strict_expected_pass_count == 4
    assert profile.predictive_expected_pass_count == 6
    assert np.isclose(profile.equal_current_profile_margin, np.mean([.5, .75, 1, 1.25, 1.5, 1.75]))


def phenotype_row(family: str, point: str, phenotype: str, margin: float, **coordinates):
    row = {
        "operator_family": family,
        "operator_point_id": point,
        "target_condition": "MFA",
        "scramble": 0,
        "expected_phenotype": phenotype,
        "n_sources": 4,
        "n_complete_sources": 4,
        "profile_complete_source_fraction": 1.0,
        "equal_profile_positive_source_fraction": 1.0 if margin > 0 else 0.0,
        "reliability_profile_positive_source_fraction": 1.0 if margin > 0 else 0.0,
        "information_profile_positive_source_fraction": 1.0 if margin > 0 else 0.0,
        "equal_profile_margin_q20": margin,
        "equal_profile_margin_mean": margin,
        "reliability_profile_margin_q20": margin,
        "reliability_profile_margin_mean": margin,
        "information_profile_margin_q20": margin,
        "information_profile_margin_mean": margin,
        "strict_mean_current_pass_fraction": 0.5,
        "predictive_mean_current_pass_fraction": 0.8,
        "strict_6of6_source_fraction": 0.0,
        "predictive_6of6_source_fraction": 0.5,
        "strict_ge4_source_fraction": 0.5,
        "predictive_ge4_source_fraction": 1.0,
        "strict_wrong_region_only_mean_count": 0.0,
        "predictive_wrong_region_only_mean_count": 0.0,
        "median_strict_expected_normalized_distance": 1.1,
        "median_predictive_expected_normalized_distance": 0.7,
    }
    row.update({c: 0.0 if c == "gate_midpoint_shift_mM" else 1.0 for c in COORDINATES})
    row.update(coordinates)
    return row


def test_hypothesis_tables_distinguish_H0_H1_H2_H3(tmp_path):
    c = cfg(tmp_path)
    rows = [
        phenotype_row("rhoAlpha_x_Pkgap", "shared", "DH", 0.2, rho_alpha_factor=.7, Pkgap_factor=.7),
        phenotype_row("rhoAlpha_x_Pkgap", "shared", "VH", -0.1, rho_alpha_factor=.7, Pkgap_factor=.7),
        phenotype_row("rhoAlpha_x_Pkgap", "dh", "DH", 1.0, rho_alpha_factor=.4, Pkgap_factor=.4),
        phenotype_row("rhoAlpha_x_Pkgap", "dh", "VH", -0.2, rho_alpha_factor=.4, Pkgap_factor=.4),
        phenotype_row("rhoAlpha_x_Pkgap", "vh", "DH", -0.2, rho_alpha_factor=.8, Pkgap_factor=.8),
        phenotype_row("rhoAlpha_x_Pkgap", "vh", "VH", 0.9, rho_alpha_factor=.8, Pkgap_factor=.8),
        phenotype_row("alphaS_x_Pkgap", "a_dh", "DH", 0.8, alpha_s_factor=.5, Pkgap_factor=.5),
        phenotype_row("alphaS_x_Pkgap", "a_dh", "VH", -0.2, alpha_s_factor=.5, Pkgap_factor=.5),
        phenotype_row("alphaS_x_Pkgap", "a_vh", "DH", -0.1, alpha_s_factor=.9, Pkgap_factor=.9),
        phenotype_row("alphaS_x_Pkgap", "a_vh", "VH", 1.1, alpha_s_factor=.9, Pkgap_factor=.9),
    ]
    result = build_hypothesis_tables(c, pd.DataFrame(rows), ray_candidate_pool=8, ray_cosine_threshold=.95)
    assert len(result["H0_preferred"]) == 1
    assert len(result["H1_preferred"]) == 1
    assert len(result["H1_ordered_preferred"]) == 1
    assert len(result["H2_preferred"]) == 1
    assert set(result["H3_best"].expected_phenotype) == {"DH", "VH"}
    assert result["H1_ordered_preferred"].iloc[0].VH_over_DH_magnitude <= 1.0 + 1e-12


def test_ray_interpolates_identity_logarithmically():
    endpoint = {
        "Pkgap_factor": 0.1,
        "rho_alpha_factor": 0.25,
        "gate_slope_factor": 0.36,
    }
    family = next(f for f in FAMILIES if f.name == "rhoAlpha_x_Pkgap_x_kappa")
    zero = _ray_point(endpoint, family, 0.0)
    half = _ray_point(endpoint, family, 0.5)
    one = _ray_point(endpoint, family, 1.0)
    assert np.isclose(zero["Pkgap_factor"], 1.0)
    assert np.isclose(half["Pkgap_factor"], np.sqrt(.1))
    assert np.isclose(half["rho_alpha_factor"], .5)
    assert np.isclose(one["gate_slope_factor"], .36)


def test_exact_old_mfa_resolver_requires_real_coordinates(tmp_path):
    c = cfg(tmp_path)
    table = pd.DataFrame([{
        "target_condition": "MFA",
        "operator_family": "rhoAlpha_x_Pkgap_x_kappa",
        "operator_point_id": "old-best",
        "Pkgap_factor": .1126,
        "rho_alpha_factor": .3007,
        "gate_slope_factor": .2920,
    }])
    table.to_csv(c.stage31_32 / "stage32_preferred_shared_operator_full_final.csv", index=False)
    point = _find_old_mfa_point(c)
    assert point["coordinate_source"] == "exact_stage32_saved_preferred_operator"
    assert np.isclose(point["Pkgap_factor"], .1126)
    assert np.isclose(point["rho_alpha_factor"], .3007)
    assert np.isclose(point["gate_slope_factor"], .2920)


def test_joint_bootstrap_resamples_whole_cell_profiles(tmp_path):
    c = cfg(tmp_path, classifier_bootstrap_reps=3)
    rows = []
    rng = np.random.default_rng(4)
    for condition in ["MFA", "BARIUM"]:
        for region, offset in [("DH", 0.0), ("VH", 2.0)]:
            for cell in range(3):
                for current in c.currents_na:
                    rows.append({
                        "condition": condition,
                        "region": region,
                        "cell_id": f"{condition}_{region}_{cell}",
                        "current_na": current,
                        **{name: offset + current / 100.0 + rng.normal(0, .05) for name in FEATURES},
                    })
    pd.DataFrame(rows).to_csv(c.stage2 / "complete_kpump_features_by_cell_sweep.csv", index=False)
    result = build_joint_profile_bootstrap_registry(c, reps=3)
    assert result["bootstrap_reps"] == 3
    with open(c.out / "tables" / "stage33_ds_joint_profile_bootstrap.pkl", "rb") as handle:
        payload = pickle.load(handle)
    for current in c.currents_na:
        assert len(payload["LDA"][("MFA", current, "LDA")]) == 3
        assert payload["LDA"][("MFA", current, "LDA")][1]["replicate"] == 1


def test_preflight_requires_complete_family_scramble_inventory(tmp_path):
    c = cfg(tmp_path, operator_sobol_scrambles=1)
    t = c.out / "tables"
    t.mkdir(parents=True, exist_ok=True)
    sources = pd.DataFrame([
        {"source_configuration_id": "d", "expected_phenotype": "DH"},
        {"source_configuration_id": "v", "expected_phenotype": "VH"},
    ])
    sources.to_csv(t / "stage33_realized_core_source_manifest.csv", index=False)
    profiles = []
    for sid in ["d", "v"]:
        for current in c.currents_na:
            profiles.append({"source_configuration_id": sid, "target_current_na": current, "Kbath_middle_mM": 4.0, "epsilon_effective_stim": .01})
    pd.DataFrame(profiles).to_csv(t / "stage33_frozen_source_current_profiles.csv", index=False)
    pd.DataFrame([{"condition": "MFA", "classifier": "shrinkage_LDA", "cell_id": "x", "expected_region": "DH", "current_na": 50, "expected_margin": 1.0}]).to_csv(t / "stage33_experimental_classifier_LOO.csv", index=False)
    with open(t / "stage33_experimental_classifier_bootstrap.pkl", "wb") as handle:
        pickle.dump({"LDA": {}, "QDA": {}, "feature_names": FEATURES}, handle)
    pd.DataFrame([{"x": 1}]).to_csv(t / "stage33_sobol_convergence_summary.csv", index=False)
    pd.DataFrame([{"x": 1}]).to_csv(t / "stage33_sobol_convergence_winners.csv", index=False)

    reg = {}
    for condition in ["CONTROL", "MFA", "BARIUM"]:
        scopes = ["POOLED"] if condition == "CONTROL" else ["DH", "VH"]
        for current in c.currents_na:
            for scope in scopes:
                reg[(condition, current, scope.lower())] = registry_entry(np.zeros(7), 3.75, 5.0)
    with open(c.stage2 / "complete_uncertainty_registry.pkl", "wb") as handle:
        pickle.dump(reg, handle)

    checkpoint = c.out / "checkpoints" / "sobol_convergence_test"
    checkpoint.mkdir(parents=True)
    for i, family in enumerate(FAMILIES):
        pd.DataFrame([{
            "operator_family": family.name,
            "target_condition": family.target_condition,
            "operator_point_id": f"{family.name}:scr0:0000",
        }]).to_csv(checkpoint / f"job_{i:02d}.csv.gz", index=False, compression="gzip")
    (c.out / "stage33_sobol_convergence_run_summary.json").write_text(
        '{"checkpoint_namespace": "' + str(checkpoint) + '"}'
    )
    result = preflight_differential_sensitivity(c)
    assert result["status"] == "PASS"
    assert result["n_checkpoint_files"] == len(FAMILIES)


def test_targeted_old_mfa_and_ray_are_source_level_not_per_current_tuned(tmp_path, monkeypatch):
    from stage33 import differential_sensitivity as ds

    c = cfg(tmp_path)
    t = c.out / "tables"
    t.mkdir(parents=True, exist_ok=True)
    source_rows = []
    for phenotype, sid in [("DH", "d1"), ("VH", "v1")]:
        source_rows.append({
            "source_configuration_id": sid,
            "expected_phenotype": phenotype,
            "parent_configuration_id": sid,
            "gki": 1.0,
            "d": 1.0,
            "pk": 1.0,
            "gs": 1.0,
            "gt": 1.0,
            "w_a": 2000.0,
            "eps": 0.01,
            "eps_middle": 1.0,
            "zth": 4.0,
            "zs": 1.0,
            "gate_family": "sigmoid",
        })
    pd.DataFrame(source_rows).to_csv(t / "stage33_realized_core_source_manifest.csv", index=False)
    profiles = []
    for sid in ["d1", "v1"]:
        for current in c.currents_na:
            profiles.append({
                "source_configuration_id": sid,
                "target_current_na": current,
                "Kbath_middle_mM": 4.0,
                "epsilon_effective_stim": 0.01,
            })
    pd.DataFrame(profiles).to_csv(t / "stage33_frozen_source_current_profiles.csv", index=False)

    reg = {}
    for condition in ["MFA", "BARIUM"]:
        for current in c.currents_na:
            reg[(condition, current, "dh")] = registry_entry(np.zeros(7), 3.75, 5.0)
            reg[(condition, current, "vh")] = registry_entry(np.full(7, 5.0), 3.75, 8.0)
    with open(c.stage2 / "complete_uncertainty_registry.pkl", "wb") as handle:
        pickle.dump(reg, handle)

    pd.DataFrame([{
        "target_condition": "MFA",
        "operator_family": "rhoAlpha_x_Pkgap_x_kappa",
        "operator_point_id": "old",
        "Pkgap_factor": .1126,
        "rho_alpha_factor": .3007,
        "gate_slope_factor": .2920,
    }]).to_csv(c.stage31_32 / "stage32_preferred_shared_operator_full_final.csv", index=False)

    def fake_simulate(params, experiment, current, dt):
        phenotype = str(params.get("expected_phenotype", "DH"))
        center = 0.0 if phenotype == "DH" else 5.0
        metrics = {
            **{f"V_{name}": center for name in FEATURES},
            "physical_sanity_pass": True,
        }
        return object(), metrics

    monkeypatch.setattr(ds, "simulate_metrics", fake_simulate)
    exact = ds.run_exact_old_mfa_audit(c)
    assert exact["n_predictions"] == 2 * len(c.currents_na)
    assert "design_signature" in exact
    ray = ds.run_mfa_sensitivity_ray(c, lambdas=[0.0, 0.5, 1.0])
    assert ray["n_predictions"] == 3 * 2 * len(c.currents_na)
    points = pd.read_csv(t / "stage33_ds_MFA_sensitivity_ray_points.csv")
    assert points.sensitivity_lambda.tolist() == [0.0, 0.5, 1.0]
    h = pd.read_csv(t / "stage33_ds_MFA_sensitivity_ray_H0_H1_summary.csv")
    assert "H1_ORDERED_VH_MAGNITUDE_LE_DH" in set(h.hypothesis)


def test_barium_zero_sweep_preserves_design_metadata_without_duplicate_suffixes(tmp_path, monkeypatch):
    from stage33 import differential_sensitivity as ds

    c = cfg(tmp_path)
    t = c.out / "tables"
    t.mkdir(parents=True, exist_ok=True)
    sources = []
    for phenotype, sid in [("DH", "d1"), ("VH", "v1")]:
        sources.append({
            "source_configuration_id": sid,
            "expected_phenotype": phenotype,
            "parent_configuration_id": sid,
            "gki": 1.0,
            "d": 1.0,
            "pk": 1.0,
            "gs": 1.0,
            "gt": 1.0,
            "w_a": 2000.0,
            "eps": 0.01,
            "eps_middle": 1.0,
            "zth": 4.0,
            "zs": 1.0,
            "gate_family": "sigmoid",
        })
    pd.DataFrame(sources).to_csv(t / "stage33_realized_core_source_manifest.csv", index=False)
    profiles = [
        {
            "source_configuration_id": sid,
            "target_current_na": current,
            "Kbath_middle_mM": 4.0,
            "epsilon_effective_stim": 0.01,
        }
        for sid in ["d1", "v1"]
        for current in c.currents_na
    ]
    pd.DataFrame(profiles).to_csv(t / "stage33_frozen_source_current_profiles.csv", index=False)

    reg = {}
    for current in c.currents_na:
        reg[("BARIUM", current, "dh")] = registry_entry(np.zeros(7), 3.75, 5.0)
        reg[("BARIUM", current, "vh")] = registry_entry(np.full(7, 5.0), 3.75, 8.0)
    with open(c.stage2 / "complete_uncertainty_registry.pkl", "wb") as handle:
        pickle.dump(reg, handle)

    family = "alphaS_x_Pkgap_x_gki"
    point_id = f"{family}:scr0:0001"
    h0 = pd.DataFrame([{
        "target_condition": "BARIUM",
        "operator_family": family,
        "operator_point_id": point_id,
        "balanced_profile_complete_source_fraction": 1.0,
        "balanced_equal_profile_positive_source_fraction": 0.5,
        "balanced_equal_profile_margin_q20": 0.1,
        "balanced_equal_profile_margin_mean": 0.2,
        "balanced_information_profile_positive_source_fraction": 0.5,
        "balanced_information_profile_margin_q20": 0.1,
        "balanced_information_profile_margin_mean": 0.2,
        "balanced_predictive_ge4_source_fraction": 0.5,
        "balanced_strict_ge4_source_fraction": 0.0,
        "balanced_predictive_mean_current_pass_fraction": 0.5,
        "balanced_strict_mean_current_pass_fraction": 0.0,
        "DH_predictive_wrong_region_only_mean_count": 0.0,
        "VH_predictive_wrong_region_only_mean_count": 0.0,
        "balanced_predictive_wrong_region_only_mean_count": 0.0,
        "balanced_median_predictive_expected_normalized_distance": 0.8,
        "Pkgap_factor": 0.5,
        "alpha_s_factor": 0.5,
        "rho_alpha_factor": 1.0,
        "gate_midpoint_shift_mM": 0.0,
        "gate_slope_factor": 1.0,
        "gki_factor": 0.001,
    }])
    h0.to_csv(t / "stage33_ds_H0_shared_point_by_family.csv", index=False)
    pd.DataFrame(columns=["target_condition", "operator_family", "DH_operator_point_id", "VH_operator_point_id"]).to_csv(
        t / "stage33_ds_H2_same_family_separate_points.csv", index=False
    )
    point_rows = []
    for phenotype in ["DH", "VH"]:
        point_rows.append({
            "target_condition": "BARIUM",
            "operator_family": family,
            "operator_point_id": point_id,
            "scramble": 0,
            "expected_phenotype": phenotype,
            "Pkgap_factor": 0.5,
            "alpha_s_factor": 0.5,
            "rho_alpha_factor": 1.0,
            "gate_midpoint_shift_mM": 0.0,
            "gate_slope_factor": 1.0,
            "gki_factor": 0.001,
        })
    pd.DataFrame(point_rows).to_csv(t / "stage33_ds_point_phenotype_profiles.csv.gz", index=False, compression="gzip")

    def fake_simulate(params, experiment, current, dt):
        phenotype = str(params.get("expected_phenotype", "DH"))
        center = 0.0 if phenotype == "DH" else 5.0
        return object(), {
            **{f"V_{name}": center for name in FEATURES},
            "physical_sanity_pass": True,
        }

    monkeypatch.setattr(ds, "simulate_metrics", fake_simulate)
    result = ds.run_barium_exact_zero_sweep(c, gki_grid=[0.0, 1e-3], top_families=1)
    assert result["n_predictions"] == 2 * 2 * len(c.currents_na)
    scores = pd.read_csv(t / "stage33_ds_BARIUM_zero_sweep_phenotype_scores.csv")
    assert "gki_sweep_value" in scores
    assert "base_role" in scores
    assert not any(col.endswith("_x") or col.endswith("_y") for col in scores.columns)
    assert set(np.round(scores.gki_sweep_value.astype(float), 6)) == {0.0, 0.001}


def test_plotter_accepts_sampled_H1_schema(tmp_path):
    from stage33.differential_sensitivity_plots import plot_differential_sensitivity

    c = cfg(tmp_path)
    t = c.out / "tables"
    t.mkdir(parents=True, exist_ok=True)
    pd.DataFrame([
        {"condition": "MFA", "scope": "DH", "current_na": 50, "acceptance_threshold_primary": 3.7506, "acceptance_threshold_cv": 5.0},
        {"condition": "MFA", "scope": "VH", "current_na": 50, "acceptance_threshold_primary": 3.7506, "acceptance_threshold_cv": 10.0},
    ]).to_csv(t / "stage33_ds_acceptance_radius_registry.csv", index=False)
    pd.DataFrame([{
        "target_condition": "MFA",
        "hypothesis": "H1_SHARED_FAMILY_DIRECTION_SEPARATE_MAGNITUDE",
        "balanced_profile_margin_mean": 0.2,
    }]).to_csv(t / "stage33_ds_hypothesis_comparison.csv", index=False)
    h1 = pd.DataFrame([{
        "target_condition": "MFA",
        "operator_family": "rhoAlpha_x_Pkgap_x_kappa",
        "balanced_equal_profile_margin_mean": 0.2,
        "VH_over_DH_magnitude": 0.5,
    }])
    h1.to_csv(t / "stage33_ds_H1_sampled_shared_direction_by_family.csv", index=False)
    h1.to_csv(t / "stage33_ds_H1_ordered_sampled_direction_by_family.csv", index=False)
    result = plot_differential_sensitivity(c)
    assert result["status"] == "PASS"
    assert result["n_figures"] == 4
