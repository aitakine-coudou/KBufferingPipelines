from __future__ import annotations

from pathlib import Path
import json

import numpy as np
import pandas as pd

from astrodeg.model import ModelOptions, simulate
from stage3.coordinates import add_effective_coordinates, coordinate_value

from stage31.config import Stage31Config
from stage31.enrich import apply_synthesis
from stage31.model_variant import VariantModelOptions, components, row_params, simulate_variant
from stage31.phenotype import add_source_phenotype_scores, mechanistic_mode, post_operator_direction_scores, regional_specificity
from stage32.operators import (
    _combine_checkpoints,
    apply_operator,
    FAMILIES,
    family_registry,
    kir_rectification_probe_ratio,
    operator_points_screen,
)
from stage32.postprocess import shared_point_scores


def sample_row() -> dict:
    return {
        "configuration_id": "sample",
        "db_file": "CONTROL_100nA.db",
        "experiment": "CONTROL",
        "current_na": 100,
        "trial_number": 1,
        "objective": 1.0,
        "eps": 1e-3,
        "eps_middle": 1.0,
        "gki": 10.0,
        "pk": 3e-5,
        "gs": 6.5,
        "gt": 6.0,
        "ca": 400.0,
        "d": 1.0,
        "w_a": 2000.0,
        "wo": 1500.0,
        "wo_middle": 1.0,
        "K_bath_value_middle": 8.2,
        "gl_a": 0.01,
        "Va_s": -90.0,
        "Va_l": -70.0,
        "switching_function": "sigmoid",
        "zth": 0.2,
        "zs": 0.05,
        "hill_coefficient": 2.0,
        "K_d": 1.0,
        "stim_log10_local_uptake_over_spatial_export": 1.0,
        "stim_current_log10_kir_over_gap": 1.0,
        "stim_dKs_activation_score": 0.1,
        "stim_gate_end": 0.1,
        "stim_lag_dKs_vs_Igap_s": 10.0,
        "stim_voltage_coupling_fraction": 0.2,
        "stim_kir_current_fraction": 0.7,
        "stim_log10_Q_gap_electrical": 1.0,
        "stim_log10_Q_Kir": 2.0,
        "Ko_pred_peak_depolarization_mV": 2.0,
        "Ko_pred_rise_slope_mV_per_s": 1.0,
        "pooled_normalized_distance": 0.5,
        "pooled_accepted": True,
        "physical_sanity_pass": True,
        "equilibrium_type": "stable_zero_throughput_equilibrium",
    }


def test_default_variant_matches_core_model():
    row = sample_row()
    core = simulate(row, ModelOptions(), dt_ms=100.0)
    variant = simulate_variant(row, VariantModelOptions(), dt_ms=100.0)
    assert np.max(np.abs(core["state"] - variant["state"])) < 1e-8
    assert np.max(np.abs(core["details"]["IKir"] - variant["details"]["IKir"])) < 1e-8


def test_rectification_changes_current_without_changing_gki():
    row = sample_row()
    p0 = row_params(row, options=VariantModelOptions())
    p1 = row_params(
        row,
        options=VariantModelOptions(
            kir_rectification_slope_mV=9.6,
            kir_rectification_shift_mV=-10.0,
        ),
    )
    state = np.array([-60.0, 1.0, 0.0, 0.0])
    c0 = components(state, 20000.0, p0)
    c1 = components(state, 20000.0, p1)
    assert np.isclose(p0["gkir"], p1["gkir"])
    assert not np.isclose(c0["IKir"], c1["IKir"])


def test_mechanistic_mode_strict_spatial():
    row = {
        "stim_log10_local_uptake_over_spatial_export": -1.0,
        "stim_current_log10_kir_over_gap": -1.0,
    }
    assert mechanistic_mode(row) == "STRICTLY_SPATIAL"


def test_baseline_source_phenotype_is_calculated_pre_perturbation(tmp_path):
    rows = []
    for index, scale in enumerate([0.1, 0.5, 0.9]):
        row = sample_row()
        row.update(
            {
                "configuration_id": str(index),
                "gki": 20.0 - 10.0 * scale,
                "d": 0.5 + scale,
                "pk": 2e-5 + scale * 2e-5,
                "gs": 5.0 + 5.0 * scale,
                "stim_log10_local_uptake_over_spatial_export": 1.0 - 2.0 * scale,
                "stim_current_log10_kir_over_gap": 1.0 - 2.0 * scale,
                "stim_dKs_activation_score": scale,
                "stim_gate_end": scale,
                "stim_lag_dKs_vs_Igap_s": 10.0 - 9.0 * scale,
                "stim_voltage_coupling_fraction": scale,
                "stim_kir_current_fraction": 1.0 - scale,
                "stim_log10_Q_gap_electrical": scale,
                "stim_log10_Q_Kir": 1.0 - scale,
                "Ko_pred_peak_depolarization_mV": scale,
                "Ko_pred_rise_slope_mV_per_s": scale,
            }
        )
        rows.append(row)
    frame = add_effective_coordinates(pd.DataFrame(rows))
    registry_rows = []
    for measure, directions in {
        "gki": ("high", "low"),
        "Pkgap": ("low", "high"),
        "Ko_pred_peak_depolarization_mV": ("low", "high"),
        "Ko_pred_rise_slope_mV_per_s": ("low", "high"),
        "alpha_s": ("low", "high"),
        "stim_dKs_activation_score": ("low", "high"),
        "stim_gate_end": ("low", "high"),
        "stim_lag_dKs_vs_Igap_s": ("high", "low"),
        "stim_log10_Q_gap_electrical": ("low", "high"),
        "stim_log10_Q_Kir": ("high", "low"),
        "stim_voltage_coupling_fraction": ("low", "high"),
        "stim_kir_current_fraction": ("high", "low"),
    }.items():
        values = pd.to_numeric(frame[measure] if measure in frame else frame.apply(lambda r: coordinate_value(r, measure), axis=1))
        registry_rows.append(
            {
                "current_na": 100,
                "measure": measure,
                "q33": values.quantile(1 / 3),
                "q67": values.quantile(2 / 3),
                "DH_direction": directions[0],
                "VH_direction": directions[1],
                "evidence_tier": "qualitative_kiani_inspired_direction" if measure in {"gki", "Pkgap", "Ko_pred_peak_depolarization_mV", "Ko_pred_rise_slope_mV_per_s"} else "model_internal_recruitment_hypothesis",
            }
        )
    path = tmp_path / "registry.csv"
    pd.DataFrame(registry_rows).to_csv(path, index=False)
    scored = add_source_phenotype_scores(frame, path, spatial_readiness_threshold=0.6, vh_proximal_threshold=0.5)
    assert scored.loc[2, "baseline_VH_directional_fraction"] > scored.loc[0, "baseline_VH_directional_fraction"]
    assert scored.loc[2, "baseline_expected_region"] == "VH"


def test_rectification_synthesis_holds_gki_fixed():
    row = sample_row()
    point = {
        "Pkgap_factor": 2.0,
        "alpha_s_factor": 2.0,
        "rho_alpha_factor": 1.0,
        "gate_midpoint_shift_mM": -10.0,
        "gate_slope_factor": 2.0,
        "gki_factor": 1.0,
        "kir_rectification_slope_factor": 0.5,
        "kir_rectification_shift_mV": -5.0,
    }
    out = apply_synthesis(row, point)
    assert np.isclose(out["gki"], row["gki"])
    assert np.isclose(out["kir_rectification_slope_mV"], 9.6)
    assert np.isclose(out["kir_rectification_shift_mV"], -5.0)


def test_regional_specificity_retains_joint_acceptance():
    result = regional_specificity(True, True, 0.7, 0.9, "DH", margin=0.05)
    assert result["expected_region_accepted"]
    assert result["other_region_accepted"]
    assert result["regional_specificity_class"] == "joint_accepted_expected_region_closer"


def test_rectification_operator_can_hold_gki_fixed():
    row = sample_row()
    point = {
        "Pkgap_factor": 0.5,
        "alpha_s_factor": 0.5,
        "rho_alpha_factor": 1.0,
        "gate_midpoint_shift_mM": 10.0,
        "gate_slope_factor": 1.0,
        "gki_factor": 1.0,
        "kir_rectification_slope_factor": 0.5,
        "kir_rectification_shift_mV": -10.0,
    }
    out = apply_operator(row, point)
    assert np.isclose(out["gki"], row["gki"])
    assert np.isclose(out["kir_rectification_slope_mV"], 9.6)


def test_shared_point_score_rewards_both_source_groups():
    frame = pd.DataFrame(
        [
            {
                "configuration_id": "dh",
                "source_current_na": 100,
                "baseline_expected_region": "DH",
                "baseline_source_phenotype": "DH_LIKE",
                "source_origin": "x",
                "source_parent_configuration_id": "dh",
                "target_condition": "MFA",
                "operator_family": "f",
                "operator_phase": "screen",
                "operator_point_id": "p",
                "operator_point_type": "sobol",
                "expected_region_accepted": True,
                "other_region_accepted": False,
                "joint_accepted": False,
                "expected_region_normalized_distance": 0.5,
                "other_region_normalized_distance": 1.5,
                "expected_region_closer": True,
                "regional_closeness_margin": 1.0,
                "regional_specificity_class": "expected_region_specific",
                "post_operator_direction_fraction": 1.0,
                "simulation_ok": True,
                "error": "",
                **{key: value for key, value in {
                    "Pkgap_factor": 0.5, "alpha_s_factor": 0.5, "rho_alpha_factor": 1.0,
                    "gate_midpoint_shift_mM": 0.0, "gate_slope_factor": 1.0, "gki_factor": 1.0,
                    "kir_rectification_slope_factor": 1.0, "kir_rectification_shift_mV": 0.0,
                }.items()},
            },
            {
                "configuration_id": "vh",
                "source_current_na": 100,
                "baseline_expected_region": "VH",
                "baseline_source_phenotype": "VH_LIKE_RECRUITED",
                "source_origin": "x",
                "source_parent_configuration_id": "vh",
                "target_condition": "MFA",
                "operator_family": "f",
                "operator_phase": "screen",
                "operator_point_id": "p",
                "operator_point_type": "sobol",
                "expected_region_accepted": False,
                "other_region_accepted": False,
                "joint_accepted": False,
                "expected_region_normalized_distance": 1.5,
                "other_region_normalized_distance": 1.4,
                "expected_region_closer": False,
                "regional_closeness_margin": -0.1,
                "regional_specificity_class": "neither",
                "post_operator_direction_fraction": 1.0,
                "simulation_ok": True,
                "error": "",
                "Pkgap_factor": 0.5, "alpha_s_factor": 0.5, "rho_alpha_factor": 1.0,
                "gate_midpoint_shift_mM": 0.0, "gate_slope_factor": 1.0, "gki_factor": 1.0,
                "kir_rectification_slope_factor": 1.0, "kir_rectification_shift_mV": 0.0,
            },
        ]
    )
    scores = shared_point_scores(frame)
    assert np.isclose(scores.iloc[0]["DH_expected_pass_fraction"], 1.0)
    assert np.isclose(scores.iloc[0]["VH_expected_pass_fraction"], 0.0)
    assert np.isclose(scores.iloc[0]["balanced_expected_pass_fraction"], 0.0)


def test_post_operator_direction_is_separate_from_baseline_identity():
    base = sample_row()
    transformed = dict(base)
    transformed["pk"] = base["pk"] * 0.5
    output = post_operator_direction_scores(
        base,
        transformed,
        {"stim_log10_Q_gap_electrical": 2.0, "stim_voltage_coupling_fraction": 0.5, "stim_dKs_activation_score": 0.8, "stim_gate_end": 0.8, "stim_lag_dKs_vs_Igap_s": 1.0},
        {"stim_log10_Q_gap_electrical": 1.0, "stim_voltage_coupling_fraction": 0.2, "stim_dKs_activation_score": 0.2, "stim_gate_end": 0.2, "stim_lag_dKs_vs_Igap_s": 2.0},
        "MFA",
    )
    assert output["post_operator_direction_fraction"] > 0.5
    assert "baseline_source_phenotype" not in output


def test_config_roundtrip(tmp_path):
    payload = {
        "stage1_results": str(tmp_path / "s1"),
        "stage2_results": str(tmp_path / "s2"),
        "stage3_results": str(tmp_path / "s3"),
        "output_dir": str(tmp_path / "out"),
    }
    path = tmp_path / "config.json"
    path.write_text(json.dumps(payload))
    cfg = Stage31Config.load(path)
    assert cfg.stage1.name == "s1"
    assert cfg.crossfit_source_conditions == ("MFA",)


def test_operator_checkpoint_combiner_uses_union_schema(tmp_path):
    checkpoint_dir = tmp_path / "checkpoints"
    checkpoint_dir.mkdir()
    first = pd.DataFrame(
        [
            {
                "configuration_id": "a",
                "operator_family": "f1",
                "target_condition": "MFA",
                "baseline_expected_region": "DH",
                "run_profile": "pilot",
                "operator_phase": "screen",
                "simulation_ok": True,
                "delta__gate": -1.0,
            }
        ]
    )
    second = pd.DataFrame(
        [
            {
                "configuration_id": "b",
                "operator_family": "f2",
                "target_condition": "BARIUM",
                "baseline_expected_region": "VH",
                "run_profile": "pilot",
                "operator_phase": "screen",
                "simulation_ok": True,
                "delta__Kir": -2.0,
                "extra_rectification_audit": 3.0,
            }
        ]
    )
    first.to_pickle(checkpoint_dir / "shared_operator_a.pkl.gz", compression="gzip")
    second.to_pickle(checkpoint_dir / "shared_operator_b.pkl.gz", compression="gzip")
    output = tmp_path / "combined.csv.gz"
    n_rows, manifest = _combine_checkpoints(checkpoint_dir, output, "pilot", "screen")
    combined = pd.read_csv(output, low_memory=False)
    assert n_rows == 2
    assert len(manifest) == 2
    assert len(combined) == 2
    assert {"delta__gate", "delta__Kir", "extra_rectification_audit"}.issubset(combined.columns)
    assert combined.loc[combined["configuration_id"].eq("a"), "delta__Kir"].isna().all()
    assert combined.loc[combined["configuration_id"].eq("b"), "delta__gate"].isna().all()



def test_stage32_rectification_required_family_registry(tmp_path):
    cfg_path = tmp_path / "config.json"
    cfg_path.write_text(json.dumps({
        "stage1_results": str(tmp_path / "s1"),
        "stage2_results": str(tmp_path / "s2"),
        "stage3_results": str(tmp_path / "s3"),
        "output_dir": str(tmp_path / "out"),
    }))
    cfg = Stage31Config.load(cfg_path)
    registry = family_registry(cfg)
    assert len(FAMILIES) == 20
    assert len(registry) == 20
    counts = registry["operator_hypothesis_class"].value_counts().to_dict()
    assert counts == {
        "mfa_shared_spatial_primary": 6,
        "barium_rectification_required_test": 6,
        "barium_gki_reduction_test": 6,
        "barium_gki_plus_rectification_test": 2,
    }
    assert "barium_spatial_only_null" not in counts
    rect = registry[registry["operator_hypothesis_class"].eq("barium_rectification_required_test")]
    assert rect["kir_rectification_is_changed"].all()
    assert (~rect["gki_is_changed"]).all()
    combined = registry[registry["operator_hypothesis_class"].eq("barium_gki_plus_rectification_test")]
    assert combined["kir_rectification_is_changed"].all()
    assert combined["gki_is_changed"].all()


def test_stage32_rectification_screen_is_bidirectional_and_anchor_reduces_inward_rectification(tmp_path):
    cfg_path = tmp_path / "config.json"
    cfg_path.write_text(json.dumps({
        "stage1_results": str(tmp_path / "s1"),
        "stage2_results": str(tmp_path / "s2"),
        "stage3_results": str(tmp_path / "s3"),
        "output_dir": str(tmp_path / "out"),
    }))
    cfg = Stage31Config.load(cfg_path)
    assert cfg.operator_kir_rectification_slope_factor_bounds == (0.50, 2.00)
    assert cfg.operator_kir_rectification_shift_bounds_mV == (-30.0, 30.0)
    assert cfg.anchor_kir_rectification_slope_factor == 1.50
    assert cfg.anchor_kir_rectification_shift_mV == 15.0

    nominal_ratio = kir_rectification_probe_ratio(19.2, 0.0)
    anchor_ratio = kir_rectification_probe_ratio(
        19.2 * cfg.anchor_kir_rectification_slope_factor,
        cfg.anchor_kir_rectification_shift_mV,
    )
    assert anchor_ratio < nominal_ratio

    for family in FAMILIES:
        if "rectification" not in family.hypothesis_class:
            continue
        points = operator_points_screen(cfg, family, 64)
        active = points[points["operator_point_type"].eq("sobol")]
        assert active["kir_rectification_slope_factor"].min() < 1.0
        assert active["kir_rectification_slope_factor"].max() > 1.0
        assert active["kir_rectification_shift_mV"].min() < 0.0
        assert active["kir_rectification_shift_mV"].max() > 0.0

        ratios = np.array([
            kir_rectification_probe_ratio(
                19.2 * float(row.kir_rectification_slope_factor),
                float(row.kir_rectification_shift_mV),
            )
            for row in active.itertuples(index=False)
        ])
        assert np.nanmin(ratios) < nominal_ratio
        assert np.nanmax(ratios) > nominal_ratio


def test_rectification_probe_direction_is_auditable():
    nominal = kir_rectification_probe_ratio(19.2, 0.0)
    reduced = kir_rectification_probe_ratio(19.2 * 1.5, 15.0)
    strengthened = kir_rectification_probe_ratio(19.2 * 0.5, -15.0)
    assert reduced < nominal < strengthened

