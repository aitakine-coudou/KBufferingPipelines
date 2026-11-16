from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from stage33.config import Stage33Config
from stage33.enrichment import DH_FAMILIES, evaluate_synthesis_candidate
from stage33.operators import FAMILIES, _select_diverse_seed
from stage33.discovery import confirmatory_registry_from_basins
from stage33.confirmation import _parent_lineage_permutation_null


def cfg(tmp_path: Path) -> Stage33Config:
    return Stage33Config(
        stage2_results=str(tmp_path / "s2"),
        stage3_results=str(tmp_path / "s3"),
        stage31_32_results=str(tmp_path / "s31"),
        output_dir=str(tmp_path / "out"),
    )


def test_publication_config_generator_separates_outputs(tmp_path):
    root = Path(__file__).resolve().parents[1]
    for name in ("s2", "s3", "s31", "results"):
        (tmp_path / name).mkdir()
    heavy = tmp_path / "s31" / "stage32_shared_operator_predictions_full_screen.csv.gz"
    pd.DataFrame({"x": [1]}).to_csv(heavy, index=False, compression="gzip")
    q = tmp_path / "q.json"
    p = tmp_path / "p.json"
    proc = subprocess.run(
        [
            sys.executable,
            str(root / "configure_stage33_final.py"),
            "--pipeline-root",
            str(root),
            "--stage2-results",
            str(tmp_path / "s2"),
            "--stage3-results",
            str(tmp_path / "s3"),
            "--stage31-32-results",
            str(tmp_path / "s31"),
            "--output-parent",
            str(tmp_path / "results"),
            "--quick-config",
            str(q),
            "--publication-config",
            str(p),
        ],
        capture_output=True,
        text=True,
    )
    assert proc.returncode == 0, proc.stdout + proc.stderr
    qcfg = json.loads(q.read_text())
    pcfg = json.loads(p.read_text())
    assert Path(qcfg["output_dir"]).resolve() != Path(pcfg["output_dir"]).resolve()
    assert "quickcheck" in qcfg["output_dir"]
    assert "gate_aware_confirmation" in pcfg["output_dir"]


def test_cross_current_enrichment_challenge_uses_nominal_stimulation(monkeypatch, tmp_path):
    import stage33.enrichment as en

    c = cfg(tmp_path)
    calls = []

    def fake_simulate(params, condition, current, dt):
        calls.append((int(current), params.get("Kbath_middle_mM"), params.get("epsilon_effective_stim")))
        return None, {"stub": True}

    monkeypatch.setattr(en, "simulate_metrics", fake_simulate)
    monkeypatch.setattr(en, "registry_entry", lambda *args, **kwargs: {})
    monkeypatch.setattr(
        en,
        "score_metrics",
        lambda *args, **kwargs: {"accepted": True, "normalized_distance": 0.5, "physical_sanity_pass": True},
    )
    monkeypatch.setattr(
        en,
        "current_mechanism",
        lambda *args, **kwargs: {"gate_end": 0.1, "activation": 0.1, "D_F": 1.0, "D_I": 1.0},
    )
    parent = pd.Series(
        {
            "configuration_id": "p1",
            "gki": 10.0,
            "pk": 1e-4,
            "d": 1.0,
            "gs": 2.0,
            "gt": 2.0,
            "zth": 1.0,
            "zs": 0.2,
            "w_a": 2000.0,
            # Deliberately origin-specific forcing which must NOT leak into 150/175.
            "Kbath_middle_mM": 6.0,
            "epsilon_effective_stim": 1e-3,
        }
    )
    point = pd.Series(
        {
            "synthesis_point_index": 0,
            "Pkgap_factor": 1.0,
            "alpha_s_factor": 1.0,
            "rho_alpha_factor": 1.0,
            "gate_midpoint_shift_mM": 0.0,
            "gate_slope_factor": 1.0,
            "gki_factor": 1.0,
        }
    )
    nominal = {
        150: {"Kbath_middle_mM": 10.1, "epsilon_effective_stim": 0.003, "stimulation_point_id": "n150"},
        175: {"Kbath_middle_mM": 10.5, "epsilon_effective_stim": 0.004, "stimulation_point_id": "n175"},
    }
    out = evaluate_synthesis_candidate(c, {}, parent, DH_FAMILIES[0], point, 50, "DH", nominal)
    assert out["simulation_ok"] is True
    assert calls[0][0] == 50
    assert calls[1] == (150, 10.1, 0.003)
    assert calls[2] == (175, 10.5, 0.004)
    assert out["c150__challenge_stimulation_point_id"] == "n150"
    assert out["c175__challenge_stimulation_point_id"] == "n175"


def test_refinement_seed_selection_enforces_distance_when_available(tmp_path):
    c = cfg(tmp_path)
    c.operator_refinement_seed_min_distance = 0.2
    family = [f for f in FAMILIES if f.name == "alphaS_x_Pkgap"][0]
    ordered = pd.DataFrame(
        [
            {"operator_point_id": "a", "Pkgap_factor": 0.95, "alpha_s_factor": 0.95},
            {"operator_point_id": "b", "Pkgap_factor": 0.90, "alpha_s_factor": 0.90},
            {"operator_point_id": "c", "Pkgap_factor": 0.15, "alpha_s_factor": 0.35},
        ]
    )
    first, _, _ = _select_diverse_seed(c, family, ordered, [])
    second, distance, shortfall = _select_diverse_seed(c, family, ordered, [first])
    assert second["operator_point_id"] == "c"
    assert distance >= c.operator_refinement_seed_min_distance
    assert shortfall is False


def _score_rows(target: str, family: str, point: str, mean: float, q25: float, coverage: int) -> dict:
    return {
        "target_condition": target,
        "operator_family": family,
        "operator_point_id": point,
        "current_coverage_count": coverage,
        "current_balanced_q25": q25,
        "current_balanced_mean": mean,
        "expected_margin_q20": 1.0,
        "expected_margin_mean": 1.0,
        "balanced_expected_pass_fraction": mean,
        "expected_region_specific_fraction": mean,
        "wrong_region_only_fraction": 0.0,
        "median_expected_region_normalized_distance": 0.8,
        "median_post_operator_direction_fraction": 1.0,
        "Pkgap_factor": 0.5,
        "alpha_s_factor": 0.7,
        "rho_alpha_factor": 1.0,
        "gate_midpoint_shift_mM": 0.0,
        "gate_slope_factor": 1.0,
        "gki_factor": 1.0,
    }


def test_confirmatory_registry_rejects_isolated_discovery_winner(tmp_path):
    c = cfg(tmp_path)
    scores = pd.DataFrame(
        [
            _score_rows("MFA", "alphaS_x_Pkgap", "isolated_best", 0.9, 0.9, 6),
            _score_rows("MFA", "alphaS_x_Pkgap", "basin_supported", 0.7, 0.7, 6),
            _score_rows("BARIUM", "alphaS_x_Pkgap_x_gki", "ba_isolated", 0.5, 0.5, 5),
        ]
    )
    basin = pd.DataFrame(
        [
            {
                "target_condition": "MFA",
                "operator_family": "alphaS_x_Pkgap",
                "basin_center_point_id": "basin_supported",
                "basin_robust_fraction": 0.8,
                "basin_success_fraction": 0.8,
                "basin_confirmation_eligible": True,
            },
            {
                "target_condition": "BARIUM",
                "operator_family": "alphaS_x_Pkgap_x_gki",
                "basin_center_point_id": "ba_isolated",
                "basin_robust_fraction": 0.1,
                "basin_success_fraction": 0.1,
                "basin_confirmation_eligible": False,
            },
        ]
    )
    reg = confirmatory_registry_from_basins(c, scores, basin)
    mfa = reg.loc[reg.target_condition.eq("MFA")].iloc[0]
    ba = reg.loc[reg.target_condition.eq("BARIUM")].iloc[0]
    assert mfa.confirmation_eligible
    assert mfa.operator_point_id == "basin_supported"
    assert not ba.confirmation_eligible
    assert ba.confirmation_status == "NO_BASIN_SUPPORTED_OPERATOR"


def test_parent_lineage_permutation_is_parent_level(tmp_path):
    c = cfg(tmp_path)
    c.confirmation_parent_permutation_reps = 6
    rows = []
    for parent, phenotype in [("d1", "DH"), ("d2", "DH"), ("v1", "VH"), ("v2", "VH")]:
        for child in range(2):
            rows.append(
                {
                    "source_configuration_id": f"{parent}_{child}",
                    "parent_configuration_id": parent,
                    "operator_family": "alphaS_x_Pkgap",
                    "operator_point_id": "p",
                    "target_condition": "MFA",
                    "target_current_na": 50,
                    "expected_phenotype": phenotype,
                    "expected_region_accepted": phenotype == "DH",
                    "other_region_accepted": phenotype == "VH",
                    "expected_region_specific": phenotype == "DH",
                    "wrong_region_only": phenotype == "VH",
                    "joint_accepted": False,
                    "simulation_ok": True,
                    "expected_region_normalized_distance": 0.8,
                    "regional_closeness_margin": 0.2,
                    "post_operator_direction_fraction": 1.0,
                    "Pkgap_factor": 0.3,
                    "alpha_s_factor": 0.7,
                    "rho_alpha_factor": 1.0,
                    "gate_midpoint_shift_mM": 0.0,
                    "gate_slope_factor": 1.0,
                    "gki_factor": 1.0,
                    "operator_point_type": "confirm",
                }
            )
    out = _parent_lineage_permutation_null(c, pd.DataFrame(rows))
    assert len(out) > 0
    assert set(out.confirmation_control) == {"parent_lineage_label_permutation"}
    assert out.permutation_rep.nunique() == c.confirmation_parent_permutation_reps
    assert out.n_permuted_parent_lineages.max() <= 4


def test_publication_runner_contract_uses_discovery_panel_size(tmp_path):
    # Import the orchestration module without running it.
    root = Path(__file__).resolve().parents[1]
    sys.path.insert(0, str(root))
    import run_stage33_publication as pub

    c = cfg(tmp_path)
    c.classifier_bootstrap_reps = 1000
    c.operator_sobol_scrambles = 4
    c.operator_sobol_max_power = 9
    contract = pub.publication_config_contract(c)
    assert contract["final_sources"] == 60
    assert contract["discovery_sources"] == 40
    assert contract["confirmation_sources"] == 20
    assert contract["screen_predictions"] == 40 * 6 * 12 * 194
    assert contract["refinement_predictions"] == 40 * 6 * 12 * 32


def test_source_manifold_excludes_confirmation_panel(monkeypatch, tmp_path):
    import stage33.manifold as mf
    c = cfg(tmp_path)
    paths = c.ensure_dirs()
    frozen = pd.DataFrame([
        {"source_configuration_id":"d_disc","analysis_panel":"discovery","expected_phenotype":"DH","gki":10.,"pk":1e-4,"d":1.,"gs":1.,"gt":2.,"zth":1.,"zs":.2,"w_a":2000.},
        {"source_configuration_id":"v_conf","analysis_panel":"confirmation","expected_phenotype":"VH","gki":5.,"pk":2e-4,"d":1.,"gs":2.,"gt":1.,"zth":1.,"zs":.2,"w_a":2000.},
    ])
    frozen.to_csv(paths["tables"] / "stage33_frozen_source_manifest.csv", index=False)
    robust = pd.DataFrame([
        {"configuration_id":"amb","objective":1.0,"base_mode":"BALANCED","gki":7.,"pk":1.5e-4,"d":1.,"gs":1.5,"gt":1.5,"zth":1.,"zs":.2,"w_a":2000.},
    ])
    monkeypatch.setattr(mf, "load_robust_control", lambda _cfg: robust)
    nodes, _ = mf.build_source_graph(c)
    assert "d_disc" in set(nodes.source_configuration_id)
    assert "v_conf" not in set(nodes.source_configuration_id)
    assert "amb" in set(nodes.source_configuration_id)


def test_origin_seed_command_allows_stratum_shortage_for_publication(tmp_path):
    root = Path(__file__).resolve().parents[1]
    sys.path.insert(0, str(root))
    import run_stage33_publication as pub
    config = tmp_path / "config.json"
    config.write_text("{}")
    cmd = pub.cmd_for("origin-seeds", config, resume=False)
    assert "--allow-shortage" in cmd
    vcmd = pub.validator_for("origin-seeds", config)
    assert vcmd is not None and "--allow-shortage" in vcmd


def test_origin_seed_feasibility_allows_per_current_shortage_when_pooled_contract_possible(tmp_path):
    root = Path(__file__).resolve().parents[1]
    sys.path.insert(0, str(root))
    import run_stage33_publication as pub
    c = cfg(tmp_path)
    t = c.out / "tables"
    t.mkdir(parents=True)
    # 36 unique seeds from 12 parents, uneven across origin currents and with shortage in every stratum.
    rows = []
    for i in range(36):
        rows.append({
            "configuration_id": f"s{i}",
            "source_configuration_id": f"s{i}",
            "parent_configuration_id": f"p{i%12}",
            "origin_current_na": [50,75,100,125,150,175][i%6],
        })
    pd.DataFrame(rows).to_csv(t / "stage33_DH_origin_current_seed_library_full.csv", index=False)
    pd.DataFrame([
        {"origin_current_na": cur, "n_eligible": 12, "n_selected": 6, "shortage": 24}
        for cur in [50,75,100,125,150,175]
    ]).to_csv(t / "stage33_DH_origin_current_seed_coverage_full.csv", index=False)
    out = pub.origin_seed_feasibility(c)
    assert out["status"] == "PASS_WITH_ORIGIN_STRATUM_SHORTAGE"
    assert out["feasible_to_attempt_multicurrent_qualification"] is True
    assert out["n_unique_DH_seeds"] == 36
    assert out["n_parent_lineages"] == 12


def test_origin_seed_feasibility_stops_when_final_DH_contract_is_impossible(tmp_path):
    root = Path(__file__).resolve().parents[1]
    sys.path.insert(0, str(root))
    import run_stage33_publication as pub
    c = cfg(tmp_path)
    t = c.out / "tables"
    t.mkdir(parents=True)
    rows = []
    for i in range(20):
        rows.append({
            "configuration_id": f"s{i}",
            "source_configuration_id": f"s{i}",
            "parent_configuration_id": f"p{i%8}",
            "origin_current_na": [50,75,100,125,150,175][i%6],
        })
    pd.DataFrame(rows).to_csv(t / "stage33_DH_origin_current_seed_library_full.csv", index=False)
    pd.DataFrame([
        {"origin_current_na": cur, "n_eligible": 5, "n_selected": 3, "shortage": 27}
        for cur in [50,75,100,125,150,175]
    ]).to_csv(t / "stage33_DH_origin_current_seed_coverage_full.csv", index=False)
    out = pub.origin_seed_feasibility(c)
    assert out["status"] == "STOP_SOURCE_FEASIBILITY"
    assert out["feasible_to_attempt_multicurrent_qualification"] is False
