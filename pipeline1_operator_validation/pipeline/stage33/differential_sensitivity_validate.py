from __future__ import annotations

from pathlib import Path
import json
import pickle

import numpy as np
import pandas as pd

from .config import Stage33Config
from .differential_sensitivity import DS_VERSION
from .operators import FAMILIES
from .io import read_csv


STAGES = [
    "preflight",
    "rescore",
    "profile-bootstrap",
    "bootstrap-candidates",
    "old-mfa",
    "mfa-ray",
    "bootstrap-targeted",
    "barium-zero",
    "review",
    "figures",
]


def _require(path: Path) -> Path:
    if not path.exists():
        raise FileNotFoundError(path)
    return path


def _json(path: Path) -> dict:
    return json.loads(_require(path).read_text())


def _bool_count(frame: pd.DataFrame, column: str) -> int:
    if column not in frame:
        return 0
    values = frame[column]
    if values.dtype == bool:
        return int(values.fillna(False).sum())
    return int(values.astype(str).str.lower().isin(["true", "1", "1.0", "yes"]).sum())


def validate_differential_sensitivity(cfg: Stage33Config, stage: str) -> dict:
    if stage not in STAGES:
        raise ValueError(stage)
    paths = cfg.ensure_dirs()
    t = paths["tables"]
    result: dict = {"stage": stage, "version": DS_VERSION, "status": "PASS"}

    if stage == "preflight":
        summary = _json(cfg.out / "stage33_ds_preflight_summary.json")
        assert summary["status"] == "PASS"
        assert int(summary["n_checkpoint_files"]) == len(FAMILIES) * int(cfg.operator_sobol_scrambles)
        assert int(summary["n_families"]) == len(FAMILIES)
        assert int(summary["n_scrambles"]) == int(cfg.operator_sobol_scrambles)
        assert sorted(summary["currents_per_source"]) == [len(cfg.currents_na)]
        radius = read_csv(_require(t / "stage33_ds_acceptance_radius_registry.csv"))
        perturb = radius.loc[radius.condition.astype(str).isin(["MFA", "BARIUM"])]
        assert len(perturb) == 2 * 2 * len(cfg.currents_na)
        assert np.isfinite(pd.to_numeric(perturb.acceptance_threshold_cv, errors="coerce")).all()
        result.update(summary)

    elif stage == "rescore":
        summary = _json(cfg.out / "stage33_ds_rescore_summary.json")
        assert summary["status"] == "PASS" and int(summary["n_new_ODE_simulations"]) == 0
        required = [
            "stage33_ds_point_source_profiles.csv.gz",
            "stage33_ds_point_current_phenotype.csv.gz",
            "stage33_ds_point_phenotype_profiles.csv.gz",
            "stage33_ds_H0_preferred_shared_point.csv",
            "stage33_ds_H1_preferred_sampled_direction.csv",
            "stage33_ds_H1_ordered_preferred_sampled_direction.csv",
            "stage33_ds_H2_preferred_same_family.csv",
            "stage33_ds_H3_phenotype_specific_best.csv",
            "stage33_ds_hypothesis_comparison.csv",
            "stage33_ds_candidate_registry.csv",
        ]
        for name in required:
            _require(t / name)
        phenotype = pd.read_csv(t / "stage33_ds_point_phenotype_profiles.csv.gz", low_memory=False)
        assert phenotype.operator_family.nunique() == len(FAMILIES)
        assert phenotype.scramble.nunique() == int(cfg.operator_sobol_scrambles)
        assert set(phenotype.expected_phenotype.astype(str)) == {"DH", "VH"}
        assert set(phenotype.target_condition.astype(str)) == {"MFA", "BARIUM"}
        comparison = read_csv(t / "stage33_ds_hypothesis_comparison.csv")
        expected_h = {
            "H0_IDENTICAL_SHARED_POINT",
            "H1_SHARED_FAMILY_DIRECTION_SEPARATE_MAGNITUDE",
            "H1_ORDERED_VH_MAGNITUDE_LE_DH",
            "H2_SHARED_FAMILY_INDEPENDENT_POINTS",
            "H3_INDEPENDENT_FAMILY_AND_POINT",
        }
        assert expected_h.issubset(set(comparison.hypothesis.astype(str)))
        result.update(summary)

    elif stage == "profile-bootstrap":
        summary = _json(cfg.out / "stage33_ds_joint_profile_bootstrap_run_summary.json")
        assert summary["status"] == "PASS"
        registry_path = _require(t / "stage33_ds_joint_profile_bootstrap.pkl")
        with registry_path.open("rb") as handle:
            payload = pickle.load(handle)
        reps = int(summary["bootstrap_reps"])
        for condition in ["MFA", "BARIUM"]:
            for current in cfg.currents_na:
                for classifier in ["LDA", "QDA"]:
                    assert len(payload[classifier][(condition, int(current), classifier)]) == reps
        result.update(summary)

    elif stage == "bootstrap-candidates":
        summary = _json(cfg.out / "stage33_ds_bootstrap_summary.json")
        assert summary["status"] == "PASS" and int(summary["n_new_ODE_simulations"]) == 0
        profiles = read_csv(_require(t / "stage33_ds_bootstrap_candidate_bootstrap_source_profiles.csv"))
        scores = read_csv(_require(t / "stage33_ds_bootstrap_candidate_bootstrap_phenotype_scores.csv"))
        assert len(profiles) > 0 and len(scores) > 0
        assert set(profiles.classifier.astype(str)) == {"LDA", "QDA"}
        assert set(profiles.profile_weighting.astype(str)) == {"equal_current", "expected_region_cv_radius_reliability"}
        result.update(summary)

    elif stage == "old-mfa":
        summary = _json(cfg.out / "stage33_ds_exact_old_MFA_summary.json")
        assert summary["status"] == "PASS"
        pred = pd.read_csv(_require(t / "stage33_ds_exact_old_MFA_predictions.csv.gz"), low_memory=False)
        n_sources = pred.source_configuration_id.nunique()
        assert len(pred) == n_sources * len(cfg.currents_na)
        assert pred.target_current_na.nunique() == len(cfg.currents_na)
        assert _bool_count(pred, "simulation_ok") == len(pred)
        point = _json(cfg.out / "stage33_ds_exact_old_MFA_point.json")
        assert point["operator_family"] == "rhoAlpha_x_Pkgap_x_kappa"
        assert point["coordinate_source"].startswith("exact_stage32") or "explicitly_approved" in point["coordinate_source"]
        result.update(summary)

    elif stage == "mfa-ray":
        summary = _json(cfg.out / "stage33_ds_MFA_sensitivity_ray_summary.json")
        assert summary["status"] == "PASS"
        points = read_csv(_require(t / "stage33_ds_MFA_sensitivity_ray_points.csv"))
        assert np.isclose(points.sensitivity_lambda.min(), 0.0)
        assert np.isclose(points.sensitivity_lambda.max(), 1.0)
        assert ((points.sensitivity_lambda >= 0) & (points.sensitivity_lambda <= 1)).all()
        pred = pd.read_csv(_require(t / "stage33_ds_MFA_sensitivity_ray_predictions.csv.gz"), low_memory=False)
        assert len(pred) == int(summary["n_lambdas"]) * int(summary["n_sources"]) * len(cfg.currents_na)
        assert _bool_count(pred, "simulation_ok") == len(pred)
        h = read_csv(_require(t / "stage33_ds_MFA_sensitivity_ray_H0_H1_summary.csv"))
        assert {"H0_SAME_DIRECTION_IDENTICAL_MAGNITUDE", "H1_SAME_DIRECTION_DIFFERENT_MAGNITUDE", "H1_ORDERED_VH_MAGNITUDE_LE_DH"}.issubset(set(h.hypothesis.astype(str)))
        ordered = h.loc[h.hypothesis.eq("H1_ORDERED_VH_MAGNITUDE_LE_DH")]
        assert (ordered.lambda_VH <= ordered.lambda_DH + 1e-12).all()
        loso = read_csv(_require(t / "stage33_ds_MFA_sensitivity_ray_LOSO_summary.csv"))
        loco = read_csv(_require(t / "stage33_ds_MFA_sensitivity_ray_LOCO_summary.csv"))
        assert len(loso) > 0 and len(loco) > 0
        result.update(summary)

    elif stage == "bootstrap-targeted":
        summary = _json(cfg.out / "stage33_ds_targeted_bootstrap_summary.json")
        assert summary["status"] == "PASS" and int(summary["n_new_ODE_simulations"]) == 0
        assert len(summary["completed"]) > 0
        for entry in summary["completed"]:
            prefix = entry["output_prefix"]
            _require(t / f"{prefix}_bootstrap_source_profiles.csv")
            _require(t / f"{prefix}_bootstrap_phenotype_scores.csv")
        result.update(summary)

    elif stage == "barium-zero":
        summary = _json(cfg.out / "stage33_ds_BARIUM_zero_sweep_summary.json")
        assert summary["status"] == "PASS"
        points = read_csv(_require(t / "stage33_ds_BARIUM_zero_sweep_points.csv"))
        assert np.isclose(points.gki_sweep_value, 0.0).any()
        assert np.isclose(points.gki_sweep_value, 1e-3).any()
        assert (points.gki_sweep_value >= 0).all()
        pred = pd.read_csv(_require(t / "stage33_ds_BARIUM_zero_sweep_predictions.csv.gz"), low_memory=False)
        assert _bool_count(pred, "simulation_ok") == len(pred)
        _require(t / "stage33_ds_BARIUM_zero_saturation_summary.csv")
        result.update(summary)

    elif stage == "review":
        packet = _json(cfg.out / "stage33_ds_review_packet.json")
        _require(cfg.out / "stage33_ds_review_summary.md")
        assert packet["heavy_search_status"] == "REVIEW_REQUIRED_NOT_AUTOMATICALLY_APPROVED"
        result.update({"heavy_search_status": packet["heavy_search_status"]})

    elif stage == "figures":
        summary = _json(paths["figures"] / "differential_sensitivity_v336" / "figure_summary.json")
        manifest = read_csv(_require(paths["figures"] / "differential_sensitivity_v336" / "figure_manifest.csv"))
        assert summary["status"] == "PASS"
        assert int(summary["n_figures"]) == len(manifest)
        for path in manifest.figure.astype(str):
            _require(Path(path))
        result.update(summary)

    return result
