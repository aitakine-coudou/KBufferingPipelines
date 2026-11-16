from __future__ import annotations

from pathlib import Path
import json
import numpy as np
import pandas as pd

from .config import Stage33Config
from .io import read_csv
from .operators import family_registry


def _require(path: Path) -> Path:
    if not path.exists():
        raise FileNotFoundError(path)
    return path


def validate(cfg: Stage33Config, stage: str, profile: str = "full", require_zero_failures: bool = False, allow_shortage: bool = False) -> dict:
    t = cfg.out / "tables"
    f = cfg.out / "figures"
    result = {"stage": stage, "profile": profile, "status": "PASS"}

    if stage == "prepare":
        summary = json.loads(_require(cfg.out / "stage33_prepare_summary.json").read_text())
        assert summary["stage2_read_only"] and summary["stage3_read_only"] and summary["stage31_32_read_only"]
        result.update(summary)

    elif stage == "enrichment":
        d = pd.read_csv(_require(t / f"stage33_DH_enrichment_predictions_{profile}.csv.gz"), low_memory=False)
        fail = int((~d.simulation_ok.fillna(False)).sum())
        result.update(n_rows=len(d), n_failures=fail, n_origin_accepted=int(d.origin_current_accepted.fillna(False).sum()))
        if require_zero_failures:
            assert fail == 0

    elif stage == "vh-audit":
        d = read_csv(_require(t / "stage33_VH_low_current_gate_audit_by_source.csv"))
        result.update(n_sources=len(d), n_qualified=int(d.vh_low_current_gate_pass_count.ge(cfg.vh_low_current_required_count).sum()))

    elif stage == "structural":
        dh = read_csv(_require(t / f"stage33_DH_structural_validation_{profile}.csv"))
        dh_errors = int(dh.structural_analysis_error.fillna("").astype(str).str.strip().ne("").sum())
        vh_path = t / f"stage33_VH_structural_validation_{profile}.csv"
        if vh_path.exists():
            vh = read_csv(vh_path)
            vh_errors = int(vh.structural_analysis_error.fillna("").astype(str).str.strip().ne("").sum())
        else:
            vh = pd.DataFrame(columns=["structural_robust_all_five", "structural_analysis_error"])
            vh_errors = 0
        errors = dh_errors + vh_errors
        result.update(
            n_rows=len(dh) + len(vh),
            n_robust=int(dh.structural_robust_all_five.fillna(False).sum()) + int(vh.structural_robust_all_five.fillna(False).sum()),
            n_errors=errors,
            n_DH_rows=len(dh),
            n_DH_robust=int(dh.structural_robust_all_five.fillna(False).sum()),
            n_VH_rows=len(vh),
            n_VH_robust=int(vh.structural_robust_all_five.fillna(False).sum()),
        )
        assert errors == 0

    elif stage == "origin-seeds":
        c = read_csv(_require(t / f"stage33_DH_origin_current_seed_coverage_{profile}.csv"))
        result.update(
            n_origin_strata=int((c.n_selected > 0).sum()),
            n_selected=int(c.n_selected.sum()),
            total_shortage=int(c.shortage.sum()),
        )
        if not allow_shortage:
            assert int(c.shortage.sum()) == 0

    elif stage == "stimulation":
        d = pd.read_csv(_require(t / f"stage33_multicurrent_stimulation_predictions_{profile}.csv.gz"), low_memory=False)
        fail = int((~d.simulation_ok.fillna(False)).sum())
        result.update(n_rows=len(d), n_sources=d.source_configuration_id.nunique(), n_failures=fail)
        assert sorted(d.target_current_na.unique()) == list(cfg.currents_na)
        if require_zero_failures:
            assert fail == 0

    elif stage == "profiles":
        q = read_csv(_require(t / f"stage33_source_multicurrent_qualification_{profile}.csv"))
        result.update(
            n_sources=len(q),
            n_core=int(q.coverage_tier.eq("CORE_6_OF_6").sum()),
            n_gate_policy_pass=int(q.profile_gate_policy_pass.fillna(False).sum()),
        )

    elif stage == "profile-structural":
        q = read_csv(_require(t / f"stage33_source_multicurrent_structural_qualification_{profile}.csv"))
        errors = int(q.profile_structural_error_count.fillna(0).sum())
        result.update(n_sources=len(q), n_all_six=int(q.profile_structural_all_six.fillna(False).sum()), n_errors=errors)
        assert errors == 0

    elif stage == "sources":
        s = read_csv(_require(t / "stage33_frozen_source_manifest.csv"))
        p = read_csv(_require(t / "stage33_frozen_source_current_profiles.csv"))
        result.update(
            n_sources=s.source_configuration_id.nunique(),
            n_profiles=len(p),
            n_DH=int(s.expected_phenotype.eq("DH").sum()),
            n_VH=int(s.expected_phenotype.eq("VH").sum()),
            n_discovery=int(s.analysis_panel.eq("discovery").sum()),
            n_confirmation=int(s.analysis_panel.eq("confirmation").sum()),
        )
        if not allow_shortage:
            assert result["n_sources"] == 60 and result["n_DH"] == 30 and result["n_VH"] == 30 and result["n_profiles"] == 360
            assert result["n_discovery"] == 40 and result["n_confirmation"] == 20
        assert not (set(s.loc[s.analysis_panel.eq("discovery"), "parent_configuration_id"]) & set(s.loc[s.analysis_panel.eq("confirmation"), "parent_configuration_id"]))

    elif stage == "classifier":
        d = read_csv(_require(t / "stage33_experimental_classifier_LOO.csv"))
        thresholds = read_csv(_require(t / "stage33_experimental_classifier_thresholds.csv"))
        result["profile"] = "not_applicable"
        result.update(
            n_rows=len(d),
            n_threshold_rows=len(thresholds),
            LDA_accuracy=float(d.loc[d.classifier.eq("shrinkage_LDA"), "correct"].mean()),
            QDA_accuracy=float(d.loc[d.classifier.eq("shrinkage_QDA"), "correct"].mean()),
        )
        assert len(thresholds) > 0
        assert pd.to_numeric(thresholds.select_dtypes(include=[np.number]).stack(), errors="coerce").notna().any()

    elif stage == "manifold":
        d = read_csv(_require(t / "stage33_source_manifold_edge_summary.csv"))
        detail = read_csv(_require(t / "stage33_source_manifold_interpolation_audit.csv"))
        n_errors = 0
        if "structural_analysis_error" in detail:
            n_errors = int(detail.structural_analysis_error.fillna("").astype(str).str.strip().ne("").sum())
        result.update(
            n_edges=len(d),
            median_acceptance=float(d.CONTROL_accept_fraction.median()) if len(d) else np.nan,
            n_audited_corridors=int(d.get("audited_corridor_pass", pd.Series(False, index=d.index)).fillna(False).sum()) if len(d) else 0,
            n_structural_tests=int(detail.get("structural_tested", pd.Series(False, index=detail.index)).fillna(False).sum()) if len(detail) else 0,
            n_structural_errors=n_errors,
        )
        assert n_errors == 0
        if cfg.manifold_require_structural and len(detail) and detail.get("accepted", pd.Series(False, index=detail.index)).fillna(False).any():
            assert "structural_robust_all_five" in detail

    elif stage == "prior":
        b = read_csv(_require(t / "stage33_operator_focused_bounds.csv"))
        s = read_csv(_require(t / "stage33_previous_screen_prior_scores.csv"))
        result.update(n_bounds=len(b), n_prior_scores=len(s), prior_modes=sorted(set(b.prior_mode.astype(str))) if len(b) else [])
        assert len(b) > 0

    elif stage == "design":
        r = family_registry()
        assert len(r) == 12 and int(r.target_condition.eq("MFA").sum()) == 6 and int(r.target_condition.eq("BARIUM").sum()) == 6 and not r.kir_rectification_is_changed.any()
        result.update(n_families=len(r))

    elif stage == "operators-screen":
        d = pd.read_csv(_require(t / f"stage33_operator_predictions_{profile}_discovery.csv.gz"), low_memory=False)
        fail = int((~d.simulation_ok.fillna(False)).sum())
        result.update(n_rows=len(d), n_failures=fail, n_families=d.operator_family.nunique())
        if require_zero_failures:
            assert fail == 0

    elif stage == "operators-screen-postprocess":
        s = read_csv(_require(t / f"stage33_operator_scores_{profile}_discovery.csv"))
        seeds = read_csv(_require(t / f"stage33_operator_refinement_seeds_{profile}_discovery.csv"))
        result.update(
            n_scores=len(s),
            n_families=s.operator_family.nunique(),
            n_refinement_seeds=len(seeds),
            n_seed_diversity_shortfalls=int(seeds.get("seed_diversity_shortfall", pd.Series(False, index=seeds.index)).fillna(False).sum()),
            n_duplicate_seed_roles=int(seeds.get("seed_duplicate_of_previous", pd.Series(False, index=seeds.index)).fillna(False).sum()),
        )
        assert s.operator_family.nunique() == 12
        assert len(seeds) == 12 * cfg.operator_refinement_seeds_per_family
        assert result["n_duplicate_seed_roles"] == 0

    elif stage == "operators-refine":
        d = pd.read_csv(_require(t / f"stage33_operator_predictions_{profile}_discovery_refine.csv.gz"), low_memory=False)
        fail = int((~d.simulation_ok.fillna(False)).sum()) if len(d) else 0
        result.update(n_rows=len(d), n_failures=fail, n_families=d.operator_family.nunique() if len(d) else 0)
        if require_zero_failures:
            assert fail == 0

    elif stage == "operators-final":
        d = read_csv(_require(t / f"stage33_operator_scores_{profile}_discovery_final.csv"))
        p = read_csv(_require(t / f"stage33_preferred_operator_{profile}_discovery_final.csv"))
        result.update(n_scores=len(d), n_families=d.operator_family.nunique(), n_preferred=len(p))
        assert d.operator_family.nunique() == 12 and len(p) == 2

    elif stage == "convergence":
        d = read_csv(_require(t / "stage33_sobol_convergence_summary.csv"))
        result.update(n_rows=len(d), n_scrambles=d.scramble.nunique(), max_budget=int(d.budget.max()))
        assert d.scramble.nunique() == cfg.operator_sobol_scrambles

    elif stage == "basins":
        d = read_csv(_require(t / "stage33_operator_basin_summary.csv"))
        c = read_csv(_require(t / "stage33_confirmatory_operator_registry.csv"))
        result.update(
            n_basins=len(d),
            n_families=d.operator_family.nunique() if len(d) else 0,
            n_confirmation_eligible_basins=int(d.get("basin_confirmation_eligible", pd.Series(False, index=d.index)).fillna(False).sum()) if len(d) else 0,
            n_confirmation_eligible_targets=int(c.get("confirmation_eligible", pd.Series(False, index=c.index)).fillna(False).sum()) if len(c) else 0,
        )
        assert set(c.target_condition.astype(str).str.upper()) == {"MFA", "BARIUM"}

    elif stage == "confirmation":
        registry = read_csv(_require(t / "stage33_confirmatory_operator_registry.csv"))
        eligible_targets = int(registry.confirmation_eligible.fillna(False).sum())
        score_path = _require(t / "stage33_locked_confirmation_scores.csv")
        d = read_csv(score_path)
        parent_perm = read_csv(_require(t / "stage33_parent_lineage_permutation_scores.csv"))
        result.update(
            n_scores=len(d),
            n_controls=d.confirmation_control.nunique() if len(d) else 0,
            n_basin_supported_targets=eligible_targets,
            n_parent_lineage_permutation_scores=len(parent_perm),
        )
        if eligible_targets:
            assert {"frozen_operator", "identity", "operator_reversal", "phenotype_label_permutation"}.issubset(set(d.confirmation_control))
            if cfg.confirmation_parent_permutation_reps > 0:
                assert len(parent_perm) > 0

    elif stage == "fim-null":
        summary = json.loads(_require(cfg.out / "stage33_FIM_null_robustness_summary.json").read_text())
        detail = pd.read_csv(_require(t / "stage33_FIM_null_robustness_predictions.csv.gz"), low_memory=False)
        scores = read_csv(_require(t / "stage33_FIM_null_robustness_scores.csv"))
        result.update(
            n_rows=len(detail),
            n_control_equivalent=int(detail.get("CONTROL_equivalent", pd.Series(False,index=detail.index)).fillna(False).sum()) if len(detail) else 0,
            n_structurally_robust=int(detail.get("structural_robust_all_six", pd.Series(False,index=detail.index)).fillna(False).sum()) if len(detail) else 0,
            n_operator_test_rows=int(detail.get("operator_tested", pd.Series(False,index=detail.index)).fillna(False).sum()) if len(detail) else 0,
            n_scores=len(scores),
        )
        assert int(summary.get("n_rows", len(detail))) == len(detail)

    elif stage == "sequential":
        run_summary = json.loads(_require(cfg.out / "stage33_sequential_BARIUM_run_summary.json").read_text())
        d = read_csv(_require(t / "stage33_sequential_MFA_then_BARIUM_summary.csv"))
        if run_summary.get("status") == "SKIPPED_NO_BASIN_SUPPORTED_MFA":
            result.update(status="PASS_SKIPPED_NO_BASIN_SUPPORTED_MFA", n_gki_points=0, best_balanced=0.0)
        else:
            result.update(n_gki_points=len(d), best_balanced=float(d.balanced_sequential_success_fraction.max()) if len(d) else 0.0)

    elif stage == "figures":
        d = read_csv(_require(f / "figure_manifest.csv"))
        missing = [x for x in d.figure if not (f / x).exists()]
        assert not missing
        result.update(n_figures=len(d))

    else:
        raise ValueError(stage)
    return result
