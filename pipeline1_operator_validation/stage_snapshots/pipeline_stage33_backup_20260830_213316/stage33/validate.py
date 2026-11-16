from __future__ import annotations

from pathlib import Path
import json
import pandas as pd

from .config import Stage33Config
from .io import read_csv
from .operators import family_registry


def _require(path: Path) -> Path:
    if not path.exists(): raise FileNotFoundError(path)
    return path


def validate(cfg: Stage33Config, stage: str, profile: str = "full", require_zero_failures: bool = False, allow_shortage: bool = False) -> dict:
    t=cfg.out/'tables'; f=cfg.out/'figures'
    result={'stage':stage,'profile':profile,'status':'PASS'}
    if stage=='prepare':
        summary=json.loads(_require(cfg.out/'stage33_prepare_summary.json').read_text());assert summary['stage2_read_only'] and summary['stage3_read_only'] and summary['stage31_32_read_only'];result.update(summary)
    elif stage=='enrichment':
        d=pd.read_csv(_require(t/f'stage33_DH_enrichment_predictions_{profile}.csv.gz'),low_memory=False);fail=int((~d.simulation_ok.fillna(False)).sum());result.update(n_rows=len(d),n_failures=fail,n_origin_accepted=int(d.origin_current_accepted.fillna(False).sum()));
        if require_zero_failures: assert fail==0
    elif stage=='vh-audit':
        d=read_csv(_require(t/'stage33_VH_low_current_gate_audit_by_source.csv'));result.update(n_sources=len(d),n_qualified=int(d.vh_low_current_gate_pass_count.ge(cfg.vh_low_current_required_count).sum()))
    elif stage=='structural':
        dh=read_csv(_require(t/f'stage33_DH_structural_validation_{profile}.csv'))
        dh_errors=int(dh.structural_analysis_error.fillna('').astype(str).str.strip().ne('').sum())
        vh_path=t/f'stage33_VH_structural_validation_{profile}.csv'
        if vh_path.exists():
            vh=read_csv(vh_path)
            vh_errors=int(vh.structural_analysis_error.fillna('').astype(str).str.strip().ne('').sum())
        else:
            vh=pd.DataFrame(columns=['structural_robust_all_five','structural_analysis_error'])
            vh_errors=0
        errors=dh_errors+vh_errors
        result.update(
            n_rows=len(dh)+len(vh),
            n_robust=int(dh.structural_robust_all_five.fillna(False).sum())+int(vh.structural_robust_all_five.fillna(False).sum()),
            n_errors=errors,
            n_DH_rows=len(dh),
            n_DH_robust=int(dh.structural_robust_all_five.fillna(False).sum()),
            n_VH_rows=len(vh),
            n_VH_robust=int(vh.structural_robust_all_five.fillna(False).sum()),
        )
        assert errors==0
    elif stage=='stimulation':
        d=pd.read_csv(_require(t/f'stage33_multicurrent_stimulation_predictions_{profile}.csv.gz'),low_memory=False);fail=int((~d.simulation_ok.fillna(False)).sum());result.update(n_rows=len(d),n_sources=d.source_configuration_id.nunique(),n_failures=fail);assert sorted(d.target_current_na.unique())==list(cfg.currents_na);
        if require_zero_failures:assert fail==0
    elif stage=='profiles':
        q=read_csv(_require(t/f'stage33_source_multicurrent_qualification_{profile}.csv'));result.update(n_sources=len(q),n_core=int(q.coverage_tier.eq('CORE_6_OF_6').sum()),n_gate_policy_pass=int(q.profile_gate_policy_pass.fillna(False).sum()))
    elif stage=='profile-structural':
        q=read_csv(_require(t/f'stage33_source_multicurrent_structural_qualification_{profile}.csv'));errors=int(q.profile_structural_error_count.fillna(0).sum());result.update(n_sources=len(q),n_all_six=int(q.profile_structural_all_six.fillna(False).sum()),n_errors=errors);assert errors==0
    elif stage=='sources':
        s=read_csv(_require(t/'stage33_frozen_source_manifest.csv'));p=read_csv(_require(t/'stage33_frozen_source_current_profiles.csv'));result.update(n_sources=s.source_configuration_id.nunique(),n_profiles=len(p),n_DH=int(s.expected_phenotype.eq('DH').sum()),n_VH=int(s.expected_phenotype.eq('VH').sum()),n_discovery=int(s.analysis_panel.eq('discovery').sum()),n_confirmation=int(s.analysis_panel.eq('confirmation').sum()));
        if not allow_shortage:
            assert result['n_sources']==60 and result['n_DH']==30 and result['n_VH']==30 and result['n_profiles']==360
        assert not(set(s.loc[s.analysis_panel.eq('discovery'),'parent_configuration_id']) & set(s.loc[s.analysis_panel.eq('confirmation'),'parent_configuration_id']))
    elif stage=='classifier':
        d=read_csv(_require(t/'stage33_experimental_classifier_LOO.csv'));result.update(n_rows=len(d),LDA_accuracy=float(d.loc[d.classifier.eq('shrinkage_LDA'),'correct'].mean()),QDA_accuracy=float(d.loc[d.classifier.eq('shrinkage_QDA'),'correct'].mean()))
    elif stage=='manifold':
        d=read_csv(_require(t/'stage33_source_manifold_edge_summary.csv'));result.update(n_edges=len(d),median_acceptance=float(d.CONTROL_accept_fraction.median()))
    elif stage=='design':
        r=family_registry();assert len(r)==12 and int(r.target_condition.eq('MFA').sum())==6 and int(r.target_condition.eq('BARIUM').sum())==6 and not r.kir_rectification_is_changed.any();result.update(n_families=len(r))
    elif stage=='operators-screen':
        d=pd.read_csv(_require(t/f'stage33_operator_predictions_{profile}_discovery.csv.gz'),low_memory=False);fail=int((~d.simulation_ok.fillna(False)).sum());result.update(n_rows=len(d),n_failures=fail,n_families=d.operator_family.nunique());
        if require_zero_failures:assert fail==0
    elif stage=='operators-final':
        d=read_csv(_require(t/f'stage33_operator_scores_{profile}_discovery_final.csv'));p=read_csv(_require(t/f'stage33_preferred_operator_{profile}_discovery_final.csv'));result.update(n_scores=len(d),n_families=d.operator_family.nunique(),n_preferred=len(p));assert d.operator_family.nunique()==12 and len(p)==2
    elif stage=='convergence':
        d=read_csv(_require(t/'stage33_sobol_convergence_summary.csv'));result.update(n_rows=len(d),n_scrambles=d.scramble.nunique(),max_budget=int(d.budget.max()));assert d.scramble.nunique()==cfg.operator_sobol_scrambles
    elif stage=='basins':
        d=read_csv(_require(t/'stage33_operator_basin_summary.csv'));result.update(n_basins=len(d),n_families=d.operator_family.nunique())
    elif stage=='confirmation':
        d=read_csv(_require(t/'stage33_locked_confirmation_scores.csv'));result.update(n_scores=len(d),n_controls=d.confirmation_control.nunique());assert {'frozen_operator','identity','operator_reversal','phenotype_label_permutation'}.issubset(set(d.confirmation_control))
    elif stage=='sequential':
        d=read_csv(_require(t/'stage33_sequential_MFA_then_BARIUM_summary.csv'));result.update(n_gki_points=len(d),best_balanced=float(d.balanced_sequential_success_fraction.max()))
    elif stage=='figures':
        d=read_csv(_require(f/'figure_manifest.csv'));missing=[x for x in d.figure if not (f/x).exists()];assert not missing;result.update(n_figures=len(d))
    else: raise ValueError(stage)
    return result
