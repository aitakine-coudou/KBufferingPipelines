#!/usr/bin/env python3
from __future__ import annotations
import argparse,json
from pathlib import Path
import pandas as pd


def require(p:Path):
    if not p.exists(): raise FileNotFoundError(p)
    return p

def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--config',required=True); ap.add_argument('--stage',required=True,choices=['adopt','atlas','convergence','pilot','full-final','crossvalidation','basins','controls','fim-null','sequential','backup','handoff','figures']); a=ap.parse_args()
    cfg=json.load(open(a.config)); root=Path(cfg['output_dir']); t=root/'tables'; f=root/'figures'; stage=a.stage; out={'stage':stage,'status':'PASS'}
    if stage=='adopt':
        p=pd.read_csv(require(t/'stage33_realized_core_source_manifest.csv'),low_memory=False); b=pd.read_csv(require(t/'stage33_realized_core_backup_manifest.csv'),low_memory=False)
        out.update(n_primary=p.source_configuration_id.nunique(),n_DH=int(p.expected_phenotype.eq('DH').sum()),n_VH=int(p.expected_phenotype.eq('VH').sum()),n_backup=b.source_configuration_id.nunique(),n_parent_lineages=p.parent_configuration_id.nunique())
        assert out['n_DH']>0 and out['n_VH']>0 and set(p.analysis_panel)=={'primary'}
        assert p.get('lineage_hard_gate_applied',pd.Series(False,index=p.index)).fillna(False).sum()==0
    elif stage=='atlas':
        d=pd.read_csv(require(t/'stage33_realized_core_CONTROL_metrics.csv'),low_memory=False); out.update(n_rows=len(d),n_sources=d.source_configuration_id.nunique()); assert d.groupby('source_configuration_id').size().min()==6
    elif stage=='convergence':
        d=pd.read_csv(require(t/'stage33_sobol_convergence_summary.csv')); out.update(n_rows=len(d),n_scrambles=d.scramble.nunique(),max_budget=int(d.budget.max())); assert d.scramble.nunique()==int(cfg.get('operator_sobol_scrambles',4))
    elif stage=='pilot':
        d=pd.read_csv(require(t/'stage33_operator_scores_pilot_primary_final.csv')); out.update(n_scores=len(d),n_families=d.operator_family.nunique()); assert d.operator_family.nunique()==12
    elif stage=='full-final':
        d=pd.read_csv(require(t/'stage33_operator_scores_full_primary_final.csv')); p=pd.read_csv(require(t/'stage33_preferred_operator_full_primary_final.csv')); out.update(n_scores=len(d),n_families=d.operator_family.nunique(),n_preferred=len(p)); assert d.operator_family.nunique()==12 and len(p)==2 and set(d.primary_weighting)=={'source_equal'}
    elif stage=='crossvalidation':
        d=pd.read_csv(require(t/'stage33_crossvalidated_operator_summary.csv')); s=pd.read_csv(require(t/'stage33_crossvalidated_operator_stability.csv')); out.update(n_summary_rows=len(d),cv_types=sorted(d.cv_type.unique().tolist()),n_stability_rows=len(s)); assert 'leave_one_source_out' in set(d.cv_type) and 'leave_one_current_out' in set(d.cv_type)
    elif stage=='basins':
        d=pd.read_csv(require(t/'stage33_operator_basin_summary.csv')); r=pd.read_csv(require(t/'stage33_confirmatory_operator_registry.csv')); out.update(n_basins=len(d),n_supported=int(r.confirmation_eligible.fillna(False).sum())); assert set(r.target_condition.astype(str).str.upper())=={'MFA','BARIUM'}
    elif stage=='controls':
        d=pd.read_csv(require(t/'stage33_realized_core_operator_control_scores.csv')); p=pd.read_csv(require(t/'stage33_realized_core_source_label_permutation_scores.csv')); out.update(n_scores=len(d),n_permutations=int(p.permutation_rep.nunique()) if len(p) else 0); assert {'frozen_operator','identity','operator_reversal'}.issubset(set(d.confirmation_control)) if len(d) else True
    elif stage=='fim-null':
        d=pd.read_csv(require(t/'stage33_FIM_null_robustness_scores.csv')); out.update(n_scores=len(d))
    elif stage=='sequential':
        s=json.loads(require(root/'stage33_sequential_BARIUM_run_summary.json').read_text()); out.update(run_status=s.get('status','COMPLETED'),best_balanced=s.get('best_balanced_success',0.0))
    elif stage=='backup':
        b=pd.read_csv(require(t/'stage33_realized_core_backup_manifest.csv')); out.update(n_backups=len(b)); audit=t/'stage33_realized_core_backup_structural_audit.csv'; out['audit_exists']=audit.exists()
    elif stage=='handoff':
        s=pd.read_csv(require(t/'pipeline2_stage33_realized_core_source_manifest_final.csv')); c=pd.read_csv(require(t/'pipeline2_stage33_realized_core_source_current_manifest_final.csv')); out.update(n_sources=s.source_configuration_id.nunique(),n_source_current_rows=len(c)); assert out['n_source_current_rows']==6*out['n_sources']
    elif stage=='figures':
        m=pd.read_csv(require(f/'stage33_realized_core_figure_manifest.csv')); missing=[x for x in m.figure if not (f/x).exists()]; assert not missing; out.update(n_figures=len(m))
    print(json.dumps(out,indent=2,default=str))
if __name__=='__main__': main()
