#!/usr/bin/env python3
from __future__ import annotations
import argparse,json
from pathlib import Path

from stage33.config import Stage33Config
from stage33.realized_core import adopt_realized_core, build_source_atlas_data
from stage33.classifier import calibrate_classifier
from stage33.manifold import run_edge_interpolation_audit
from stage33.operators import build_previous_screen_prior, run_operator_screen, postprocess_screen
from stage33.discovery import run_sobol_convergence, run_refinement, postprocess_final_discovery, run_operator_basins
from stage33.crossvalidation import run_crossvalidated_operator_selection
from stage33.realized_confirmation import run_primary_operator_controls, audit_backup_core_structural, run_backup_operator_challenge, finalize_pipeline2_handoff
from stage33.confirmation import run_fim_null_robustness
from stage33.sequential import run_sequential_barium
from stage33.realized_plots import plot_realized_core

STAGES=['adopt','atlas','classifier','manifold','prior','convergence','pilot-screen','pilot-postprocess','pilot-refine','pilot-final','full-screen','full-postprocess','full-refine','full-final','crossvalidation','basins','controls','fim-null','sequential','backup-audit','backup-challenge','handoff','figures']


def main():
    ap=argparse.ArgumentParser(description='Stage 3.3.5 realized-Core, high-resolution cross-validated operator continuation.')
    ap.add_argument('--config',required=True)
    ap.add_argument('--start-at',choices=STAGES,default='adopt')
    ap.add_argument('--through',choices=STAGES,default='figures')
    ap.add_argument('--resume',action='store_true')
    ap.add_argument('--max-convergence-budget',type=int,default=1024,choices=[64,128,256,512,1024])
    ap.add_argument('--approve-expensive-search',action='store_true')
    ap.add_argument('--approve-backup-challenge',action='store_true')
    ap.add_argument('--backup-limit',type=int)
    a=ap.parse_args(); cfg=Stage33Config.load(a.config)
    if not cfg.realized_core_mode: raise RuntimeError('Use configure_stage33_realized_core.py first; realized_core_mode is false.')
    i0=STAGES.index(a.start_at); i1=STAGES.index(a.through)
    if i0>i1: raise ValueError('--start-at occurs after --through')
    selected=STAGES[i0:i1+1]
    print(json.dumps({'version':'3.3.5-realized-core-crossvalidated','stages':selected,'primary_weighting':'source_equal','lineage':'secondary_sensitivity_only','dimension_total_sobol_points':cfg.realized_core_operator_total_points_by_dimension,'identity_anchor_points_per_family':2,'max_convergence_budget':a.max_convergence_budget},indent=2))
    panel=str(cfg.realized_core_primary_panel)
    for stage in selected:
        print(f'\n=== {stage} ===',flush=True)
        if stage=='adopt': out=adopt_realized_core(cfg,'full')
        elif stage=='atlas': out=build_source_atlas_data(cfg)
        elif stage=='classifier': out=calibrate_classifier(cfg)
        elif stage=='manifold': out=run_edge_interpolation_audit(cfg)
        elif stage=='prior':
            scores,bounds=build_previous_screen_prior(cfg); out={'stage':'prior','n_old_scores':len(scores),'n_focused_bounds':len(bounds)}
        elif stage=='convergence': out=run_sobol_convergence(cfg,resume=a.resume,max_budget=a.max_convergence_budget,panel=panel)
        elif stage=='pilot-screen': out=run_operator_screen(cfg,'pilot',panel,a.resume)
        elif stage=='pilot-postprocess': out=postprocess_screen(cfg,'pilot',panel)
        elif stage=='pilot-refine': out=run_refinement(cfg,'pilot',panel,a.resume)
        elif stage=='pilot-final': out=postprocess_final_discovery(cfg,'pilot',panel)
        elif stage=='full-screen':
            if not a.approve_expensive_search:
                print('STOP_REVIEW_REQUIRED: inspect source atlas, Sobol convergence and pilot operator results before the dimension-dependent full screen.',flush=True); return
            out=run_operator_screen(cfg,'full',panel,a.resume)
        elif stage=='full-postprocess': out=postprocess_screen(cfg,'full',panel)
        elif stage=='full-refine': out=run_refinement(cfg,'full',panel,a.resume)
        elif stage=='full-final': out=postprocess_final_discovery(cfg,'full',panel)
        elif stage=='crossvalidation': out=run_crossvalidated_operator_selection(cfg,'full',panel)
        elif stage=='basins': out=run_operator_basins(cfg,'full',a.resume,panel)
        elif stage=='controls': out=run_primary_operator_controls(cfg,'full',panel)
        elif stage=='fim-null': out=run_fim_null_robustness(cfg,panel=panel)
        elif stage=='sequential': out=run_sequential_barium(cfg,panel)
        elif stage=='backup-audit': out=audit_backup_core_structural(cfg,'full',a.backup_limit)
        elif stage=='backup-challenge':
            if not a.approve_backup_challenge:
                print('STOP_BACKUP_REVIEW_REQUIRED: backups failed one or more strict phenotype-policy gates. They may only be tested after the primary operator is frozen, with no retuning.',flush=True); return
            out=run_backup_operator_challenge(cfg,'full')
        elif stage=='handoff': out=finalize_pipeline2_handoff(cfg)
        elif stage=='figures': out=plot_realized_core(cfg)
        else: raise ValueError(stage)
        print(json.dumps(out,indent=2,default=str),flush=True)

if __name__=='__main__': main()
