#!/usr/bin/env python3
from __future__ import annotations
import argparse,json
from pathlib import Path


def main():
    ap=argparse.ArgumentParser(description='Create the Stage-3.3.5 realized-Core continuation config from the existing publication config.')
    ap.add_argument('--base-config',default='configs/stage33_local_publication.json')
    ap.add_argument('--output-config',default='configs/stage33_local_realized_core.json')
    a=ap.parse_args()
    src=Path(a.base_config); dst=Path(a.output_config)
    if not src.exists(): raise FileNotFoundError(src)
    cfg=json.loads(src.read_text())
    cfg.update({
        'realized_core_mode': True,
        'realized_core_primary_panel': 'primary',
        'realized_core_use_all_strict_eligible': True,
        'realized_core_lineage_hard_gate': False,
        'realized_core_distance_hard_gate': False,
        'realized_core_backup_policy': 'post_freeze_challenge_only',
        'manifold_source_panel': 'primary',
        'operator_primary_weighting': 'source_equal',
        'operator_lineage_sensitivity': True,
        'operator_source_loo': True,
        'operator_current_loo': True,
        'operator_lineage_loo_sensitivity': True,
        'operator_full_range_points': 512,
        'operator_prior_focused_points': 512,
        'realized_core_operator_total_points_by_dimension': {'2':256,'3':512,'4':1024},
        'operator_refinement_points': 64,
        'operator_sobol_max_power': 10,
        'operator_sobol_scrambles': 4,
        'operator_convergence_sources_per_phenotype': 4,
        'operator_basin_jitter_points': 128,
        'operator_basin_top_points_per_family': 2,
        'classifier_bootstrap_reps': 1000,
    })
    dst.parent.mkdir(parents=True,exist_ok=True); dst.write_text(json.dumps(cfg,indent=2))
    print(json.dumps({'status':'PASS','config':str(dst),'output_dir':cfg['output_dir'],'dimension_total_sobol_points':cfg['realized_core_operator_total_points_by_dimension'],'identity_anchor_points_per_family':2,'policy':'strict Core eligibility hard; lineage/distance sensitivity only'},indent=2))
if __name__=='__main__': main()
