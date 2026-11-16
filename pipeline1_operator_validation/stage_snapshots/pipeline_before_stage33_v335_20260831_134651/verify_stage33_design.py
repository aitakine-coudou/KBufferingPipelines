#!/usr/bin/env python3
from __future__ import annotations
import argparse, json
from stage33.config import Stage33Config
from stage33.operators import family_registry

def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--config',required=True); a=ap.parse_args(); cfg=Stage33Config.load(a.config)
    r=family_registry(); assert len(r)==12; assert int(r.target_condition.eq('MFA').sum())==6; assert int(r.target_condition.eq('BARIUM').sum())==6; assert not r.kir_rectification_is_changed.any()
    assert cfg.dh_challenge_currents_na==[150,175]; assert cfg.vh_low_currents_na==[50,75]
    final_sources=2*cfg.final_sources_per_phenotype
    discovery_sources=2*cfg.discovery_sources_per_phenotype
    confirmation_sources=2*cfg.confirmation_sources_per_phenotype
    points=cfg.operator_full_range_points+cfg.operator_prior_focused_points+cfg.operator_identity_and_anchor_points
    screen=discovery_sources*len(cfg.currents_na)*len(r)*points
    refine=discovery_sources*len(cfg.currents_na)*len(r)*cfg.operator_refinement_points
    payload={
        'status':'PASS','n_families':len(r),'MFA_families':6,'BARIUM_families':6,'kir_rectification_changed':False,
        'DH_high_current_gate_challenge':cfg.dh_challenge_currents_na,'VH_low_current_gate_challenge':cfg.vh_low_currents_na,
        'final_unique_sources':final_sources,'source_current_rows':final_sources*len(cfg.currents_na),
        'discovery_sources':discovery_sources,'confirmation_sources':confirmation_sources,
        'operator_points_per_family':points,
        'publication_discovery_screen_predictions':screen,
        'publication_discovery_refinement_predictions':refine,
        'confirmation_source_current_rows':confirmation_sources*len(cfg.currents_na),
        'sobol_scrambles':cfg.operator_sobol_scrambles,
        'sobol_max_budget':2**cfg.operator_sobol_max_power,
        'basin_min_robust_fraction':cfg.operator_basin_min_robust_fraction,
        'parent_lineage_permutation_reps':cfg.confirmation_parent_permutation_reps,
    }
    print(json.dumps(payload,indent=2))

if __name__=='__main__': main()
