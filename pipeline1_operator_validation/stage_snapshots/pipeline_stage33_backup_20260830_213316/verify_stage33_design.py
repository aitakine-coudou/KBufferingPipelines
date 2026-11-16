#!/usr/bin/env python3
from __future__ import annotations
import argparse,json
from stage33.config import Stage33Config
from stage33.operators import family_registry

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--config',required=True);a=ap.parse_args();cfg=Stage33Config.load(a.config);r=family_registry();assert len(r)==12;assert r.target_condition.eq('MFA').sum()==6;assert r.target_condition.eq('BARIUM').sum()==6;assert not r.kir_rectification_is_changed.any();assert cfg.dh_challenge_currents_na==[150,175];assert cfg.vh_low_currents_na==[50,75];screen=60*6*12*(cfg.operator_full_range_points+cfg.operator_prior_focused_points+2);refine=60*6*12*cfg.operator_refinement_points;payload={'status':'PASS','n_families':12,'DH_high_current_gate_challenge':cfg.dh_challenge_currents_na,'VH_low_current_gate_challenge':cfg.vh_low_currents_na,'final_unique_sources':60,'source_current_rows':360,'discovery_sources':40,'confirmation_sources':20,'publication_screen_source_current_predictions':screen,'publication_refinement_source_current_predictions':refine};print(json.dumps(payload,indent=2))
if __name__=='__main__':main()
