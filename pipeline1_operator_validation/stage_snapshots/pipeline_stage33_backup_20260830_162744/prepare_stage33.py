#!/usr/bin/env python3
from __future__ import annotations
import argparse, json
import pandas as pd
from stage33.config import Stage33Config
from stage33.provenance import prepare_provenance
from stage33.loaders import load_robust_control, load_stage31_sources
from stage33.operators import family_registry
from stage33.io import atomic_to_csv, atomic_write_json
from stage33.constants import RAW_INTRINSIC_ALIASES


def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--config',required=True); a=ap.parse_args()
    cfg=Stage33Config.load(a.config); paths=cfg.ensure_dirs(); provenance=prepare_provenance(cfg)
    robust=load_robust_control(cfg); stage31=load_stage31_sources(cfg)
    registry_rows=[]
    for conceptual, aliases in RAW_INTRINSIC_ALIASES.items():
        registry_rows.append({"conceptual_coordinate":conceptual,"aliases":"|".join(aliases),"intrinsic_coordinate": conceptual not in {"kbath","eps_middle"},"stimulation_coordinate": conceptual in {"kbath","eps","eps_middle"},"frozen_across_current": conceptual not in {"kbath","eps_middle"}})
    atomic_to_csv(pd.DataFrame(registry_rows),paths['tables']/"stage33_intrinsic_vs_stimulation_coordinate_registry.csv")
    atomic_to_csv(family_registry(),paths['tables']/"stage33_operator_family_registry.csv")
    summary={**provenance,"n_robust_CONTROL":len(robust),"n_existing_stage31_sources":len(stage31),"n_existing_DH":int(stage31.expected_phenotype.eq('DH').sum()),"n_existing_VH":int(stage31.expected_phenotype.str.contains('VH').sum()),"gate_aware_DH_challenge_currents":cfg.dh_challenge_currents_na,"gate_aware_VH_low_currents":cfg.vh_low_currents_na}
    atomic_write_json(summary,cfg.out/"stage33_prepare_summary.json"); print(json.dumps(summary,indent=2,default=str))
if __name__=='__main__': main()
