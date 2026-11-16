#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json

from stage3.config import Stage3Config
from stage3.io import ensure_output_tree
from stage3.pairwise import augment_pairwise
from stage3.plots import plot_control_pairwise_atlas, plot_stage3_identifiability, plot_stage3_operator_results, plot_stage3_source_selection
from stage3.postprocess import postprocess_operator_phase
from stage3.prepare import prepare_stage3
from stage3.sampling import select_hierarchical_sources
from stage3.sensitivity import run_identifiability
from stage3.operators_extended import run_extended_operators


def main() -> None:
    parser = argparse.ArgumentParser(description="Orchestrate the read-only Stage 3 extension.")
    parser.add_argument("--config", required=True)
    parser.add_argument("--stage", action="append", required=True, choices=[
        "prepare", "identifiability", "pairwise", "sources",
        "operator-screen", "postprocess-screen", "operator-refine", "postprocess-final",
    ])
    parser.add_argument("--profile", choices=["pilot", "full"], default="pilot")
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--limit", type=int, default=None)
    args = parser.parse_args()
    cfg = Stage3Config.load(args.config)
    paths = ensure_output_tree(cfg)
    summaries = {}

    for stage in args.stage:
        if stage == "prepare":
            summaries[stage] = prepare_stage3(cfg)
        elif stage == "identifiability":
            summaries[stage] = run_identifiability(cfg, limit=args.limit, resume=args.resume)
            summaries[stage]["figures"] = [str(p) for p in plot_stage3_identifiability(paths["tables"], paths["figures"])]
        elif stage == "pairwise":
            summaries[stage] = augment_pairwise(cfg, resume=args.resume)
            summaries[stage]["figures"] = [str(p) for p in plot_control_pairwise_atlas(paths["tables"], paths["figures"])]
        elif stage == "sources":
            summaries[stage] = select_hierarchical_sources(cfg)
            summaries[stage]["figures"] = [str(p) for p in plot_stage3_source_selection(paths["tables"], paths["figures"])]
        elif stage == "operator-screen":
            summaries[stage] = run_extended_operators(cfg, args.profile, "screen", resume=args.resume)
        elif stage == "postprocess-screen":
            summaries[stage] = postprocess_operator_phase(cfg, args.profile, "screen")
        elif stage == "operator-refine":
            summaries[stage] = run_extended_operators(cfg, args.profile, "refine", resume=args.resume)
        elif stage == "postprocess-final":
            summaries[stage] = postprocess_operator_phase(cfg, args.profile, "final")
            summaries[stage]["figures"] = [str(p) for p in plot_stage3_operator_results(paths["tables"], paths["figures"], args.profile)]

    print(json.dumps(summaries, indent=2, default=str))


if __name__ == "__main__":
    main()
