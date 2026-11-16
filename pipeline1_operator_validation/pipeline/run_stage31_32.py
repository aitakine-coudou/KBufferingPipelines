#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json

from stage31.config import Stage31Config
from stage31.crossfit import run_crossfit
from stage31.enrich import run_enrichment
from stage31.plots import plot_stage31
from stage31.prepare import prepare_stage31
from stage31.selection import select_stage31_sources
from stage31.structural import run_structural_validation
from stage32.operators import run_shared_operators
from stage32.plots import plot_stage32
from stage32.postprocess import postprocess_stage32


STAGES = (
    "prepare",
    "crossfit",
    "enrichment-pilot",
    "structural-pilot",
    "enrichment-full",
    "structural-full",
    "sources",
    "operators-pilot-screen",
    "operators-pilot-refine",
    "operators-full-screen",
    "operators-full-refine",
    "postprocess-pilot-screen",
    "postprocess-pilot-final",
    "postprocess-full-screen",
    "postprocess-full-final",
    "plots",
)


def main() -> None:
    parser = argparse.ArgumentParser(description="Optional orchestrator for Stage 3.1/3.2.")
    parser.add_argument("--config", required=True)
    parser.add_argument("--stage", action="append", choices=STAGES, required=True)
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args()
    cfg = Stage31Config.load(args.config)
    results = []
    for stage in args.stage:
        if stage == "prepare":
            results.append(prepare_stage31(cfg))
        elif stage == "crossfit":
            results.append(run_crossfit(cfg, resume=args.resume))
        elif stage == "enrichment-pilot":
            results.append(run_enrichment(cfg, "pilot", resume=args.resume))
        elif stage == "structural-pilot":
            results.append(run_structural_validation(cfg, "pilot", resume=args.resume))
        elif stage == "enrichment-full":
            results.append(run_enrichment(cfg, "full", resume=args.resume))
        elif stage == "structural-full":
            results.append(run_structural_validation(cfg, "full", resume=args.resume))
        elif stage == "sources":
            results.append(select_stage31_sources(cfg, "full"))
        elif stage == "operators-pilot-screen":
            results.append(run_shared_operators(cfg, "pilot", "screen", resume=args.resume))
        elif stage == "operators-pilot-refine":
            results.append(run_shared_operators(cfg, "pilot", "refine", resume=args.resume))
        elif stage == "operators-full-screen":
            results.append(run_shared_operators(cfg, "full", "screen", resume=args.resume))
        elif stage == "operators-full-refine":
            results.append(run_shared_operators(cfg, "full", "refine", resume=args.resume))
        elif stage == "postprocess-pilot-screen":
            results.append(postprocess_stage32(cfg, "pilot", "screen"))
        elif stage == "postprocess-pilot-final":
            results.append(postprocess_stage32(cfg, "pilot", "final"))
        elif stage == "postprocess-full-screen":
            results.append(postprocess_stage32(cfg, "full", "screen"))
        elif stage == "postprocess-full-final":
            results.append(postprocess_stage32(cfg, "full", "final"))
        elif stage == "plots":
            results.append({"stage31_figures": plot_stage31(cfg), "stage32_figures": plot_stage32(cfg)})
    print(json.dumps(results, indent=2, default=str))


if __name__ == "__main__":
    main()
