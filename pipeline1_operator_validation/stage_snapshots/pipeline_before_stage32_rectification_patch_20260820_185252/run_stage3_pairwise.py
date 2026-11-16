#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
from pathlib import Path

from stage3.config import Stage3Config
from stage3.io import ensure_output_tree
from stage3.pairwise import augment_pairwise
from stage3.plots import plot_control_pairwise_atlas


def main() -> None:
    parser = argparse.ArgumentParser(description="Augment corrected pairwise degeneracy with effective parameter distances.")
    parser.add_argument("--config", required=True)
    parser.add_argument("--skip-plots", action="store_true")
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args()
    cfg = Stage3Config.load(args.config)
    summary = augment_pairwise(cfg, resume=args.resume)
    if not args.skip_plots:
        paths = ensure_output_tree(cfg)
        figures = plot_control_pairwise_atlas(paths["tables"], paths["figures"])
        summary["control_pairwise_figures"] = [str(p) for p in figures]
    print(json.dumps(summary, indent=2, default=str))


if __name__ == "__main__":
    main()
