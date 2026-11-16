#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json

from stage3.config import Stage3Config
from stage3.io import ensure_output_tree
from stage3.plots import plot_stage3_source_selection
from stage3.sampling import select_hierarchical_sources


def main() -> None:
    parser = argparse.ArgumentParser(description="Select the 300-source hierarchical CONTROL panel for Stage 3.")
    parser.add_argument("--config", required=True)
    parser.add_argument("--skip-plots", action="store_true")
    args = parser.parse_args()
    cfg = Stage3Config.load(args.config)
    summary = select_hierarchical_sources(cfg)
    if not args.skip_plots:
        paths = ensure_output_tree(cfg)
        summary["figures"] = [str(p) for p in plot_stage3_source_selection(paths["tables"], paths["figures"])]
    print(json.dumps(summary, indent=2, default=str))


if __name__ == "__main__":
    main()
