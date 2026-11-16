#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json

from stage3.config import Stage3Config
from stage3.sensitivity import run_identifiability
from stage3.io import ensure_output_tree
from stage3.plots import plot_stage3_identifiability


def main() -> None:
    parser = argparse.ArgumentParser(description="Run Stage 3 observable and mechanistic sensitivity/FIM analyses.")
    parser.add_argument("--config", required=True)
    parser.add_argument("--limit", type=int, default=None, help="Pilot limit on configurations.")
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--skip-plots", action="store_true")
    args = parser.parse_args()
    cfg = Stage3Config.load(args.config)
    summary = run_identifiability(cfg, limit=args.limit, resume=args.resume)
    if not args.skip_plots:
        paths = ensure_output_tree(cfg)
        summary["figures"] = [str(p) for p in plot_stage3_identifiability(paths["tables"], paths["figures"])]
    print(json.dumps(summary, indent=2, default=str))


if __name__ == "__main__":
    main()
