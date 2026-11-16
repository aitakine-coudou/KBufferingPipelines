#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json

from stage3.config import Stage3Config
from stage3.postprocess import postprocess_operator_phase
from stage3.io import ensure_output_tree
from stage3.plots import plot_stage3_operator_results


def main() -> None:
    parser = argparse.ArgumentParser(description="Postprocess Stage 3 operator screen or final adaptive search.")
    parser.add_argument("--config", required=True)
    parser.add_argument("--profile", choices=["pilot", "full"], required=True)
    parser.add_argument("--phase", choices=["screen", "final"], required=True)
    parser.add_argument("--skip-plots", action="store_true")
    args = parser.parse_args()
    cfg = Stage3Config.load(args.config)
    summary = postprocess_operator_phase(cfg, args.profile, args.phase)
    if args.phase == "final" and not args.skip_plots:
        paths = ensure_output_tree(cfg)
        summary["figures"] = [str(p) for p in plot_stage3_operator_results(paths["tables"], paths["figures"], args.profile)]
    print(json.dumps(summary, indent=2, default=str))


if __name__ == "__main__":
    main()
