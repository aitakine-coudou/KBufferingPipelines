#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json

from stage3.config import Stage3Config
from stage3.operators_extended import run_extended_operators


def main() -> None:
    parser = argparse.ArgumentParser(description="Run adaptive Stage 3 gate-aware pharmacology operators.")
    parser.add_argument("--config", required=True)
    parser.add_argument("--profile", choices=["pilot", "full"], required=True)
    parser.add_argument("--phase", choices=["screen", "refine"], required=True)
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--limit-sources", type=int, default=None)
    parser.add_argument("--limit-families", type=int, default=None)
    args = parser.parse_args()
    summary = run_extended_operators(
        Stage3Config.load(args.config),
        profile=args.profile,
        phase=args.phase,
        resume=args.resume,
        limit_sources=args.limit_sources,
        limit_families=args.limit_families,
    )
    print(json.dumps(summary, indent=2, default=str))


if __name__ == "__main__":
    main()
