#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json

from stage31.config import Stage31Config
from stage32.operators import run_shared_operators


def main() -> None:
    parser = argparse.ArgumentParser(description="Run Stage 3.2 shared regional operators.")
    parser.add_argument("--config", required=True)
    parser.add_argument("--profile", choices=["pilot", "full"], required=True)
    parser.add_argument("--phase", choices=["screen", "refine"], required=True)
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--limit-sources", type=int)
    parser.add_argument("--limit-families", type=int)
    args = parser.parse_args()
    summary = run_shared_operators(
        Stage31Config.load(args.config),
        profile=args.profile,
        phase=args.phase,
        resume=args.resume,
        limit_sources=args.limit_sources,
        limit_families=args.limit_families,
    )
    print(json.dumps(summary, indent=2, default=str))


if __name__ == "__main__":
    main()
