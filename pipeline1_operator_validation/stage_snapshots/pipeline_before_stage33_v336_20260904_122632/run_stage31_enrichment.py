#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json

from stage31.config import Stage31Config
from stage31.enrich import run_enrichment


def main() -> None:
    parser = argparse.ArgumentParser(description="Run mechanism-directed Stage 3.1 source synthesis.")
    parser.add_argument("--config", required=True)
    parser.add_argument("--profile", choices=["pilot", "full"], required=True)
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--limit-parents", type=int)
    parser.add_argument("--limit-families", type=int)
    args = parser.parse_args()
    summary = run_enrichment(
        Stage31Config.load(args.config),
        profile=args.profile,
        resume=args.resume,
        limit_parents=args.limit_parents,
        limit_families=args.limit_families,
    )
    print(json.dumps(summary, indent=2, default=str))


if __name__ == "__main__":
    main()
