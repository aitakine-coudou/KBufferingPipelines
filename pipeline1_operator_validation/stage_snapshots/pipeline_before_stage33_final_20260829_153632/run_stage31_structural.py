#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json

from stage31.config import Stage31Config
from stage31.structural import run_structural_validation


def main() -> None:
    parser = argparse.ArgumentParser(description="Run five-part structural and NESS validation for new Stage 3.1 candidates.")
    parser.add_argument("--config", required=True)
    parser.add_argument("--profile", choices=["pilot", "full"], required=True)
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--limit", type=int)
    args = parser.parse_args()
    summary = run_structural_validation(
        Stage31Config.load(args.config),
        profile=args.profile,
        resume=args.resume,
        limit=args.limit,
    )
    print(json.dumps(summary, indent=2, default=str))


if __name__ == "__main__":
    main()
