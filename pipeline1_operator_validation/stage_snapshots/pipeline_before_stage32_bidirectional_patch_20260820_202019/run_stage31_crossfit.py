#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json

from stage31.config import Stage31Config
from stage31.crossfit import run_crossfit


def main() -> None:
    parser = argparse.ArgumentParser(description="Cross-fit current MFA database configurations under the CONTROL protocol.")
    parser.add_argument("--config", required=True)
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--limit-rows", type=int)
    args = parser.parse_args()
    summary = run_crossfit(Stage31Config.load(args.config), resume=args.resume, limit_rows=args.limit_rows)
    print(json.dumps(summary, indent=2, default=str))


if __name__ == "__main__":
    main()
