#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json

from stage31.config import Stage31Config
from stage31.selection import select_stage31_sources


def main() -> None:
    parser = argparse.ArgumentParser(description="Select parameter-diverse DH-like and VH-like Stage 3.1 source libraries.")
    parser.add_argument("--config", required=True)
    parser.add_argument("--profile", choices=["pilot", "full"], default="full")
    args = parser.parse_args()
    summary = select_stage31_sources(Stage31Config.load(args.config), profile=args.profile)
    print(json.dumps(summary, indent=2, default=str))


if __name__ == "__main__":
    main()
