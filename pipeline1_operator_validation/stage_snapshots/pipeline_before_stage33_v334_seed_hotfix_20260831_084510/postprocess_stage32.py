#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json

from stage31.config import Stage31Config
from stage32.postprocess import postprocess_stage32


def main() -> None:
    parser = argparse.ArgumentParser(description="Postprocess Stage 3.2 shared regional operators.")
    parser.add_argument("--config", required=True)
    parser.add_argument("--profile", choices=["pilot", "full"], required=True)
    parser.add_argument("--phase", choices=["screen", "final"], required=True)
    args = parser.parse_args()
    summary = postprocess_stage32(Stage31Config.load(args.config), profile=args.profile, phase=args.phase)
    print(json.dumps(summary, indent=2, default=str))


if __name__ == "__main__":
    main()
