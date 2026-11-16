#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json

from stage3.config import Stage3Config
from stage3.prepare import prepare_stage3


def main() -> None:
    parser = argparse.ArgumentParser(description="Prepare the read-only Stage 3 extension.")
    parser.add_argument("--config", required=True)
    args = parser.parse_args()
    summary = prepare_stage3(Stage3Config.load(args.config))
    print(json.dumps(summary, indent=2, default=str))


if __name__ == "__main__":
    main()
