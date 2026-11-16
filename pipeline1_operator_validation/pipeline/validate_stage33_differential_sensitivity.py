#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json

from stage33.config import Stage33Config
from stage33.differential_sensitivity_validate import STAGES, validate_differential_sensitivity


def main() -> None:
    parser = argparse.ArgumentParser(description="Validate Stage 3.3.6 differential-sensitivity outputs")
    parser.add_argument("--config", required=True)
    parser.add_argument("--stage", required=True, choices=STAGES)
    args = parser.parse_args()
    result = validate_differential_sensitivity(Stage33Config.load(args.config), args.stage)
    print(json.dumps(result, indent=2, default=str))


if __name__ == "__main__":
    main()
