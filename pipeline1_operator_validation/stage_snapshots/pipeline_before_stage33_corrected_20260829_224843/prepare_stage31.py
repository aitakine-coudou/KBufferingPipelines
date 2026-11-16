#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json

from stage31.config import Stage31Config
from stage31.prepare import prepare_stage31


def main() -> None:
    parser = argparse.ArgumentParser(description="Prepare Stage 3.1 baseline source-phenotype audit.")
    parser.add_argument("--config", required=True)
    args = parser.parse_args()
    summary = prepare_stage31(Stage31Config.load(args.config))
    print(json.dumps(summary, indent=2, default=str))


if __name__ == "__main__":
    main()
