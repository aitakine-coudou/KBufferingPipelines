#!/usr/bin/env python3
from __future__ import annotations

import argparse
import multiprocessing as mp

from astrodeg.config import PipelineConfig
from astrodeg.pipeline import run


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Run the astrocyte degeneracy-validation pipeline."
    )
    parser.add_argument(
        "--config",
        required=True,
        help="Path to the pipeline JSON configuration.",
    )
    parser.add_argument(
        "--source-script",
        action="append",
        default=[],
        help=(
            "Original source script retained for provenance. "
            "This argument can be supplied multiple times."
        ),
    )
    args = parser.parse_args()

    config = PipelineConfig.load(args.config)
    outputs = run(config, args.source_script)
    print(outputs)


if __name__ == "__main__":
    # Required for safe multiprocessing with the spawn method used by macOS.
    mp.freeze_support()
    main()