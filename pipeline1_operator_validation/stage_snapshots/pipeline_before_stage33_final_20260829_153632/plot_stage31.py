#!/usr/bin/env python3
from __future__ import annotations

import argparse

from stage31.config import Stage31Config
from stage31.plots import plot_stage31


def main() -> None:
    parser = argparse.ArgumentParser(description="Plot Stage 3.1 source-completion diagnostics.")
    parser.add_argument("--config", required=True)
    parser.add_argument("--profile", choices=["pilot", "full"], default="full")
    args = parser.parse_args()
    figures = plot_stage31(Stage31Config.load(args.config), profile=args.profile)
    print(f"Saved {len(figures)} Stage-3.1 figures.")


if __name__ == "__main__":
    main()
