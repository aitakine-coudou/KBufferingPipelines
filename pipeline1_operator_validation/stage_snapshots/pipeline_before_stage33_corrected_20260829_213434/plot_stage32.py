#!/usr/bin/env python3
from __future__ import annotations

import argparse

from stage31.config import Stage31Config
from stage32.plots import plot_stage32


def main() -> None:
    parser = argparse.ArgumentParser(description="Plot Stage 3.2 shared-operator diagnostics.")
    parser.add_argument("--config", required=True)
    parser.add_argument("--profile", choices=["pilot", "full"], default="full")
    parser.add_argument("--phase", choices=["screen", "final"], default="final")
    args = parser.parse_args()
    figures = plot_stage32(Stage31Config.load(args.config), profile=args.profile, phase=args.phase)
    print(f"Saved {len(figures)} Stage-3.2 figures.")


if __name__ == "__main__":
    main()
