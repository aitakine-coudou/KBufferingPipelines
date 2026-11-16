#!/usr/bin/env python3
from __future__ import annotations
import argparse, json
from stage33.config import Stage33Config
from stage33.differential_sensitivity_plots import plot_differential_sensitivity


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--config', required=True)
    args = ap.parse_args()
    print(json.dumps(plot_differential_sensitivity(Stage33Config.load(args.config)), indent=2, default=str))


if __name__ == '__main__':
    main()
