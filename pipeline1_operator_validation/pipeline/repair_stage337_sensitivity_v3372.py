#!/usr/bin/env python3
from __future__ import annotations
import argparse, json
from pathlib import Path
from stage337.common import load_config
from stage337_v3372_sidecar import repair_secondary_sensitivity


def main() -> int:
    p = argparse.ArgumentParser(description="Repair Stage-3.3.7 secondary sensitivity exports for statsmodels 0.15 without modifying primary scoring.")
    p.add_argument("--config", required=True, type=Path)
    a = p.parse_args()
    cfg, cfg_path, root = load_config(a.config)
    out = repair_secondary_sensitivity(cfg, cfg_path, root)
    print(json.dumps(out, indent=2, default=str))
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
