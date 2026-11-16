#!/usr/bin/env python3
from __future__ import annotations
import argparse, json
from pathlib import Path
from stage337.common import load_config, ContractError
from stage337_v3372_sidecar import replay_candidates


def main() -> int:
    p = argparse.ArgumentParser(description="Targeted Stage-3.3.7 membrane time-series QC sidecar. Does not change primary scoring.")
    p.add_argument("--config", required=True, type=Path)
    p.add_argument("--candidate", action="append", default=[], help="Exact candidate_id; may be repeated.")
    p.add_argument("--candidate-file", type=Path, help="Optional CSV with candidate_id column.")
    p.add_argument("--source", action="append", default=[], help="Optional exact source ID; may be repeated.")
    p.add_argument("--only-qc-required", action="store_true")
    p.add_argument("--max-sources", type=int)
    p.add_argument("--resume", action="store_true")
    p.add_argument("--approve-ode", action="store_true")
    a = p.parse_args()
    if not a.approve_ode:
        raise SystemExit("Refusing new simulations: pass --approve-ode explicitly for this visual-QC replay.")
    ids = list(a.candidate)
    if a.candidate_file:
        import pandas as pd
        d = pd.read_csv(a.candidate_file, low_memory=False)
        if "candidate_id" not in d:
            raise SystemExit("candidate file must contain candidate_id")
        ids.extend(d.candidate_id.dropna().astype(str).tolist())
    ids = list(dict.fromkeys(ids))
    if not ids:
        raise SystemExit("Provide at least one --candidate or --candidate-file. This sidecar never auto-selects an operator.")
    cfg, cfg_path, root = load_config(a.config)
    out = replay_candidates(cfg, cfg_path, root, ids, resume=a.resume,
                            source_ids=a.source or None,
                            only_qc_required=a.only_qc_required,
                            max_sources=a.max_sources)
    print(json.dumps(out, indent=2, default=str))
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
