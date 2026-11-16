#!/usr/bin/env python3
"""Apply the frozen Kabeer/acquirer ledger to a freshly scanned cohort manifest.

The scan remains the source of current local file counts and candidate names.
The clarified ledger is the source of cohort inclusion, PXP overrides, date
corrections, protocol policy, source priority, and QC metadata.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

# Shared admission contract in the complementary base engine.
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src"))
from kbuffer_full.ingress import EXPECTED_COUNTS, identities, validate_manifest
import pandas as pd

KEYS = ["Condition", "ZT", "DateCode"]



def norm(df: pd.DataFrame) -> pd.DataFrame:
    return identities(df)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--scanned-manifest", type=Path, required=True)
    ap.add_argument("--clarified-ledger", type=Path, required=True)
    ap.add_argument("--data-root", type=Path, required=True)
    ap.add_argument("--output", type=Path, required=True)
    ap.add_argument("--audit", type=Path, required=True)
    args = ap.parse_args()

    scan = norm(pd.read_csv(args.scanned_manifest, dtype={"DateCode": str}))
    led = validate_manifest(norm(pd.read_csv(args.clarified_ledger, dtype={"DateCode": str})))
    if scan.duplicated(KEYS).any():
        raise SystemExit("STOP: freshly scanned manifest contains duplicate Condition/ZT/DateCode rows")
    if led.duplicated(KEYS).any():
        raise SystemExit("STOP: clarified ledger contains duplicate Condition/ZT/DateCode rows")

    scan_keys = set(map(tuple, scan[KEYS].itertuples(index=False, name=None)))
    ledger_keys = set(map(tuple, led[KEYS].itertuples(index=False, name=None)))
    missing_from_scan = sorted(ledger_keys - scan_keys)
    unledgered_scan = sorted(scan_keys - ledger_keys)
    if missing_from_scan:
        raise SystemExit(
            "STOP: local scan is missing ledger animals. Rerun scan against the updated data root. Missing: "
            + repr(missing_from_scan)
        )
    if unledgered_scan:
        raise SystemExit(
            "STOP: local scan found date folders not adjudicated in the clarified ledger: "
            + repr(unledgered_scan)
        )

    # Preserve live scan inventory/candidate metadata. Only reviewed decisions
    # and analysis policies are taken from the frozen ledger.
    live_scan_cols = {
        "SelectedPXP", "PXPSelectionStatus", "PXPCandidateCount", "PXPCandidates",
        "DATCount", "ABFCount", "RLTCount", "NotebookCount", "NotebookFiles",
        "NotebookQCFlagCount", "NotebookQCFlags", "FilenameRegions",
    }
    decision_cols = [c for c in led.columns if c not in KEYS and c not in live_scan_cols]
    merged = scan.drop(columns=[c for c in decision_cols if c in scan.columns], errors="ignore").merge(
        led[KEYS + decision_cols], on=KEYS, how="left", validate="one_to_one"
    )

    # Make override a real string column and validate every included source path.
    merged["PXPOverride"] = merged.get("PXPOverride", "").astype("string").fillna("")
    merged = validate_manifest(merged)
    root = args.data_root.expanduser().resolve()
    checks = []
    for i, r in merged.iterrows():
        folder = root / str(r["RelativeFolder"])
        final_pxp = str(r.get("FinalPXP", "") or "").strip()
        if not final_pxp:
            final_pxp = str(r.get("PXPOverride", "") or "").strip() or str(r.get("SelectedPXP", "") or "").strip()
        pxp_path = folder / final_pxp if final_pxp else None
        checks.append({
            "Condition": r.Condition, "ZT": int(r.ZT), "DateCode": r.DateCode,
            "Include": bool(r.Include), "Folder": str(folder), "FolderExists": folder.is_dir(),
            "FinalPXP": final_pxp, "FinalPXPExists": bool(pxp_path and pxp_path.is_file()),
            "DATCountLive": len(list(folder.rglob("*.dat"))) + len(list(folder.rglob("*.DAT"))) if folder.is_dir() else 0,
            "ABFCountLive": len(list(folder.rglob("*.abf"))) + len(list(folder.rglob("*.ABF"))) if folder.is_dir() else 0,
        })
    audit = pd.DataFrame(checks)
    blocking = audit[
        audit["Include"] & (
            ~audit["FolderExists"]
            | ((~audit["FinalPXPExists"]) & (audit["DATCountLive"] == 0) & (audit["ABFCountLive"] == 0))
        )
    ]
    if len(blocking):
        args.audit.parent.mkdir(parents=True, exist_ok=True)
        audit.to_csv(args.audit, index=False)
        raise SystemExit("STOP: included rows lack an existing folder and/or every usable data source. See " + str(args.audit))

    # Every automatic PXP ambiguity must have an explicit human override.
    unresolved = merged[
        merged["Include"]
        & merged.get("PXPSelectionStatus", "").astype(str).str.contains("AMBIGUOUS", na=False)
        & merged["PXPOverride"].str.strip().eq("")
    ]
    if len(unresolved):
        raise SystemExit("STOP: unresolved PXP ambiguities remain:\n" + unresolved[KEYS + ["PXPCandidates"]].to_string(index=False))

    actual = merged[merged.Include].groupby(["Condition", "ZT"]).size().to_dict()
    if actual != EXPECTED_COUNTS:
        raise SystemExit(f"STOP: final included counts do not match the frozen cohort. Expected {EXPECTED_COUNTS}; got {actual}")

    args.output.parent.mkdir(parents=True, exist_ok=True)
    merged.to_csv(args.output, index=False)
    args.audit.parent.mkdir(parents=True, exist_ok=True)
    audit.to_csv(args.audit, index=False)
    summary = {
        "Status": "PASS", "Rows": len(merged), "Included": int(merged.Include.sum()),
        "Excluded": int((~merged.Include).sum()), "IncludedByCell": [
            {"Condition": k[0], "ZT": k[1], "N": v} for k, v in sorted(actual.items())
        ], "UnresolvedPXP": 0, "SourcePathFailures": 0,
    }
    args.output.with_suffix(".summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
