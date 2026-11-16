#!/usr/bin/env python3
"""Recover per-wave historical K calibration equations and zeroing operations.

The script scans the human-selected PXP with the platform `strings` utility.
It does not use PXP as the primary experimental waveform; it recovers the
calibration/zeroing provenance needed to transform DAT/ABF raw physiology.
"""
from __future__ import annotations

import argparse
import json
import re
import subprocess
from pathlib import Path
import sys

# Shared admission contract in the complementary base engine.
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src"))
from kbuffer_full.ingress import validate_manifest
from kbuffer_full.pipeline import _authoritative_pxp
from typing import Any

import pandas as pd

VERSION = "2026-09-02-calibration-provenance-v2"
NUM = r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?"
KEY_RE = re.compile(r"^(?:root:)?K_(DH|VH)_(2[_\.]?5Hz40s?|5Hz20s?|10Hz10s?|10Hz30s?|100Hz)_([12])\s*=\s*(.+)$", re.I)
ZERO_RE = re.compile(r"(?:root:)?['\"]?(DH|VH)_(2[_\.]?5Hz40s?|5Hz20s?|10Hz10s?|10Hz30s?|100Hz)_([12])_K['\"]?\s*-\=\s*(%s)" % NUM, re.I)


def pid(token: str) -> str:
    t = token.lower().replace(".", "_").replace("s", "")
    return {
        "2_5hz40": "2.5Hz_40s", "5hz20": "5Hz_20s", "10hz10": "10Hz_10s",
        "10hz30": "10Hz_30s", "100hz": "100Hz_1s",
    }[t]


def parse_expression(expr: str) -> dict[str, Any] | None:
    clean = expr.strip().replace("−", "-")
    # Accept only the algebra actually implemented by transform(). Never
    # discard an inner gain/offset or combine different source wave names.
    wave = r"(?:root:)?[A-Za-z_][A-Za-z_0-9]*"
    # Igor permits quotes and redundant parentheses around a wave reference.
    # Normalize only those tokens, never parentheses containing arithmetic.
    clean = re.sub(rf"['\"]({wave})['\"]", r"\1", clean)
    clean = re.sub(rf"\(\s*({wave})\s*\)", r"\1", clean)
    # Second-order polynomial: c0 + c1*x + c2*x^2.
    pm = re.fullmatch(rf"\s*({NUM})\s*\+\s*({NUM})\s*\*\s*({wave})\s*\+\s*({NUM})\s*\*\s*\3\s*\^\s*2\s*", clean)
    if pm:
        return {"CalibrationModel": "Polynomial2", "C0": float(pm.group(1)),
                "C1": float(pm.group(2)), "C2": float(pm.group(4)),
                "A": None, "TauV": None, "C": None, "InputWave": pm.group(3)}
    # Standard exponential: A*exp(raw/tau)+C. Clampfit may preserve a negative C.
    em = re.match(rf"^\s*({NUM})\s*\*\s*exp\((.+)\)\s*({NUM})?\s*$", clean, re.I)
    if em:
        A = float(em.group(1)); inner = em.group(2); tail = em.group(3)
        tm = re.fullmatch(rf"\s*({wave})\s*/\s*({NUM})\s*", inner)
        if not tm:
            return None
        return {"CalibrationModel": "ExponentialStandard", "A": A,
                "TauV": float(tm.group(2)), "C": float(tail) if tail else 0.0,
                "C0": None, "C1": None, "C2": None, "InputWave": tm.group(1)}
    return None


def stream_strings(path: Path):
    proc = subprocess.Popen(["strings", "-a", "-n", "4", str(path)], stdout=subprocess.PIPE,
                            stderr=subprocess.PIPE, text=True, errors="replace")
    assert proc.stdout is not None
    for line in proc.stdout:
        yield line.rstrip("\r\n")
    stderr = proc.stderr.read() if proc.stderr else ""
    code = proc.wait()
    if code != 0:
        raise RuntimeError(f"strings failed for {path}: {stderr}")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data-root", type=Path, required=True)
    ap.add_argument("--manifest", type=Path, required=True)
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args(); args.output.mkdir(parents=True, exist_ok=True)
    manifest = validate_manifest(pd.read_csv(args.manifest, dtype={"DateCode": str}))
    manifest = manifest[manifest.Include.fillna(False)].copy()
    eq_rows, zero_rows, statuses, rejected = [], [], [], []
    for _, r in manifest.iterrows():
        pxp, selection_reason, _ = _authoritative_pxp(args.data_root, r.to_dict())
        n_eq = n_zero = 0
        seen_eq = set(); seen_zero = set()
        for line in stream_strings(pxp):
            s = line.strip()
            km = KEY_RE.match(s)
            if km:
                region, token, rep, expr = km.groups()
                parsed = parse_expression(expr)
                key = (region.upper(), pid(token), int(rep), expr)
                if parsed is None:
                    rejected.append({"AnimalID": r.AnimalID, "PXPFile": str(pxp),
                                     "HistoryLine": s, "Reason": "UNSUPPORTED_ALGEBRA_NOT_APPROXIMATED"})
                if parsed and key not in seen_eq:
                    eq_rows.append({
                        "Version": VERSION, "Condition": r.Condition, "ZT": int(r.ZT),
                        "DateCode": str(r.DateCode), "AnimalID": r.AnimalID,
                        "Region": region.upper(), "ProtocolID": pid(token), "Repeat": int(rep),
                        "PXPFile": str(pxp), "Expression": expr, **parsed,
                        "Provenance": "PXP_HISTORY_EXACT_EXPRESSION",
                    })
                    seen_eq.add(key); n_eq += 1
            zm = ZERO_RE.search(s)
            if zm:
                region, token, rep, offset = zm.groups()
                key = (region.upper(), pid(token), int(rep), float(offset))
                if key not in seen_zero:
                    zero_rows.append({"Condition": r.Condition, "ZT": int(r.ZT), "DateCode": str(r.DateCode),
                                      "AnimalID": r.AnimalID, "Region": region.upper(),
                                      "ProtocolID": pid(token), "Repeat": int(rep),
                                      "PXPZeroOffset_V": float(offset), "HistoryLine": s, "PXPFile": str(pxp)})
                    seen_zero.add(key); n_zero += 1
        statuses.append({"AnimalID": r.AnimalID, "Status": "SUCCESS", "PXP": str(pxp), "PXPSelectionReason": selection_reason,
                         "EquationsRecovered": n_eq, "ZeroOperationsRecovered": n_zero})
    eq = pd.DataFrame(eq_rows); zero = pd.DataFrame(zero_rows); status = pd.DataFrame(statuses)
    eq.to_csv(args.output / "calibration_equations.csv", index=False)
    zero.to_csv(args.output / "pxp_zeroing_operations.csv", index=False)
    status.to_csv(args.output / "calibration_provenance_status.csv", index=False)
    pd.DataFrame(rejected, columns=["AnimalID", "PXPFile", "HistoryLine", "Reason"]).to_csv(args.output / "unsupported_calibration_history.csv", index=False)
    summary = {"Version": VERSION, "Animals": len(manifest), "EquationRows": len(eq),
               "ZeroOperationRows": len(zero), "AnimalsWithEquations": int(eq.AnimalID.nunique()) if len(eq) else 0}
    (args.output / "CALIBRATION_PROVENANCE_SUMMARY.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2)); return 0


if __name__ == "__main__":
    raise SystemExit(main())
