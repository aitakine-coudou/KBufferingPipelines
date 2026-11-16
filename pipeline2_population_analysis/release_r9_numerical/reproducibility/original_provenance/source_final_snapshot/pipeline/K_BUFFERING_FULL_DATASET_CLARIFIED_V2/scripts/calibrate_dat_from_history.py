#!/usr/bin/env python3
"""Audit historical PXP equations against DAT calibration-transfer readiness.

An equation alone cannot validate DAT gain, units and zero reference. Only an
explicit, content-bound, per-recording physical calibration contract admits a
concentration measurement. Missing contracts remain individually blocked.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

# Shared admission contract in the complementary base engine.
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src"))
from kbuffer_full.ingress import admit_rows, validate_manifest
from kbuffer_full.ingress import strict_bool
from kbuffer_full.pipeline import feature_row, make_config
from kbuffer_full.calibration_contract import (
    CalibrationContractError, apply_contract, select_contract, validate_contract,
)
from typing import Any

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE / "engine"))
sys.path.insert(0, str(HERE / "scripts"))
import k_buffering_local_pipeline as eng
from extract_dat_primary_protocols import aliases, binomial100, smoothing_comparison, safe_float

VERSION = "2026-09-02-dat-historical-calibration-v2"


def coeff_signature(r: pd.Series) -> tuple:
    return (str(r.CalibrationModel), safe_float(r.get("C0")), safe_float(r.get("C1")),
            safe_float(r.get("C2")), safe_float(r.get("A")), safe_float(r.get("TauV")), safe_float(r.get("C")))


def unique_equation(df: pd.DataFrame) -> pd.Series | None:
    if df.empty:
        return None
    # NaN coefficients are absent, not unequal equations. Preserve expression
    # identity too: coefficients alone cannot distinguish DH from VH history.
    unique = df[[c for c in ["CalibrationModel", "Expression", "C0", "C1", "C2", "A", "TauV", "C"] if c in df]].drop_duplicates()
    if len(unique) != 1:
        return None
    return df.iloc[0]


def choose_equation(eq: pd.DataFrame, row: pd.Series, segments: pd.DataFrame) -> tuple[pd.Series | None, str]:
    if len(segments) and "ProtocolID" not in segments:
        raise ValueError("Calibration segments require ProtocolID; missing schema is not a wildcard")
    if eq.empty:
        return None, "NO_UNAMBIGUOUS_EQUATION"
    date, region, pid, rep = str(row.DateCode), str(row.Region), str(row.ProtocolID), int(row.Repeat)
    exact = eq[(eq.DateCode == date) & (eq.Region == region) & (eq.ProtocolID == pid) & (eq.Repeat == rep)]
    if "AnimalID" in exact and "AnimalID" in row:
        exact = exact[exact.AnimalID.eq(row.AnimalID)]
    if len(exact):
        selected = unique_equation(exact)
        return selected, "EXACT_WAVE_EQUATION" if selected is not None else "AMBIGUOUS_EXACT_HISTORY"
    # Find the reviewed segment rule, when one exists. The protocol list is
    # semicolon-delimited; '*' means every analytical protocol.
    segment = None
    if not segments.empty:
        q = segments[(segments.DateCode.astype(str) == date) & (segments.Region.astype(str) == region)]
        for _, sr in q.iterrows():
            prots = set(str(sr.get("ProtocolID", "")).split(";"))
            if "*" in prots or pid in prots:
                segment = sr; break
    # Same date/region equation is allowed when the sensor is unchanged and the
    # specific calibrated wave was not saved.
    same_region = eq[(eq.DateCode == date) & (eq.Region == region)]
    if date == "250424" and region == "VH" and pid in {"5Hz_20s", "2.5Hz_40s"}:
        return unique_equation(same_region), "LEDGER_RULE_SAME_DATE_VH_SENSOR_250424"
    # Kabeer confirmed the late DH protocols and all VH protocols in 240515
    # used the post-switch K1 sensor. Use the dominant VH K1 equation.
    if date == "240515" and region == "DH" and pid in {"5Hz_20s", "2.5Hz_40s"}:
        vh = eq[(eq.DateCode == date) & (eq.Region == "VH")]
        return unique_equation(vh), "LEDGER_RULE_K1_POST_SWITCH_FROM_VH_240515"
    # 230925 explicitly shares the 230926 calibration.
    if date == "230925":
        proxy = eq[(eq.DateCode == "230926") & (eq.Region == region) & (eq.ProtocolID == pid)]
        if len(proxy):
            same_rep = proxy[proxy.Repeat == rep]
            selected = unique_equation(same_rep if len(same_rep) else proxy)
            return selected, "CONFIRMED_PROXY_230926" if selected is not None else "AMBIGUOUS_PROXY_HISTORY"
    # General same-date/region fallback is used only if all recovered equations
    # agree exactly, making the inference unambiguous.
    if len(same_region):
        selected = unique_equation(same_region)
        if selected is not None:
            return selected, "UNIQUE_SAME_DATE_REGION_EQUATION"
    return None, "NO_UNAMBIGUOUS_EQUATION"


def transform(x: np.ndarray, equation: pd.Series) -> np.ndarray:
    x = np.asarray(x, dtype=float)
    model = str(equation.CalibrationModel)
    if model == "Polynomial2":
        return float(equation.C0) + float(equation.C1) * x + float(equation.C2) * x * x
    if model == "ExponentialStandard":
        return float(equation.A) * np.exp(x / float(equation.TauV)) + float(equation.C)
    raise ValueError(f"unsupported calibration model {model}")


def direct_decay_crossing(arrays: dict[str, Any], amplitude: float, fraction: float) -> float:
    decay_t = np.asarray(arrays.get("decay_time", []), float)
    decay_y = np.asarray(arrays.get("decay_envelope", []), float)
    all_t = np.asarray(arrays.get("time", []), float)
    peak_index = arrays.get("peak_index")
    if not np.isfinite(amplitude) or amplitude <= 0 or len(decay_t) < 3 or peak_index is None:
        return np.nan
    crossing, _ = eng.inverse_monotonic_crossing(decay_t, decay_y, fraction * amplitude, False)
    if crossing is None:
        return np.nan
    return float(crossing - all_t[int(peak_index)])


def feature_aliases(features: dict[str, Any], arrays: dict[str, Any]) -> dict[str, Any]:
    out = aliases(features, arrays)
    # Ensure concentration-domain generic aliases are present.
    return out


def calibrate_recording(row: dict[str, Any], contract: dict[str, Any]) -> dict[str, Any]:
    """Apply independently validated evidence to one exact acquisition signal."""
    channel = strict_bool(row.get("SourceChannelValidated"), field="SourceChannelValidated", optional=True)
    if pd.isna(channel) or not channel:
        raise CalibrationContractError("Source channel has not independently passed admission")
    validate_contract(contract, row)
    with np.load(row["WaveCacheNPZ"], allow_pickle=False) as wave:
        t, raw = np.asarray(wave["time"], float), np.asarray(wave["raw"], float)
        onset, offset = float(wave["stim_onset"]), float(wave["stim_offset"])
    cfg = make_config(Path(row["DATFile"]).parent, Path(row["WaveCacheNPZ"]).parent,
                      onset, row["ProtocolID"])
    if not np.isclose(offset, cfg.stim_offset_s):
        raise CalibrationContractError("Stimulus window conflicts with protocol")
    mask = (t >= cfg.baseline_start_s) & (t <= cfg.baseline_end_s)
    if not mask.any():
        raise CalibrationContractError("Missing pre-stimulus baseline window")
    converted = apply_contract(raw, contract, raw_baseline=float(np.median(raw[mask])))
    features = feature_row(t, converted["concentration"], cfg)
    usable = bool(features.get("PrimaryUsableAutomated", False))
    return {**row, **features, "Domain": "HistoricalCalibratedK_DAT", "Units": "mM",
            "SourceType": "DAT_PLUS_HISTORICAL_CALIBRATION", "CalibrationValid": True,
            "CalibrationValidationStatus": "VALIDATED", "CalibrationContractID": contract["ContractID"],
            "CalibrationProvenance": "SENSOR_SESSION_CONTENT_BOUND_CONTRACT",
            "CalibrationSourceFile": contract["CalibrationSourceFile"],
            "CalibrationExpression": contract["Expression"],
            "CalibrationValidationError": contract["CalibrationValidationError"],
            "CalibrationUncertaintyDescription": contract["CalibrationUncertaintyDescription"],
            "CalibrationInputGain": contract["InputGain"], "CalibrationInputOffset": contract["InputOffset"],
            "CalibrationBaseline_mM": converted["baseline_concentration"],
            "StrictEvokedSelected": usable, "ExtensionUsable": usable,
            "PrimaryKUsable": usable and row["ProtocolID"] != "100Hz_1s"}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--manifest", type=Path, required=True)
    ap.add_argument("--dat-traces", type=Path, required=True)
    ap.add_argument("--equations", type=Path, required=True)
    ap.add_argument("--zeroing", type=Path, required=False)
    ap.add_argument("--calibration-segments", type=Path, required=True)
    ap.add_argument("--calibration-contracts", type=Path,
                    help="JSON list of independently validated per-recording physical contracts")
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args(); args.output.mkdir(parents=True, exist_ok=True)
    manifest = validate_manifest(pd.read_csv(args.manifest, dtype={"DateCode": str}))
    dat = admit_rows(pd.read_csv(args.dat_traces, dtype={"DateCode": str}), manifest=manifest)
    eq = pd.read_csv(args.equations, dtype={"DateCode": str}) if args.equations.exists() and args.equations.stat().st_size else pd.DataFrame()
    if len(eq):
        eq["Repeat"] = pd.to_numeric(eq.Repeat, errors="coerce").astype("Int64")
    zero = pd.read_csv(args.zeroing, dtype={"DateCode": str}) if args.zeroing and args.zeroing.exists() and args.zeroing.stat().st_size else pd.DataFrame()
    segments = pd.read_csv(args.calibration_segments, dtype={"DateCode": str}) if args.calibration_segments.exists() else pd.DataFrame()
    contracts = json.loads(args.calibration_contracts.read_text()) if args.calibration_contracts else []
    if not isinstance(contracts, list):
        raise ValueError('Calibration contracts must be an explicit JSON list')
    rows, audit = [], []
    for _, r in dat.iterrows():
        if str(r.get("ExtractionStatus")) != "SUCCESS" or not bool(r.get("StrictEvokedSelected", False)):
            audit.append({"AnimalID": r.AnimalID, "Region": r.Region, "ProtocolID": r.ProtocolID,
                          "Repeat": r.Repeat, "Status": "SOURCE_NOT_ADMITTED",
                          "Reason": str(r.get("DATChannelAdmissionReason", r.get("ExtractionError", "Failed source/measurement admission")))})
            continue
        try:
            contract = select_contract(contracts, r)
            if contract is not None:
                rows.append(calibrate_recording(r.to_dict(), contract))
                audit.append({'AnimalID': r.AnimalID, 'Region': r.Region, 'ProtocolID': r.ProtocolID,
                              'Repeat': r.Repeat, 'Status': 'CALIBRATION_APPLIED',
                              'Reason': contract['ContractID'], 'CalibrationSelectionReason': 'EXPLICIT_PHYSICAL_CONTRACT'})
                continue
        except (CalibrationContractError, OSError, KeyError, ValueError) as exc:
            audit.append({'AnimalID': r.AnimalID, 'Region': r.Region, 'ProtocolID': r.ProtocolID,
                          'Repeat': r.Repeat, 'Status': 'CALIBRATION_CONTRACT_REJECTED', 'Reason': str(exc)})
            continue
        equation, reason = choose_equation(eq, r, segments)
        if equation is None:
            audit.append({"AnimalID": r.AnimalID, "Region": r.Region, "ProtocolID": r.ProtocolID,
                          "Repeat": r.Repeat, "Status": "NO_CALIBRATION", "Reason": reason})
            continue
        # Missing evidence blocks this recording, not another sensor/session.
        audit.append({"AnimalID": r.AnimalID, "Region": r.Region, "ProtocolID": r.ProtocolID,
                      "Repeat": r.Repeat, "Status": "CALIBRATION_TRANSFER_NOT_VALIDATED",
                      "Reason": "DAT gain/units/zero-reference transfer to historical PXP equation is not validated",
                      "CalibrationSelectionReason": reason})
    out = pd.DataFrame(rows) if rows else pd.DataFrame(columns=list(dict.fromkeys([*dat.columns, "Domain", "Units", "CalibrationValid", "CalibrationValidationStatus"])))
    aud = pd.DataFrame(audit, columns=["AnimalID", "Region", "ProtocolID", "Repeat", "Status", "Reason", "CalibrationSelectionReason"])
    out.to_csv(args.output / "calibrated_dat_trace_features.csv", index=False)
    aud.to_csv(args.output / "calibration_application_audit.csv", index=False)
    summary = {"Version": VERSION, "InputDATUsable": int(dat.get("StrictEvokedSelected", False).fillna(False).sum()),
               "CalibratedTraceRows": len(out), "MissingCalibrationRows": int((aud.Status == "NO_CALIBRATION").sum()) if len(aud) else 0,
               "TransferBlockedRows": int((aud.Status == "CALIBRATION_TRANSFER_NOT_VALIDATED").sum()) if len(aud) else 0,
               "ContractRejectedRows": int((aud.Status == "CALIBRATION_CONTRACT_REJECTED").sum()) if len(aud) else 0,
               "SourceNotAdmittedRows": int((aud.Status == "SOURCE_NOT_ADMITTED").sum())}
    (args.output / "CALIBRATION_APPLICATION_SUMMARY.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2)); return 0


if __name__ == "__main__":
    raise SystemExit(main())
