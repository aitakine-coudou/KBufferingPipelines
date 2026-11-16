#!/usr/bin/env python3
"""Extract the four primary K protocols from HEKA DAT files.

DAT is treated as the preferred experimental waveform. PXP is not required for
this stage. One valid technical trial is sufficient. The script preserves each
trial and writes an NPZ waveform cache so historical calibration can be applied
later when PXP/RLT/calibration provenance is available.
"""
from __future__ import annotations

import argparse
import json
import math
import re
import sys
from pathlib import Path

# Shared admission contract in the complementary base engine.
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src"))
from kbuffer_full.ingress import validate_manifest
from typing import Any

import numpy as np
import pandas as pd
from scipy import signal, stats

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE / "engine"))
import k_buffering_local_pipeline as eng
sys.path.insert(0, str(Path(__file__).resolve().parent))
from audit_dat_channel_admission_r2 import audit_channel

VERSION = "2026-09-02-dat-primary-protocols-v2"
PRIMARY_PROTOCOLS = {
    "2.5Hz_40s": {"frequency": 2.5, "duration": 40.0, "pulses": 100,
                    "patterns": [r"2[\.,_ ]?5\s*Hz.*40\s*(?:s|sec)"]},
    "5Hz_20s": {"frequency": 5.0, "duration": 20.0, "pulses": 100,
                  "patterns": [r"(?<!\d)5\s*Hz.*20\s*(?:s|sec)"]},
    "10Hz_10s": {"frequency": 10.0, "duration": 10.0, "pulses": 100,
                   "patterns": [r"10\s*Hz.*10\s*(?:s|sec)"]},
    "10Hz_30s": {"frequency": 10.0, "duration": 30.0, "pulses": 300,
                   "patterns": [r"10\s*Hz.*30\s*(?:s|sec)"]},
}
SENSITIVITY_100HZ = {
    "100Hz_1s": {"frequency": 100.0, "duration": 1.0, "pulses": 100,
                   "patterns": [r"100\s*Hz.*1\s*(?:s|sec)"]}
}


def protocol_from_line(text: str, include_100hz: bool) -> str | None:
    s = eng.normalize_text(text)
    rules = dict(PRIMARY_PROTOCOLS)
    if include_100hz:
        rules.update(SENSITIVITY_100HZ)
    # Test 100 Hz first to avoid 10-Hz substring confusion.
    order = ["100Hz_1s", "10Hz_30s", "10Hz_10s", "5Hz_20s", "2.5Hz_40s"]
    for pid in order:
        if pid not in rules:
            continue
        if any(re.search(p, s, flags=re.I) for p in rules[pid]["patterns"]):
            if pid == "100Hz_1s" and re.search(r"condition", s, re.I):
                return None
            return pid
    return None


def notebook_protocol_map(path: Path, include_100hz: bool) -> pd.DataFrame:
    """Parse protocol series using slice number as the primary section key.

    Notebook dorsal/ventral labels occasionally contain copy/paste errors. DAT
    filenames reliably preserve slice1/slice2 and DH/VH, so the extractor maps
    notebook series by slice number and assigns region from the selected DAT.
    """
    lines = eng.extract_docx_lines(path)
    current_region: str | None = None
    current_slice: int | None = None
    post_barium = False
    occurrence: dict[tuple[int | None, str], int] = {}
    rows: list[dict[str, Any]] = []
    for line in lines:
        text = line["Text"]
        sm = re.search(r"(?i)\bslice\s*(\d+)", text)
        header = eng._region_from_header_line(text)
        if sm or header:
            if sm:
                current_slice = int(sm.group(1))
            if header:
                current_region = header
            post_barium = False
            continue
        if re.search(r"(?i)\bbarium\b|BaCl2|Ba\+?\+", text):
            post_barium = True
            continue
        pid = protocol_from_line(text, include_100hz)
        count = eng._line_series_count(text)
        if current_slice is None or pid is None or count is None or post_barium:
            continue
        explicit = 1 if re.search(r"(?i)\b(?:1st|first)\b", text) else (
            2 if re.search(r"(?i)\b(?:2nd|second)\b", text) else None
        )
        key = (current_slice, pid)
        occurrence[key] = occurrence.get(key, 0) + 1
        rep = explicit if explicit is not None else occurrence[key]
        # Standard analysis uses at most two technical trials. Later unnumbered
        # 10-Hz/30-s entries are intensity-challenge recordings, not repeats.
        if rep > 2:
            continue
        rows.append({
            "SliceNumber": current_slice, "NotebookRegionLabel": current_region,
            "ProtocolID": pid, "Repeat": int(rep), "SeriesCount": int(count),
            "NotebookLine": int(line["Line"]), "NotebookText": text,
            "NotebookInterrupted": bool(re.search(r"(?i)interrupt|malform|lost.*sensitiv|failed|bad", text)),
            "NotebookSpontaneous": bool(re.search(r"(?i)spontaneous|IEA|interictal|secondary spike", text)),
        })
    out = pd.DataFrame(rows)
    if len(out):
        out = out.sort_values(["SliceNumber", "SeriesCount"]).drop_duplicates(
            ["SliceNumber", "ProtocolID", "Repeat"], keep="first"
        )
    return out


def select_dat(folder: Path, region: str, override: str = "") -> tuple[Path | None, str]:
    if override:
        p = folder / override
        return (p, "EXPLICIT_OVERRIDE") if p.is_file() else (None, "OVERRIDE_NOT_FOUND")
    candidates = []
    for p in folder.rglob("*"):
        if not p.is_file() or p.suffix.lower() != ".dat":
            continue
        info = eng.classify_dat_candidate(p, eng.PipelineConfig(folder, folder / "_tmp"))
        if info.get("Region") != region or not (info.get("PreferredCandidate") or info.get("FallbackEligible")):
            continue
        tier = str(info.get("CandidateTier", "ineligible"))
        rank = {"preferred_redo": 0, "preferred_original": 1, "fallback_redo": 2, "fallback_nonstandard": 3}.get(tier, 9)
        candidates.append((rank, len(p.name), p, tier))
    if not candidates:
        return None, "NO_REGION_DAT"
    candidates.sort(key=lambda x: (x[0], x[1], x[2].name.lower()))
    best = candidates[0]
    if len(candidates) > 1 and candidates[1][0] == best[0]:
        return best[2], "MULTIPLE_SAME_TIER_CHOSE_LEXICAL:" + ";".join(x[2].name for x in candidates if x[0] == best[0])
    return best[2], best[3]


def infer_slice_number(path: Path) -> int | None:
    m = re.search(r"(?i)slice[_ -]?(\d+)", path.stem)
    return int(m.group(1)) if m else None


def series_inventory(dat: Path) -> tuple[list[dict[str, Any]], dict[int, list[tuple[int, int, Any]]]]:
    rows = []
    by_count: dict[int, list[tuple[int, int, Any]]] = {}
    with eng.PatchMasterFile(dat) as patch:
        for gi, group in enumerate(patch):
            for si, series in enumerate(group):
                count = int(series.hd.get("SeSeriesCount", si + 1))
                rows.append({"GroupIndex": gi, "SeriesIndex": si, "SeriesCount": count,
                             "SeriesLabel": series.label(), "SweepCount": len(series)})
                by_count.setdefault(count, []).append((gi, si, series.label()))
    return rows, by_count


def protocol_from_series_label(label: str) -> str | None:
    text = eng.normalize_text(label)
    if re.search(r"(?i)100\s*Hz", text): return "100Hz_1s"
    if re.search(r"(?i)10\s*Hz\s*30", text): return "10Hz_30s"
    if re.search(r"(?i)10\s*Hz", text): return "10Hz_10s"
    if re.search(r"(?i)5\s*Hz\s*20", text): return "5Hz_20s"
    if re.search(r"(?i)2[\.,_ ]?5\s*Hz\s*40", text): return "2.5Hz_40s"
    return None


def protocol_series_map(inventory: list[dict[str, Any]]) -> dict[str, list[tuple[int,int,str,int]]]:
    out: dict[str, list[tuple[int,int,str,int]]] = {}
    for r in inventory:
        pid = protocol_from_series_label(str(r["SeriesLabel"]))
        if pid is None: continue
        out.setdefault(pid, []).append((int(r["GroupIndex"]), int(r["SeriesIndex"]), str(r["SeriesLabel"]), int(r["SeriesCount"])))
    for pid in out:
        out[pid].sort(key=lambda x: (x[0], x[1]))
    return out


def binomial100(values: np.ndarray) -> np.ndarray:
    y = np.asarray(values, dtype=float)
    if len(y) < 100:
        return y.copy()
    kernel = stats.binom.pmf(np.arange(100), 99, 0.5)
    kernel /= kernel.sum()
    pad = len(kernel) // 2
    yp = np.pad(y, (pad, len(kernel) - 1 - pad), mode="reflect")
    return signal.fftconvolve(yp, kernel, mode="valid")


def direct_decay_crossing(arrays: dict[str, Any], amplitude: float, fraction: float) -> float:
    decay_t = np.asarray(arrays.get("decay_time", []), float)
    decay_y = np.asarray(arrays.get("decay_envelope", []), float)
    all_t = np.asarray(arrays.get("time", []), float)
    peak_index = arrays.get("peak_index")
    if not np.isfinite(amplitude) or amplitude <= 0 or len(decay_t) < 3 or peak_index is None:
        return np.nan
    crossing, _ = eng.inverse_monotonic_crossing(decay_t, decay_y, fraction * amplitude, False)
    if crossing is None or int(peak_index) >= len(all_t):
        return np.nan
    return float(crossing - all_t[int(peak_index)])


def safe_float(value: Any) -> float:
    try:
        x = float(value)
        return x if np.isfinite(x) else np.nan
    except (TypeError, ValueError):
        return np.nan


def aliases(features: dict[str, Any], arrays: dict[str, Any]) -> dict[str, Any]:
    peak = safe_float(features.get("PeakAmplitude_sensorV"))
    rise = safe_float(features.get("RiseSlope_25_75_sensorV_per_s"))
    clear = safe_float(features.get("DecaySlope_75_25_sensorV_per_s"))
    ef = rise / clear if rise > 0 and clear > 0 else np.nan
    tau = safe_float(features.get("TauDecay_s"))
    auc = safe_float(features.get("K_AUC_Fixed_Positive_sensorVs"))
    under = safe_float(features.get("UndershootMagnitude_sensorV"))
    return {
        "PeakAmplitude": peak,
        "AccumulationRate_25_75": rise,
        "ClearanceRate_75_25": clear,
        "EF_AccumulationOverClearance": ef,
        "LogEF_AccumulationOverClearance": math.log(ef) if ef > 0 else np.nan,
        "EBF_AccumulationDominance": (rise - clear) / (rise + clear) if rise > 0 and clear > 0 else np.nan,
        "T1e_Direct_s": direct_decay_crossing(arrays, peak, 1 / math.e),
        "T50_Direct_s": direct_decay_crossing(arrays, peak, 0.5),
        "BuskilaClearanceRate_90_10": safe_float(features.get("DecaySlope_90_10_sensorV_per_s", features.get("DecaySlope_10_90_sensorV_per_s"))),
        "BuskilaAccumulationRate_10_90": safe_float(features.get("RiseSlope_10_90_sensorV_per_s")),
        "PeakOverTau_ClearanceRate": peak / tau if peak > 0 and tau > 0 else np.nan,
        "PositiveExposure": auc,
        "PositiveExposurePerPeak_s": auc / peak if peak > 0 else np.nan,
        "UndershootMagnitude": under,
        "UndershootPerPeak": under / peak if peak > 0 else np.nan,
    }


def smoothing_comparison(std: dict[str, Any], alt: dict[str, Any]) -> dict[str, Any]:
    def rel(a: Any, b: Any) -> float:
        try:
            a, b = float(a), float(b)
            return abs(a - b) / max(abs(a), abs(b), np.finfo(float).eps)
        except Exception:
            return np.nan
    pe = rel(std.get("PeakAmplitude"), alt.get("PeakAmplitude"))
    ef1, ef2 = std.get("EF_AccumulationOverClearance"), alt.get("EF_AccumulationOverClearance")
    logef = abs(math.log(float(ef2) / float(ef1))) if float(ef1 or 0) > 0 and float(ef2 or 0) > 0 else np.nan
    rise = rel(std.get("RiseTime_25_75_s"), alt.get("RiseTime_25_75_s"))
    decay = rel(std.get("DecayTime_75_25_s"), alt.get("DecayTime_75_25_s"))
    stable = bool(np.isfinite(pe) and np.isfinite(logef) and pe <= 0.15 and logef <= 0.25
                  and (not np.isfinite(rise) or rise <= 0.25) and (not np.isfinite(decay) or decay <= 0.25))
    return {"SmoothingPeakRelativeDifference": pe, "SmoothingAbsDeltaLogEF": logef,
            "SmoothingRiseRelativeDifference": rise, "SmoothingDecayRelativeDifference": decay,
            "SmoothingStabilityPassed": stable}


def is_manual_excluded(qc: pd.DataFrame, condition: str, zt: int, date: str, region: str, pid: str, rep: int) -> tuple[bool, str]:
    if qc.empty:
        return False, ""
    for _, r in qc.iterrows():
        def match(value: Any, actual: Any) -> bool:
            s = str(value)
            return s in {"*", "nan", ""} or s == str(actual) or str(actual) in s.split(";")
        if all([
            match(r.get("Condition"), condition), match(r.get("ZT"), zt), match(r.get("DateCode"), date),
            match(r.get("Region"), region), match(r.get("ProtocolID"), pid), match(r.get("Repeat"), rep),
        ]) and str(r.get("Action", "")).upper() == "EXCLUDE_TRIAL":
            return True, str(r.get("Reason", ""))
    return False, ""


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data-root", type=Path, required=True)
    ap.add_argument("--manifest", type=Path, required=True)
    ap.add_argument("--qc-rules", type=Path, required=True)
    ap.add_argument("--output", type=Path, required=True)
    ap.add_argument("--include-100hz-sensitivity", action="store_true")
    args = ap.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    wave_dir = args.output / "wave_cache"; wave_dir.mkdir(exist_ok=True)
    manifest = validate_manifest(pd.read_csv(args.manifest, dtype={"DateCode": str}))
    manifest["ZT"] = pd.to_numeric(manifest.ZT).astype(int)
    manifest = manifest[manifest.Include.fillna(False)].copy()
    qc = pd.read_csv(args.qc_rules, dtype={"DateCode": str}) if args.qc_rules.exists() else pd.DataFrame()
    noise_dates = {"230925", "250505", "250506"}
    rows, statuses, series_rows = [], [], []

    for _, mr in manifest.iterrows():
        condition, zt, date = str(mr.Condition), int(mr.ZT), str(mr.DateCode)
        animal = str(mr.AnimalID); folder = args.data_root / str(mr.RelativeFolder)
        notebooks = sorted(folder.glob("Notebook*.docx"))
        if not notebooks:
            statuses.append({"AnimalID": animal, "Status": "SKIP_NO_NOTEBOOK", "Detail": "PXP/raw fallback remains available"})
            continue
        protocol_map = notebook_protocol_map(notebooks[0], args.include_100hz_sensitivity)
        if protocol_map.empty:
            statuses.append({"AnimalID": animal, "Status": "SKIP_NO_PROTOCOL_MAP", "Detail": str(notebooks[0])})
            continue
        animal_success = 0
        for region in ("DH", "VH"):
            override_col = f"DATOverride_{region}"
            dat, selection_reason = select_dat(folder, region, str(mr.get(override_col, "") or ""))
            if dat is None:
                statuses.append({"AnimalID": animal, "Region": region, "Status": "NO_DAT", "Detail": selection_reason})
                continue
            slice_number = infer_slice_number(dat)
            section = protocol_map[protocol_map.SliceNumber == slice_number] if slice_number is not None else pd.DataFrame()
            if section.empty:
                section = protocol_map[protocol_map.NotebookRegionLabel == region]
            if section.empty:
                statuses.append({"AnimalID": animal, "Region": region, "Status": "NO_NOTEBOOK_SECTION_FOR_DAT", "Detail": str(dat)})
                continue
            inv, by_count = series_inventory(dat)
            pseries = protocol_series_map(inv)
            for ir in inv:
                series_rows.append({"AnimalID": animal, "Condition": condition, "ZT": zt, "DateCode": date,
                                    "Region": region, "SliceNumber": slice_number, "DATFile": str(dat), **ir})
            for _, pr in section.iterrows():
                pid, rep, count = str(pr.ProtocolID), int(pr.Repeat), int(pr.SeriesCount)
                excluded, exreason = is_manual_excluded(qc, condition, zt, date, region, pid, rep)
                if excluded:
                    rows.append({"Version": VERSION, "Condition": condition, "ZT": zt, "DateCode": date,
                                 "AnimalID": animal, "Region": region, "ProtocolID": pid, "Repeat": rep,
                                 "Domain": "RawVoltage_DAT", "Units": "V", "DATFile": str(dat),
                                 "SeriesCount": count, "ExtractionStatus": "MANUAL_EXCLUDE",
                                 "ManualQCAction": "EXCLUDE_TRIAL", "ManualQCReason": exreason,
                                 "StrictEvokedSelected": False, "ExtensionUsable": False,
                                 "PrimaryKUsable": False})
                    continue
                # Series labels are primary because notebook series numbers can
                # be shifted by unexported/continuous records. Repeat is the
                # occurrence order among protocol-labelled series.
                label_candidates = pseries.get(pid, [])
                candidates = []
                match_reason = "PROTOCOL_LABEL_OCCURRENCE"
                if len(label_candidates) >= rep:
                    gi0, si0, lab0, cnt0 = label_candidates[rep - 1]
                    candidates = [(gi0, si0, lab0)]
                    count = cnt0
                else:
                    candidates = by_count.get(count, [])
                    match_reason = "EXACT_NOTEBOOK_SERIES_COUNT_FALLBACK"
                if len(candidates) != 1:
                    rows.append({"Version": VERSION, "Condition": condition, "ZT": zt, "DateCode": date,
                                 "AnimalID": animal, "Region": region, "ProtocolID": pid, "Repeat": rep,
                                 "Domain": "RawVoltage_DAT", "Units": "V", "DATFile": str(dat),
                                 "SeriesCount": count, "ExtractionStatus": "SERIES_NOT_UNIQUE",
                                 "ExtractionError": f"{len(candidates)} candidates", "StrictEvokedSelected": False,
                                 "ExtensionUsable": False, "PrimaryKUsable": False})
                    continue
                gi, si, label = candidates[0]
                meta = PRIMARY_PROTOCOLS.get(pid, SENSITIVITY_100HZ.get(pid))
                onset = float(mr.get("DefaultStimOnset_s", 30.0) or 30.0)
                offset = onset + float(meta["duration"])
                cfg = eng.PipelineConfig(folder, args.output / "_internal", write_excel=False, save_trace_pdf=False)
                cfg.stim_onset_s, cfg.stim_offset_s = onset, offset
                cfg.baseline_start_s, cfg.baseline_end_s = max(0.0, onset - 20.0), max(1.0, onset - 1.0)
                try:
                    with eng.PatchMasterFile(dat) as patch:
                        series = patch.groups[gi].series[si]
                        if not series.sweeps:
                            raise ValueError("series contains no sweeps")
                        sweep = series.sweeps[0]
                        channel_evidence = audit_channel(sweep)
                        if not channel_evidence["SourceChannelValidated"]:
                            rows.append({"Version": VERSION, "Condition": condition, "ZT": zt, "DateCode": date,
                                         "AnimalID": animal, "Region": region, "ProtocolID": pid, "Repeat": rep,
                                         "Domain": "RawVoltage_DAT", "Units": "V", "DATFile": str(dat),
                                         "SeriesCount": count, "GroupIndex": gi, "SeriesIndex": si, "SeriesLabel": label,
                                         "ExtractionStatus": "SOURCE_CHANNEL_UNVERIFIED",
                                         "ExtractionError": channel_evidence["DATChannelAdmissionReason"],
                                         "StrictEvokedSelected": False, "ExtensionUsable": False,
                                         "PrimaryKUsable": False, **channel_evidence})
                            continue
                        kidx = channel_evidence["SelectedKChannel"]
                        lfpidx = channel_evidence["SelectedLFPChannel"]
                        kw = sweep.traces[kidx]
                        t, raw = kw.times(), kw.values()
                        feat, arrays = eng.analyze_k_trace(t, raw, cfg, cutoff_hz=cfg.butter_lowpass_hz)
                        row_alias = aliases(feat, arrays)
                        lfp = {}
                        if lfpidx is not None:
                            lw = sweep.traces[lfpidx]
                            lfp = eng.detect_stimulus_from_lfp(lw.times(), lw.values(), cfg)
                    npz_rel = Path(condition) / f"ZT{zt}" / date / f"{region}_{pid}_r{rep}.npz"
                    npz_path = wave_dir / npz_rel; npz_path.parent.mkdir(parents=True, exist_ok=True)
                    np.savez_compressed(npz_path, time=np.asarray(t), raw=np.asarray(raw),
                                        stim_onset=onset, stim_offset=offset)
                    alt_fields = {}
                    if date in noise_dates:
                        alt_raw = binomial100(np.asarray(raw))
                        af, aa = eng.analyze_k_trace(t, alt_raw, cfg, cutoff_hz=cfg.butter_lowpass_hz)
                        ar = {**af, **aliases(af, aa)}
                        alt_fields = {"Binomial100_" + k: v for k, v in ar.items()
                                      if k in {"PeakAmplitude", "EF_AccumulationOverClearance", "RiseTime_25_75_s", "DecayTime_75_25_s"}}
                        alt_fields.update(smoothing_comparison({**feat, **row_alias}, ar))
                    usable = bool(feat.get("PrimaryUsableAutomated", False))
                    if pid == "100Hz_1s":
                        primary_k = False
                    else:
                        primary_k = usable
                    row = {
                        "Version": VERSION, "Condition": condition, "ZT": zt, "DateCode": date,
                        "AnimalID": animal, "Region": region, "ProtocolID": pid,
                        "ProtocolFamily": "Primary300Pulse" if pid == "10Hz_30s" else "EqualPulse100",
                        "Repeat": rep, "FrequencyHz": meta["frequency"], "StimDuration_s": meta["duration"],
                        "NominalPulses": meta["pulses"], "StimOnset_s_Config": onset, "StimOffset_s_Config": offset,
                        "DATFile": str(dat), "DATSelectionReason": selection_reason, "SeriesCount": count,
                        "GroupIndex": gi, "SeriesIndex": si, "SeriesLabel": label, "SeriesMatchReason": match_reason,
                        "NotebookFile": str(notebooks[0]), "NotebookText": pr.NotebookText,
                        "NotebookInterrupted": bool(pr.NotebookInterrupted),
                        "NotebookSpontaneousMention": bool(pr.NotebookSpontaneous),
                        "WaveCacheNPZ": str(npz_path), "Domain": "RawVoltage_DAT", "Units": "V",
                        "CalibrationProvenance": "UNCALIBRATED_RAW_DAT", "ExtractionStatus": "SUCCESS",
                        "ExtractionError": "", "ManualQCAction": "", "ManualQCReason": "",
                        "StrictEvokedSelected": usable, "ExtensionUsable": usable,
                        "PrimaryKUsable": primary_k, "Use100HzInPrimaryK": False,
                        **feat, **row_alias, **lfp, **alt_fields, **channel_evidence,
                    }
                    rows.append(row); animal_success += 1
                except Exception as exc:
                    rows.append({"Version": VERSION, "Condition": condition, "ZT": zt, "DateCode": date,
                                 "AnimalID": animal, "Region": region, "ProtocolID": pid, "Repeat": rep,
                                 "Domain": "RawVoltage_DAT", "Units": "V", "DATFile": str(dat),
                                 "SeriesCount": count, "ExtractionStatus": "FAILED", "ExtractionError": repr(exc),
                                 "StrictEvokedSelected": False, "ExtensionUsable": False, "PrimaryKUsable": False})
        statuses.append({"AnimalID": animal, "Status": "SUCCESS" if animal_success else "NO_DAT_TRACES_EXTRACTED",
                         "DATTraceRows": animal_success})

    trace = pd.DataFrame(rows)
    trace.to_csv(args.output / "dat_trace_features.csv", index=False)
    pd.DataFrame(statuses).to_csv(args.output / "dat_extraction_status.csv", index=False)
    pd.DataFrame(series_rows).to_csv(args.output / "dat_series_inventory.csv", index=False)
    summary = {
        "Version": VERSION, "IncludedAnimals": len(manifest), "TraceRows": len(trace),
        "SuccessfulTraceRows": int((trace.get("ExtractionStatus", "") == "SUCCESS").sum()) if len(trace) else 0,
        "OneTrialAllowed": True, "PrimaryProtocols": list(PRIMARY_PROTOCOLS), "PrimaryUses100Hz": False,
    }
    (args.output / "DAT_EXTRACTION_SUMMARY.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
