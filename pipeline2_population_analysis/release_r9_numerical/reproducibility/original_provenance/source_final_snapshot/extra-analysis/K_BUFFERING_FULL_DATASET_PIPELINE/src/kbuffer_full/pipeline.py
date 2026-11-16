from __future__ import annotations

import gc
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import sys
import traceback
from dataclasses import asdict
from pathlib import Path
from typing import Any, Iterable

import numpy as np
import pandas as pd
from docx import Document

from .igor_pxp_reader import IgorWave, iter_pxp
from .local_trace import PipelineConfig, analyze_k_trace, inverse_monotonic_crossing
from .protocols import PROTOCOLS, WaveKey, parse_standard_wave_name
from .ingress import admit_rows, authority, strict_bool, validate_animal, validate_manifest

VERSION = "2026-08-21-full-dataset-pxp-v1"
DATE_RE = re.compile(r"^\d{6}$")
CONDITION_DIRS = {"Control Experiment": "Control", "Epileptic Experiment": "Epileptic"}
KNOWN_DEFAULT_ONSETS = {("Control", 3, "230925"): 10.0}


NOTEBOOK_QC_PATTERNS = {
    "SENSOR_OSCILLATION": re.compile(r"oscillat", re.I),
    "SPONTANEOUS_ACTIVITY": re.compile(r"spontaneous|\bSLE\b|seizure", re.I),
    "ARTIFACT": re.compile(r"artifact|artefact", re.I),
    "NOISE_OR_DRIFT": re.compile(r"noisy|noise|drift", re.I),
    "FAILED_OR_BAD": re.compile(r"not usable|unusable|exclude|failed|failure|broken|bad sensor", re.I),
    "MISSING_REGION": re.compile(r"missing|no\s+DH|no\s+VH|without\s+DH|without\s+VH", re.I),
}


def _read_docx_text(path: Path) -> str:
    """Read notebook paragraphs and tables for preflight QC flagging.

    Flags are audit prompts only. They never exclude data automatically.
    """
    doc = Document(path)
    chunks = [p.text for p in doc.paragraphs if p.text]
    for table in doc.tables:
        for row in table.rows:
            chunks.append(" | ".join(cell.text for cell in row.cells))
    return "\n".join(chunks)


def _notebook_qc_flags(notebooks: list[Path]) -> list[dict[str, str]]:
    flags: list[dict[str, str]] = []
    for path in notebooks:
        try:
            text = _read_docx_text(path)
        except Exception as exc:
            flags.append({"Notebook": path.name, "Flag": "NOTEBOOK_READ_ERROR", "Snippet": f"{type(exc).__name__}: {exc}"})
            continue
        flat = re.sub(r"\s+", " ", text)
        for label, pattern in NOTEBOOK_QC_PATTERNS.items():
            for match in pattern.finditer(flat):
                a = max(0, match.start() - 90); b = min(len(flat), match.end() + 150)
                flags.append({"Notebook": path.name, "Flag": label, "Snippet": flat[a:b].strip()})
                break
    return flags


def _bool(x: Any) -> bool:
    return strict_bool(x)


def _safe_float(x: Any) -> float:
    try:
        z = float(x)
        return z if np.isfinite(z) else np.nan
    except Exception:
        return np.nan


def _candidate_name_score(path: Path, date: str) -> float:
    s = path.stem.lower()
    score = 0.0
    if date in s:
        score += 20
    if "experiment" in s or "exp" in s:
        score += 8
    if "pilo" in s:
        score += 2
    if "copy" in s:
        score -= 8
    if "backup" in s or "bak" in s:
        score -= 12
    if "redo" in s:
        score += 1  # do not silently assume redo is authoritative
    try:
        score += min(path.stat().st_size / 1e9, 1.0)
    except OSError:
        pass
    return score


def _select_pxp(folder: Path, date: str, override: str | None = None) -> tuple[Path | None, str, list[Path]]:
    candidates = sorted(p for p in folder.rglob("*") if p.is_file() and p.suffix.lower() == ".pxp")
    if override and str(override).strip() and str(override).strip().lower() != "nan":
        ov = str(override).strip()
        p = folder / ov
        if not p.exists():
            matches = [x for x in candidates if x.name == Path(ov).name]
            p = matches[0] if len(matches) == 1 else p
        return (p if p.exists() else None), ("OVERRIDE" if p.exists() else "OVERRIDE_NOT_FOUND"), candidates
    if not candidates:
        return None, "NO_PXP", candidates
    if len(candidates) == 1:
        return candidates[0], "UNIQUE", candidates
    # A plain file plus files explicitly marked Copy can be selected safely.
    noncopies = [p for p in candidates if "copy" not in p.stem.lower()]
    if len(noncopies) == 1 and all("copy" in p.stem.lower() for p in candidates if p != noncopies[0]):
        return noncopies[0], "AUTO_NONCOPY_WITH_COPY_BACKUPS", candidates
    ranked = sorted(candidates, key=lambda p: _candidate_name_score(p, date), reverse=True)
    return ranked[0], "AMBIGUOUS_MULTIPLE_PXP", candidates


def _source_text(value: Any) -> str:
    return "" if value is None or pd.isna(value) else str(value).strip()


def _authoritative_pxp(data_root: Path, row: dict[str, Any]) -> tuple[Path, str, list[Path]]:
    """Open only the October-approved source; scanner choices are provenance."""
    policy = authority().set_index("AnimalID").loc[row["AnimalID"]]
    folder = data_root / str(policy.SourceFolderRelative)
    if (data_root / str(row["RelativeFolder"])).resolve() != folder.resolve():
        raise ValueError(f"Source folder conflicts with authoritative identity: {row['AnimalID']}")
    final = _source_text(row.get("FinalPXP"))
    override = _source_text(row.get("PXPOverride"))
    selected = _source_text(row.get("SelectedPXP"))
    approved = str(policy.AuthoritativePXPFilename)
    for label, value in (("FinalPXP", final), ("PXPOverride", override)):
        if value and value != approved:
            raise ValueError(f"{label} conflicts with authoritative PXP for {row['AnimalID']}: {value}")
    name = final or override or selected
    if name != approved:
        raise ValueError(f"Missing or conflicting authoritative PXP selection for {row['AnimalID']}: {name}")
    path = folder / approved
    if not path.is_file():
        raise FileNotFoundError(f"Authoritative PXP does not exist: {path}")
    if path.resolve().parent != folder.resolve():
        raise ValueError(f"Authoritative PXP resolves outside its animal folder: {path}")
    return path, "AUTHORITATIVE_FINAL_PXP" if final else "AUTHORITATIVE_FALLBACK_FIELD", sorted(folder.glob("*.pxp"))


def scan_dataset(data_root: Path, output: Path) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    data_root = data_root.expanduser().resolve()
    output.mkdir(parents=True, exist_ok=True)
    rows: list[dict[str, Any]] = []
    issues: list[dict[str, Any]] = []
    notebook_flag_rows: list[dict[str, Any]] = []
    for condition_dir, condition in CONDITION_DIRS.items():
        croot = data_root / condition_dir
        if not croot.exists():
            issues.append({"Severity": "ERROR", "Issue": "MISSING_CONDITION_DIRECTORY", "Path": str(croot)})
            continue
        for ztdir in sorted(p for p in croot.iterdir() if p.is_dir() and re.fullmatch(r"ZT\s*\d+", p.name, re.I)):
            zt = int(re.search(r"\d+", ztdir.name).group())
            for animal_dir in sorted(p for p in ztdir.iterdir() if p.is_dir() and DATE_RE.fullmatch(p.name)):
                date = animal_dir.name
                selected, status, candidates = _select_pxp(animal_dir, date)
                files = [p for p in animal_dir.rglob("*") if p.is_file()]
                dats = [p for p in files if p.suffix.lower() == ".dat"]
                abfs = [p for p in files if p.suffix.lower() == ".abf"]
                rlts = [p for p in files if p.suffix.lower() == ".rlt"]
                notebooks = [p for p in files if p.suffix.lower() == ".docx" and not p.name.startswith(("~$", "~WRL"))]
                notebook_flags = _notebook_qc_flags(notebooks)
                for flag in notebook_flags:
                    notebook_flag_rows.append({
                        "Condition": condition, "ZT": zt, "DateCode": date,
                        "RelativeFolder": str(animal_dir.relative_to(data_root)), **flag,
                    })
                regions = set()
                for p in dats:
                    n = p.name.upper()
                    if "DHC" in n or "DHPC" in n or "_DH" in n: regions.add("DH")
                    if "VHC" in n or "VHPC" in n or "_VH" in n: regions.add("VH")
                row = {
                    "Include": True,
                    "Condition": condition,
                    "ZT": zt,
                    "DateCode": date,
                    "AnimalID": f"{condition}_ZT{zt}_{date}",
                    "RelativeFolder": str(animal_dir.relative_to(data_root)),
                    "PXPOverride": "",
                    "SelectedPXP": str(selected.relative_to(animal_dir)) if selected else "",
                    "PXPSelectionStatus": status,
                    "PXPCandidateCount": len(candidates),
                    "PXPCandidates": ";".join(str(p.relative_to(animal_dir)) for p in candidates),
                    "DATCount": len(dats),
                    "ABFCount": len(abfs),
                    "RLTCount": len(rlts),
                    "NotebookCount": len(notebooks),
                    "NotebookFiles": ";".join(p.name for p in notebooks),
                    "NotebookQCFlagCount": len(notebook_flags),
                    "NotebookQCFlags": ";".join(sorted({x["Flag"] for x in notebook_flags})),
                    "FilenameRegions": ";".join(sorted(regions)),
                    "DefaultStimOnset_s": KNOWN_DEFAULT_ONSETS.get((condition, zt, date), 30.0),
                    "Notes": "",
                }
                rows.append(row)
                if status in {"NO_PXP", "OVERRIDE_NOT_FOUND", "AMBIGUOUS_MULTIPLE_PXP"}:
                    sev = "ERROR" if status != "AMBIGUOUS_MULTIPLE_PXP" else "REVIEW"
                    issues.append({"Severity": sev, "Issue": status, "Condition": condition, "ZT": zt, "DateCode": date,
                                   "Path": str(animal_dir), "Details": row["PXPCandidates"]})
                if not notebooks:
                    issues.append({"Severity": "REVIEW", "Issue": "NO_NOTEBOOK", "Condition": condition, "ZT": zt, "DateCode": date, "Path": str(animal_dir)})
                if notebook_flags:
                    issues.append({"Severity": "REVIEW", "Issue": "NOTEBOOK_QC_KEYWORD_HIT", "Condition": condition, "ZT": zt, "DateCode": date,
                                   "Path": str(animal_dir), "Details": ";".join(sorted({x["Flag"] for x in notebook_flags}))})
                if not dats:
                    issues.append({"Severity": "INFO", "Issue": "NO_DAT_AUDIT_FILE", "Condition": condition, "ZT": zt, "DateCode": date, "Path": str(animal_dir)})
    inventory = pd.DataFrame(rows).sort_values(["Condition", "ZT", "DateCode"]).reset_index(drop=True) if rows else pd.DataFrame()
    manifest = inventory.copy()
    issue_df = pd.DataFrame(issues)
    notebook_flag_df = pd.DataFrame(notebook_flag_rows)
    inventory.to_csv(output / "dataset_inventory.csv", index=False)
    manifest.to_csv(output / "cohort_manifest.csv", index=False)
    issue_df.to_csv(output / "preflight_issues.csv", index=False)
    notebook_flag_df.to_csv(output / "notebook_qc_flags.csv", index=False)
    summary = {
        "Version": VERSION,
        "DataRoot": str(data_root),
        "AnimalsFound": int(len(inventory)),
        "ByCell": inventory.groupby(["Condition", "ZT"]).size().reset_index(name="N").to_dict("records") if len(inventory) else [],
        "AmbiguousPXP": int((inventory.PXPSelectionStatus == "AMBIGUOUS_MULTIPLE_PXP").sum()) if len(inventory) else 0,
        "MissingPXP": int((inventory.PXPSelectionStatus == "NO_PXP").sum()) if len(inventory) else 0,
        "NotebookQCFlags": int(len(notebook_flag_df)),
    }
    (output / "SCAN_SUMMARY.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return inventory, manifest, issue_df


def load_timing_overrides(path: Path | None) -> dict[tuple[str, int, str, str, str], float]:
    out: dict[tuple[str, int, str, str, str], float] = {}
    if path is None or not path.exists():
        return out
    d = pd.read_csv(path, dtype={"DateCode": str})
    for _, r in d.iterrows():
        out[(str(r.Condition), int(r.ZT), str(r.DateCode), str(r.Region), str(r.ProtocolID))] = float(r.StimOnset_s)
    return out


def load_manual_qc(path: Path | None) -> list[dict[str, Any]]:
    if path is None or not path.exists():
        return []
    d = pd.read_csv(path, dtype={"DateCode": str})
    return d.to_dict("records")


def _manual_qc_action(rows: list[dict[str, Any]], condition: str, zt: int, date: str, region: str, protocol: str, repeat: int) -> tuple[str | None, str | None]:
    for r in rows:
        def match(field: str, value: Any) -> bool:
            x = str(r.get(field, "*")).strip()
            return x in {"", "*", "nan"} or x.lower() == str(value).lower()
        if all([match("Condition", condition), match("ZT", zt), match("DateCode", date), match("Region", region),
                match("ProtocolID", protocol), match("Repeat", repeat)]):
            return str(r.get("Action", "")).upper(), str(r.get("Reason", ""))
    return None, None


def read_pxp_selected(path: Path) -> tuple[dict[WaveKey, IgorWave], dict[WaveKey, list[str]], str, list[dict[str, Any]]]:
    chosen: dict[WaveKey, tuple[tuple[int, int, int], IgorWave]] = {}
    candidate_paths: dict[WaveKey, list[str]] = {}
    text_chunks: list[bytes] = []
    errors: list[dict[str, Any]] = []
    for rec in iter_pxp(path):
        typ = rec["type"]
        if typ == "wave":
            w: IgorWave = rec["wave"]
            key = parse_standard_wave_name(w.name)
            if key is None:
                continue
            candidate_paths.setdefault(key, []).append(w.full_path)
            n = int(np.asarray(w.data).size) if hasattr(w.data, "size") else 0
            root_bonus = 2 if w.folder_path == ("root",) else 0
            old_bonus = 1 if key.domain == "VoltagePXP" and any("old" in x.lower() for x in w.folder_path) else 0
            rank = (root_bonus if key.domain == "ExactHistoricalK" else old_bonus, n, -len(w.folder_path))
            if key not in chosen or rank > chosen[key][0]:
                chosen[key] = (rank, w)
        elif typ in {"history", "recreation", "procedure"}:
            text_chunks.append(rec["data"])
        elif typ == "wave_error":
            errors.append({k: v for k, v in rec.items() if k != "data"})
    text = b"\n".join(text_chunks).decode("utf-8", errors="replace")
    return {k: v[1] for k, v in chosen.items()}, candidate_paths, text, errors


def _direct_decay_crossing(arrays: dict[str, Any], amplitude: float, fraction: float) -> float:
    decay_t = np.asarray(arrays.get("decay_time", []), float)
    decay_y = np.asarray(arrays.get("decay_envelope", []), float)
    all_t = np.asarray(arrays.get("time", []), float)
    peak_index = arrays.get("peak_index")
    if amplitude <= 0 or len(decay_t) < 3 or len(decay_y) != len(decay_t) or peak_index is None:
        return np.nan
    crossing, _ = inverse_monotonic_crossing(decay_t, decay_y, fraction * amplitude, False)
    if crossing is None or int(peak_index) >= len(all_t):
        return np.nan
    peak_t = float(all_t[int(peak_index)])
    return float(crossing - peak_t) if crossing > peak_t else np.nan


def make_config(root: Path, out: Path, onset: float, protocol_id: str) -> PipelineConfig:
    duration = float(PROTOCOLS[protocol_id]["duration"])
    cfg = PipelineConfig(root_dir=root, output_dir=out, write_excel=False, save_trace_pdf=False)
    cfg.stim_onset_s = float(onset)
    cfg.stim_offset_s = float(onset + duration)
    cfg.baseline_start_s = max(0.0, onset - 20.0)
    cfg.baseline_end_s = max(cfg.baseline_start_s + 1.0, onset - 1.0)
    return cfg


def feature_row(t: np.ndarray, y: np.ndarray, cfg: PipelineConfig) -> dict[str, Any]:
    feat, arrays = analyze_k_trace(t, y, cfg, cutoff_hz=cfg.butter_lowpass_hz)
    peak = _safe_float(feat.get("PeakAmplitude_sensorV"))
    rise = _safe_float(feat.get("RiseSlope_25_75_sensorV_per_s"))
    clear = _safe_float(feat.get("DecaySlope_75_25_sensorV_per_s"))
    ef = rise / clear if rise > 0 and clear > 0 else np.nan
    tau = _safe_float(feat.get("TauDecay_s"))
    auc = _safe_float(feat.get("K_AUC_Fixed_Positive_sensorVs"))
    under = _safe_float(feat.get("UndershootMagnitude_sensorV"))
    feat.update({
        "TraceStart_s": float(arrays["time"][0]), "TraceEnd_s": float(arrays["time"][-1]),
        "PeakAmplitude": peak,
        "AccumulationRate_25_75": rise,
        "ClearanceRate_75_25": clear,
        "EF_AccumulationOverClearance": ef,
        "LogEF_AccumulationOverClearance": math.log(ef) if ef > 0 else np.nan,
        "EBF_AccumulationDominance": (rise - clear) / (rise + clear) if rise > 0 and clear > 0 else np.nan,
        "T1e_Direct_s": _direct_decay_crossing(arrays, peak, 1 / math.e),
        "T50_Direct_s": _direct_decay_crossing(arrays, peak, 0.5),
        "BuskilaClearanceRate_90_10": _safe_float(feat.get("DecaySlope_10_90_sensorV_per_s")),
        "BuskilaAccumulationRate_10_90": _safe_float(feat.get("RiseSlope_10_90_sensorV_per_s")),
        "PeakOverTau_ClearanceRate": peak / tau if peak > 0 and tau > 0 else np.nan,
        "PositiveExposure": auc,
        "PositiveExposurePerPeak_s": auc / peak if peak > 0 else np.nan,
        "K_AUC_Fixed_Positive_per_Peak_s": auc / peak if peak > 0 else np.nan,
        "UndershootMagnitude": under,
        "UndershootPerPeak": under / peak if peak > 0 else np.nan,
    })
    # Recorded crossing evidence is distinct from admitting a finite metric.
    feat["T1eCrossingObserved"] = bool(np.isfinite(feat["T1e_Direct_s"]) and feat["T1e_Direct_s"] > 0)
    return feat


def _pxp_smoothing_evidence(t: np.ndarray, y: np.ndarray, cfg: PipelineConfig,
                            standard: dict[str, Any]) -> dict[str, Any]:
    """Apply the existing binomial-100 sensitivity independently in this domain."""
    clarified = Path(__file__).resolve().parents[4] / "pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts"
    if str(clarified) not in sys.path:
        sys.path.insert(0, str(clarified))
    from extract_dat_primary_protocols import binomial100, smoothing_comparison
    try:
        alternate = feature_row(t, binomial100(y), cfg)
        evidence = smoothing_comparison(standard, alternate)
        fields = ("PeakAmplitude", "EF_AccumulationOverClearance", "RiseTime_25_75_s", "DecayTime_75_25_s")
        valid = all(np.isfinite(_safe_float(f.get(name))) and _safe_float(f.get(name)) > 0
                    for f in (standard, alternate) for name in fields)
        evidence.update({"Binomial100_" + name: alternate.get(name, np.nan) for name in fields})
        evidence["SmoothingEvidenceStatus"] = ("STABLE" if evidence["SmoothingStabilityPassed"] else "UNSTABLE") if valid else "INVALID_METRIC"
        if not valid:
            evidence["SmoothingStabilityPassed"] = pd.NA
        return evidence
    except Exception as exc:
        return {"SmoothingStabilityPassed": pd.NA, "SmoothingEvidenceStatus": "FAILED",
                "SmoothingEvidenceError": f"{type(exc).__name__}: {exc}"}


def _fingerprint(path: Path, row: dict[str, Any], timing_path: Path | None, qc_path: Path | None) -> str:
    st = path.stat()
    payload = {"path": str(path.resolve()), "size": st.st_size, "mtime_ns": st.st_mtime_ns,
               "manifest": row, "timing": str(timing_path), "qc": str(qc_path), "version": VERSION}
    return hashlib.sha256(json.dumps(payload, sort_keys=True, default=str).encode()).hexdigest()


def extract_animal(data_root: Path, manifest_row: dict[str, Any], output: Path,
                   timing_overrides: dict[tuple[str, int, str, str, str], float], manual_qc: list[dict[str, Any]],
                   timing_path: Path | None = None, qc_path: Path | None = None, force: bool = False) -> dict[str, Any]:
    manifest_row = validate_animal(manifest_row)
    condition = str(manifest_row["Condition"])
    zt = int(manifest_row["ZT"])
    date = str(manifest_row["DateCode"])
    animal_id = str(manifest_row.get("AnimalID") or f"{condition}_ZT{zt}_{date}")
    pxp, status, candidates = _authoritative_pxp(data_root, manifest_row)
    animal_out = output / "cache" / condition / f"ZT{zt}" / date
    animal_out.mkdir(parents=True, exist_ok=True)
    fp = _fingerprint(pxp, manifest_row, timing_path, qc_path)
    fp_path = animal_out / "fingerprint.txt"
    trial_path = animal_out / "trial_features.csv"
    if not force and fp_path.exists() and fp_path.read_text().strip() == fp and trial_path.exists():
        return {"AnimalID": animal_id, "Status": "CACHED", "PXP": str(pxp), "TrialCSV": str(trial_path), "Fingerprint": fp}

    waves, duplicate_paths, history, errors = read_pxp_selected(pxp)
    keys = sorted({(k.region, k.protocol_id, k.repeat) for k in waves}, key=lambda x: (x[0], list(PROTOCOLS).index(x[1]), x[2]))
    rows: list[dict[str, Any]] = []
    for region, protocol_id, repeat in keys:
        onset = timing_overrides.get((condition, zt, date, region, protocol_id), float(manifest_row.get("DefaultStimOnset_s", 30.0)))
        cfg = make_config(data_root, animal_out / "internal", onset, protocol_id)
        action, reason = _manual_qc_action(manual_qc, condition, zt, date, region, protocol_id, repeat)
        for domain in ("VoltagePXP", "ExactHistoricalK"):
            key = WaveKey(domain, region, protocol_id, repeat)
            w = waves.get(key)
            if w is None:
                continue
            y = np.asarray(w.data, float).squeeze()
            t = w.x_values()
            n = min(len(t), len(y)); t = t[:n]; y = y[:n]
            try:
                feat = feature_row(t, y, cfg)
                extraction_status = "SUCCESS"
                extraction_error = ""
            except Exception as exc:
                feat = {}
                extraction_status = "FAILED"
                extraction_error = f"{type(exc).__name__}: {exc}"
            sensitivity = {}
            if date in {"230925", "250505", "250506"}:
                sensitivity = (_pxp_smoothing_evidence(t, y, cfg, feat) if extraction_status == "SUCCESS" else
                               {"SmoothingStabilityPassed": pd.NA, "SmoothingEvidenceStatus": "EXTRACTION_FAILED"})
            auto_usable = bool(feat.get("PrimaryUsableAutomated", extraction_status == "SUCCESS"))
            strict = extraction_status == "SUCCESS" and auto_usable
            if action == "EXCLUDE": strict = False
            if action == "INCLUDE" and extraction_status == "SUCCESS": strict = True
            meta = PROTOCOLS[protocol_id]
            rows.append({
                "Version": VERSION, "Condition": condition, "ZT": zt, "DateCode": date, "AnimalID": animal_id,
                "Region": region, "ProtocolID": protocol_id, "ProtocolFamily": meta["family"], "Repeat": repeat,
                "FrequencyHz": meta["frequency"], "StimDuration_s": meta["duration"], "NominalPulses": meta["pulses"],
                "StimOnset_s_Config": onset, "StimOffset_s_Config": onset + meta["duration"],
                "PXPFile": str(pxp), "PXPWave": w.full_path, "PXPWaveCandidates": ";".join(duplicate_paths.get(key, [])),
                "PXPSelectionReason": status, "ScannerSelectedPXP": _source_text(manifest_row.get("SelectedPXP")),
                "Domain": domain, "Units": "mM" if domain == "ExactHistoricalK" else "V",
                "CalibrationProvenance": "Author stored calibrated Igor wave" if domain == "ExactHistoricalK" else "Raw Igor K-electrode wave",
                "CalibrationValid": pd.NA,
                "CalibrationValidationStatus": "UNKNOWN" if domain == "ExactHistoricalK" else "NOT_APPLICABLE",
                "CalibrationValidationReason": "Stored concentration labels require independent source/sensor/unit/zero-reference validation" if domain == "ExactHistoricalK" else "Voltage-domain observation",
                "ExtractionStatus": extraction_status, "ExtractionError": extraction_error,
                "ManualQCAction": action or "", "ManualQCReason": reason or "",
                "StrictEvokedSelected": strict, "ExtensionUsable": strict,
                **feat, **sensitivity,
            })
    trial_df = pd.DataFrame(rows)
    trial_df.to_csv(trial_path, index=False)
    pd.DataFrame(errors).to_csv(animal_out / "pxp_parse_errors.csv", index=False)
    duplicates = []
    for key, paths in duplicate_paths.items():
        if len(paths) > 1:
            duplicates.append({**asdict(key), "Candidates": ";".join(paths), "Selected": waves[key].full_path})
    pd.DataFrame(duplicates).to_csv(animal_out / "duplicate_wave_candidates.csv", index=False)
    audit = {
        "AnimalID": animal_id, "PXP": str(pxp), "PXPSelectionStatus": status, "RecognizedWaveKeys": len(waves),
        "TrialRows": len(trial_df), "VoltageRows": int((trial_df.Domain == "VoltagePXP").sum()) if len(trial_df) else 0,
        "ExactKRows": int((trial_df.Domain == "ExactHistoricalK").sum()) if len(trial_df) else 0,
        "PXPParseErrors": len(errors), "HistoryCharacters": len(history), "Fingerprint": fp,
    }
    (animal_out / "audit.json").write_text(json.dumps(audit, indent=2), encoding="utf-8")
    fp_path.write_text(fp + "\n", encoding="utf-8")
    del waves, trial_df
    gc.collect()
    return {"AnimalID": animal_id, "Status": "SUCCESS", "PXP": str(pxp), "TrialCSV": str(trial_path), **audit}


def aggregate_trials(trace: pd.DataFrame) -> pd.DataFrame:
    trace = admit_rows(trace)
    d = trace[(trace.ExtractionStatus == "SUCCESS") & trace.ExtensionUsable.fillna(False)].copy()
    numeric = [
        "PeakAmplitude", "AccumulationRate_25_75", "ClearanceRate_75_25", "EF_AccumulationOverClearance",
        "LogEF_AccumulationOverClearance", "EBF_AccumulationDominance", "RiseTime_25_75_s", "DecayTime_75_25_s",
        "T1e_Direct_s", "T50_Direct_s", "TauDecay_s", "TauFit_R2", "BuskilaClearanceRate_90_10",
        "BuskilaAccumulationRate_10_90", "PeakOverTau_ClearanceRate", "PositiveExposure", "PositiveExposurePerPeak_s",
        "K_AUC_Fixed_Positive_per_Peak_s", "UndershootMagnitude", "UndershootPerPeak",
    ]
    keys = ["Condition", "ZT", "DateCode", "AnimalID", "Region", "ProtocolID", "ProtocolFamily", "FrequencyHz",
            "StimDuration_s", "NominalPulses", "Domain", "Units"]
    rows = []
    for key, g in d.groupby(keys, dropna=False):
        r = dict(zip(keys, key)); r["TechnicalRepeatCount"] = len(g)
        r["RepeatIDs"] = ";".join(map(str, sorted(g.Repeat.astype(int).tolist())))
        r["ExtensionUsable"] = True
        for c in numeric:
            vals = pd.to_numeric(g[c], errors="coerce").dropna().to_numpy() if c in g else np.array([])
            if c == "EF_AccumulationOverClearance" and np.any(vals > 0):
                r[c] = float(np.exp(np.mean(np.log(vals[vals > 0]))))
            elif c == "LogEF_AccumulationOverClearance" and len(vals):
                r[c] = float(np.mean(vals))
            else:
                r[c] = float(np.mean(vals)) if len(vals) else np.nan
        rows.append(r)
    out = pd.DataFrame(rows)
    if out.empty:
        return out
    out["Peak_RelativeTo2p5Hz"] = np.nan
    for _, g in out.groupby(["Condition", "ZT", "AnimalID", "Region", "Domain"]):
        b = g[g.ProtocolID == "2.5Hz_40s"].PeakAmplitude
        base = float(b.iloc[0]) if len(b) and np.isfinite(b.iloc[0]) and b.iloc[0] > 0 else np.nan
        if np.isfinite(base):
            out.loc[g.index, "Peak_RelativeTo2p5Hz"] = out.loc[g.index, "PeakAmplitude"] / base
    return out


def extract_dataset(data_root: Path, manifest_path: Path, output: Path, timing_path: Path | None,
                    qc_path: Path | None, force: bool = False, continue_on_error: bool = True) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    output.mkdir(parents=True, exist_ok=True)
    manifest = validate_manifest(pd.read_csv(manifest_path, dtype={"DateCode": str}))
    timing = load_timing_overrides(timing_path)
    qc = load_manual_qc(qc_path)
    status_rows = []
    for _, r in manifest.iterrows():
        if not r.Include:
            status_rows.append({"AnimalID": r.get("AnimalID"), "Status": "EXCLUDED_BY_MANIFEST"})
            continue
        try:
            status = extract_animal(data_root, r.to_dict(), output, timing, qc, timing_path, qc_path, force)
            if status.get("AnimalID") != r.AnimalID:
                raise ValueError(f"Extraction status identity mismatch for {r.AnimalID}: {status.get('AnimalID')}")
            status_rows.append(status)
        except Exception as exc:
            status_rows.append({"AnimalID": r.get("AnimalID"), "Status": "FAILED", "Error": f"{type(exc).__name__}: {exc}",
                                "Traceback": traceback.format_exc()})
            if not continue_on_error:
                raise
    statuses = pd.DataFrame(status_rows)
    parts, audit, considered = [], [], set()
    for i, status in statuses[statuses.Status.isin(["SUCCESS", "CACHED"])].iterrows():
        animal = manifest.loc[manifest.AnimalID.eq(status.AnimalID)].iloc[0]
        expected = output / "cache" / animal.Condition / f"ZT{animal.ZT}" / animal.DateCode / "trial_features.csv"
        p = Path(str(status.get("TrialCSV", "")))
        considered.add(expected.absolute())
        try:
            if p.absolute() != expected.absolute() or not p.resolve().is_relative_to((output / "cache").resolve()):
                raise ValueError("TrialCSV is not the current animal's cache path")
            fp = expected.parent / "fingerprint.txt"
            current = status.get("Fingerprint")
            if not isinstance(current, str) or not current or not fp.is_file() or fp.read_text().strip() != current:
                raise ValueError("Missing or stale current extraction fingerprint")
            cached = admit_rows(pd.read_csv(p, dtype={"DateCode": str}), manifest=manifest)
            if cached.empty or not cached.AnimalID.eq(animal.AnimalID).all():
                raise ValueError("Empty cache or cached animal differs from current extraction")
            required = {"ProtocolFamily", "FrequencyHz", "StimDuration_s", "NominalPulses", "Units"}
            if required - set(cached):
                raise ValueError(f"Partial cache; missing aggregation metadata: {sorted(required - set(cached))}")
            if "Version" not in cached or not cached.Version.eq(VERSION).all():
                raise ValueError("Missing or stale cached feature version")
            if not cached.Domain.isin(["VoltagePXP", "ExactHistoricalK"]).all():
                raise ValueError("Cached domain is not a base PXP extraction domain")
            if "ExtractionStatus" not in cached or not cached.ExtractionStatus.isin(["SUCCESS", "FAILED"]).all():
                raise ValueError("Missing or unknown cached extraction status")
            parts.append(cached)
            audit.append({"AnimalID": animal.AnimalID, "TrialCSV": str(p), "Status": "ADMITTED", "Reason": "Current successful extraction and metadata contract"})
        except (ValueError, OSError, pd.errors.ParserError) as exc:
            reason = f"{type(exc).__name__}: {exc}"
            statuses.loc[i, "Status"] = "FAILED"
            statuses.loc[i, "Error"] = "Cache admission: " + reason
            audit.append({"AnimalID": animal.AnimalID, "TrialCSV": str(p), "Status": "REJECTED_CURRENT_CACHE", "Reason": reason})
    # Inventory only: unreferenced caches are never loaded, even if their rows
    # look usable. Historical files remain untouched.
    for p in sorted((output / "cache").rglob("trial_features.csv")):
        if p.absolute() not in considered:
            audit.append({"AnimalID": "", "TrialCSV": str(p), "Status": "REJECTED_NOT_CURRENT_SUCCESS", "Reason": "No successful current included extraction references this cache"})
    statuses.to_csv(output / "extraction_status.csv", index=False)
    pd.DataFrame(audit, columns=["AnimalID", "TrialCSV", "Status", "Reason"]).to_csv(output / "cache_admission_audit.csv", index=False)
    if not continue_on_error and any(a["Status"] == "REJECTED_CURRENT_CACHE" for a in audit):
        raise ValueError("Current cache admission failed; see cache_admission_audit.csv")
    trace = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame()
    protocol = aggregate_trials(trace) if len(trace) else pd.DataFrame()
    trace.to_csv(output / "all_trace_features.csv", index=False)
    protocol.to_csv(output / "all_protocol_features.csv", index=False)
    for domain in ["VoltagePXP", "ExactHistoricalK"]:
        trace[trace.Domain == domain].to_csv(output / f"{domain}_trace_features.csv", index=False) if len(trace) else None
        protocol[protocol.Domain == domain].to_csv(output / f"{domain}_protocol_features.csv", index=False) if len(protocol) else None
    summary = {"Version": VERSION, "ManifestRows": len(manifest), "SuccessfulAnimals": int((statuses.Status.isin(["SUCCESS", "CACHED"])).sum()),
               "FailedAnimals": int((statuses.Status == "FAILED").sum()), "TraceRows": len(trace), "ProtocolRows": len(protocol),
               "Domains": sorted(trace.Domain.dropna().unique().tolist()) if len(trace) else []}
    (output / "EXTRACTION_SUMMARY.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return trace, protocol, statuses


def probe_pxp_candidates(folder: Path, output_csv: Path) -> pd.DataFrame:
    """Parse only candidate PXPs in one ambiguous animal folder."""
    folder = folder.expanduser().resolve()
    rows=[]
    for p in sorted(x for x in folder.rglob('*') if x.is_file() and x.suffix.lower()=='.pxp'):
        try:
            waves, duplicates, history, errors = read_pxp_selected(p)
            exact=[k for k in waves if k.domain=='ExactHistoricalK']
            raw=[k for k in waves if k.domain=='VoltagePXP']
            rows.append({'PXP':str(p.relative_to(folder)),'SizeMB':round(p.stat().st_size/1e6,2),
                         'ExactKStandardKeys':len(exact),'VoltageStandardKeys':len(raw),
                         'Regions':';'.join(sorted({k.region for k in waves})),
                         'Protocols':';'.join(sorted({k.protocol_id for k in waves})),
                         'UniqueKeyCount':len(waves),'DuplicateKeyCount':sum(len(v)>1 for v in duplicates.values()),
                         'WaveParseErrors':len(errors),'HistoryCharacters':len(history),'Status':'PARSED'})
        except Exception as exc:
            rows.append({'PXP':str(p.relative_to(folder)),'SizeMB':round(p.stat().st_size/1e6,2),'Status':f'FAILED:{type(exc).__name__}:{exc}'})
        gc.collect()
    d=pd.DataFrame(rows)
    output_csv.parent.mkdir(parents=True,exist_ok=True);d.to_csv(output_csv,index=False)
    return d
