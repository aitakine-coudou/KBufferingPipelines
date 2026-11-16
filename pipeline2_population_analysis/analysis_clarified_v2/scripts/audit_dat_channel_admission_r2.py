#!/usr/bin/env python3
"""Audit DAT channel identity using HEKA headers; preserve original extraction.

The old rate/index heuristic is replayed, never replaced with another channel.
Only an unambiguous potassium-labelled voltage channel is admitted. Sampling
rate or channel position alone is not physical source identity. Rejected rows
retain computed measurements, with primary usability disabled in a new table.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src"))
from kbuffer_full.ingress import admit_rows, validate_manifest
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "engine"))
import k_buffering_local_pipeline as eng


class _HeaderTrace:
    def __init__(self, trace):
        self.trace = trace

    def times(self):
        # The selector needs the sampling interval, not a 3-million-point
        # timestamp array. Waveform samples are never requested.
        dt = float(self.trace.hd["TrXInterval"])
        if not np.isfinite(dt) or dt <= 0:
            raise ValueError("Invalid sampling interval in source header")
        return np.array([0.0, dt, 2 * dt])

    def label(self): return self.trace.label()
    def value_unit(self): return self.trace.value_unit()
    def time_unit(self): return self.trace.time_unit()
    def count_samples(self): return self.trace.count_samples()


def potassium_label(label):
    s = str(label).strip().lower()
    if re.search(r"ref|lfp|field", s):
        return False
    return bool(re.fullmatch(r"k(?:\+|ext|[_ -]?(?:raw|sensor|electrode))?", s)
                or re.search(r"\bpotassium\b|\bk\+", s))


def audit_channel(sweep):
    proxies = [_HeaderTrace(trace) for trace in sweep.traces]
    selected, lfp, channels = eng.select_channels(proxies)
    for info, trace in zip(channels, sweep.traces):
        dt = float(trace.hd["TrXInterval"])
        info["SamplingHz"] = 1 / dt
        info["Duration_s"] = max(0, trace.count_samples() - 1) * dt
        info["ADCChannel"] = trace.hd.get("TrAdcChannel")
        info["SourceChannel"] = trace.hd.get("TrSourceChannel")
    chosen = channels[selected]
    labelled = [i for i, item in enumerate(channels) if potassium_label(item["ChannelLabel"])]
    if chosen["ValueUnit"].strip() != "V" or chosen["TimeUnit"].strip() != "s":
        reason = "Selected source units do not match the DAT producer's volts and seconds contract"
    elif len(labelled) != 1 or labelled[0] != selected:
        reason = "Selected channel lacks unique explicit potassium identity; sampling rate/index cannot certify K"
    else:
        reason = "Unique explicit potassium-labelled voltage channel matches the existing selection"
    valid = (chosen["ValueUnit"].strip() == "V" and chosen["TimeUnit"].strip() == "s"
             and len(labelled) == 1 and labelled[0] == selected)
    return {"SourceChannelValidated": valid, "SelectedKChannel": selected,
            "SelectedKChannelLabel": chosen["ChannelLabel"], "SelectedLFPChannel": lfp,
            "DATChannelAdmissionStatus": "ADMITTED" if valid else "REJECTED_UNVERIFIED_CHANNEL",
            "DATChannelAdmissionReason": reason, "DATChannelHeadersJSON": json.dumps(channels)}


def apply_decision(row, decision):
    row = row.copy()
    for field in ["StrictEvokedSelected", "ExtensionUsable", "PrimaryKUsable", "TraceUsable"]:
        if field in row:
            row["Original" + field] = row[field]
            if not decision["SourceChannelValidated"]:
                row[field] = False
    for field, value in decision.items():
        row[field] = value
    return row


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--dat", type=Path, required=True)
    ap.add_argument("--manifest", type=Path, required=True)
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args()
    manifest = validate_manifest(pd.read_csv(args.manifest, dtype={"DateCode": str}))
    frame = admit_rows(pd.read_csv(args.dat, dtype={"DateCode": str}), manifest=manifest)
    if "SourceChannelValidated" in frame:
        raise ValueError("Input has already been channel-audited; use the original extraction table")
    args.output.mkdir(parents=True, exist_ok=False)
    results, audits = [], []
    for filename, group in frame.groupby("DATFile", dropna=False, sort=False):
        try:
            patch = eng.PatchMasterFile(Path(str(filename)))
            opening_error = None
        except (OSError, ValueError, EOFError) as exc:
            patch = None
            opening_error = f"{type(exc).__name__}: {exc}"
        try:
            for index, row in group.iterrows():
                try:
                    if row.get("ExtractionStatus") != "SUCCESS":
                        raise ValueError("Original waveform extraction was not successful")
                    if patch is None:
                        raise ValueError(opening_error)
                    gi, si = float(row.GroupIndex), float(row.SeriesIndex)
                    if not gi.is_integer() or not si.is_integer() or gi < 0 or si < 0:
                        raise ValueError("Invalid extraction series index")
                    series = patch.groups[int(gi)].series[int(si)]
                    if str(series.label()) != str(row.SeriesLabel) or int(series.hd["SeSeriesCount"]) != int(row.SeriesCount):
                        raise ValueError("Source series identity differs from extracted metadata")
                    decision = audit_channel(series.sweeps[0])
                except (ValueError, IndexError, KeyError, AttributeError) as exc:
                    decision = {"SourceChannelValidated": False,
                                "DATChannelAdmissionStatus": "REJECTED_SOURCE_METADATA",
                                "DATChannelAdmissionReason": f"{type(exc).__name__}: {exc}"}
                results.append(apply_decision(row, decision))
                audits.append({"InputRow": int(index), **{k: row.get(k) for k in
                               ["AnimalID", "Region", "ProtocolID", "Repeat", "DATFile", "GroupIndex", "SeriesIndex"]}, **decision})
        finally:
            if patch is not None:
                patch.close()
    candidate = pd.DataFrame(results).sort_index()
    audit = pd.DataFrame(audits)
    candidate.to_csv(args.output / "dat_trace_features_channel_admitted.csv", index=False)
    audit.to_csv(args.output / "dat_channel_admission_audit.csv", index=False)
    summary = {"Input": str(args.dat.resolve()),
               "InputCSV_SHA256": hashlib.sha256(args.dat.read_bytes()).hexdigest(),
               "Rows": len(candidate), "SourceFiles": int(frame.DATFile.nunique()),
               "ChannelValidatedRows": int(candidate.SourceChannelValidated.sum()),
               "RejectedRows": int((~candidate.SourceChannelValidated).sum()),
               "ByStatus": audit.DATChannelAdmissionStatus.value_counts().to_dict(),
               "Policy": "Headers only; no channel substitution; only uniquely explicit K-labelled voltage channels with time in seconds admitted; all measurements preserved"}
    (args.output / "DAT_CHANNEL_ADMISSION_SUMMARY.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
