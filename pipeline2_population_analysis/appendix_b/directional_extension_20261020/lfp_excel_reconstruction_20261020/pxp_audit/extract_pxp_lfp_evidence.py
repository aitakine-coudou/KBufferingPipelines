"""Read two original PXP experiments; retain small historical LFP outputs only.

No DAT/ABF reader, signal filter, calibration or population inference is called.
All exported wave values are preserved numerical evidence, not new measurements.
"""
from __future__ import annotations
import hashlib
import json
from pathlib import Path
import re
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(ROOT / "extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src"))
from kbuffer_full.igor_pxp_reader import iter_pxp

OUT = Path(__file__).resolve().parent
R6 = ROOT / "extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_applied_calibration_r6_20261015T191034Z/01_inventory"


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for b in iter(lambda: f.read(8 * 1024 * 1024), b""): h.update(b)
    return h.hexdigest()


def array_sha(value):
    return hashlib.sha256(np.ascontiguousarray(value).tobytes()).hexdigest()


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    manifests, summaries, arguments, matches, graph_totals = [], [], [], [], []
    for date in ["231002", "231003"]:
        animal = "Control_ZT3_" + date
        pxp = ROOT / "Kabeer_data/Control Experiment/ZT3" / date / (date + "_Experiment.pxp")
        expected = pd.read_csv(R6 / "PXP_input_sha256.csv")
        history_path = R6 / animal / "history.txt"
        history = history_path.read_text(errors="replace").splitlines()
        calls = []
        for line, text in enumerate(history, 1):
            m = re.search(r'PopSpike\("([^"]+)"\s*,\s*([^)]*)\)', text)
            if m:
                nums = [float(x.strip()) for x in m.group(2).split(",")]
                call = {"AnimalID": animal, "HistoryLine": line, "Wave": m.group(1),
                        **{f"NumericArgument{i+1}": x for i, x in enumerate(nums)}}
                calls.append(call)
                arguments.append(call)
        small, raw, metadata = {}, {}, []
        for record in iter_pxp(pxp):
            if record["type"] != "wave": continue
            wave = record["wave"]
            if not isinstance(wave.data, np.ndarray) or wave.data.dtype.kind not in "fi": continue
            size = wave.data.size
            keep_raw = wave.name in {c["Wave"] for c in calls}
            keep_small = size <= 1000
            if keep_small: small[wave.full_path] = np.asarray(wave.data)
            if keep_raw: raw[wave.name] = np.asarray(wave.data)
            if keep_raw or keep_small:
                metadata.append({"AnimalID": animal, "PXPWave": wave.full_path, "N": size,
                                 "Units": wave.data_units, "AxisStart": wave.axis_start[0],
                                 "AxisDelta": wave.axis_delta[0], "AxisUnits": wave.axis_units[0],
                                 "Dtype": str(wave.data.dtype), "ArraySHA256": array_sha(wave.data),
                                 "Notes": wave.notes.decode("utf-8", errors="replace"),
                                 "Formula": wave.formula.decode("utf-8", errors="replace"),
                                 "SavedSmallArray": keep_small})
        np.savez_compressed(OUT / f"{date}_small_original_waves.npz", **small)
        pd.DataFrame(metadata).to_csv(OUT / f"{date}_wave_metadata.csv", index=False)
        # Numerical summaries retain both candidate integral types. No choice is
        # made solely from closeness to a workbook value.
        for name, value in small.items():
            if "integral" not in name.lower(): continue
            if re.search(r'(?:DH|VH)_(?:10Hz30|10Hz10|5Hz20|2_5Hz40)_[12]_lfp(?:_PSP)? integral$', name, re.I):
                summaries.append({"AnimalID": animal, "PXPWave": name, "N": len(value),
                                  "Sum": float(np.sum(value)), "Mean": float(np.mean(value)),
                                  "SumFloat64": float(np.sum(value, dtype=np.float64)),
                                  "MeanFloat64": float(np.mean(value, dtype=np.float64)),
                                  "Min": float(np.min(value)), "Max": float(np.max(value)),
                                  "ArraySHA256": array_sha(value)})
        # The remaining working arrays can describe the last function call,
        # which may be a dose variant. They are not admitted biological trials.
        by_leaf = {name.split(":")[-1]: value for name, value in small.items()}
        retained_raw_segments = {}
        for call in calls:
            leaf = call["Wave"]
            if leaf not in raw: continue
            y = raw[leaf]
            start, count, length = [int(call[f"NumericArgument{i}"]) for i in [1, 2, 3]]
            standard = bool(re.search(r'_(?:10Hz30|10Hz10|5Hz20|2_5Hz40)_[12]_lfp$', leaf, re.I))
            for candidate_spacing in [1000, 2000, 4000]:
                starts = start + np.arange(count, dtype=int) * candidate_spacing
                valid = starts + length <= len(y)
                if not valid.all(): continue
                segments = y[starts[:, None] + np.arange(length)[None, :]]
                if standard:
                    retained_raw_segments[f"{leaf}__line{call['HistoryLine']}__spacing{candidate_spacing}"] = segments
            for working in ["intermidiate", "copy", "PSPwave", "diffint"]:
                if working not in by_leaf: continue
                v = by_leaf[working]
                if len(v) != length: continue
                # Check only directly evidenced call/last-pulse alignments;
                # arbitrary shifts and gains are not optimized here.
                for spacing in [1000, 2000, 4000]:
                    idx = start + (count - 1) * spacing
                    if idx + length > len(y): continue
                    s = y[idx:idx + length].astype(float)
                    diff = v.astype(float) - s
                    matches.append({"AnimalID": animal, "WorkingWave": working, "CallHistoryLine": call["HistoryLine"],
                                    "CallWave": leaf, "StandardTrial": standard, "PulseSpacingSamplesCandidate": spacing,
                                    "PulseIndexCandidateZeroBased": count - 1, "StartIndexCandidate": idx,
                                    "ExactRawMatch": bool(np.array_equal(v, s)),
                                    "RawRMSE": float(np.sqrt(np.mean(diff**2))),
                                    "OffsetOnlyMean": float(np.mean(diff)), "OffsetOnlyResidualMax": float(np.max(np.abs(diff - np.mean(diff))))})
        np.savez_compressed(OUT / f"{date}_call_aligned_segment_candidates.npz", **retained_raw_segments)
        # Read the large tail working array once; identify exact raw-array
        # equality at the recorded cut point. No fitting or filtering.
        for record in iter_pxp(pxp):
            if record["type"] != "wave": continue
            w = record["wave"]
            if w.name != "testfile": continue
            for call in calls:
                if call["Wave"] not in raw: continue
                start = int(call["NumericArgument1"])
                candidate = raw[call["Wave"]][start:]
                if candidate.shape == w.data.shape:
                    plus_difference = w.data.astype(float) - candidate.astype(float)
                    minus_difference = w.data.astype(float) + candidate.astype(float)
                    matches.append({"AnimalID": animal, "WorkingWave": "testfile", "CallHistoryLine": call["HistoryLine"],
                                    "CallWave": call["Wave"], "StartIndexCandidate": start,
                                    "ExactRawMatch": bool(np.array_equal(candidate, w.data)),
                                    "RawRMSE": float(np.sqrt(np.mean(plus_difference**2))),
                                    "PlusOneOffset": float(np.mean(plus_difference)),
                                    "PlusOneMaxResidual": float(np.max(np.abs(plus_difference - np.mean(plus_difference)))),
                                    "MinusOneOffset": float(np.mean(minus_difference)),
                                    "MinusOneMaxResidual": float(np.max(np.abs(minus_difference - np.mean(minus_difference))))})
        manifests.append({"AnimalID": animal, "PXP": str(pxp.relative_to(ROOT)), "PXP_SHA256": sha(pxp),
                          "History": str(history_path.relative_to(ROOT)), "HistorySHA256": sha(history_path),
                          "RawWavesRead": len(raw), "SmallWavesExported": len(small),
                          "RawWaveValuesChanged": False})
        print(animal, "small", len(small), "raw", len(raw), flush=True)
    pd.DataFrame(summaries).to_csv(OUT / "standard_integral_array_summaries.csv", index=False)
    pd.DataFrame(arguments).to_csv(OUT / "recorded_popspike_arguments.csv", index=False)
    pd.DataFrame(matches).to_csv(OUT / "working_array_call_alignment.csv", index=False)
    (OUT / "ORIGINAL_INPUT_MANIFEST.json").write_text(json.dumps(manifests, indent=2) + "\n")


if __name__ == "__main__": main()
