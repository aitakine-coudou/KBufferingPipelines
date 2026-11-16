#!/usr/bin/env python3
"""Targeted, read-only 230925 VH10Hz30 source and landmark diagnostic.

Uses unchanged production extractors/thresholds. Outputs are candidates only;
neither a shared historical equation nor a usable stored wave certifies mM.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src"))
from kbuffer_full.igor_pxp_reader import iter_pxp
from kbuffer_full.protocols import parse_standard_wave_name
from kbuffer_full.pipeline import make_config, feature_row, _read_docx_text
from kbuffer_full.local_trace import analyze_k_trace
import extract_dat_primary_protocols as dat


def sha256(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args()
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=False)
    folder = ROOT / "Kabeer_data/Control Experiment/ZT3/230925"
    calibration = ROOT / "Kabeer_data/Control Experiment/ZT3/230926"
    pxp = folder / "230925_Exp_bis.pxp"
    datfile = folder / "slice2_VHPC.dat"
    hashes, histories, inventory, waves, rows, lfp_waves = [], [], [], [], [], []
    sources = [pxp, datfile, *folder.glob("Notebook*.docx"),
               *calibration.glob("Notebook*.docx"), *sorted((calibration / "calibration data").glob("*"))]
    for path in sources:
        if path.is_file():
            hashes.append({"SourceFile": str(path), "Bytes": path.stat().st_size, "SHA256": sha256(path)})
    pd.DataFrame(hashes).to_csv(out / "input_hashes.csv", index=False)
    for path in [*folder.glob("Notebook*.docx"), *calibration.glob("Notebook*.docx")]:
        (out / (path.stem + ".txt")).write_text(_read_docx_text(path))
    for record in iter_pxp(pxp):
        if record["type"] == "wave":
            w = record["wave"]
            key = parse_standard_wave_name(w.name)
            if key and key.region == "VH" and key.protocol_id == "10Hz_30s":
                name = w.full_path
                y, t = np.asarray(w.data, float).squeeze(), w.x_values()
                meta = {"Source": "PXP", "SourceFile": str(pxp), "Wave": name,
                        "Domain": key.domain, "Repeat": key.repeat, "RawUnits": w.data_units,
                        "AxisUnits": w.axis_units[0], "Samples": len(y),
                        "Start_s": float(t[0]), "End_s": float(t[-1]),
                        "Delta_s": w.axis_delta[0], "Formula": w.formula.decode(errors="replace"),
                        "WaveNotes": w.notes.decode(errors="replace")}
                inventory.append(meta)
                waves.append((meta, t, y))
        elif record["type"] in {"history", "recreation", "procedure"}:
            for line in record["data"].decode(errors="replace").splitlines():
                if ("VH" in line and "10Hz30" in line) or "63.6" in line or "3.8*" in line:
                    histories.append({"RecordType": record["type"], "HistoryLine": line})
    pd.DataFrame(histories).to_csv(out / "pxp_relevant_history.csv", index=False)
    inv, _ = dat.series_inventory(datfile)
    pd.DataFrame(inv).to_csv(out / "dat_series_inventory.csv", index=False)
    target = dat.protocol_series_map(inv).get("10Hz_30s", [])
    with dat.eng.PatchMasterFile(datfile) as patch:
        for rep, (gi, si, label, count) in enumerate(target, 1):
            sweep = patch.groups[gi].series[si].sweeps[0]
            ki, li, channels = dat.eng.select_channels(sweep)
            w = sweep.traces[ki]
            t, y = w.times(), w.values()
            cfg = make_config(folder, out, 10.0, "10Hz_30s")
            lfp = dat.eng.detect_stimulus_from_lfp(sweep.traces[li].times(), sweep.traces[li].values(), cfg) if li is not None else {}
            if li is not None:
                lw = sweep.traces[li]
                lfp_waves.append((rep, lw.times(), lw.values()))
            meta = {"Source": "DAT", "SourceFile": str(datfile), "Wave": label,
                    "Domain": "RawVoltage_DAT", "Repeat": rep,
                    "SeriesCount": count, "GroupIndex": gi, "SeriesIndex": si,
                    "RawUnits": w.value_unit(), "AxisUnits": w.time_unit(),
                    "Channel": ki, "ChannelsJSON": json.dumps(channels), "Samples": len(y),
                    "Start_s": float(t[0]), "End_s": float(t[-1]),
                    "Delta_s": float(np.median(np.diff(t))), **lfp}
            inventory.append(meta)
            waves.append((meta, np.asarray(t), np.asarray(y)))
    pd.DataFrame(inventory).to_csv(out / "wave_inventory.csv", index=False)
    agreement = []
    for meta, t, y in waves:
        if meta["Domain"] != "ExactHistoricalK":
            continue
        for rm, rt, raw in waves:
            if rm["Domain"] != "VoltagePXP" or rm["Repeat"] != meta["Repeat"]:
                continue
            if len(t) != len(rt) or not np.array_equal(t, rt):
                raise ValueError("Stored K and raw PXP use different time axes")
            expected = 3.5 + 3.8 * raw + 63.6 * raw ** 2
            agreement.append({"Repeat": meta["Repeat"], "StoredWave": meta["Wave"],
                              "InputWave": rm["Wave"], "Equation": "3.5 + 3.8*V + 63.6*V**2",
                              "MaxAbsoluteError": float(np.max(np.abs(y - expected))),
                              "RMSE": float(np.sqrt(np.mean((y - expected) ** 2))),
                              "Interpretation": "Stored-wave computation fidelity; physical calibration validation is separate"})
    pd.DataFrame(agreement).to_csv(out / "stored_k_equation_agreement.csv", index=False)
    # Use the independent ABF reader for channels/units rather than the old
    # audit parser's known ambiguous string-table offsets.
    import pyabf
    abf_rows = []
    for path in sorted((calibration / "calibration data").glob("*.abf")):
        abf = pyabf.ABF(str(path), loadData=False)
        abf_rows.append({"SourceFile": str(path), "Channels": json.dumps(abf.adcNames),
                         "Units": json.dumps(abf.adcUnits), "SampleRateHz": abf.dataRate,
                         "Duration_s": abf.dataLengthSec, "Tags": json.dumps(list(zip(abf.tagTimesSec, abf.tagComments)))})
    pd.DataFrame(abf_rows).to_csv(out / "calibration_abf_metadata.csv", index=False)
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt
    fig, axs = plt.subplots(len(waves), 1, figsize=(12, max(4, 3 * len(waves))), squeeze=False)
    for ix, (meta, t, y) in enumerate(waves):
        cfg = make_config(folder, out, 10.0, "10Hz_30s")
        feat, arrays = analyze_k_trace(t, y, cfg, cutoff_hz=cfg.butter_lowpass_hz)
        standard = {**feat, **feature_row(t, y, cfg)}
        alt = feature_row(t, dat.binomial100(y), cfg)
        comparison = dat.smoothing_comparison(standard, alt)
        rows.append({**meta, "Processing": "production_unchanged", **standard, **comparison})
        rows.append({**meta, "Processing": "binomial100_then_production_sensitivity", **alt})
        ax = axs[ix, 0]
        step = max(1, len(t) // 5000)
        ax.plot(t[::step], arrays["raw_baseline_corrected"][::step], alpha=.3, linewidth=.5, label="raw baseline corrected")
        ax.plot(t[::step], arrays["analysis_trace"][::step], linewidth=.8, label="production")
        ax.plot(arrays["rise_time"], arrays["rise_envelope"], linewidth=.8, label="rise envelope")
        ax.plot(arrays["decay_time"], arrays["decay_envelope"], linewidth=.8, label="decay envelope")
        ax.axvspan(10, 40, color="grey", alpha=.15)
        for key in ["RiseLowTime_25_75_s", "RiseHighTime_25_75_s", "DecayHighTime_25_75_s", "DecayLowTime_25_75_s"]:
            v = feat.get(key)
            if v is not None:
                ax.axvline(v, linestyle=":", linewidth=.8)
        ax.set_title(f'{meta["Source"]} r{meta["Repeat"]} {meta["Wave"]}: {feat["QCStatusAutomated"]} {feat["AutomatedQCFlags"]}', fontsize=8)
        ax.set_ylabel(meta["Domain"] + "\n" + str(meta["RawUnits"]))
        ax.legend(fontsize=6, loc="upper right")
    axs[-1, 0].set_xlabel("Time (s); stimulus 10–40 s; vertical lines are existing 25/75% landmarks")
    fig.tight_layout()
    fig.savefig(out / "waveform_landmarks.png", dpi=150)
    plt.close(fig)
    if lfp_waves:
        fig, axs = plt.subplots(len(lfp_waves), 1, figsize=(12, 3 * len(lfp_waves)), squeeze=False)
        for ax, (rep, t, y) in zip(axs[:, 0], lfp_waves):
            # Max/min in 10 ms bins preserves stimulus transients for visual
            # verification; no event realignment or measurement gate is added.
            width = max(1, int(round(.01 / float(np.median(np.diff(t))))))
            n = len(t) // width
            block = y[:n * width].reshape(n, width)
            centers = t[:n * width].reshape(n, width).mean(axis=1)
            ax.fill_between(centers, block.min(axis=1), block.max(axis=1), alpha=.6)
            ax.axvspan(10, 40, color="grey", alpha=.15)
            ax.set_xlim(5, 45)
            ax.set_title(f"DAT VH10Hz30 r{rep}: recorded LFP, 10 ms extrema; configured stimulus 10–40 s")
            ax.set_ylabel("Recorded V")
        axs[-1, 0].set_xlabel("Time (s)")
        fig.tight_layout()
        fig.savefig(out / "lfp_stimulus_alignment.png", dpi=150)
        plt.close(fig)
    pd.DataFrame(rows).to_csv(out / "candidate_features.csv", index=False)
    matches = []
    for meta, t, y in waves:
        if meta["Source"] != "PXP":
            continue
        for dm, dt, dy in waves:
            if dm["Source"] != "DAT" or dm["Repeat"] != meta["Repeat"]:
                continue
            mask = (t >= dt[0]) & (t <= dt[-1])
            target_y = np.interp(t[mask], dt, dy)
            slope, offset = np.polyfit(target_y, y[mask], 1)
            resid = y[mask] - (slope * target_y + offset)
            # Comparison only, never a new calibration or source selection.
            matches.append({"PXPWave": meta["Wave"], "Domain": meta["Domain"], "Repeat": meta["Repeat"],
                            "DATSeriesCount": dm["SeriesCount"], "SamplesCompared": int(mask.sum()),
                            "PXP_per_DAT_slope": slope, "PXP_offset": offset,
                            "ResidualRMSE": float(np.sqrt(np.mean(resid ** 2))),
                            "Correlation": float(np.corrcoef(target_y, y[mask])[0, 1]),
                            "Interpretation": "Descriptive waveform comparison only; no calibration certification"})
    pd.DataFrame(matches).to_csv(out / "pxp_dat_waveform_comparison.csv", index=False)
    summary = {"AnimalID": "Control_ZT3_230925", "Region": "VH", "ProtocolID": "10Hz_30s",
               "StimulusWindow_s": [10, 40], "ThresholdsModified": False,
               "ScientificStatus": "TARGETED_DIAGNOSTIC_ONLY_NOT_CALIBRATION_CERTIFICATION",
               "InputFilesHashed": len(hashes), "WaveCandidates": len(waves)}
    (out / "DIAGNOSTIC_SUMMARY.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
