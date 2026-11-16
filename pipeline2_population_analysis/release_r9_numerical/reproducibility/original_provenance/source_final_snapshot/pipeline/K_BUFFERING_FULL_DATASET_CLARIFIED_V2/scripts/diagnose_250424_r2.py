#!/usr/bin/env python3
"""Read-only 250424 VH calibration/source diagnostics, never a calibration fit.

Native 10 kHz production kinetics are left to the fresh extractor; this script
does not downsample for numerical feature estimation or manufacture missing K.
Plots use display bins only. Waveform comparisons do not set CalibrationValid.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyabf

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src"))
from kbuffer_full.igor_pxp_reader import iter_pxp
from kbuffer_full.protocols import parse_standard_wave_name
from kbuffer_full.pipeline import _read_docx_text
from diagnose_230925_r2 import sha256
import extract_dat_primary_protocols as dat

PRIMARY = ["2.5Hz_40s", "5Hz_20s", "10Hz_10s", "10Hz_30s"]


def display_envelope(ax, t, y, label, maximum_bins=5000):
    """Preserve extrema when reducing samples for display, not measurement."""
    width = max(1, int(np.ceil(len(y) / maximum_bins)))
    n = len(y) // width
    block = y[:n * width].reshape(n, width)
    centers = t[:n * width].reshape(n, width).mean(axis=1)
    ax.fill_between(centers, block.min(axis=1), block.max(axis=1), alpha=.4, label=label)
    ax.plot(centers, np.median(block, axis=1), linewidth=.6)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args()
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=False)
    folder = ROOT / "Kabeer_data/Epileptic Experiment/ZT15/250424"
    pxp = folder / "250424_ZT15_Pilo_Experiment.pxp"
    datfile = folder / "slice2_VHC.dat"
    notebook = folder / "Notebook_24-Apr-2025.docx"
    anchors = ROOT / "updated_handover/KABEER_HISTORICAL_CALIBRATION_REFERENCES_2026-10-13.csv"
    paths = [pxp, datfile, notebook, anchors, folder / "25424002.abf", folder / "25424003.abf"]
    pd.DataFrame([{"SourceFile": str(p), "Bytes": p.stat().st_size, "SHA256": sha256(p)} for p in paths]).to_csv(out / "input_hashes.csv", index=False)
    (out / "notebook.txt").write_text(_read_docx_text(notebook))
    history, inventory, waves = [], [], {}
    for record in iter_pxp(pxp):
        if record["type"] == "wave":
            w = record["wave"]
            key = parse_standard_wave_name(w.name)
            if key and key.region == "VH" and key.protocol_id in PRIMARY:
                inventory.append({"SourceFile": str(pxp), "Wave": w.full_path, "Domain": key.domain,
                                  "ProtocolID": key.protocol_id, "Repeat": key.repeat,
                                  "Samples": w.dims[0], "SamplingHz": 1 / w.axis_delta[0],
                                  "Start_s": w.axis_start[0], "Duration_s": w.dims[0] * w.axis_delta[0],
                                  "RawUnits": w.data_units, "AxisUnits": w.axis_units[0],
                                  "Formula": w.formula.decode(errors="replace")})
                waves[(key.domain, key.protocol_id, key.repeat)] = w
        elif record["type"] in {"history", "recreation", "procedure"}:
            for line in record["data"].decode(errors="replace").splitlines():
                if "32.1071" in line or "937823" in line or ("VH" in line and ("-=" in line or "Smooth" in line)):
                    history.append({"RecordType": record["type"], "HistoryLine": line})
    pd.DataFrame(inventory).to_csv(out / "pxp_wave_inventory.csv", index=False)
    pd.DataFrame(history).to_csv(out / "pxp_calibration_history.csv", index=False)
    agreement, availability = [], []
    for protocol in PRIMARY:
        for rep in (1, 2):
            raw = waves.get(("VoltagePXP", protocol, rep))
            stored = waves.get(("ExactHistoricalK", protocol, rep))
            availability.append({"ProtocolID": protocol, "Repeat": rep, "RawPXPExists": raw is not None,
                                 "StoredKExists": stored is not None, "CalibrationValid": False,
                                 "ValidationStatus": "BLOCKED_PHYSICAL_CALIBRATION_PROVENANCE"})
            if raw is not None and stored is not None:
                voltage = np.asarray(raw.data, dtype=float).squeeze()
                k = np.asarray(stored.data, dtype=float).squeeze()
                expected = 32.1071 * np.exp(voltage / .937823) - 28.6695
                resid = k - expected
                agreement.append({"ProtocolID": protocol, "Repeat": rep, "RawWave": raw.full_path,
                                  "StoredWave": stored.full_path, "Samples": len(k),
                                  "MaxAbsoluteError": float(np.max(np.abs(resid))),
                                  "RMSE": float(np.sqrt(np.mean(resid ** 2))),
                                  "Interpretation": "Equation fidelity only; not physical mM certification"})
    pd.DataFrame(availability).to_csv(out / "protocol_source_availability.csv", index=False)
    pd.DataFrame(agreement).to_csv(out / "stored_k_equation_agreement.csv", index=False)
    inv, _ = dat.series_inventory(datfile)
    pd.DataFrame(inv).to_csv(out / "dat_series_inventory.csv", index=False)
    pseries = dat.protocol_series_map(inv)
    matches = []
    with dat.eng.PatchMasterFile(datfile) as patch:
        for protocol in PRIMARY:
            for rep, (gi, si, label, count) in enumerate(pseries.get(protocol, [])[:2], 1):
                raw = waves.get(("VoltagePXP", protocol, rep))
                if raw is None:
                    continue
                sweep = patch.groups[gi].series[si].sweeps[0]
                ki, li, channels = dat.eng.select_channels(sweep)
                pt, py = raw.x_values(), np.asarray(raw.data, dtype=float).squeeze()
                # Uniformly sample a deterministic comparison grid only. No
                # kinetic/calibration estimator is run on decimated signals.
                for ci, trace in enumerate(sweep.traces):
                    t, y = trace.times(), trace.values()
                    idx = np.arange(0, len(pt), max(1, len(pt) // 100000))
                    idx = idx[(pt[idx] >= t[0]) & (pt[idx] <= t[-1])]
                    dy = np.interp(pt[idx], t, y)
                    slope, offset = np.polyfit(dy, py[idx], 1)
                    resid = py[idx] - (slope * dy + offset)
                    matches.append({"ProtocolID": protocol, "Repeat": rep, "PXPWave": raw.full_path,
                                    "DATSeriesCount": count, "DATSeriesLabel": label, "Channel": ci,
                                    "SelectedByCurrentHeuristic": ci == ki,
                                    "ChannelsJSON": json.dumps(channels), "DATUnits": trace.value_unit(),
                                    "PXPUnits": raw.data_units, "DATSampleCount": len(t),
                                    "ComparisonSamples": len(idx), "PXP_per_DAT_slope": slope,
                                    "PXP_offset": offset, "ResidualRMSE": float(np.sqrt(np.mean(resid ** 2))),
                                    "Correlation": float(np.corrcoef(dy, py[idx])[0, 1]),
                                    "CalibrationValid": False,
                                    "Interpretation": "Source-identity comparison only; no calibration/gain correction applied"})
    pd.DataFrame(matches).to_csv(out / "pxp_dat_source_comparison.csv", index=False)
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt
    metadata = []
    for name in ["25424002.abf", "25424003.abf"]:
        abf = pyabf.ABF(str(folder / name))
        metadata.append({"SourceFile": str(folder / name), "PreferredByNotebook": name == "25424003.abf",
                         "ChannelNames": json.dumps(abf.adcNames), "ChannelUnits": json.dumps(abf.adcUnits),
                         "SamplingHz": abf.dataRate, "Duration_s": abf.dataLengthSec,
                         "Tags": json.dumps(list(zip(abf.tagTimesSec, abf.tagComments))),
                         "CalibrationValid": False, "UseAsCalibration": False})
        fig, axs = plt.subplots(abf.channelCount, 1, figsize=(13, 3 * abf.channelCount), squeeze=False)
        for ax, channel in zip(axs[:, 0], abf.channelList):
            abf.setSweep(0, channel=channel)
            display_envelope(ax, abf.sweepX, abf.sweepY, abf.adcNames[channel])
            for t, comment in zip(abf.tagTimesSec, abf.tagComments):
                ax.axvline(t, color="grey", alpha=.4)
                ax.text(t, .96, comment, transform=ax.get_xaxis_transform(), rotation=90, va="top", fontsize=6)
            ax.set_ylabel(abf.adcNames[channel] + " / " + abf.adcUnits[channel])
        axs[0, 0].set_title(name + ": recorded waveform and original tags; no calibration segment inferred")
        axs[-1, 0].set_xlabel("Time (s)")
        fig.tight_layout()
        fig.savefig(out / (name + "_overview.png"), dpi=150)
        plt.close(fig)
    pd.DataFrame(metadata).to_csv(out / "abf_metadata.csv", index=False)
    # Preserve author reference anchors verbatim; no attempt to force a match.
    refs = pd.read_csv(anchors, dtype={"DateCode": str})
    refs[refs.DateCode.eq("250424")].to_csv(out / "historical_reference_anchors.csv", index=False)
    summary = {"AnimalID": "Epileptic_ZT15_250424", "Region": "VH",
               "Status": "BLOCKED_PHYSICAL_CALIBRATION_PROVENANCE",
               "PreferredFile": "25424003.abf", "AlternativeSubstituted": False,
               "FeaturesComputedHere": False,
               "FeatureReason": "Native 10kHz unchanged production extraction belongs to fresh extraction stage; no downsampled feature estimates",
               "StoredKPrimaryProtocols": sorted({key[1] for key in waves if key[0] == "ExactHistoricalK"}),
               "RawPrimaryProtocols": sorted({key[1] for key in waves if key[0] == "VoltagePXP"})}
    (out / "DIAGNOSTIC_SUMMARY.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
