"""Read accepted 10-Hz/30-s measurements; derive only the requested offset features.

No recording reader, filter, calibration, fit or simulation is called. Technical
trials remain separate in this export. Existing reliability decisions are read,
not recalculated. Run from any directory with the existing scientific environment.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
OUT = Path(__file__).resolve().parents[1] / "data"
R9 = ROOT / "extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_full_advanced_r9_20261017T183242Z"
REPAIR = ROOT / "extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_report_repair_20261018T215959Z"
KEYS = ["Condition", "ZT", "DateCode", "AnimalID", "Region", "ProtocolID", "Repeat", "Domain"]


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def flag(value):
    if isinstance(value, (bool, np.bool_)):
        return bool(value)
    if isinstance(value, str) and value in {"True", "False"}:
        return value == "True"
    raise ValueError(f"Unknown required Boolean: {value!r}")


def offset_features(t, response, peak_amplitude, peak_time, onset, offset, peak_eligible):
    """Measure offset response without extrapolation, refiltering or clipping.

    The supplied peak is the accepted producer's local median, not a newly
    selected maximum. Invalid trials can retain an indicator for inspection,
    but no inspection-only value is eligible for animal aggregation.
    """
    peak_eligible = flag(peak_eligible)
    before = float(peak_time < offset) if np.isfinite(peak_time) else np.nan
    coverage = False
    fraction = np.nan
    if peak_eligible:
        t, response = np.asarray(t), np.asarray(response)
        if (t.ndim != 1 or response.shape != t.shape or len(t) < 2
                or not np.isfinite(t).all() or not np.isfinite(response).all()
                or not np.all(np.diff(t) > 0)
                or not np.isfinite(peak_amplitude) or peak_amplitude <= 0):
            raise ValueError("Accepted peak requires finite ordered response arrays and a positive amplitude")
        coverage = bool(t[0] <= offset <= t[-1])
        if coverage and onset <= peak_time < offset:
            fraction = float(np.interp(offset, t, response) / peak_amplitude)
    return {"PeakBeforeOffset": before, "PeakBeforeOffsetEligible": peak_eligible,
            "OffsetCovered": coverage, "FractionPeakRemainingAtOffset": fraction,
            "FractionEligible": bool(peak_eligible and coverage and onset <= peak_time < offset)}


def terminal_measurement(value, exposure_eligible):
    """Retain the existing terminal median and the exposure reliability gate."""
    return float(value), bool(flag(exposure_eligible) and np.isfinite(value))


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    trial_file = R9 / "02_population_adjudicated/historical_trial_features.csv"
    eligibility_file = R9 / "02_population_adjudicated/historical_per_trial_metric_eligibility.csv"
    manifest_file = REPAIR / "waveforms/PROCESSED_WAVEFORM_TRIAL_MANIFEST.csv"
    trials = pd.read_csv(trial_file)
    trials = trials.loc[trials.ProtocolID.eq("10Hz_30s")].copy()
    eligibility = pd.read_csv(eligibility_file)
    eligibility = eligibility.loc[eligibility.ProtocolID.eq("10Hz_30s")].copy()
    manifest = pd.read_csv(manifest_file)
    manifest = manifest.loc[manifest.Domain.eq("HistoricalAppliedK")].copy()
    assert not trials.duplicated(KEYS).any()
    assert not eligibility.duplicated(KEYS + ["Metric"]).any()
    assert not manifest.duplicated(KEYS).any()
    assert len(trials) == len(manifest) == 176
    assert not trials.AnimalID.isin(["Control_ZT3_250401", "Epileptic_ZT8_240515"]).any()
    assert trials.StimDuration_s.eq(30).all()
    joined = trials.merge(manifest, on=KEYS, how="outer", validate="one_to_one", indicator=True,
                          suffixes=("", "_manifest"))
    assert joined._merge.eq("both").all()
    evidence = eligibility.set_index(KEYS + ["Metric"])
    rows, array_checks = [], []
    for item in joined.to_dict("records"):
        identity = tuple(item[key] for key in KEYS)
        peak = evidence.loc[identity + ("PeakAmplitude",)]
        exposure = evidence.loc[identity + ("PositiveExposure",)]
        peak_ok, exposure_ok = flag(peak.Eligible), flag(exposure.Eligible)
        assert peak_ok == flag(item["MeasurementEligible"])
        onset, offset = float(item["StimOnset_s"]), float(item["StimOffset_s"])
        peak_time, peak_amplitude = float(item["PeakTime_s"]), float(item["PeakAmplitude"])
        time_to_peak = float(item["TimeToPeakFromStim_s"])
        assert np.isclose(time_to_peak, peak_time - onset, rtol=0, atol=1e-12)
        t = response = None
        if peak_ok:
            assert flag(item["ProcessedExportExists"])
            assert item["FeatureRegressionStatus"] == "STRICT_PASS"
            assert flag(item["ExistingContractPass"])
            path = Path(item["ExportNPZ"])
            actual_sha = sha(path)
            assert actual_sha == item["ExportNPZSHA256"]
            with np.load(path, allow_pickle=False) as arrays:
                t, response = arrays["time"], arrays["processed_response"]
                assert np.array_equal(arrays["time_from_stimulus_onset"], t - onset)
            assert t.shape == response.shape and np.isfinite(response).all()
            assert np.isfinite(t).all() and np.all(np.diff(t) > 0)
            response_sha = hashlib.sha256(np.ascontiguousarray(response, dtype=float).tobytes()).hexdigest()
            assert response_sha == item["ProcessedResponseSHA256"]
            config = json.loads(Path(item["ConfigJSON"]).read_text())
            assert np.isclose(t[int(config["PeakIndex"])], peak_time, rtol=0, atol=1e-10)
            coverage = bool(t[0] <= offset <= t[-1])
            array_checks.append({**{k: item[k] for k in KEYS}, "ExportNPZ": str(path.relative_to(ROOT)),
                                 "ExpectedSHA256": item["ExportNPZSHA256"], "ActualSHA256": actual_sha,
                                 "ProcessedResponseSHA256": response_sha, "OffsetCovered": coverage,
                                 "PeakIndexMatchesAcceptedPeakTime": True})
        # The historical terminal measurement is the existing 10-s median,
        # not a newly sampled terminal point or a new baseline calculation.
        offset_result = offset_features(t, response, peak_amplitude, peak_time, onset, offset, peak_ok)
        coverage = offset_result["OffsetCovered"]
        fraction = offset_result["FractionPeakRemainingAtOffset"]
        terminal, terminal_ok = terminal_measurement(float(item["AUC_EndMedian_hKU"]), exposure_ok)
        if terminal_ok:
            assert t is not None and t[0] <= offset + 110 <= offset + 120 <= t[-1]
            terminal_mask = (t >= offset + 110) & (t <= offset + 120)
            assert np.isclose(np.median(response[terminal_mask]), terminal, rtol=1e-12, atol=1e-12)
        specs = [
            ("TimeOfPeakFromOnset_s", time_to_peak, peak_ok, "s",
             "ACCEPTED_PEAK_ELIGIBILITY", "TimeToPeakFromStim_s",
             "Exact copy of accepted peak time minus train onset; no new peak detection."),
            ("PeakBeforeOffset", offset_result["PeakBeforeOffset"],
             offset_result["PeakBeforeOffsetEligible"], "dimensionless", "ACCEPTED_PEAK_ELIGIBILITY", "PeakTime_s;StimOffset_s",
             "1 if accepted peak is strictly before train offset, otherwise 0. Animal mean is the proportion of eligible technical trials."),
            ("FractionPeakRemainingAtOffset", fraction, offset_result["FractionEligible"],
             "dimensionless", "ACCEPTED_PEAK_ELIGIBILITY_AND_PEAK_DURING_TRAIN_AND_OFFSET_COVERAGE",
             "processed_response;PeakAmplitude;PeakTime_s;StimOffset_s",
             "Linear interpolation of the unchanged full-rate processed response at offset, divided by the accepted 0.30-s local-median peak; no clipping."),
            ("Terminal10sMedianResponse", terminal, terminal_ok, "hKU",
             "ACCEPTED_POSITIVE_EXPOSURE_ELIGIBILITY", "AUC_EndMedian_hKU",
             "Existing median from offset+110 through offset+120 seconds; full-window baseline/drift and late-negative-end rules inherited unchanged."),
        ]
        for metric, value, eligible, units, gate, feature, method in specs:
            if eligible:
                reason = "PASS_ACCEPTED_GATES"
            elif metric == "Terminal10sMedianResponse":
                reason = str(exposure.Reason) if not exposure_ok else "NONFINITE_EXISTING_TERMINAL_MEDIAN"
            elif not peak_ok:
                reason = str(peak.Reason)
            elif not coverage:
                reason = "OFFSET_OUTSIDE_PROCESSED_RECORDING"
            else:
                reason = "PEAK_NOT_STRICTLY_DURING_TRAIN"
            rows.append({**{k: item[k] for k in KEYS}, "Metric": metric, "Value": value,
                         "Eligible": bool(eligible), "Units": units, "Reason": reason,
                         "AdmissionGate": gate, "Method": method, "SourceFeature": feature,
                         "ProvenanceFile": str(trial_file.relative_to(ROOT)),
                         "ExportNPZ": str(item["ExportNPZ"]) if peak_ok else "",
                         "PXPWave": item["PXPWave"], "SourceDecision": item["SourceDecision"]})
    result = pd.DataFrame(rows)
    assert not result.duplicated(KEYS + ["Metric"]).any()
    assert np.isfinite(result.loc[result.Eligible, "Value"]).all()
    result.to_csv(OUT / "new_trial_features.csv", index=False)
    pd.DataFrame(array_checks).to_csv(OUT / "processed_array_integrity_checks.csv", index=False)
    summary = result.groupby(["Metric", "Condition", "ZT", "Region"], dropna=False).agg(
        TrialSlots=("Value", "size"), EligibleTrials=("Eligible", "sum")).reset_index()
    summary.to_csv(OUT / "new_feature_trial_counts.csv", index=False)
    result.groupby(["Metric", "Eligible", "Reason"], dropna=False).size().rename("Count").reset_index().to_csv(
        OUT / "new_feature_missing_reasons.csv", index=False)
    manifest_out = {
        "InputFiles": [{"Path": str(p.relative_to(ROOT)), "SHA256": sha(p)} for p in
                       [trial_file, eligibility_file, manifest_file]],
        "Script": str(Path(__file__).relative_to(ROOT)), "ScriptSHA256": sha(__file__),
        "TrialSlots": len(trials), "AcceptedFullRateArraysRead": len(array_checks),
        "OutputRows": len(result), "FeatureCounts": result.groupby("Metric").Eligible.sum().to_dict(),
        "RawRecordingsRead": 0, "FiltersRun": 0, "CalibrationTransformsRun": 0,
        "FeatureProducerExecutions": 0, "PhysicalCalibrationClaimed": False,
        "NoImputation": True, "NoResponseClipping": True,
        "Coordinate": "Existing accepted full-rate time arrays; stimulation onset/offset read per trial.",
    }
    (OUT / "new_feature_provenance.json").write_text(json.dumps(manifest_out, indent=2) + "\n")
    print(json.dumps(manifest_out["FeatureCounts"], indent=2))


if __name__ == "__main__":
    main()
