"""Production reader metadata fixtures; no waveform data are read.

--baseline demonstrates acceptance failures of the existing unguarded
select_channels heuristic; default exercises the new admission boundary.
"""
from pathlib import Path
import sys
import unittest
from unittest import mock
import tempfile
from types import SimpleNamespace
import contextlib
import pandas as pd
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "engine"))
import k_buffering_local_pipeline as eng

BASELINE = "--baseline" in sys.argv
if BASELINE:
    sys.argv.remove("--baseline")


def sweep(labels, rates=None, units=None):
    rates = rates or [10000] * len(labels)
    units = units or ["V"] * len(labels)
    traces = [eng.HekaTrace(None, {"TrLabel": label, "TrYUnit": unit, "TrXUnit": "s",
                                   "TrXInterval": 1 / rate, "TrXStart": 0,
                                   "TrTimeOffset": 0, "TrDataPoints": 100})
              for label, rate, unit in zip(labels, rates, units)]
    return eng.HekaSweep(None, {}, traces)


def admission(value):
    if BASELINE:
        selected, _, _ = eng.select_channels(value)
        return {"SourceChannelValidated": True, "SelectedKChannel": selected}
    from audit_dat_channel_admission_r2 import audit_channel
    return audit_channel(value)


class DATChannelAdmission(unittest.TestCase):
    def test_same_rate_adc2_adc3_is_rejected(self):
        s = sweep(["Adc-2", "Adc-3"])
        self.assertEqual(eng.select_channels(s)[0], 0)  # real legacy regression
        self.assertFalse(admission(s)["SourceChannelValidated"])

    def test_lowest_rate_without_identity_is_not_proof(self):
        self.assertFalse(admission(sweep(["Adc-2", "Adc-3"], [10000, 100]))["SourceChannelValidated"])

    def test_explicit_potassium_label_is_admitted(self):
        r = admission(sweep(["LFP", "K+"], [10000, 100]))
        self.assertTrue(r["SourceChannelValidated"])
        self.assertEqual(r["SelectedKChannel"], 1)

    def test_wrong_units_do_not_become_voltage(self):
        self.assertFalse(admission(sweep(["K+"], [100], ["A"]))["SourceChannelValidated"])

    def test_reference_channel_is_not_potassium_measurement(self):
        self.assertFalse(admission(sweep(["K_ref"], [100]))["SourceChannelValidated"])

    def test_audit_reads_headers_only(self):
        s = sweep(["LFP", "K+"])
        with mock.patch.object(eng.HekaTrace, "values", side_effect=AssertionError("raw read forbidden")), \
             mock.patch.object(eng.HekaTrace, "times", side_effect=AssertionError("time allocation forbidden")):
            self.assertTrue(admission(s)["SourceChannelValidated"])

    def test_rejection_preserves_values_and_original_eligibility(self):
        import pandas as pd
        row = pd.Series({"StrictEvokedSelected": True, "ExtensionUsable": True,
                         "PrimaryKUsable": True, "PeakAmplitude": .42, "ExtractionStatus": "SUCCESS"})
        if BASELINE:
            result = row.copy()
        else:
            from audit_dat_channel_admission_r2 import apply_decision
            result = apply_decision(row.copy(), {"SourceChannelValidated": False,
                                             "DATChannelAdmissionStatus": "REJECTED",
                                             "DATChannelAdmissionReason": "Unknown label"})
        self.assertTrue(row.StrictEvokedSelected)
        self.assertFalse(result.StrictEvokedSelected)
        self.assertFalse(result.ExtensionUsable)
        self.assertFalse(result.PrimaryKUsable)
        self.assertTrue(result.OriginalStrictEvokedSelected)
        self.assertEqual(result.PeakAmplitude, .42)
        self.assertEqual(result.ExtractionStatus, "SUCCESS")

    def producer(self, labels):
        import extract_dat_primary_protocols as producer
        with tempfile.TemporaryDirectory() as name:
            root = Path(name)
            manifest = pd.read_csv(ROOT / "config/Cohort_Final.csv", dtype={"DateCode": str})
            mpath = root / "manifest.csv"
            manifest.to_csv(mpath, index=False)
            animal = manifest.loc[manifest.AnimalID.eq("Control_ZT3_230926")].iloc[0]
            folder = root / str(animal.RelativeFolder)
            folder.mkdir(parents=True)
            (folder / "Notebook_synthetic.docx").touch()
            sw = sweep(labels)
            series = SimpleNamespace(sweeps=[sw])
            patch = SimpleNamespace(groups=[SimpleNamespace(series=[series])])
            args = SimpleNamespace(data_root=root, manifest=mpath, qc_rules=root / "no_qc.csv",
                                   output=root / "output", include_100hz_sensitivity=False)
            protocol = pd.DataFrame([{"SliceNumber": 1, "NotebookRegionLabel": "DH", "ProtocolID": "10Hz_30s",
                                      "Repeat": 1, "SeriesCount": 1, "NotebookText": "synthetic protocol",
                                      "NotebookInterrupted": False, "NotebookSpontaneous": False}])
            inventory = [{"GroupIndex": 0, "SeriesIndex": 0, "SeriesCount": 1,
                          "SeriesLabel": "train10Hz30sec", "SweepCount": 1}]
            features = {"PrimaryUsableAutomated": True, "PeakAmplitude_sensorV": 1,
                        "RiseSlope_25_75_sensorV_per_s": 2, "DecaySlope_75_25_sensorV_per_s": 1}
            raw_access = mock.Mock(return_value=np.zeros(100)) if "K+" in labels else mock.Mock(side_effect=AssertionError("Unverified source read"))
            with mock.patch.object(producer.argparse.ArgumentParser, "parse_args", return_value=args), \
                 mock.patch.object(producer, "notebook_protocol_map", return_value=protocol), \
                 mock.patch.object(producer, "select_dat", side_effect=lambda f, region, override: (folder / "slice1_DHC.dat", "synthetic") if region == "DH" else (None, "none")), \
                 mock.patch.object(producer, "series_inventory", return_value=(inventory, {1: [(0, 0, "train10Hz30sec")]})), \
                 mock.patch.object(eng, "PatchMasterFile", side_effect=lambda _: contextlib.nullcontext(patch)), \
                 mock.patch.object(eng.HekaTrace, "values", raw_access), \
                 mock.patch.object(eng, "analyze_k_trace", return_value=(features, {})) as analyze:
                producer.main()
            result = pd.read_csv(args.output / "dat_trace_features.csv")
            return result.iloc[0], analyze.call_count, raw_access.call_count

    def test_producer_rejects_before_read_or_analysis(self):
        row, analysis_calls, raw_reads = self.producer(["Adc-2", "Adc-3"])
        self.assertEqual(row.ExtractionStatus, "SOURCE_CHANNEL_UNVERIFIED")
        self.assertFalse(row.StrictEvokedSelected)
        self.assertFalse(row.SourceChannelValidated)
        self.assertEqual(analysis_calls, 0)
        self.assertEqual(raw_reads, 0)

    def test_producer_admits_explicit_k_channel_without_changing_rank(self):
        row, analysis_calls, raw_reads = self.producer(["LFP", "K+"])
        self.assertEqual(row.ExtractionStatus, "SUCCESS")
        self.assertTrue(row.SourceChannelValidated)
        self.assertEqual(row.SelectedKChannel, 1)
        self.assertTrue(row.StrictEvokedSelected)
        self.assertEqual(analysis_calls, 1)
        self.assertGreater(raw_reads, 0)


if __name__ == "__main__":
    unittest.main(verbosity=2)
