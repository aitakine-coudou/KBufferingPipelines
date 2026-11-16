"""Actual-estimator provisional export tests; synthetic tables only."""
import contextlib
import io
import json
from pathlib import Path
import tempfile
import unittest
from unittest import mock

import numpy as np
import pandas as pd

from test_r2_statistics import reference_fixture
import analyze_provisional_r2 as provisional


class ProvisionalContracts(unittest.TestCase):
    def fixture(self, root, mixed=False):
        inp = root / "input"; inp.mkdir(); trace = reference_fixture()
        if mixed:
            mask = trace.AnimalID.eq("Control_ZT3_230925") & trace.Region.eq("DH") & trace.ProtocolID.eq("10Hz_30s")
            trace.loc[mask, "SourceType"] = "DAT_RAW"
            trace.loc[mask, "SourceChannelValidated"] = True
            trace.loc[mask, "SelectedKChannel"] = 1
            trace.loc[mask, "SelectedKChannelLabel"] = "K+"
            trace.loc[mask, "SelectedLFPChannel"] = 0
            trace.loc[mask, "DATChannelAdmissionStatus"] = "ADMITTED"
        protocol = trace.drop(columns=["Repeat", "StrictEvokedSelected", "ExtractionStatus", "SourceType"])
        protocol["SelectedSourceTypes"] = trace.SourceType
        trace.to_csv(inp / "RawVoltage_Reconciled_trace_features.csv", index=False)
        protocol.to_csv(inp / "RawVoltage_Reconciled_protocol_features.csv", index=False)
        preflight = root / "preflight.json"; preflight.write_text(json.dumps({"Status": "NO_GO", "AutomatedFailures": ["CALIBRATION_BLOCKED"]}))
        return inp, preflight

    def invoke(self, inp, preflight, out):
        with contextlib.redirect_stdout(io.StringIO()):
            return provisional.main(["--input", str(inp), "--preflight-status", str(preflight), "--output", str(out),
                                     "--bootstrap", "20", "--seed", "11", "--synthetic"])

    def test_source_mask_changes_only_predictor_and_preserves_canonical(self):
        data = reference_fixture(); data["SelectedSourceTypes"] = "PXP_RAW_FALLBACK"
        mask = data.AnimalID.eq("Control_ZT3_230925") & data.Region.eq("DH")
        data.loc[mask & data.ProtocolID.eq("10Hz_30s"), "SelectedSourceTypes"] = "DAT_RAW"
        before = data.copy(deep=True); derived, audit = provisional.admit_load(data)
        pd.testing.assert_frame_equal(data, before)
        pd.testing.assert_frame_equal(derived.drop(columns="Peak_RelativeTo2p5Hz"), before.drop(columns="Peak_RelativeTo2p5Hz"))
        self.assertTrue(derived.loc[mask, "Peak_RelativeTo2p5Hz"].isna().all())
        pd.testing.assert_series_equal(derived.loc[~mask, "Peak_RelativeTo2p5Hz"], before.loc[~mask, "Peak_RelativeTo2p5Hz"])
        self.assertEqual(int(audit.LoadAdmissionStatus.eq("BLOCKED_MIXED_OR_MISSING_SOURCE_SCALE").sum()), 1)

    def test_missing_normalizer_never_uses_finite_cached_predictor(self):
        data = reference_fixture(); data = data[data.ProtocolID.ne("2.5Hz_40s")].copy()
        data["SelectedSourceTypes"] = "PXP_RAW_FALLBACK"
        working, audit = provisional.admit_load(data)
        self.assertTrue(working.Peak_RelativeTo2p5Hz.isna().all())
        self.assertTrue(audit.LoadAdmissionStatus.eq("NOT_ESTIMABLE_MISSING_2P5_NORMALIZER").all())

    def test_real_exports_no_manifold_or_scientific_success_and_metric_N(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp); inp, preflight = self.fixture(root, mixed=True); out = root / "analysis"
            before = {p: p.read_bytes() for p in inp.iterdir()}
            with mock.patch.object(provisional.stats, "healthy_manifold", side_effect=AssertionError("Manifold forbidden")) as manifold:
                self.assertEqual(self.invoke(inp, preflight, out), 0); manifold.assert_not_called()
            for p, contents in before.items(): self.assertEqual(p.read_bytes(), contents)
            manifest = json.loads((out / "RUN_SUMMARY.json").read_text())
            self.assertEqual(manifest["AnalysisStatus"], "PROVISIONAL_VOLTAGE_ONLY")
            self.assertEqual(manifest["ExecutionState"], "EXECUTED_PROVISIONAL")
            self.assertEqual(manifest["Preflight"]["Status"], "NO_GO")
            self.assertTrue(manifest["SyntheticFixture"])
            self.assertFalse((out / "SUCCESS.txt").exists())
            self.assertFalse((out / "tables/09_primary_healthy_manifold_distances.csv").exists())
            phenotype = pd.read_csv(out / "tables/10_integrated_animal_phenotype_vectors.csv")
            self.assertTrue(phenotype.HealthyManifoldDistance.isna().all())
            self.assertEqual(phenotype.AnimalID.nunique(), 7)
            counts = pd.read_csv(out / "audit/16_per_metric_valid_n.csv")
            primary = counts[counts.Scope.eq("PRIMARY_ANIMAL_REGION")]
            self.assertTrue(primary[primary.Metric.eq("TauDecay_s")].NAnimals.eq(0).all())
            self.assertTrue(primary[primary.Metric.eq("HealthyManifoldDistance")].NAnimals.eq(0).all())
            self.assertEqual(set(primary[primary.Metric.eq("T1e_Direct_s")].Units), {"s"})
            self.assertEqual(set(primary[primary.Metric.eq("EF_AccumulationOverClearance")].Units), {"dimensionless"})
            for path in out.rglob("*.csv"):
                table = pd.read_csv(path)
                self.assertIn("AnalysisStatus", table)
                self.assertTrue(table.AnalysisStatus.eq("PROVISIONAL_VOLTAGE_ONLY").all())

    def test_existing_destination_and_wrong_units_reject(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp); inp, preflight = self.fixture(root); out = root / "existing"; out.mkdir()
            with self.assertRaises(FileExistsError): self.invoke(inp, preflight, out)
            path = inp / "RawVoltage_Reconciled_protocol_features.csv"
            d = pd.read_csv(path); d["Units"] = "mM"; d.to_csv(path, index=False)
            with self.assertRaisesRegex(ValueError, "Units"):
                self.invoke(inp, preflight, root / "rejected")
            manifest = json.loads((root / "rejected/RUN_SUMMARY.json").read_text())
            self.assertEqual(manifest["ExecutionState"], "FAILED")

    def test_finite_poor_fit_tau_is_not_counted_as_metric_validated(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp); inp, preflight = self.fixture(root)
            for kind in ["trace", "protocol"]:
                path = inp / f"RawVoltage_Reconciled_{kind}_features.csv"
                data = pd.read_csv(path); data["TauDecay_s"] = 12.; data["TauFit_R2"] = .1
                data["AutomatedQCFlags"] = "TAU_POOR_FIT;AUC_UNRESOLVED_NEGATIVE_END"
                data.to_csv(path, index=False)
            self.invoke(inp, preflight, root / "analysis")
            counts = pd.read_csv(root / "analysis/audit/16_per_metric_valid_n.csv")
            tau = counts[counts.Metric.eq("TauDecay_s")]
            self.assertTrue(tau.NFiniteAnimals.gt(0).all())
            self.assertTrue(tau.NMetricValidatedAnimals.isna().all())
            self.assertTrue(tau.CountBasis.eq("FINITE_AFTER_PRIMARY_QC_NOT_METRIC_VALIDATED").all())
            qc = pd.read_csv(root / "analysis/audit/17_trace_optional_metric_qc.csv")
            self.assertTrue(qc.TauDecay_s.eq(12.).all())
            self.assertTrue(qc.TauFit_R2.eq(.1).all())
            self.assertTrue(qc.AutomatedQCFlags.str.contains("TAU_POOR_FIT").all())


if __name__ == "__main__": unittest.main(verbosity=2)
