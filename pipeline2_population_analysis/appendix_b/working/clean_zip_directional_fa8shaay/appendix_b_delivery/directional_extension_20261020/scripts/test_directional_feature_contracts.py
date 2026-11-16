"""Deterministic measurement contracts; synthetic arrays and accepted metadata only."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
import unittest

import numpy as np
import pandas as pd

from extract_directional_features import OUT, ROOT, flag, offset_features, terminal_measurement


class OffsetFeatureContracts(unittest.TestCase):
    def setUp(self):
        self.t = np.array([0.0, 2.0, 4.0])
        self.s = np.array([0.0, 3.0, 2.0])

    def test_before_offset_uses_interpolation_in_accepted_response_coordinate(self):
        measured = offset_features(self.t, self.s, 3.0, 2.0, 0.0, 3.0, True)
        self.assertEqual(measured["PeakBeforeOffset"], 1.0)
        self.assertTrue(measured["FractionEligible"])
        self.assertAlmostEqual(measured["FractionPeakRemainingAtOffset"], 2.5 / 3.0)

    def test_peak_after_offset_is_excluded_from_offset_fraction(self):
        measured = offset_features(self.t, self.s, 3.0, 2.0, 0.0, 1.0, True)
        self.assertEqual(measured["PeakBeforeOffset"], 0.0)
        self.assertTrue(measured["PeakBeforeOffsetEligible"])
        self.assertFalse(measured["FractionEligible"])
        self.assertTrue(np.isnan(measured["FractionPeakRemainingAtOffset"]))

    def test_peak_exactly_at_offset_is_not_strictly_before_offset(self):
        measured = offset_features(self.t, self.s, 3.0, 2.0, 0.0, 2.0, True)
        self.assertEqual(measured["PeakBeforeOffset"], 0.0)
        self.assertFalse(measured["FractionEligible"])
        self.assertTrue(np.isnan(measured["FractionPeakRemainingAtOffset"]))

    def test_missing_offset_coverage_does_not_extrapolate(self):
        measured = offset_features(self.t, self.s, 3.0, 2.0, 0.0, 5.0, True)
        self.assertFalse(measured["OffsetCovered"])
        self.assertFalse(measured["FractionEligible"])
        self.assertTrue(np.isnan(measured["FractionPeakRemainingAtOffset"]))

    def test_fraction_is_not_clipped_to_one(self):
        measured = offset_features(self.t, self.s, 1.0, 2.0, 0.0, 3.0, True)
        self.assertEqual(measured["FractionPeakRemainingAtOffset"], 2.5)

    def test_ineligible_peak_cannot_admit_an_offset_measurement(self):
        measured = offset_features(None, None, 3.0, 2.0, 0.0, 3.0, False)
        self.assertFalse(measured["PeakBeforeOffsetEligible"])
        self.assertFalse(measured["FractionEligible"])
        self.assertTrue(np.isnan(measured["FractionPeakRemainingAtOffset"]))

    def test_invalid_ordered_coordinate_is_rejected(self):
        with self.assertRaisesRegex(ValueError, "finite ordered"):
            offset_features(self.t[::-1], self.s, 3.0, 2.0, 0.0, 3.0, True)
        with self.assertRaisesRegex(ValueError, "positive amplitude"):
            offset_features(self.t, self.s, 0.0, 2.0, 0.0, 3.0, True)

    def test_measurement_does_not_modify_arrays(self):
        before_t, before_s = self.t.tobytes(), self.s.tobytes()
        offset_features(self.t, self.s, 3.0, 2.0, 0.0, 3.0, True)
        self.assertEqual(self.t.tobytes(), before_t)
        self.assertEqual(self.s.tobytes(), before_s)

    def test_terminal_measurement_keeps_negative_value_and_exposure_gate(self):
        self.assertEqual(terminal_measurement(-0.5, True), (-0.5, True))
        self.assertEqual(terminal_measurement(-0.5, False), (-0.5, False))
        self.assertFalse(terminal_measurement(np.nan, True)[1])

    def test_missing_or_malformed_boolean_cannot_admit_measurement(self):
        for value in [None, np.nan, "unknown", "", "yes"]:
            with self.subTest(value=value), self.assertRaises(ValueError):
                flag(value)


class AcceptedDataContracts(unittest.TestCase):
    def test_existing_input_files_remain_byte_identical(self):
        manifest = json.loads((OUT / "new_feature_provenance.json").read_text())
        for row in manifest["InputFiles"]:
            with self.subTest(path=row["Path"]):
                self.assertEqual(hashlib.sha256((ROOT / row["Path"]).read_bytes()).hexdigest(), row["SHA256"])
        arrays = pd.read_csv(OUT / "processed_array_integrity_checks.csv")
        self.assertEqual(len(arrays), 170)
        self.assertTrue(arrays.ExpectedSHA256.eq(arrays.ActualSHA256).all())

    def test_fixture_refactor_preserved_exact_measurement_table(self):
        reference = json.loads((OUT / "new_trial_features.before_helper_sha256.json").read_text())
        self.assertEqual(hashlib.sha256((ROOT / reference["Path"]).read_bytes()).hexdigest(), reference["SHA256"])

    def test_no_missing_or_excluded_value_enters_eligible_rows(self):
        rows = pd.read_csv(OUT / "new_trial_features.csv")
        self.assertFalse(rows.duplicated(["AnimalID", "Region", "ProtocolID", "Repeat", "Metric"]).any())
        self.assertFalse(rows.AnimalID.isin(["Control_ZT3_250401", "Epileptic_ZT8_240515"]).any())
        self.assertTrue(np.isfinite(rows.loc[rows.Eligible, "Value"]).all())
        blocked = rows[rows.Reason.eq("PEAK_NOT_STRICTLY_DURING_TRAIN")]
        self.assertEqual(len(blocked), 6)
        self.assertFalse(blocked.Eligible.any())
        self.assertTrue(blocked.Value.isna().all())
        self.assertEqual(rows.groupby("Metric").Eligible.sum().to_dict(), {
            "FractionPeakRemainingAtOffset": 164, "PeakBeforeOffset": 170,
            "Terminal10sMedianResponse": 133, "TimeOfPeakFromOnset_s": 170})


if __name__ == "__main__":
    unittest.main(verbosity=2)
