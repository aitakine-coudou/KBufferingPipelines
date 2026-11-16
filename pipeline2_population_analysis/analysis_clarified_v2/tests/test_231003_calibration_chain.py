from pathlib import Path
import sys, unittest
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
try:
    import audit_231003_calibration_chain as chain
except ImportError:
    chain = None


class OneChainContracts(unittest.TestCase):
    def setUp(self):
        self.assertIsNotNone(chain, 'One-chain numerical evidence helper is absent')

    def test_typed_cells_do_not_decode_string_references_as_numbers(self):
        import struct
        data = struct.pack('<Hd', 0x1000, 3.5) + struct.pack('<Hd', 0xd000, .25)
        np.testing.assert_array_equal(chain.numeric_cells(data, 2, 2), [3.5, .25])
        with self.assertRaises(ValueError):
            chain.numeric_cells(struct.pack('<Hd', 0xd800, 3.5), 2, 1)

    def test_plateau_windows_are_explicit_and_mV_is_not_silently_volts(self):
        t = np.arange(10.)
        result = chain.plateau_stats(t, np.arange(10.) * 100., 2., 5., 'mV')
        self.assertEqual(result['NRecordedSamples'], 4)
        self.assertAlmostEqual(result['Mean_V'], .35)
        for start, stop, unit in [(5., 2., 'mV'), (15., 20., 'mV'), (2., 5., 'arbitrary')]:
            with self.subTest(start=start, stop=stop, unit=unit), self.assertRaises(ValueError):
                chain.plateau_stats(t, t, start, stop, unit)

    def test_recovered_inverse_fit_preserves_the_recorded_reference(self):
        raw = np.array([.02, .04, .08, .16, .32])
        total = 3.56 + 4.0312 * (raw - .02) + 85.06 * (raw - .02) ** 2
        result = chain.reconstruct_fit(raw, total)
        np.testing.assert_allclose(result['Coefficients'], [3.56, 4.0312, 85.06], rtol=1e-10)
        self.assertEqual(result['RecordedReference_V'], .02)

    def test_perfect_historical_match_cannot_override_missing_physical_evidence(self):
        evidence = dict(SensorIdentity=True, StandardMapping=True, CalibrationCoordinate=True,
                        ExperimentalCoordinate=True, PhysicalGain=True, FitValidation=True)
        self.assertTrue(chain.admission_decision(evidence)['Admitted'])
        for field in evidence:
            for unknown in [False, None, 'True']:
                with self.subTest(field=field, value=unknown):
                    decision = chain.admission_decision(evidence | {field: unknown})
                    self.assertFalse(decision['Admitted'])
                    self.assertIn(field, decision['UnresolvedEvidence'])


if __name__ == '__main__': unittest.main(verbosity=2)
