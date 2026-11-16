"""Synthetic, deterministic contracts for scoped within-animal challenge fits."""
from pathlib import Path
import sys
import unittest

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT / 'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src'),
                str(ROOT / 'pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts')]
from kbuffer_full import statistics
import analyze_robustness_non100hz as robustness


def fixture(reference=True):
    amplitude = np.array([.1, .2, .4, .8])
    return pd.DataFrame({
        'Domain': 'VoltagePXP', 'Units': 'V', 'Condition': 'Control', 'ZT': 3,
        'AnimalID': 'Control_ZT3_230926', 'DateCode': '230926', 'Region': 'DH',
        'ProtocolID': ['2.5Hz_40s', '5Hz_20s', '10Hz_10s', '10Hz_30s'],
        'ProtocolFamily': ['EqualPulse100'] * 3 + ['Primary300Pulse'],
        'FrequencyHz': [2.5, 5, 10, 10], 'ExtensionUsable': True,
        'SelectedSourceTypes': 'PXP_RAW_FALLBACK', 'PeakAmplitude': amplitude,
        'Peak_RelativeTo2p5Hz': amplitude / amplitude[0] if reference else np.nan,
        'EF_AccumulationOverClearance': 3 * amplitude ** .4,
        'AccumulationRate_25_75': 2 * amplitude ** .5,
        'ClearanceRate_75_25': 5 * amplitude ** 1.5,
        'BuskilaClearanceRate_90_10': 999., 'BuskilaAccumulationRate_10_90': 999.,
    })


def fits(data):
    from kbuffer_full.challenge_slopes import fit_challenge_slopes
    return fit_challenge_slopes(data)


def model(data, name='Robustness'):
    return fits(data).set_index('Model').loc[name]


class ChallengeSlopes(unittest.TestCase):
    def test_01_missing_reference_three_protocols_still_fit_existing_entrypoint(self):
        data = fixture(False).iloc[1:].copy()
        result = statistics.animal_protocol_slopes(data).iloc[0]
        self.assertIn('RobustnessAbsSlope', result)
        self.assertAlmostEqual(result.RobustnessAbsSlope, .4)

    def test_02_clarified_entrypoint_no_reference(self):
        result = robustness.fit(fixture(False).iloc[1:])
        self.assertIsNotNone(result)
        self.assertAlmostEqual(result['SignedSlope'], .4)

    def test_03_normalization_invariance_same_points(self):
        data = fixture()
        data.loc[1, 'EF_AccumulationOverClearance'] *= 1.17
        old = stats.linregress(np.log(data.Peak_RelativeTo2p5Hz),
                              np.log(data.EF_AccumulationOverClearance))
        new = model(data)
        self.assertAlmostEqual(new.SignedSlope, old.slope, places=13)
        self.assertAlmostEqual(new.R2, old.rvalue ** 2, places=13)
        x = np.log(data.PeakAmplitude)
        np.testing.assert_allclose(new.CenteredIntercept + new.SignedSlope * (x-x.mean()),
                                   old.intercept + old.slope*np.log(data.Peak_RelativeTo2p5Hz))

    def test_04_common_scale_invariant_but_not_nonlinear_transform(self):
        data = fixture(); changed = data.copy(); changed['PeakAmplitude'] *= 1000
        self.assertAlmostEqual(model(data).SignedSlope, model(changed).SignedSlope, places=13)
        changed['PeakAmplitude'] = data.PeakAmplitude ** 2
        self.assertAlmostEqual(model(changed).SignedSlope, model(data).SignedSlope / 2)

    def test_05_two_protocols_and_flat_predictor_not_estimable(self):
        self.assertEqual(model(fixture().iloc[:2]).FitStatus, 'NOT_ESTIMABLE_FEWER_THAN_3_PROTOCOLS')
        data = fixture(); data['PeakAmplitude'] = 1.
        self.assertEqual(model(data).FitStatus, 'NOT_ESTIMABLE_PREDICTOR_NO_VARIATION')

    def test_06_invalid_values_removed_only_from_affected_model(self):
        data = fixture(); data.loc[0, 'EF_AccumulationOverClearance'] = np.inf
        result = fits(data).set_index('Model')
        self.assertEqual(result.loc['Robustness', 'NProtocolPoints'], 3)
        self.assertEqual(result.loc['ClearanceAmplitude', 'NProtocolPoints'], 4)
        self.assertEqual(result.loc['ClearanceRise', 'NProtocolPoints'], 4)
        data.loc[1, 'PeakAmplitude'] = -1
        self.assertTrue(pd.isna(model(data).SignedSlope))

    def test_07_duplicate_protocols_rejected_not_trial_pseudoreplication(self):
        data = pd.concat([fixture(), fixture().iloc[:1]], ignore_index=True)
        with self.assertRaisesRegex(ValueError, 'Duplicate.*protocol'):
            fits(data)

    def test_08_100hz_is_never_used(self):
        data = fixture(); extra = data.iloc[:1].copy()
        extra['ProtocolID'] = '100Hz_1s'; extra['PeakAmplitude'] = 1000
        result = model(pd.concat([data, extra], ignore_index=True))
        self.assertEqual(result.NProtocolPoints, 4)
        self.assertNotIn('100Hz', result.ProtocolsUsed)
        self.assertAlmostEqual(result.SignedSlope, .4)

    def test_09_source_and_scale_mixing_rejected(self):
        data = fixture(); data.loc[0, 'SelectedSourceTypes'] = 'DAT_RAW'
        self.assertEqual(model(data).FitStatus, 'NOT_ESTIMABLE_SOURCE_SCALE_CONFLICT')
        data = fixture(); data['SourceScaleID'] = ['gain1', 'gain1', 'gain2', 'gain1']
        self.assertEqual(model(data).FitStatus, 'NOT_ESTIMABLE_SOURCE_SCALE_CONFLICT')

    def test_10_missing_source_units_and_malformed_boolean_rejected(self):
        data = fixture(); data['SelectedSourceTypes'] = pd.NA
        self.assertEqual(model(data).FitStatus, 'NOT_ESTIMABLE_SOURCE_SCALE_UNKNOWN')
        data = fixture(); data['Units'] = 'mM'
        self.assertEqual(model(data).FitStatus, 'NOT_ESTIMABLE_DOMAIN_UNITS_CONFLICT')
        data = fixture(); data['ExtensionUsable'] = 'False?'
        with self.assertRaisesRegex(ValueError, 'invalid Boolean'):
            fits(data)

    def test_11_model_specific_eligibility_unknown_never_affirmative(self):
        data = fixture(); data['ClearanceRate_75_25_Eligible'] = [True, True, pd.NA, False]
        result = fits(data).set_index('Model')
        self.assertEqual(result.loc['Robustness', 'NProtocolPoints'], 4)
        self.assertEqual(result.loc['ClearanceAmplitude', 'NProtocolPoints'], 2)
        self.assertTrue(pd.isna(result.loc['ClearanceRise', 'SignedSlope']))

    def test_12_scaling_coefficients_use_core_rates_and_explicit_units(self):
        result = fits(fixture()).set_index('Model')
        amp = result.loc['ClearanceAmplitude']; rise = result.loc['ClearanceRise']
        self.assertAlmostEqual(amp.SignedSlope, 1.5)
        self.assertAlmostEqual(amp.CoefficientAtReference, 5.)
        self.assertEqual(amp.PredictorReferenceUnits, 'V')
        self.assertEqual(amp.ResponseReferenceUnits, 'V/s')
        self.assertAlmostEqual(rise.SignedSlope, 3.)
        self.assertAlmostEqual(rise.CoefficientAtReference, 5/8)
        self.assertEqual(rise.PredictorColumn, 'AccumulationRate_25_75')
        self.assertEqual(rise.ResponseColumn, 'ClearanceRate_75_25')

    def test_13_model_based_ci_and_loo_reported(self):
        data = fixture(); data.loc[1, 'EF_AccumulationOverClearance'] *= 1.17
        result = model(data)
        reference = stats.linregress(np.log(data.PeakAmplitude), np.log(data.EF_AccumulationOverClearance))
        self.assertAlmostEqual(result.SlopeSE, reference.stderr)
        self.assertAlmostEqual(result.SlopeCI95Low,
                               reference.slope - stats.t.ppf(.975, 2)*reference.stderr)
        self.assertEqual(result.ResidualDF, 2)
        self.assertEqual(result.LOOEstimableFits, 4)
        self.assertEqual(result.UncertaintyType, 'OLS_MODEL_BASED_CONDITIONAL_ON_PROTOCOL_POINTS')
        self.assertAlmostEqual(result.PredictorLogRange, np.log(8.))
        sparse = model(data.iloc[1:])
        self.assertEqual(sparse.LOOEstimableFits, 0)
        self.assertEqual(sparse.LOOStatus, 'NOT_ESTIMABLE_AFTER_OMISSION_FEWER_THAN_3_PROTOCOLS')

    def test_14_domains_separate_and_concentration_requires_evidence(self):
        voltage = fixture(); concentration = fixture()
        concentration['Domain'] = 'ExactHistoricalK'; concentration['Units'] = 'mM'
        concentration['SelectedSourceTypes'] = 'PXP_STORED_HISTORICAL_K'
        mixed = pd.concat([voltage, concentration], ignore_index=True)
        result = fits(mixed)
        self.assertEqual(len(result), 6)
        self.assertTrue(result[result.Domain.eq('ExactHistoricalK')].SignedSlope.isna().all())
        concentration['CalibrationValid'] = True
        concentration['CalibrationValidationStatus'] = 'VALIDATED'
        self.assertEqual(model(concentration).FitStatus, 'ESTIMATED')


if __name__ == '__main__':
    unittest.main()
