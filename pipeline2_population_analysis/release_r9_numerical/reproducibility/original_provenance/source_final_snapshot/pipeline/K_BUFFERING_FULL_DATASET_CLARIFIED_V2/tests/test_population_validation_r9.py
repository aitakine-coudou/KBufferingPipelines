"""Independent validator assertions detect deliberately contaminated metadata."""
from pathlib import Path
import sys
import unittest

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'scripts'))
from validate_population_r9 import (
    CORE, SUPPLEMENTAL, EF, GROUP, TRACE, expected_policy, assert_identities,
    aggregation_checks, ef_checks, flag,
    metric_semantics,
    declared_family_adjustment,
)


def synthetic_design():
    policy, grid = expected_policy()
    records = []
    for row in grid.to_dict('records'):
        for i, metric in enumerate(CORE+SUPPLEMENTAL, 1):
            base = 'hKU' if row['Domain'] == 'HistoricalAppliedK' else 'V'
            unit = ('s' if metric.endswith('_s') else base+'/s' if 'Rate' in metric else
                    base if metric in ['PeakAmplitude', 'UndershootMagnitude'] else
                    base+'*s' if metric in ['PositiveExposure', 'NegativeExposureMagnitude'] else 'dimensionless')
            value = 1. if metric == 'UndershootPresence' else .3 if metric == 'EBF_AccumulationDominance' else float(i)
            records.append(row | dict(Metric=metric, Value=value, Units=unit,
                                      Eligible=True, Repeat=1, EligibilityStatus='ESTIMATED', Reason=''))
    trials = pd.DataFrame(records)
    animals = trials.drop(columns=['Repeat', 'EligibilityStatus', 'Reason']).copy()
    animals['NTrials'] = 1
    animals['NEligibleTrials'] = 1
    animals['NTrialEligibilityRecords'] = 1
    animals['NRecordedTrials'] = 1
    animals['RepeatIDsUsed'] = '1'
    animals['MetricStatus'] = 'ESTIMATED'
    animals['MissingReason'] = ''
    animals['TechnicalSD'] = np.nan
    animals['TechnicalSE'] = np.nan
    trace = grid.assign(Repeat=1, ExtractionStatus='SUCCESS')
    return policy, grid, animals, trials, trace


class IndependentPopulationValidationR9(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.policy, cls.grid, cls.animals, cls.trials, cls.trace = synthetic_design()

    def test_independent_cohort_keeps_exact45_88_352_design_and_date_alias(self):
        self.assertEqual(len(self.policy), 45)
        self.assertEqual(len(self.grid), 704)
        self.assertIn('Epileptic_ZT15_250402', set(self.policy.AnimalID))
        self.assertNotIn('Control_ZT3_250401', set(self.policy.AnimalID))
        assert_identities(self.grid, self.policy, 'synthetic')

    def test_identity_and_singleton_region_contamination_rejected(self):
        for animal, region in [('Control_ZT3_250401', 'DH'), ('Epileptic_ZT8_240515', 'VH'),
                               ('Epileptic_ZT3_240516', 'DH'), ('Epileptic_ZT8_250128', 'VH')]:
            q = self.grid.iloc[:1].copy()
            q['AnimalID'] = animal; q['Region'] = region
            condition, zt, date = animal.split('_')
            q['Condition'] = condition; q['ZT'] = int(zt[2:]); q['DateCode'] = date
            with self.subTest(animal=animal, region=region):
                with self.assertRaises(AssertionError):
                    assert_identities(q, self.policy, 'mutated')

    def test_full_single_trial_aggregation_and_mismatched_value_detection(self):
        result = aggregation_checks(self.animals, self.trials, self.trace, self.grid)
        self.assertEqual(result['OneValidTrialAnimalProtocolMetrics'], len(self.animals))
        self.assertEqual(result['MaximumAggregateOrTechnicalError'], 0.)
        changed = self.animals.copy(); changed.loc[0, 'Value'] += 1
        with self.assertRaisesRegex(AssertionError, 'numerical mismatch'):
            aggregation_checks(changed, self.trials, self.trace, self.grid)

    def test_missing_design_slot_and_duplicate_trial_rejected(self):
        with self.assertRaisesRegex(AssertionError, 'missing or extra design slot'):
            aggregation_checks(self.animals.iloc[1:], self.trials, self.trace, self.grid)
        with self.assertRaisesRegex(AssertionError, 'Duplicate trial-metric'):
            aggregation_checks(self.animals, pd.concat([self.trials, self.trials.iloc[:1]]), self.trace, self.grid)

    def test_EF_rate_and_time_identity_detects_wrong_direction(self):
        base = self.grid.iloc[0].to_dict() | dict(Repeat=1)
        values = {'RiseTime_25_75_s': 2., 'DecayTime_75_25_s': 6.,
                  'AccumulationRate_25_75': 1.5, 'ClearanceRate_75_25': .5,
                  EF: 3., 'LogEF_AccumulationOverClearance': np.log(3.)}
        e = pd.DataFrame([base | dict(Metric=m, Value=v, Eligible=True) for m, v in values.items()])
        r = ef_checks(e)
        self.assertEqual(r['EligibleEFTrials'], 1)
        bad = e.copy(); bad.loc[bad.Metric.eq(EF), 'Value'] = 1/3
        with self.assertRaisesRegex(AssertionError, 'EF rate identity'):
            ef_checks(bad)

    def test_required_boolean_and_no_physical_admission(self):
        for value in ['maybe', '', np.nan, 'yes', 2]:
            with self.subTest(value=str(value)):
                with self.assertRaises(AssertionError):
                    flag(value)
        q = self.grid.iloc[:1].assign(PhysicalAdmission=True)
        with self.assertRaisesRegex(AssertionError, 'physical admission asserted'):
            assert_identities(q, self.policy, 'mutated')

    def test_binary_trial_presence_and_fractional_animal_presence_differ(self):
        q = pd.DataFrame([dict(Domain='HistoricalAppliedK', Metric='UndershootPresence',
                               Value=.5, Units='dimensionless', Eligible=True)])
        metric_semantics(q)
        with self.assertRaisesRegex(AssertionError, 'Trial undershoot presence is not binary'):
            metric_semantics(q, trial_level=True)

    def test_nonestimable_hypothesis_stays_in_declared_multiplicity_denominator(self):
        p = [.01, np.nan, .04]
        np.testing.assert_allclose(declared_family_adjustment(p, 'HOLM'), [.03, np.nan, .08], equal_nan=True)
        np.testing.assert_allclose(declared_family_adjustment(p, 'BH_FDR'), [.03, np.nan, .06], equal_nan=True)


if __name__ == '__main__':
    unittest.main()
