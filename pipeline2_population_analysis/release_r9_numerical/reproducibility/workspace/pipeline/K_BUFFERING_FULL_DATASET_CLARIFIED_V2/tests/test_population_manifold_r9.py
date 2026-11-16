"""Nested reference-feature leakage and identifiability contracts."""
from pathlib import Path
import sys
import unittest

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[3]/'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src'))
from kbuffer_full.population_reference_r9 import matched_resilience
from kbuffer_full.population_manifold_r9 import nested_healthy_manifold
from test_population_reference_r9 import fixture


def manifold_fixture(ncontrol=12, nepi=2):
    protocol = fixture(ncontrol=ncontrol, nepi=nepi, noise=True)
    raw = protocol[protocol.ProtocolID.eq('10Hz_30s')].drop_duplicates(['Domain', 'Condition', 'ZT', 'AnimalID', 'Region'])
    values = []
    for row in raw.to_dict('records'):
        i = int(row['AnimalID'].rsplit('_', 1)[1])
        for metric, value, unit in [('EF_AccumulationOverClearance', np.exp(.13*i+np.sin(.7*i)), 'dimensionless'),
                                    ('PositiveExposurePerPeak_s', np.exp(.02*i*i+np.cos(.41*i)), 's')]:
            values.append(row | dict(Metric=metric, Value=value, Units=unit, Eligible=True))
    return protocol, pd.DataFrame(values)


class NestedManifoldR9Contracts(unittest.TestCase):
    def test_original_estimator_can_run_when_complete_training_distribution_identifiable(self):
        protocol, features = manifold_fixture()
        reference = matched_resilience(protocol, B=0)
        d, folds = nested_healthy_manifold(features, reference.residuals)
        self.assertEqual(len(d), 28)
        e = d[d.Condition.eq('Epileptic')]
        self.assertTrue(e.HealthyManifoldDistance.notna().all())
        self.assertTrue(e.NValidOuterFolds.eq(12).all())
        self.assertTrue(folds[folds.FoldStatus.eq('ESTIMATED')].NCompleteTrainingVectors.ge(4).all())
        self.assertFalse(d.PhysicalCalibrationCertified.any())
        self.assertTrue(d.Features.eq('LogEF|NestedResilienceResidual|LogExposurePerPeak').all())

    def test_outer_target_cannot_influence_training_residuals_or_covariance(self):
        protocol, features = manifold_fixture()
        original = matched_resilience(protocol, B=0)
        a, af = nested_healthy_manifold(features, original.residuals)
        changed = protocol.copy()
        changed.loc[changed.AnimalID.eq('Control_4') & changed.Metric.eq('T1e_Direct_s'), 'Value'] *= 10
        modified = matched_resilience(changed, B=0)
        b, bf = nested_healthy_manifold(features, modified.residuals)
        qa = af[af.TargetAnimalID.eq('Control_4')]
        qb = bf[bf.TargetAnimalID.eq('Control_4')]
        self.assertTrue(qa.TrainingFeatureCenterJSON.eq(qb.TrainingFeatureCenterJSON).all())
        self.assertTrue(qa.TrainingCovarianceJSON.eq(qb.TrainingCovarianceJSON).all())
        np.testing.assert_allclose(qa.NestedTargetResilience-qb.NestedTargetResilience, np.log(10), atol=1e-12)
        for row in qa.itertuples():
            self.assertNotIn('Control_4', row.RecoveryReferenceAllowedAnimalIDsJSON)
            self.assertNotIn('Control_4', row.CompleteTrainingAnimalIDsJSON)

    def test_small_matched_reference_and_rank_failure_stay_explicit(self):
        protocol, features = manifold_fixture(ncontrol=4)
        r = matched_resilience(protocol, B=0)
        d, folds = nested_healthy_manifold(features, r.residuals)
        self.assertTrue(d.HealthyManifoldDistance.isna().all())
        self.assertTrue(folds.CovarianceReferenceStatus.eq('NOT_ESTIMABLE_FEWER_THAN_4_COMPLETE_TRAINING_VECTORS').all())
        protocol, features = manifold_fixture()
        features.loc[features.Metric.eq('EF_AccumulationOverClearance'), 'Value'] = 1.
        r = matched_resilience(protocol, B=0)
        d, folds = nested_healthy_manifold(features, r.residuals)
        self.assertTrue(d.HealthyManifoldDistance.isna().all())
        self.assertTrue(folds.CovarianceReferenceStatus.eq('NOT_ESTIMABLE_TRAINING_FEATURE_NO_VARIATION').all())

    def test_out_of_load_support_never_becomes_a_primary_distance(self):
        protocol, features = manifold_fixture()
        protocol.loc[protocol.AnimalID.eq('Epileptic_0') & protocol.Metric.eq('PeakAmplitude'), 'Value'] = 100000.
        r = matched_resilience(protocol, B=0)
        d, folds = nested_healthy_manifold(features, r.residuals)
        q = d[d.AnimalID.eq('Epileptic_0')]
        self.assertTrue(q.HealthyManifoldDistance.isna().all())
        self.assertTrue(q.ManifoldStatus.eq('NOT_ESTIMABLE_NESTED_REFERENCE_LOAD_OUTSIDE_SUPPORT').all())


if __name__ == '__main__':
    unittest.main()
