"""Synthetic R9 healthy-reference contracts; no recordings or saved results."""
from pathlib import Path
import sys
import unittest

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[3]/'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src'))
from kbuffer_full.population_reference_r9 import (
    PRIMARY, matched_resilience, vulnerability_from_matched,
    reference_group_inference, matched_challenge_reference,
)


def fixture(protocols=PRIMARY, regions=('DH', 'VH'), ncontrol=6, nepi=3, noise=True):
    rows = []
    for condition, n in [('Control', ncontrol), ('Epileptic', nepi)]:
        for animal in range(n):
            for region in regions:
                for pi, protocol in enumerate(protocols):
                    # Epi values lie inside every healthy LOO support range.
                    load = 1 + .45*animal if condition == 'Control' else 1.95+.08*animal
                    load *= 1.25**pi
                    residual = .2-.7*np.log(load) if condition == 'Epileptic' else 0.
                    jitter = .06*np.sin(animal*1.7) if condition == 'Control' and noise else 0.
                    logt = .5+.4*np.log(load)+jitter-residual
                    for metric, value, unit in [('PeakAmplitude', load, 'hKU'), ('T1e_Direct_s', np.exp(logt), 's')]:
                        rows.append(dict(Domain='HistoricalAppliedK', Condition=condition, ZT=3,
                                         AnimalID=f'{condition}_{animal}', Region=region, ProtocolID=protocol,
                                         Metric=metric, Value=value, Units=unit, Eligible=True,
                                         RepeatIDsUsed='1', NTrials=1, MissingReason=''))
    return pd.DataFrame(rows)


class HealthyReferenceR9Contracts(unittest.TestCase):
    def test_known_law_and_vulnerability_sign_without_2p5_protocol(self):
        d = fixture(protocols=PRIMARY[1:], noise=False)
        r = matched_resilience(d, B=100, seed=2)
        e = r.residuals[r.residuals.Condition.eq('Epileptic')]
        np.testing.assert_allclose(e.ResilienceResidual, .2-.7*e.LogLoad, atol=1e-14)
        v = vulnerability_from_matched(r).animals
        epi = v[v.Condition.eq('Epileptic')]
        self.assertTrue(epi.VulnerabilityStatus.eq('ESTIMATED').all())
        self.assertTrue(epi.NProtocolPoints.eq(3).all())
        np.testing.assert_allclose(epi.VulnerabilitySlope, .7, atol=2e-14)

    def test_every_reference_is_exact_region_ZT_protocol(self):
        d = fixture()
        extra = d[d.Condition.eq('Control')].copy()
        extra.AnimalID += '_ZT8'; extra.ZT = 8
        extra.loc[extra.Metric.eq('T1e_Direct_s'), 'Value'] *= 100
        base = matched_resilience(d, B=0)
        both = matched_resilience(pd.concat([d, extra]), B=0)
        a = base.residuals.sort_values(['AnimalID', 'Region', 'ProtocolID'])
        b = both.residuals[both.residuals.ZT.eq(3)].sort_values(['AnimalID', 'Region', 'ProtocolID'])
        np.testing.assert_allclose(a.ResilienceResidual, b.ResilienceResidual, equal_nan=True)
        changed = d.copy()
        changed.loc[changed.Condition.eq('Control') & changed.Region.eq('VH') & changed.ProtocolID.eq(PRIMARY[0]) & changed.Metric.eq('T1e_Direct_s'), 'Value'] *= 100
        r = matched_resilience(changed, B=0)
        untouched = r.residuals[r.residuals.Region.eq('DH')].ResilienceResidual
        original = base.residuals[base.residuals.Region.eq('DH')].ResilienceResidual
        np.testing.assert_allclose(untouched, original, equal_nan=True)
        other_protocols = r.residuals.Region.eq('VH') & r.residuals.ProtocolID.ne(PRIMARY[0])
        np.testing.assert_allclose(r.residuals.loc[other_protocols, 'ResilienceResidual'],
                                   base.residuals.loc[other_protocols, 'ResilienceResidual'], equal_nan=True)

    def test_control_leaves_all_copies_of_own_animal_out(self):
        d = fixture()
        a = matched_resilience(d, B=80, seed=9)
        changed = d.copy()
        changed.loc[changed.AnimalID.eq('Control_2') & changed.Metric.eq('T1e_Direct_s'), 'Value'] *= 5
        b = matched_resilience(changed, B=80, seed=9)
        qa, qb = a.residuals.AnimalID.eq('Control_2'), b.residuals.AnimalID.eq('Control_2')
        np.testing.assert_allclose(a.residuals.loc[qa, 'ReferencePredictedLogT1e'], b.residuals.loc[qb, 'ReferencePredictedLogT1e'])
        np.testing.assert_allclose(a.residuals.loc[qa, 'ResilienceResidual']-b.residuals.loc[qb, 'ResilienceResidual'], np.log(5))
        ad, bd = a.residual_draws[:, qa], b.residual_draws[:, qb]
        self.assertTrue(np.array_equal(np.isnan(ad), np.isnan(bd)))
        np.testing.assert_allclose((ad-bd)[np.isfinite(ad)], np.log(5))
        for row in a.reference_folds[a.reference_folds.TargetCondition.eq('Control')].itertuples():
            self.assertNotIn(row.TargetAnimalID, row.TrainingAnimalIDsJSON)

    def test_disease_uses_all_LOO_models_with_matched_training_size(self):
        r = matched_resilience(fixture(), B=0)
        epi = r.residuals[r.residuals.Condition.eq('Epileptic')]
        self.assertTrue(epi.ReferenceFoldN.eq(6).all())
        self.assertTrue(epi.ReferenceTrainNMin.eq(5).all())
        self.assertTrue(epi.ReferenceTrainNMax.eq(5).all())
        ctrl = r.residuals[r.residuals.Condition.eq('Control')]
        self.assertTrue(ctrl.ReferenceFoldN.eq(1).all())
        self.assertTrue(ctrl.ReferenceTrainNMin.eq(5).all())
        for row in epi.itertuples():
            fold = r.reference_folds[r.reference_folds.ReferenceRowID.eq(row.ReferenceRowID)]
            self.assertAlmostEqual(row.ReferencePredictedLogT1e, fold.DiagnosticPredictedLogT1e.mean())

    def test_no_extrapolation_in_primary_but_prediction_is_audited(self):
        d = fixture()
        d.loc[d.AnimalID.eq('Epileptic_0') & d.Metric.eq('PeakAmplitude'), 'Value'] = 1000
        r = matched_resilience(d, B=50)
        q = r.residuals[r.residuals.AnimalID.eq('Epileptic_0')]
        self.assertFalse(q.PrimaryEligible.any())
        self.assertTrue(q.ResilienceResidual.isna().all())
        self.assertTrue(q.ExtrapolationOnlyResilienceResidual.notna().all())
        self.assertTrue(q.OutOfSupportFoldCount.eq(6).all())
        self.assertTrue(np.isnan(r.residual_draws[:, q.ReferenceRowID]).all())

    def test_missing_values_are_rows_not_animal_exclusions(self):
        d = fixture()
        bad = d.AnimalID.eq('Epileptic_1') & d.Region.eq('VH') & d.Metric.eq('T1e_Direct_s')
        d.loc[bad, ['Value', 'Eligible', 'MissingReason']] = [np.nan, False, 'NO_CROSSING']
        r = matched_resilience(d, B=0)
        self.assertEqual(len(r.residuals), 9*2*4)
        q = r.residuals[r.residuals.AnimalID.eq('Epileptic_1') & r.residuals.Region.eq('VH')]
        self.assertTrue(q.ReferenceStatus.eq('NOT_ESTIMABLE_TARGET_METRIC_MISSING').all())
        self.assertTrue(q.T1e_Direct_s_MissingReason.eq('NO_CROSSING').all())
        v = vulnerability_from_matched(r).animals
        self.assertEqual(len(v), 18)

    def test_fewer_than_three_training_animals_never_fabricates_prediction(self):
        r = matched_resilience(fixture(ncontrol=3), B=30)
        self.assertFalse(r.residuals.PrimaryEligible.any())
        self.assertTrue(r.residuals.ReferenceStatus.eq('NOT_ESTIMABLE_FEWER_THAN_3_TRAINING_ANIMALS').all())

    def test_constant_load_is_explicitly_nonidentifiable(self):
        d = fixture()
        d.loc[d.Condition.eq('Control') & d.Metric.eq('PeakAmplitude'), 'Value'] = 1.
        r = matched_resilience(d, B=20)
        self.assertFalse(r.residuals.PrimaryEligible.any())
        self.assertTrue(r.residuals.ReferenceStatus.eq('NOT_ESTIMABLE_REFERENCE_LOAD_NO_VARIATION').all())

    def test_joint_trial_intersection_is_enforced(self):
        d = fixture()
        d.loc[d.Metric.eq('T1e_Direct_s'), 'RepeatIDsUsed'] = '2'
        with self.assertRaisesRegex(ValueError, 'identical eligible trial intersection'):
            matched_resilience(d, B=0)

    def test_duplicates_and_missing_or_malformed_required_flags_rejected(self):
        d = fixture()
        with self.assertRaisesRegex(ValueError, 'Duplicate'):
            matched_resilience(pd.concat([d, d.iloc[:1]]), B=0)
        for value in [pd.NA, 'maybe', '']:
            changed = d.copy(); changed['Eligible'] = changed.Eligible.astype(object); changed.loc[0, 'Eligible'] = value
            with self.subTest(value=str(value)):
                with self.assertRaises(ValueError):
                    matched_resilience(changed, B=0)

    def test_units_never_promoted_to_physical_certification(self):
        r = matched_resilience(fixture(), B=0)
        self.assertFalse(r.residuals.PhysicalCalibrationCertifiedByReference.any())
        self.assertTrue(r.residuals.DomainInterpretation.str.contains('not independently validated').all())
        d = fixture(); d.loc[d.Metric.eq('PeakAmplitude'), 'Units'] = 'mM'
        with self.assertRaisesRegex(ValueError, 'units conflict'):
            matched_resilience(d, B=0)
        v = fixture(); v.Domain = 'VoltagePXP'; v.loc[v.Metric.eq('PeakAmplitude'), 'Units'] = 'V'
        vr = matched_resilience(v, B=0)
        self.assertTrue(vr.residuals.DomainInterpretation.str.startswith('VOLTAGE_REFERENCE_DIAGNOSTIC').all())

    def test_shared_animal_bootstrap_preserves_identical_region_protocol_reference(self):
        r = matched_resilience(fixture(), B=500, seed=19)
        e = r.residuals[r.residuals.AnimalID.eq('Epileptic_0') & r.residuals.ProtocolID.eq(PRIMARY[-1])]
        self.assertEqual(len(e), 2)
        a, b = e.ReferenceRowID.to_numpy(int)
        np.testing.assert_allclose(r.residual_draws[:, a], r.residual_draws[:, b], equal_nan=True)
        self.assertGreater(np.nanstd(r.residual_draws[:, a]), .001)
        self.assertLess(r.residuals.loc[a, 'ReferenceUncertaintyCI95Low'], r.residuals.loc[a, 'ReferenceUncertaintyCI95High'])

    def test_bootstrap_clones_never_count_as_independent_animals(self):
        r = matched_resilience(fixture(ncontrol=4), B=400, seed=4)
        self.assertTrue(r.reference_models.BootstrapMinimumUniqueAnimals.lt(3).all())
        self.assertTrue(r.reference_models.BootstrapValidFits.lt(400).all())
        self.assertFalse(r.residual_draws.shape[0] == 0)

    def test_bootstrap_prediction_matches_independent_explicit_clone_regression(self):
        r = matched_resilience(fixture(), B=300, seed=13)
        q = r.residuals[r.residuals.Region.eq('DH') & r.residuals.ProtocolID.eq(PRIMARY[-1])]
        ctrl = q[q.Condition.eq('Control')].set_index('AnimalID')
        ids, counts = r.control_bootstrap_counts[('HistoricalAppliedK', 3)]
        for animal in ['Control_2', 'Epileptic_0']:
            target = q[q.AnimalID.eq(animal)].iloc[0]
            good = np.flatnonzero(np.isfinite(r.residual_draws[:, int(target.ReferenceRowID)]))
            self.assertGreater(len(good), 0)
            draw = int(good[0])
            omitted_ids = [animal] if animal.startswith('Control') else ids
            predictions, weights = [], []
            for omitted in omitted_ids:
                count = counts[draw].copy(); count[ids.index(omitted)] = 0
                # Epi averages only omitted animals present in this bootstrap.
                omit_weight = counts[draw, ids.index(omitted)]
                if animal.startswith('Epileptic') and omit_weight == 0:
                    continue
                x = np.repeat(ctrl.loc[ids, 'LogLoad'].to_numpy(), count)
                y = np.repeat(ctrl.loc[ids, 'LogT1e'].to_numpy(), count)
                slope, intercept = np.polyfit(x, y, 1)
                predictions.append(intercept+slope*target.LogLoad)
                weights.append(1 if animal.startswith('Control') else omit_weight)
            expected = np.average(predictions, weights=weights)-target.LogT1e
            self.assertAlmostEqual(r.residual_draws[draw, int(target.ReferenceRowID)], expected, places=12)

    def test_seed_determinism_and_draw_uncertainty(self):
        a = matched_resilience(fixture(), B=150, seed=6)
        b = matched_resilience(fixture(), B=150, seed=6)
        np.testing.assert_allclose(a.residual_draws, b.residual_draws, equal_nan=True)
        c = matched_resilience(fixture(), B=150, seed=7)
        self.assertFalse(np.array_equal(a.residual_draws, c.residual_draws, equal_nan=True))

    def test_vulnerability_needs_three_distinct_protocols(self):
        r = matched_resilience(fixture(protocols=PRIMARY[:2]), B=20)
        v = vulnerability_from_matched(r)
        self.assertTrue(v.animals.VulnerabilitySlope.isna().all())
        self.assertTrue(v.animals.VulnerabilityStatus.eq('NOT_ESTIMABLE_FEWER_THAN_3_PROTOCOLS').all())

    def test_group_inference_retains_paired_animal_sampling_and_reference_uncertainty(self):
        r = matched_resilience(fixture(), B=500, seed=9)
        v = vulnerability_from_matched(r)
        out = reference_group_inference(r, v)
        paired = out[out.Contrast.str.startswith('VH-DH_')]
        np.testing.assert_allclose(paired.Difference, 0., atol=1e-14)
        np.testing.assert_allclose(paired.CI95Low, 0., atol=1e-14)
        np.testing.assert_allclose(paired.CI95High, 0., atol=1e-14)
        self.assertTrue(out.PValue.isna().all())
        self.assertTrue(out.UncertaintyType.str.contains('REFERENCE_BOOTSTRAP').all())
        epi = out[out.Contrast.eq('Epileptic-Control_DH') & out.Metric.eq('PrimaryResilienceResidual')].iloc[0]
        self.assertGreater(epi.CI95High-epi.CI95Low, 0)

    def test_unpaired_single_region_is_not_fabricated_as_pair(self):
        d = fixture()
        d = d[~(d.AnimalID.eq('Epileptic_0') & d.Region.eq('DH'))]
        r = matched_resilience(d, B=150)
        out = reference_group_inference(r)
        paired = out[out.Contrast.eq('VH-DH_Epileptic')].iloc[0]
        self.assertEqual(paired.NPairedEpileptic, 2)
        marginal = out[out.Contrast.eq('Epileptic-Control_VH')].iloc[0]
        self.assertEqual(marginal.N_Epileptic, 3)

    def test_single_animal_reference_interval_is_not_a_population_CI(self):
        r = matched_resilience(fixture(nepi=1), B=300)
        out = reference_group_inference(r)
        row = out[out.Contrast.eq('Epileptic-Control_DH')].iloc[0]
        self.assertEqual(row.N_Epileptic, 1)
        self.assertTrue(np.isfinite(row.Difference))
        self.assertTrue(np.isnan(row.CI95Low) and np.isnan(row.CI95High))
        self.assertTrue(np.isfinite(row.ConditionalEmpiricalBootstrapCI95Low))
        self.assertIn('N_LT_2', row.InferenceStatus)

    def test_challenge_reference_is_matched_size_LOO_without_composite(self):
        rows = []
        for region in ['DH', 'VH']:
            for cond, n in [('Control', 5), ('Epileptic', 2)]:
                for i in range(n):
                    rows.append(dict(Domain='HistoricalAppliedK', ZT=3, Condition=cond,
                                     AnimalID=f'{cond}_{i}', Region=region, Metric='RobustnessAbsSlope',
                                     Value=float(i) if cond == 'Control' else 2.5, Eligible=True))
        out, draws = matched_challenge_reference(pd.DataFrame(rows), B=100, seed=2)
        e = out[out.Condition.eq('Epileptic')]
        np.testing.assert_allclose(e.ControlMean, 2.)
        np.testing.assert_allclose(e.TargetMinusControlMean, .5)
        np.testing.assert_allclose(e.ControlPercentile, .6)
        self.assertTrue(e.NTrainingPerLOOFold.eq(4).all())
        ids = out[(out.AnimalID.eq('Epileptic_0'))].index.to_numpy()
        np.testing.assert_allclose(draws[:, ids[0]], draws[:, ids[1]], equal_nan=True)
        c = out[out.AnimalID.eq('Control_0')]
        np.testing.assert_allclose(c.ControlMean, 2.5)
        for row in c.itertuples():
            self.assertNotIn(row.AnimalID, row.ReferenceAnimalIDsJSON)


if __name__ == '__main__':
    unittest.main()
