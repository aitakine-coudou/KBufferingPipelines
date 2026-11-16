from pathlib import Path
import sys, unittest
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / 'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src'))
try:
    from kbuffer_full.applied_calibration import Journal, boxcar
except ImportError:
    Journal = boxcar = None


class AppliedCalibrationContracts(unittest.TestCase):
    def setUp(self): self.assertIsNotNone(Journal, 'Versioned history reconstruction is absent')

    def replay(self, history, observed, output='K_DH_10Hz30_1'):
        journal = Journal(history)
        journal.anchor(observed)
        journal.solve()
        return journal, journal.reconstruct(output)

    def test_sensor_expression_is_distinct_from_exponential_decay_fit(self):
        history = "K_DH_10Hz30_1=3.56+4.0312*DH_10Hz30_1_K+85.06*DH_10Hz30_1_K^2\nfit_K_DH_10Hz30_1=W_coef[0]+W_coef[1]*exp(-x/W_coef[2])"
        x = np.array([0.,.1,.2])
        j, r = self.replay(history, {'DH_10Hz30_1_K': x})
        np.testing.assert_allclose(r['Values'], 3.56+4.0312*x+85.06*x*x)
        self.assertEqual(len(r['CalibrationEvents']), 1)
        self.assertEqual(len(j.decay_fits), 1)

    def test_input_version_precedes_later_scaling_and_zeroing(self):
        history = 'K_DH_10Hz30_1=3+DH_10Hz30_1_K^2\nDH_10Hz30_1_K *= 2\nDH_10Hz30_1_K -= .1'
        _, r = self.replay(history, {'DH_10Hz30_1_K': np.array([.3,.5])})
        np.testing.assert_allclose(r['Values'], 3+np.array([.2,.3])**2)

    def test_repeated_zero_operations_are_not_deduplicated(self):
        history = 'DH_10Hz30_1_K -= .2\nDH_10Hz30_1_K -= .2\nK_DH_10Hz30_1=3+DH_10Hz30_1_K'
        j, r = self.replay(history, {'DH_10Hz30_1_K': np.array([0.,.1])})
        self.assertEqual(len([n for n in j.nodes if n.kind=='AFFINE']), 2)
        np.testing.assert_allclose(r['Values'], [3.,3.1])

    def test_copy_preserves_state_before_parent_edit(self):
        history = 'Duplicate/O DH_10Hz30_1_K, saved\nDH_10Hz30_1_K *= 2\nK_DH_10Hz30_1=3+saved^2'
        _, r = self.replay(history, {'DH_10Hz30_1_K': np.array([.2,.4])})
        np.testing.assert_allclose(r['Values'], [3.01,3.04])

    def test_last_recorded_assignment_wins_not_best_output_match(self):
        history = 'K_DH_10Hz30_1=3+DH_10Hz30_1_K\nK_DH_10Hz30_1=9+DH_10Hz30_1_K'
        _, r = self.replay(history, {'DH_10Hz30_1_K': np.array([0.,1.]), 'K_DH_10Hz30_1': np.array([3.,4.])})
        np.testing.assert_allclose(r['Values'], [9.,10.])
        self.assertEqual(r['CalibrationEvents'][-1]['Line'], 2)

    def test_post_calibration_boxcar_is_not_pre_calibration_smoothing(self):
        x = np.zeros(21); x[10]=1.
        history = 'K_DH_10Hz30_1=3+DH_10Hz30_1_K^2\nSmooth/B 3, K_DH_10Hz30_1'
        _, r = self.replay(history, {'DH_10Hz30_1_K': x})
        np.testing.assert_allclose(r['Values'], boxcar(3+x*x,3))
        self.assertFalse(np.allclose(r['Values'],3+boxcar(x,3)**2))

    def test_even_boxcar_uses_one_more_previous_point(self):
        x=np.arange(20.)
        self.assertEqual(boxcar(x,4,even=True)[10],9.5)
        self.assertEqual(boxcar(x,4,even=False)[10],10.)

    def test_stored_K_is_not_inverted_to_manufacture_input(self):
        _, r = self.replay('K_DH_10Hz30_1=3+DH_10Hz30_1_K^2', {'K_DH_10Hz30_1':np.array([3.,4.])})
        self.assertIsNone(r['Values'])
        self.assertEqual(r['Status'],'INPUT_STATE_UNRESOLVED')

    def test_multisource_history_typo_is_reproduced_without_silent_fix(self):
        _, r = self.replay('K_DH_10Hz30_1=3+DH_10Hz30_1_K+VH_10Hz30_1_K^2',
            {'DH_10Hz30_1_K':np.array([.1,.2]), 'VH_10Hz30_1_K':np.array([.3,.4])})
        np.testing.assert_allclose(r['Values'], [3.19,3.36])

    def test_import_rename_identity_is_retained(self):
        history = 'Igor text load from "DH_10Hz30_1.itx"\nwaves: Trace_1_8_1_2\nRename Trace_1_8_1_2,DH_10Hz30_1_K\nK_DH_10Hz30_1=3+DH_10Hz30_1_K'
        j, r = self.replay(history, {'DH_10Hz30_1_K':np.array([0.,1.])})
        origins=[j.nodes[i] for i in j.ancestors(j.symbols['K_DH_10Hz30_1']) if j.nodes[i].kind=='READ']
        self.assertEqual(origins[0].meta['ImportName'],'Trace_1_8_1_2')
        self.assertEqual(origins[0].meta['ImportFile'],'DH_10Hz30_1.itx')

    def test_preserved_duplicate_can_recover_missing_input_state(self):
        history='Duplicate/O DH_10Hz30_1_K,preserved\nK_DH_10Hz30_1=3+DH_10Hz30_1_K^2\nSmooth/B 3,DH_10Hz30_1_K'
        _, r=self.replay(history,{'preserved':np.array([0.,1.,0.])})
        np.testing.assert_allclose(r['Values'],[3.,4.,3.])

    def test_unsupported_later_edit_does_not_become_invertible(self):
        history='K_DH_10Hz30_1=3+DH_10Hz30_1_K\nDH_10Hz30_1_K[1]=0'
        _, r=self.replay(history,{'DH_10Hz30_1_K':np.array([0.,0.,2.])})
        self.assertIsNone(r['Values'])

    def test_recorded_background_point_recovers_precision_without_K_feedback(self):
        history='Subtract background value at point number 1\nDH_10Hz30_1_K -= .333333\nK_DH_10Hz30_1=3+DH_10Hz30_1_K'
        j=Journal(history)
        j.seed(0,np.array([.2,.3333333,.5]),'SYNTHETIC_ACQUISITION')
        j.solve(point_zero=True)
        np.testing.assert_allclose(j.reconstruct('K_DH_10Hz30_1')['Values'],[2.8666667,3.,3.1666667])

    def test_background_point_conflict_cannot_be_hidden_by_matching_output(self):
        history='Subtract background value at point number 1\nDH_10Hz30_1_K -= .333333\nK_DH_10Hz30_1=3+DH_10Hz30_1_K'
        j=Journal(history);j.seed(0,np.array([.2,.7,.5]),'SYNTHETIC_CONFLICT');j.solve(point_zero=True)
        self.assertIsNone(j.reconstruct('K_DH_10Hz30_1')['Values'])

    def test_unique_preserved_folder_voltage_retains_leaf_identity(self):
        j,r=self.replay('DH_10Hz30_1_K=DH_10Hz30_1_K/10\nK_DH_10Hz30_1=3+DH_10Hz30_1_K',
                        {'root:OLD WAVES:DH_10Hz30_1_K':np.array([.1,.2])})
        np.testing.assert_allclose(r['Values'],[3.1,3.2])
        self.assertTrue(any('INFER_UNRECORDED_FOLDER_RELOCATION' in s for s in r['Origins']))
        self.assertEqual(j.nodes[j.symbols['DH_10Hz30_1_K']].kind,'AFFINE')

    def test_ambiguous_preserved_folder_inputs_are_not_selected_by_K_match(self):
        _,r=self.replay('K_DH_10Hz30_1=3+DH_10Hz30_1_K',
            {'root:old1:DH_10Hz30_1_K':np.array([.1,.2]),'root:old2:DH_10Hz30_1_K':np.array([.3,.4])})
        self.assertIsNone(r['Values'])

    def test_repeated_self_division_is_invertible_and_versioned(self):
        j,r=self.replay('DH_10Hz30_1_K=DH_10Hz30_1_K/10\nK_DH_10Hz30_1=3+DH_10Hz30_1_K\nDH_10Hz30_1_K=DH_10Hz30_1_K/10',
                        {'DH_10Hz30_1_K':np.array([.01,.02])})
        np.testing.assert_allclose(r['Values'],[3.1,3.2])
        self.assertEqual(len([n for n in j.nodes if n.kind=='AFFINE']),2)

    def test_effective_smooth100_is_an_explicit_candidate_not_a_new_default(self):
        h='K_DH_10Hz30_1=3+DH_10Hz30_1_K\nSmooth 100,K_DH_10Hz30_1'
        x=np.zeros(401);x[200]=1
        j=Journal(h);j.use_inferred_smooth100_box7x10();j.anchor({'DH_10Hz30_1_K':x});j.solve()
        np.testing.assert_allclose(j.reconstruct('K_DH_10Hz30_1')['Values'],boxcar(3+x,7,passes=10))
        original,_=self.replay(h,{'DH_10Hz30_1_K':x})
        self.assertFalse(any(n.meta.get('InferredEffectiveBoxcar') for n in original.nodes))
        other=Journal(h.replace('100,','99,'));other.use_inferred_smooth100_box7x10()
        self.assertFalse(any(n.meta.get('InferredEffectiveBoxcar') for n in other.nodes))


if __name__=='__main__': unittest.main(verbosity=2)
