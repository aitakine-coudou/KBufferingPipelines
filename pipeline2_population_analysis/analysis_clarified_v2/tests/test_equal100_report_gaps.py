"""Omission wording is separate from scientific admission."""
import importlib.util
from pathlib import Path
import unittest
p=Path(__file__).resolve().parents[1]/'scripts/audit_equal100_report_gaps.py'
spec=importlib.util.spec_from_file_location('gaps',p)
g=importlib.util.module_from_spec(spec);spec.loader.exec_module(g)

class ReasonTests(unittest.TestCase):
    def test_exact_eight_identities_remain_separate(self):
        self.assertEqual(len(g.CASES),8)
        self.assertIn(('Control_ZT15_240325','DH'),g.CASES)
        self.assertIn(('Control_ZT15_240325','VH'),g.CASES)

    def test_source_replay_not_an_absent_recording(self):
        cats,ctx,rule=g.reason_rule('MISMATCH_RECORDED_STATE')
        self.assertEqual(cats,'SOURCE_STATE_UNRESOLVED')
        for _,_,description in g.CASES.values():
            self.assertNotIn('recording absent',description.lower())

    def test_unknown_reference_population_uncertainty_not_no_score(self):
        cats,_,_=g.reason_rule('POINT_ESTIMATE_ONLY_N_LT_2_POPULATION_UNCERTAINTY_NOT_IDENTIFIABLE')
        self.assertEqual(cats,'INSUFFICIENT_REFERENCE_UNCERTAINTY')

    def test_support_does_not_get_called_qc(self):
        cats,_,_=g.reason_rule('NOT_ESTIMABLE_REFERENCE_LOAD_OUTSIDE_TRAINING_SUPPORT')
        self.assertEqual(cats,'REFERENCE_LOAD_OUT_OF_SUPPORT')

    def test_valid_source_status_is_not_missing(self):
        for reason in ['SOURCE_VERIFIED','REPRODUCED_RECORDED_PROCESSING','VALID_R6_STORED']:
            cats,ctx,_=g.reason_rule(reason)
            self.assertEqual(cats,'');self.assertFalse(ctx)

    def test_common_trial_missing_requires_upstream_context(self):
        _,context,rule=g.reason_rule('NO_COMMON_ELIGIBLE_PEAK_AND_T1e_TRIAL')
        self.assertTrue(context)
        self.assertIn('source and metric',rule)

    def test_snr_and_landmarks_have_measured_qc_category(self):
        for reason in ['LOW_OR_UNKNOWN_SNR','INVALID_DECAY_LANDMARKS']:
            cats,_,_=g.reason_rule(reason)
            self.assertEqual(cats,'METRIC_QC_FAILED')

    def test_undershoot_absence_not_unknown_observation(self):
        a=g.reason_rule('NOT_DETECTED')[0]
        b=g.reason_rule('UNKNOWN_UNDERSHOOT_OBSERVATION')[0]
        self.assertEqual(a,'UNDERSHOOT_NOT_DETECTED')
        self.assertEqual(b,'METRIC_QC_FAILED')

if __name__=='__main__':unittest.main()
