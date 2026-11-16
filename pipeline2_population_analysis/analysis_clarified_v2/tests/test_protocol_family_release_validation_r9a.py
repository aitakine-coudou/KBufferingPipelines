import importlib.util
from pathlib import Path
import sys
import unittest

import numpy as np

SCRIPTS=Path(__file__).resolve().parents[1]/'scripts'
sys.path.insert(0,str(SCRIPTS))
spec=importlib.util.spec_from_file_location('family_validation',SCRIPTS/'validate_protocol_family_release_r9a.py')
audit=importlib.util.module_from_spec(spec);spec.loader.exec_module(audit)


class ProtocolFamilyValidation(unittest.TestCase):
    def test_positive_metric_is_log_long_over_short(self):
        self.assertAlmostEqual(audit.expected_extension(2,6,'PeakAmplitude'),np.log(3))

    def test_no_pseudocount_for_zero_or_negative_positive_metric(self):
        for short,long in [(0,1),(1,0),(-1,1),(1,-1),(np.nan,1)]:
            self.assertTrue(np.isnan(audit.expected_extension(short,long,'PeakAmplitude')))

    def test_signed_or_bounded_metric_retains_difference(self):
        self.assertAlmostEqual(audit.expected_extension(-.4,.5,'EBF_AccumulationDominance'),.9)
        self.assertEqual(audit.expected_extension(0,1,'UndershootPresence'),1)

    def test_recorded_logef_is_differenced_not_logged_again(self):
        self.assertAlmostEqual(audit.expected_extension(-1,.5,'LogEF_AccumulationOverClearance'),1.5)


if __name__=='__main__':unittest.main()
