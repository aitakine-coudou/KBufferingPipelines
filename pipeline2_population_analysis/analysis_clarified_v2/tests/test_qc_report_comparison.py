"""Only empty optional note text normalizes; scientific evidence remains strict."""
import importlib.util
from pathlib import Path
import unittest
import numpy as np
p=Path(__file__).resolve().parents[1]/'scripts/render_equal100_qc_report_repair.py'
spec=importlib.util.spec_from_file_location('qc_render',p)
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)

class CaptureComparisonTests(unittest.TestCase):
    def test_empty_optional_qc_note_has_explicit_serialization_equivalence(self):
        d=m.compare_captured_metadata({'AutomatedQCFlags':''},{'AutomatedQCFlags':np.nan},'HistoricalAppliedK')
        self.assertTrue(d.StrictAgreement.all());self.assertTrue(d.OptionalTextCSVNormalization.iloc[0])
        self.assertTrue(np.isnan(d.FrozenValue.iloc[0]))

    def test_nonempty_failure_note_is_not_fabricated_away(self):
        d=m.compare_captured_metadata({'AutomatedQCFlags':'LOW_RAW_SNR'},{'AutomatedQCFlags':np.nan},'HistoricalAppliedK')
        self.assertFalse(d.StrictAgreement.any())

    def test_missing_required_boolean_is_not_accepted(self):
        d=m.compare_captured_metadata({'PrimaryUsableAutomated':True},{'PrimaryUsableAutomated':np.nan},'HistoricalAppliedK')
        self.assertFalse(d.StrictAgreement.any())
        with self.assertRaises(ValueError):
            m.compare_captured_metadata({'PrimaryUsableAutomated':True},{'PrimaryUsableAutomated':'malformed'},'HistoricalAppliedK')

    def test_numerical_mismatch_or_missingness_cannot_normalize(self):
        for expected in [np.nan,1.]:
            d=m.compare_captured_metadata({'PeakAmplitude_hKU':2.},{'PeakAmplitude_hKU':expected},'HistoricalAppliedK')
            self.assertFalse(d.StrictAgreement.any())

if __name__=='__main__':unittest.main()
