import importlib.util
from pathlib import Path
import unittest
import tempfile
import zipfile

import numpy as np

PATH = Path(__file__).resolve().parents[1] / 'scripts/audit_protocol_family_r9a.py'
spec = importlib.util.spec_from_file_location('protocol_audit', PATH)
audit = importlib.util.module_from_spec(spec)
spec.loader.exec_module(audit)


class ProtocolAuditContracts(unittest.TestCase):
    def fixture(self):
        return [{'ProtocolID': p, 'Predictor': x, 'Response': 4*x**1.7}
                for p, x in zip(audit.EQUAL, [1., 2., 5.])]

    def test_independent_centered_log_ols(self):
        self.assertAlmostEqual(audit.equal100_slope(self.fixture()), 1.7, places=13)

    def test_300_pulse_point_does_not_change_equal100(self):
        d = self.fixture() + [{'ProtocolID': '10Hz_30s', 'Predictor': 7., 'Response': 5000.}]
        self.assertAlmostEqual(audit.equal100_slope(d), 1.7, places=13)

    def test_300_cannot_replace_missing_equal100_point(self):
        d = self.fixture()[1:] + [{'ProtocolID': '10Hz_30s', 'Predictor': 7., 'Response': 5000.}]
        self.assertTrue(np.isnan(audit.equal100_slope(d)))

    def test_repeats_cannot_supply_distinct_protocol_count(self):
        self.assertTrue(np.isnan(audit.equal100_slope(self.fixture()[:2] + [self.fixture()[1]])))

    def test_nonpositive_or_missing_response_is_not_log_admissible(self):
        for value in [0., -1., np.nan]:
            d = self.fixture(); d[1]['Response'] = value
            self.assertTrue(np.isnan(audit.equal100_slope(d)))

    def test_notebook_line_breaks_preserve_separate_region_settings(self):
        xml = ('<w:document xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main">'
               '<w:body><w:p><w:r><w:t>Slice1 Dorsal</w:t><w:br/>'
               '<w:t>stim 120µA</w:t><w:br/><w:t>Slice2 Ventral</w:t>'
               '<w:br/><w:t>stim 150µA</w:t></w:r></w:p></w:body></w:document>')
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / 'metadata.docx'
            with zipfile.ZipFile(path, 'w') as z:
                z.writestr('word/document.xml', xml)
            self.assertEqual(audit.notebook_paragraphs(path),
                             ['Slice1 Dorsal', 'stim 120µA', 'Slice2 Ventral', 'stim 150µA'])


if __name__ == '__main__':
    unittest.main()
