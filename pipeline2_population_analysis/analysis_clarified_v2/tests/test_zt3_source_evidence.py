from pathlib import Path
from types import SimpleNamespace
import sys, unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
from extract_zt3_scoped import source_evidence


class SourceEvidence(unittest.TestCase):
    def fixture(self, series=6, units='V', notebook='K sensor K2; Barium added after 23'):
        wave = SimpleNamespace(name='VH_10Hz30_1_K', data_units=units,
                               axis_units=('s', '', '', ''), axis_delta=(.01, 0, 0, 0))
        history = f'Rename Trace_1_{series}_1_2, VH_10Hz30_1_K\n'
        return source_evidence(wave, history, notebook, '240430', 'VH')

    def test_pre_barium_primary_series_admitted_with_source_evidence(self):
        evidence = self.fixture()
        self.assertTrue(evidence['SourceVerified'])
        self.assertTrue(evidence['PreBariumVerified'])

    def test_post_barium_series_is_rejected(self):
        self.assertFalse(self.fixture(series=24)['SourceVerified'])

    def test_wrong_units_or_missing_notebook_does_not_certify_source(self):
        self.assertFalse(self.fixture(units='uV')['SourceVerified'])
        self.assertFalse(self.fixture(notebook='unidentified trace')['SourceVerified'])


if __name__ == '__main__': unittest.main(verbosity=2)
