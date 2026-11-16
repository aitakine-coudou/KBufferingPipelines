from pathlib import Path
import sys, unittest
import pandas as pd
import test_zt3_scope as fixtures

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
try:
    import analyze_zt3_scoped as analysis
except ImportError:
    analysis = None


class ScopedAnalysisTests(unittest.TestCase):
    def fixture(self):
        self.assertIsNotNone(analysis, 'Scoped preflight is missing')
        d = fixtures.ScopeTests().fixture()
        d['SourceVerified'] = True
        d['SourceType'] = 'PXP_RAW_FALLBACK'
        d['Sham'] = d.DateCode.isin(['240430', '240502'])
        d['PreBariumVerified'] = d.Sham.map({True: True, False: pd.NA})
        return d

    def test_core_coverage_does_not_require_optional_metrics_or_calibration(self):
        d = self.fixture()
        result = analysis.scoped_preflight(d, d.drop(columns='Repeat'))
        self.assertEqual(result['PrimaryAnimalRegionObservations'], 25)
        self.assertEqual(result['PairedAnimals'], {'Control': 7, 'Epileptic': 5})
        self.assertEqual(result['CoreVoltageStatus'], 'PASS_SCOPED_SOURCE_AND_COVERAGE')
        self.assertEqual(result['ConcentrationStatus'], 'SEPARATE_PER_RECORDING_ADMISSION')

    def test_unknown_source_or_post_barium_blocks_core_preflight(self):
        for flag in ['SourceVerified', 'PreBariumVerified']:
            d = self.fixture()
            d.loc[d.Sham, flag] = pd.NA
            with self.subTest(flag=flag), self.assertRaises(ValueError):
                analysis.scoped_preflight(d, d.drop(columns='Repeat'))

    def test_missing_primary_region_is_not_certified_complete(self):
        d = self.fixture()
        with self.assertRaisesRegex(ValueError, 'coverage'):
            analysis.scoped_preflight(d, d.drop(columns='Repeat').iloc[1:])


if __name__ == '__main__': unittest.main(verbosity=2)
