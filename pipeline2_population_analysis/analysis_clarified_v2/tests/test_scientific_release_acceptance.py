"""Negative controls for the frozen-release verifier, using synthetic metadata."""
import csv
import hashlib
import importlib.util
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


SCRIPT = Path(__file__).resolve().parents[1] / 'scripts/build_scientific_release.py'
spec = importlib.util.spec_from_file_location('release_builder', SCRIPT)
builder = importlib.util.module_from_spec(spec)
spec.loader.exec_module(builder)


def write_csv(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


class ReleaseVerifierTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        metrics, vectors = [], []
        for domain in ['VoltagePXP', 'HistoricalAppliedK']:
            for i in range(45):
                regions = ['DH', 'VH'] if i < 43 else (['VH'] if i == 43 else ['DH'])
                for region in regions:
                    identity = dict(Domain=domain, Condition='Control' if i < 23 else 'Epileptic',
                                    ZT=str([3, 8, 15][i % 3]), AnimalID=f'Synthetic_{i}', Region=region)
                    vector = dict(identity)
                    for protocol in ['2.5Hz_40s', '5Hz_20s', '10Hz_10s', '10Hz_30s']:
                        for m in range(23):
                            metric = f'M{m}'
                            metrics.append(identity | dict(ProtocolID=protocol, Metric=metric, Units='dimensionless',
                                Value='1', NTrials='1', Eligible='True', PhysicalAdmission='False', MissingReason=''))
                            vector[protocol + '__' + metric] = '1'
                    vectors.append(vector)
        self.metrics, self.vectors = metrics, vectors
        self.sync_tables()
        for component in ['protocol', 'challenge']:
            write_csv(self.root / f'statistics/{component}/contrasts.csv', [dict(PValue='0.01', AdjustedP='0.04')])
        (self.root / 'RELEASE_STATUS.json').write_text(json.dumps(dict(MetricRecords=16192, EligibleMetricRecords=16192)))
        (self.root / 'data/DOWNSTREAM_CONTRACT.json').write_text(json.dumps(dict(
            PrimaryDatabase='animal_protocol_metrics.csv', PhenotypeVectors='animal_region_phenotype_vectors.csv')))
        (self.root / 'figures').mkdir()
        (self.root / 'figures/synthetic.bin').write_bytes(b'Not a scientific figure; byte-integrity fixture only.')
        write_csv(self.root / 'figures/RELEASE_FIGURE_INDEX.csv', [dict(Path='figures/synthetic.bin',
            SHA256=builder.sha(self.root / 'figures/synthetic.bin'))])
        (self.root / 'reproducibility').mkdir()
        (self.root / 'reproducibility/verify_release.py').write_text(builder.VERIFY)
        self.freeze()

    def sync_tables(self):
        write_csv(self.root / 'data/animal_protocol_metrics.csv', self.metrics)
        write_csv(self.root / 'data/animal_region_phenotype_vectors.csv', self.vectors)

    def freeze(self):
        manifest = {str(p.relative_to(self.root)): builder.sha(p) for p in self.root.rglob('*')
                    if p.is_file() and p.name != 'MANIFEST_SHA256.json'}
        (self.root / 'MANIFEST_SHA256.json').write_text(json.dumps(manifest))

    def verify(self):
        return subprocess.run([sys.executable, '-B', str(self.root / 'reproducibility/verify_release.py')],
                              capture_output=True, text=True)

    def test_consistent_complete_synthetic_grid_passes(self):
        result = self.verify()
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(json.loads(result.stdout)['MetricRecords'], 16192)

    def test_changed_byte_is_rejected(self):
        (self.root / 'figures/synthetic.bin').write_bytes(b'changed')
        result = self.verify()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('Release byte mismatch', result.stderr)

    def test_vector_disagreement_is_rejected_even_with_new_hash(self):
        self.vectors[0]['2.5Hz_40s__M0'] = '2'
        self.sync_tables()
        self.freeze()
        self.assertNotEqual(self.verify().returncode, 0)

    def test_physical_admission_is_rejected_even_with_new_hash(self):
        self.metrics[0]['PhysicalAdmission'] = 'True'
        self.sync_tables()
        self.freeze()
        self.assertNotEqual(self.verify().returncode, 0)

    def test_missing_required_boolean_is_rejected(self):
        self.metrics[0]['Eligible'] = ''
        self.sync_tables()
        self.freeze()
        result = self.verify()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('Required Boolean invalid', result.stderr)

    def test_original_nonportable_contract_path_is_rejected(self):
        path = self.root / 'data/DOWNSTREAM_CONTRACT.json'
        contract = json.loads(path.read_text())
        contract['PrimaryDatabase'] = '../05_corrected_database/animal_protocol_metrics.csv'
        path.write_text(json.dumps(contract))
        self.freeze()
        self.assertNotEqual(self.verify().returncode, 0)


if __name__ == '__main__':
    unittest.main()
