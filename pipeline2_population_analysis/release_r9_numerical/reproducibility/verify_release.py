#!/usr/bin/env python3
from pathlib import Path
import csv,hashlib,json,math
ROOT=Path(__file__).resolve().parents[1]
def sha(path):
 h=hashlib.sha256()
 with path.open('rb') as f:
  for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
 return h.hexdigest()
manifest=json.loads((ROOT/'MANIFEST_SHA256.json').read_text())
assert all((ROOT/p).is_file() and sha(ROOT/p)==h for p,h in manifest.items()),'Release byte mismatch'
status=json.loads((ROOT/'RELEASE_STATUS.json').read_text())
def rows(path):
 with (ROOT/path).open(newline='') as f:return list(csv.DictReader(f))
def flag(v):
 if v.strip().lower() in ['true','1']:return True
 if v.strip().lower() in ['false','0']:return False
 raise AssertionError('Required Boolean invalid: '+v)
a=rows('data/animal_protocol_metrics.csv');v=rows('data/animal_region_phenotype_vectors.csv')
assert len(a)==status['MetricRecords'] and len({r['AnimalID'] for r in a})==45
assert len(v)==176 and len({r['AnimalID'] for r in v})==45
assert len({tuple(r[k] for k in ['Domain','Condition','ZT','AnimalID','Region']) for r in v})==176
assert all(len({(r['AnimalID'],r['Region']) for r in v if r['Domain']==d})==88 for d in ['VoltagePXP','HistoricalAppliedK'])
assert len({r['Metric'] for r in a})==23
assert sum(flag(r['Eligible']) for r in a)==status['EligibleMetricRecords']
keys=['Domain','Condition','ZT','AnimalID','Region','ProtocolID','Metric']
assert len({tuple(r[k] for k in keys) for r in a})==len(a)
for r in a:
 assert r['AnimalID'] not in ['Control_ZT3_250401','Epileptic_ZT8_240515']
 assert not flag(r['PhysicalAdmission'])
 assert r['Units'] in ({'V','V/s','V*s','s','dimensionless'} if r['Domain']=='VoltagePXP' else {'hKU','hKU/s','hKU*s','s','dimensionless'})
 if flag(r['Eligible']):assert math.isfinite(float(r['Value'])) and int(r['NTrials'])>=1
 else:assert r['MissingReason'].strip()
lookup={tuple(r[k] for k in ['Domain','Condition','ZT','AnimalID','Region']):r for r in v}
for r in a:
 q=lookup[tuple(r[k] for k in ['Domain','Condition','ZT','AnimalID','Region'])]
 col=r['ProtocolID']+'__'+r['Metric'];x=r['Value'];y=q[col]
 if x.strip():assert y.strip() and math.isclose(float(x),float(y),rel_tol=1e-11,abs_tol=1e-12)
 else:assert not y.strip()
for path in ['statistics/protocol/contrasts.csv','statistics/challenge/contrasts.csv']:
 for r in rows(path):
  if r['PValue'].strip():assert 0<float(r['PValue'])<=1
  if r['AdjustedP'].strip():assert float(r['PValue'])-1e-12<=float(r['AdjustedP'])<=1
contract=json.loads((ROOT/'data/DOWNSTREAM_CONTRACT.json').read_text())
assert (ROOT/'data'/contract['PrimaryDatabase']).is_file()
assert (ROOT/'data'/contract['PhenotypeVectors']).is_file()
for r in rows('figures/RELEASE_FIGURE_INDEX.csv'):
 assert (ROOT/r['Path']).is_file() and sha(ROOT/r['Path'])==r['SHA256']
print(json.dumps({'PackageSHA256Checks':'PASS','CohortAndDatabase':'PASS','PhenotypeVectorConsistency':'PASS','PhysicalConcentrationCertification':False,'FilesVerified':len(manifest),'MetricRecords':len(a),'EligibleMetricRecords':status['EligibleMetricRecords']},indent=2))
