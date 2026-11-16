#!/usr/bin/env python3
"""Freeze an explicit, qualified numerical delivery without Git or raw edits.

Copies only reviewed numerical interfaces, accepted figures and reproducibility
material. Byte hashes are checked against the source during copying. This
packager does not perform or certify a physical calibration.
"""
from pathlib import Path
import argparse,csv,hashlib,importlib.metadata,json,shutil,sys


def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
    return h.hexdigest()


def copy_file(source,target):
    target.parent.mkdir(parents=True,exist_ok=True)
    if target.exists():raise FileExistsError(target)
    shutil.copyfile(source,target)
    if sha(source)!=sha(target):raise ValueError('Copy hash mismatch: '+str(source))


def copy_tree(source,target,suffixes=None):
    for p in sorted(source.rglob('*')):
        if p.is_file() and '__pycache__' not in p.parts and (suffixes is None or p.suffix in suffixes):
            copy_file(p,target/p.relative_to(source))


VERIFY=r'''#!/usr/bin/env python3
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
'''

REPRODUCE=r'''#!/usr/bin/env python3
"""Optional numerical reproduction from frozen admitted features; no raw I/O."""
from pathlib import Path
import argparse,json,os,subprocess,sys
ROOT=Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
out=a.output.resolve()
if out.exists() or out.is_relative_to(ROOT):raise ValueError('Choose a fresh output outside the frozen release')
out.mkdir(parents=True)
workspace=ROOT/'reproducibility/workspace';scripts=workspace/'pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts'
env=os.environ.copy();env.update(PYTHONPATH=str(workspace/'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src'),PYTHONDONTWRITEBYTECODE='1',MPLCONFIGDIR=str(out/'mpl'),MPLBACKEND='Agg')
status=json.loads((ROOT/'RELEASE_STATUS.json').read_text());run_id=status['AnalysisRunID']
def call(script,*args):
 command=[sys.executable,'-B',str(scripts/script),*map(str,args)]
 with (out/'commands.jsonl').open('a') as f:f.write(json.dumps(command)+'\n')
 subprocess.run(command,env=env,check=True)
call('analyze_population_r9.py','--input',ROOT/'reproducibility/inputs/primary_sources','--output',out/'database','--bootstrap',20000,'--seed',20261017,'--run-id',run_id)
call('analyze_population_reference_r9.py','--protocol-input',out/'database/joint_peak_T1e_long.csv','--challenge-input',out/'database/challenge_metric_long.csv','--output',out/'reference','--bootstrap',20000,'--seed',20261017,'--run-id',run_id)
call('analyze_population_manifold_r9.py','--animal-protocol-input',out/'database/animal_protocol_metrics.csv','--reference-residuals',out/'reference/protocol_resilience_residuals.csv','--output',out/'nested_manifold','--run-id',run_id)
print('Numerical reproduction completed; compare values, eligibility, n and uncertainty with the released interfaces. This did not decode recordings or certify physical mM.')
'''


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--analysis-run',type=Path,required=True);ap.add_argument('--review',type=Path,required=True)
    ap.add_argument('--summary',type=Path,required=True);ap.add_argument('--verdict',type=Path,required=True)
    ap.add_argument('--output',type=Path,required=True);args=ap.parse_args()
    verdict=json.loads(args.verdict.read_text())
    if not verdict.get('NumericalReleaseReady'):raise ValueError('Scientific acceptance does not authorize a ready release')
    if verdict.get('PhysicalConcentrationCertified'):raise ValueError('This package has no independent physical certification contract')
    r=args.analysis_run;out=args.output;out.mkdir(parents=True,exist_ok=False)
    db=r/verdict.get('FinalDatabaseDirectory','05_corrected_database')
    delivery=r/'10_delivery';reference=r/'07_matched_reference/final'
    pairs={db/'animal_protocol_metrics.csv':'data/animal_protocol_metrics.csv',
      delivery/'animal_region_phenotype_vectors_with_references.csv':'data/animal_region_phenotype_vectors.csv',
      delivery/'metric_dictionary.csv':'data/metric_dictionary.csv',
      delivery/'trial_source_qc_database.csv':'data/trial_source_qc_database.csv',
      db/'per_trial_metric_eligibility.csv':'data/per_trial_metric_eligibility.csv',
      db/'trial_features.csv':'reproducibility/inputs/final_trial_features.csv',
      delivery/'actual_metric_sample_sizes.csv':'sample_sizes/biological_animal_counts.csv',
      db/'protocol_inference/technical_repeatability.csv':'sample_sizes/technical_repeatability.csv',
      db/'protocol_inference/technical_repeat_pairs.csv':'sample_sizes/technical_repeat_pairs.csv',
      db/'animal_challenge_fits.csv':'challenge/animal_challenge_fits.csv',
      db/'joint_challenge_protocols.csv':'challenge/joint_challenge_protocols.csv',
      db/'challenge_technical_uncertainty.csv':'challenge/technical_uncertainty.csv',
      delivery/'DOWNSTREAM_CONTRACT.json':'reproducibility/original_provenance/ORIGINAL_DOWNSTREAM_CONTRACT.json',
      delivery/'group_distributions_with_prediction_admission.csv':'reference/group_distributions_with_prediction_admission.csv',
      delivery/'healthy_control_reference_distributions.csv':'reference/healthy_control_reference_distributions.csv',
      r/'SOURCE_DECISIONS.md':'limitations/SOURCE_DECISIONS.md',
    }
    for source,target in pairs.items():copy_file(source,out/target)
    contract=json.loads((delivery/'DOWNSTREAM_CONTRACT.json').read_text())
    contract.update(Schema='Pipeline2-R9-FrozenRelease-1',PrimaryDatabase='animal_protocol_metrics.csv',
      PhenotypeVectors='animal_region_phenotype_vectors.csv',
      OriginalSchema='Pipeline2-R9-1',
      OriginalContract='../reproducibility/original_provenance/ORIGINAL_DOWNSTREAM_CONTRACT.json',
      PerTrialMetricEligibility='per_trial_metric_eligibility.csv',
      SourceEvidenceCompanion='../acceptance_review/interfaces/SOURCE_EVIDENCE_CONTEXT_CROSSWALK.csv',
      SourceAdmissionProof='Use exact current source lineage and metric eligibility; legacy context or presence-derived verification fields alone do not establish admission')
    (out/'data/DOWNSTREAM_CONTRACT.json').write_text(json.dumps(contract,indent=2))
    for source,target in [(db/'protocol_inference','statistics/protocol'),(db/'challenge_inference','statistics/challenge'),
       (reference,'reference/matched'),(r/'07_matched_reference/nested_manifold_final','reference/nested_manifold'),
       (r/'06_sensitivities/final','sensitivities')]:
        copy_tree(source,out/target,{'.csv','.json','.npz','.md'})
    for component in ['main','reference_v2','sensitivity_v2']:
        copy_tree(r/'09_figures'/component,out/'figures'/component,{'.png','.pdf','.csv','.json'})
    for name in ['FINAL_FIGURE_INDEX.csv','FINAL_FIGURE_QA.json','README.txt']:
        copy_file(r/'09_figures'/name,out/'figures'/name)
    with (r/'09_figures/FINAL_FIGURE_INDEX.csv').open(newline='') as f:
        figure_rows=list(csv.DictReader(f))
    local_figures=[]
    for row in figure_rows:
        item=dict(row);item['OriginalPath']=row['Path']
        item['Path']='figures/'+row['Component']+'/'+Path(row['Path']).name
        if sha(out/item['Path'])!=row['SHA256']:raise ValueError('Figure crosswalk hash mismatch')
        local_figures.append(item)
    with (out/'figures/RELEASE_FIGURE_INDEX.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(local_figures[0]));writer.writeheader();writer.writerows(local_figures)
    copy_tree(args.summary,out/'results',{'.csv','.json','.md'})
    copy_tree(args.review,out/'acceptance_review',{'.csv','.json','.jsonl','.md','.txt','.log','.py','.patch','.stat'})
    snapshot=r/'provenance/source_final_snapshot'
    copy_tree(snapshot,out/'reproducibility/workspace',{'.py','.csv','.json','.md','.txt','.toml'})
    root=Path(__file__).resolve().parents[3]
    r6=root/'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_applied_calibration_r6_20261015T191034Z/14_delivery/per_wave_applied_calibration.csv'
    copy_file(r6,out/'reproducibility/workspace'/r6.relative_to(root))
    sourceinputs=r/verdict.get('PrimarySourceDirectory','03_supported_extension')
    for path in sourceinputs.iterdir():
        if path.is_file() and path.suffix in {'.csv','.json','.md'}:copy_file(path,out/'reproducibility/inputs/primary_sources'/path.name)
    for name in ['joint_peak_T1e_long.csv','challenge_metric_long.csv']:
        copy_file(db/name,out/'reproducibility/inputs'/name)
    copy_tree(r/'provenance',out/'reproducibility/original_provenance',
      {'.py','.csv','.json','.jsonl','.md','.txt','.log','.patch','.stat','.toml'})
    copy_tree(r/'08_independent_validation',out/'reproducibility/original_validation',
      {'.csv','.json','.md','.txt','.log'})
    for name in ['additional_source_identity_evidence','250211_prior_input_recovery_evidence',
      'strict_replay_endpoint_impact','qualified_250424_shape_candidate','source_recovery_evidence']:
        copy_tree(r/name,out/'limitations/source_evidence'/name,{'.csv','.json','.md','.txt','.log'})
    for name in ['AGENTS.md','updated_handover/PIPELINE2_AUTHORITY_2026-10-13.md',
      'updated_handover/KABEER_RESOLVED_DATA_LEDGER_2026-10-13.csv',
      'updated_handover/KABEER_RESOLVED_DATA_LEDGER_2026-10-13.md',
      'updated_handover/KABEER_HISTORICAL_CALIBRATION_REFERENCES_2026-10-13.csv',
      'handover/PIPELINE2_FULL_ADVANCED_R9_REPORT.md',
      'handover/PIPELINE2_HISTORICAL_ZT3_R7_REPORT.md',
      'handover/PIPELINE2_231003_PHYSICAL_REFERENCE_R7_REPORT.md',
      'handover/PIPELINE2_ZT3_EXCEL_VS_PXP_R8_AUDIT.md']:
        copy_file(root/name,out/'reproducibility/governing_records'/name)
    copy_file(r/'DELIVERY_SHA256.json',out/'reproducibility/ORIGINAL_ANALYSIS_MANIFEST_SHA256.json')
    versions={d.metadata['Name']:d.version for d in importlib.metadata.distributions() if d.metadata.get('Name')}
    (out/'reproducibility/runtime_versions.json').write_text(json.dumps(versions,indent=2,sort_keys=True))
    (out/'reproducibility/requirements_runtime.lock.txt').write_text('\n'.join(f'{k}=={v}' for k,v in sorted(versions.items()) if k.lower().replace('_','-')!='kbuffer-full')+'\n')
    (out/'reproducibility/verify_release.py').write_text(VERIFY)
    (out/'reproducibility/reproduce_numerical.py').write_text(REPRODUCE)
    (out/'RELEASE_STATUS.json').write_text(json.dumps(verdict,indent=2))
    (out/'README.md').write_text('''# Pipeline 2 numerical scientific release

Start with `results/SCIENTIFIC_ACCEPTANCE.md` and `RELEASE_STATUS.json`. The release preserves the supported advanced animal-level phenotypes, explicit missingness and source/calibration qualifications. V and historical hKU are separate domains; physical mM and absolute resting K are not certified.

The authoritative animal-protocol database is `data/animal_protocol_metrics.csv`; the complete vectors are `data/animal_region_phenotype_vectors.csv`. `sample_sizes`, `statistics`, `challenge`, `reference`, `sensitivities` and `figures` contain the corresponding reviewed results. Six ZT×Region strata show both conditions, hence twelve group cells per domain. Technical trials never increase biological n.

Run `python3 reproducibility/verify_release.py` to verify every packaged byte and the database/vector contracts without scientific dependencies or access to recordings. See `reproducibility/REPRODUCE.md` for the separate numerical-analysis commands. Original raw recordings remain external and read-only, identified by recorded hashes; raw re-extraction is not required to reproduce the released inference from its accepted features.

This is a checksum-frozen scientific delivery, not a Git commit or a claim that every legacy runner is safe. The accepted entry points and remaining limitations are explicit in the acceptance report. No staging, commit, merge or push was performed.
''')
    (out/'reproducibility/REPRODUCE.md').write_text('''# Reproducing the qualified numerical analysis

1. Verify the package with `python3 reproducibility/verify_release.py`.
2. Use the recorded Python/scientific-library versions in `runtime_versions.json` and the lock file. The local `kbuffer_full` source is supplied under `workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src`; do not replace it with a similarly named package. No environment installation or full analysis rerun is performed by package verification.
3. To explicitly request a fresh numerical reproduction, run `python reproducibility/reproduce_numerical.py --output /absolute/path/to/a/new/output`. The path must not exist and must be outside the frozen package. This optional script runs the supplied scalar/challenge, matched-reference and nested-distance entry points from admitted features with20,000 bootstrap draws, seed20261017 and the recorded run identity. It is supplied as a reproducibility instruction; packaging and package verification do not execute it.
4. The source-input snapshots and original R6 lineage table are included under the supplied workspace layout. Exact original commands, input hashes, source/config versions and test evidence accompany the acceptance review. Technical aggregation, common-trial intersections, biological pairing and missingness must remain unchanged.
5. Compare numerical values, eligibility, actual animal sets, source hashes, multiplicity families and valid-refit fractions with the packaged tables. Floating-point/CSV representation metadata and external absolute source paths may differ after relocation; do not replace required quantitative checks with an unconditional success flag.

The accepted numerical features are the starting point for this reproduction. Replaying acquisition-to-PXP history requires the external original recordings and the archived source-specific helpers; their hashes and original locations remain recorded. Those raw files, historical source snapshots and R4–R9 runs are not overwritten or silently converted. Physical calibration certification remains a separate unresolved question.

The legacy non-nested manifold and generic old runner are not the release entry points. Their known limitations are preserved, not suppressed.
''')
    manifest={str(p.relative_to(out)):sha(p) for p in sorted(out.rglob('*')) if p.is_file()}
    (out/'MANIFEST_SHA256.json').write_text(json.dumps(manifest,indent=2))
    print(json.dumps({'Package':str(out),'Files':len(manifest),'ManifestSHA256':sha(out/'MANIFEST_SHA256.json'),'NumericalStatus':verdict['NumericalAnalysisStatus'],'PhysicalConcentrationCertified':False},indent=2))


if __name__=='__main__':main()
