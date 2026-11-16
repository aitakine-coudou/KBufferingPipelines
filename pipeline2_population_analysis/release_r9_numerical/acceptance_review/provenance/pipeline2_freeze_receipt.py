from pathlib import Path
import csv,datetime,hashlib,json,shutil,subprocess,sys
root=Path.cwd();review=Path('/tmp/pipeline2_acceptance_current').read_text().strip();review=Path(review)
out=root/'releases/PIPELINE2_R9_NUMERICAL_RELEASE_20261018'
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
    return h.hexdigest()
pre=subprocess.run([sys.executable,'-B',str(out/'reproducibility/verify_release.py')],capture_output=True,text=True)
assert pre.returncode==0,pre.stderr
initial=sha(out/'MANIFEST_SHA256.json');late=[]
for name in ['R9_DATABASE_REFERENCE_INTERFACE_ACCEPTANCE.md','ACCEPTANCE_INTERFACE_FILES_SHA256.csv']:
    p=review/'interfaces'/name;q=out/'acceptance_review/interfaces'/name
    assert not q.exists();shutil.copyfile(p,q);assert sha(p)==sha(q)
    late.append(dict(Path=str(q.relative_to(out)),SHA256=sha(q)))
receipt=dict(Status='ALL_FINAL_ACCEPTANCE_REPORTS_INCLUDED_BEFORE_FINAL_FREEZE',
    InitialPackageVerification=json.loads(pre.stdout),InitialCopyManifestSHA256=initial,
    FinalReportsAdded=late,NewDeterministicAcceptanceTests=19,
    ScientificPopulationRerun=False,PhysicalConcentrationCertified=False,
    PackageBuildCommand=[str(root/'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/.venv-r2/bin/python'),'-B',
      'pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/build_scientific_release.py',
      '--analysis-run','extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_full_advanced_r9_20261017T183242Z',
      '--review',str(review.relative_to(root)),'--summary',str((review/'statistical_review/final_r9').relative_to(root)),
      '--verdict',str((review/'SCIENTIFIC_ACCEPTANCE_VERDICT.json').relative_to(root)),
      '--output','releases/PIPELINE2_R9_NUMERICAL_RELEASE_20261018'])
(out/'reproducibility/RELEASE_BUILD_RECEIPT.json').write_text(json.dumps(receipt,indent=2))
shutil.copyfile(__file__,out/'acceptance_review/provenance/pipeline2_freeze_receipt.py')
manifest={str(p.relative_to(out)):sha(p) for p in sorted(out.rglob('*')) if p.is_file() and p!=out/'MANIFEST_SHA256.json'}
(out/'MANIFEST_SHA256.json').write_text(json.dumps(manifest,indent=2))
result=subprocess.run([sys.executable,'-B',str(out/'reproducibility/verify_release.py')],capture_output=True,text=True)
assert result.returncode==0,result.stderr
preserved={};base=root/'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs'
for name in json.loads((review/'provenance/PRESERVATION_START.json').read_text()):
    parent=base/name;m=json.loads((parent/'DELIVERY_SHA256.json').read_text())
    bad=[p for p,h in m.items() if not (parent/p).is_file() or sha(parent/p)!=h];assert not bad,(name,bad)
    preserved[name]=dict(Entries=len(m),Mismatches=bad)
for cmd,name in [(['git','status','--short'],'git_status_release_final.txt'),(['git','diff','--stat'],'git_diff_release_final.stat'),(['git','diff','--check'],'git_diff_release_check.txt'),(['git','diff','--cached','--name-only'],'git_cached_release_final.txt')]:
    p=subprocess.run(cmd,capture_output=True);assert p.returncode==0;(review/'provenance'/name).write_bytes(p.stdout)
assert not (review/'provenance/git_cached_release_final.txt').read_text().strip()
final=dict(Status='FROZEN_NUMERICAL_RELEASE_VERIFIED_WITH_QUALIFICATIONS',UTC=datetime.datetime.now(datetime.timezone.utc).isoformat(),
    Release=str(out),ManifestSHA256=sha(out/'MANIFEST_SHA256.json'),Verification=json.loads(result.stdout),
    R4ThroughR9Preservation=preserved,NoStagingOrCommit=True,GitDiffCheck='PASS',
    OriginalSourceAndConfigPreserved=json.loads((review/'provenance/SOURCE_PRESERVATION_FINAL.json').read_text()))
(review/'FROZEN_RELEASE_RECEIPT.json').write_text(json.dumps(final,indent=2))
shutil.copyfile(__file__,review/'provenance/pipeline2_freeze_receipt.py')
print(json.dumps(final,indent=2))
