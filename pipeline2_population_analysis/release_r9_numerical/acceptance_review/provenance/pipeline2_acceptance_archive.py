from pathlib import Path
import hashlib,json,subprocess,shutil,csv
root=Path.cwd();review=Path('/tmp/pipeline2_acceptance_current').read_text().strip();review=Path(review)
prov=review/'provenance';base=root/'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE';r9=Path('/tmp/pipeline2_r9_current').read_text().strip();r9=Path(r9)
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
    return h.hexdigest()
start=json.loads((prov/'source_start_sha256.json').read_text())
assert all((root/p).is_file() and sha(root/p)==h for p,h in start.items()),'Existing scientific source changed'
current={str(p.relative_to(root)):sha(p) for d in [base/'src',root/'pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts',root/'pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests'] for p in d.rglob('*.py')}
new=sorted(set(current)-set(start));assert len(new)==7,new
snapshot=r9/'provenance/source_final_snapshot';snapbad=[];snapn=0
for p in snapshot.rglob('*'):
    if p.is_file():
        snapn+=1;q=root/p.relative_to(snapshot)
        if not q.is_file() or sha(q)!=sha(p):snapbad.append(str(q.relative_to(root)))
assert not snapbad,snapbad
(prov/'SOURCE_PRESERVATION_FINAL.json').write_text(json.dumps(dict(ExistingPythonFilesChecked=len(start),ExistingPythonFilesChanged=0,R9SnapshotFilesChecked=snapn,R9SnapshotMismatches=snapbad,NewSourceTestFiles=new),indent=2))
records=[];patch=[]
for rel in new+['handover/PIPELINE2_R9_SCIENTIFIC_ACCEPTANCE_RELEASE.md']:
    p=root/rel;records.append(dict(Path=rel,SHA256=sha(p),Bytes=p.stat().st_size,TaskChange='NEW'))
    target=prov/'acceptance_source_snapshot'/rel;target.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,target)
    diff=subprocess.run(['git','diff','--no-index','--','/dev/null',rel],capture_output=True)
    assert diff.returncode==1,diff.stderr
    patch.append(diff.stdout.decode())
    check=subprocess.run(['git','diff','--no-index','--check','--','/dev/null',rel],capture_output=True)
    # --no-index reports1 for differing files even when --check emits no
    # whitespace diagnostic. Preserve real diagnostics as failures.
    assert check.returncode in (0,1) and not check.stdout and not check.stderr,(rel,check.stdout,check.stderr)
with (prov/'TASK_CHANGED_FILES.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(records[0]));w.writeheader();w.writerows(records)
(prov/'TASK_NEW_FILES.patch').write_text(''.join(patch))
for args,name in [(['git','status','--short'],'git_status_final.txt'),(['git','diff','--stat'],'git_diff_final.stat'),(['git','diff'],'git_diff_final.patch'),(['git','diff','--check'],'git_diff_check_final.txt'),(['git','diff','--cached','--name-only'],'git_cached_final.txt')]:
    result=subprocess.run(args,capture_output=True);assert result.returncode==0,(args,result.stderr);(prov/name).write_bytes(result.stdout)
assert not (prov/'git_cached_final.txt').read_text().strip()
assert (prov/'git_diff_final.patch').read_bytes()==(prov/'git_diff_start.patch').read_bytes(),'Prior tracked diff changed'
assert subprocess.check_output(['git','branch','--show-current'],text=True).strip()=='codex/pipeline2-finalization-r2'
assert subprocess.check_output(['git','rev-parse','HEAD'],text=True).strip()=='f6cb982c1e89e240dbfece595fd2b0e745a4eb2c'
prior={}
for name in json.loads((prov/'PRESERVATION_START.json').read_text()):
    parent=base/'runs'/name;m=json.loads((parent/'DELIVERY_SHA256.json').read_text())
    bad=[rel for rel,h in m.items() if not (parent/rel).is_file() or sha(parent/rel)!=h]
    assert not bad,(name,bad);prior[name]=dict(Entries=len(m),Mismatches=bad)
(prov/'PRESERVATION_FINAL.json').write_text(json.dumps(prior,indent=2))
for source in ['/tmp/pipeline2_acceptance_stage.py','/tmp/pipeline2_acceptance_report.py','/tmp/pipeline2_acceptance_archive.py']:
    shutil.copyfile(source,prov/Path(source).name)
print(json.dumps(dict(ExistingSourceUnchanged=True,R9SnapshotFiles=snapn,NewTaskFiles=len(records),StagedPaths=0,PriorTrackedDiffUnchanged=True,R4ThroughR9Preserved=True,SourceAndTestFiles=new),indent=2))
