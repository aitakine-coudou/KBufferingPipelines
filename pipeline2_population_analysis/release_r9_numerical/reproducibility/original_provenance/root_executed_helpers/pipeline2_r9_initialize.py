from pathlib import Path
import datetime,hashlib,json,subprocess,shutil
root=Path.cwd();base=root/'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE';runs=base/'runs';stamp=datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%SZ')
run=runs/('pipeline2_full_advanced_r9_'+stamp);run.mkdir();prov=run/'provenance';prov.mkdir();Path('/tmp/pipeline2_r9_current').write_text(str(run))
for args,name in [(['git','status','--short'],'git_status_start.txt'),(['git','diff'],'git_diff_start.patch'),(['git','diff','--stat'],'git_diff_start.stat')]: (prov/name).write_bytes(subprocess.check_output(args))
assert not subprocess.check_output(['git','diff','--cached','--name-only']).strip()
sources={str(p.relative_to(root)):hashlib.sha256(p.read_bytes()).hexdigest() for d in [base/'src',root/'pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts',root/'pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests'] for p in d.rglob('*.py')}
(prov/'source_start_sha256.json').write_text(json.dumps(sources,indent=2));prior={}
for name in ['pipeline2_zt3_r4_20261015T081047Z','pipeline2_231003_calibration_r5_20261015T155936Z','pipeline2_applied_calibration_r6_20261015T191034Z','pipeline2_historical_zt3_r7_20261015T225308Z','pipeline2_zt3_excel_comparison_r8_20261017T002806Z']:
    parent=runs/name;m=json.loads((parent/'DELIVERY_SHA256.json').read_text());bad=[r for r,h in m.items() if not (parent/r).exists() or hashlib.sha256((parent/r).read_bytes()).hexdigest()!=h];assert not bad,(name,bad);prior[name]={'Entries':len(m),'Mismatches':bad}
(prov/'prior_delivery_start.json').write_text(json.dumps(prior,indent=2));shutil.copy2('/Users/aitakinezzati/.codex/attachments/34e089ad-d681-47b1-8da8-fa1068aba3c4/Pasted text.txt',prov/'AUTHOR_EXECUTION_PRIORITIES.txt')
print(run);print('PRIOR_DELIVERIES_PRESERVED',prior)
