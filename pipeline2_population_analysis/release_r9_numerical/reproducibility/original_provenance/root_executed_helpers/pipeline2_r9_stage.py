from pathlib import Path
import subprocess,datetime,sys,json,os,hashlib,shutil
root=Path.cwd();run=Path(Path('/tmp/pipeline2_r9_current').read_text().strip());stage=sys.argv[1];cmd=[sys.executable,'-B',*sys.argv[2:]];log=run/'provenance'/(stage+'.log');assert not log.exists()
env=os.environ.copy();env.update(PYTHONPATH=str(root/'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src'),PYTHONDONTWRITEBYTECODE='1',MPLCONFIGDIR=str(run/'provenance/mpl'),MPLBACKEND='Agg')
paths=list((root/'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full').glob('*.py'))+list((root/'pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts').glob('*.py'))
h={str(p.relative_to(root)):hashlib.sha256(p.read_bytes()).hexdigest() for p in paths};(run/'provenance'/(stage+'_source_sha256.json')).write_text(json.dumps(h,indent=2))
a=dict(Stage=stage,Command=cmd,StartedUTC=datetime.datetime.now(datetime.timezone.utc).isoformat())
with (run/'provenance/commands.jsonl').open('a') as f:f.write(json.dumps(a)+'\n')
with log.open('x') as f:q=subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,env=env)
a.update(ExitCode=q.returncode,FinishedUTC=datetime.datetime.now(datetime.timezone.utc).isoformat())
with (run/'provenance/commands.jsonl').open('a') as f:f.write(json.dumps(a)+'\n')
print(json.dumps(a));print(log.read_text()[-5000:]);sys.exit(q.returncode)
