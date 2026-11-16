from pathlib import Path
import datetime,hashlib,json,os,subprocess,sys
root=Path.cwd();out=Path(Path('/tmp/pipeline2_acceptance_current').read_text().strip());stage=sys.argv[1];cmd=[sys.executable,'-B',*sys.argv[2:]];log=out/'provenance'/(stage+'.log');assert not log.exists()
env=os.environ.copy();env.update(PYTHONPATH=str(root/'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src'),PYTHONDONTWRITEBYTECODE='1',MPLBACKEND='Agg',MPLCONFIGDIR=str(out/'provenance/mpl'))
a=dict(Stage=stage,Command=cmd,StartedUTC=datetime.datetime.now(datetime.timezone.utc).isoformat())
with (out/'provenance/commands.jsonl').open('a') as f:f.write(json.dumps(a)+'\n')
with log.open('x') as f:r=subprocess.run(cmd,env=env,stdout=f,stderr=subprocess.STDOUT)
a.update(FinishedUTC=datetime.datetime.now(datetime.timezone.utc).isoformat(),ExitCode=r.returncode)
with (out/'provenance/commands.jsonl').open('a') as f:f.write(json.dumps(a)+'\n')
print(json.dumps(a));print(log.read_text()[-8000:]);sys.exit(r.returncode)
