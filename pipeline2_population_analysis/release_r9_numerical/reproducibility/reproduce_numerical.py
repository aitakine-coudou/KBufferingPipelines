#!/usr/bin/env python3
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
