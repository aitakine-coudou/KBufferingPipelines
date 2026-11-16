from pathlib import Path
import json,hashlib
import numpy as np,pandas as pd
from kbuffer_full.population_reference_r9 import ReferenceResult,VulnerabilityResult,reference_group_inference
run=Path(Path('/tmp/pipeline2_r9_current').read_text().strip());src=run/'07_matched_reference/main';out=run/'07_matched_reference/group_inference_v2';out.mkdir(exist_ok=False)
def read(n):return pd.read_csv(src/n)
r=read('protocol_resilience_residuals.csv');models=read('healthy_reference_models.csv');folds=read('healthy_reference_target_folds.csv');v=read('animal_vulnerability_slopes.csv')
with np.load(src/'reference_uncertainty_draws.npz') as a:rd=a['resilience'].copy();vd=a['vulnerability'].copy()
counts={}
with np.load(src/'healthy_animal_bootstrap_counts.npz') as a:
 for s in json.loads((src/'healthy_animal_bootstrap_schedule.json').read_text()):counts[(s['Domain'],s['ZT'])]=(s['AnimalIDs'],a[s['ArrayKey']].copy())
reference=ReferenceResult(r,models,folds,rd,counts,20261017);vuln=VulnerabilityResult(v,vd)
g=reference_group_inference(reference,vuln,seed=20261018);old=read('matched_reference_group_contrasts.csv')
np.testing.assert_allclose(g.Difference,old.Difference,equal_nan=True,atol=1e-12,rtol=1e-12)
valid=g.InferenceStatus.eq('ESTIMATED_POINTWISE_ANIMAL_AND_REFERENCE_BOOTSTRAP')
np.testing.assert_allclose(g.loc[valid,['CI95Low','CI95High']],old.loc[valid,['CI95Low','CI95High']],equal_nan=True,atol=1e-12,rtol=1e-12)
low=g.InferenceStatus.str.contains('N_LT_2');assert g.loc[low,['CI95Low','CI95High']].isna().all().all()
g['RunID']=run.name;g.to_csv(out/'matched_reference_group_contrasts.csv',index=False)
report=dict(Status='PASS',SourceReferenceDirectory=str(src),ReferenceScalarOrDrawRecomputation=False,UnchangedPointEstimates=True,UnchangedAdequatelyReplicatedIntervals=True,PopulationCIUnavailableNLessThan2=int(low.sum()),InferenceStatusCounts=g.InferenceStatus.value_counts().to_dict(),SupersedesOnly=str(src/'matched_reference_group_contrasts.csv'),NewFinalGroupTable=str(out/'matched_reference_group_contrasts.csv'),InputDrawSHA256=hashlib.sha256((src/'reference_uncertainty_draws.npz').read_bytes()).hexdigest())
(out/'CONTRACT.json').write_text(json.dumps(report,indent=2));print(json.dumps(report,indent=2))
