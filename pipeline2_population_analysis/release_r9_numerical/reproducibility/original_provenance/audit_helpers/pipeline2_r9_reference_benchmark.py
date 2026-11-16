from pathlib import Path
import sys,time,json
import pandas as pd
sys.path.insert(0,str(Path.cwd()/'pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests'))
from test_population_reference_r9 import fixture
from kbuffer_full.population_reference_r9 import matched_resilience,vulnerability_from_matched,reference_group_inference
frames=[]
for zt,nc,ne in [(3,7,6),(8,8,8),(15,6,10)]:
 d=fixture(ncontrol=nc,nepi=ne);d['AnimalID']=d.AnimalID+f'_ZT{zt}';d.ZT=zt
 if zt==3:d=d[~(d.AnimalID.eq('Epileptic_0_ZT3')&d.Region.eq('DH'))]
 if zt==8:d=d[~(d.AnimalID.eq('Epileptic_0_ZT8')&d.Region.eq('VH'))]
 frames.append(d)
d=pd.concat(frames,ignore_index=True)
a=time.monotonic();r=matched_resilience(d,B=20000,seed=20261017);v=vulnerability_from_matched(r);g=reference_group_inference(r,v)
report=dict(Fixture='SYNTHETIC_45_ANIMALS_88_REGIONS_NOT_SCIENTIFIC_OUTPUT',AnimalN=d.AnimalID.nunique(),Slots=len(r.residuals),AnimalRegions=len(v.animals),Bootstrap=20000,ElapsedSeconds=time.monotonic()-a,DrawShape=r.residual_draws.shape,GroupContrasts=len(g))
run=Path(Path('/tmp/pipeline2_r9_current').read_text().strip());(run/'provenance/population_reference_synthetic45_benchmark.json').write_text(json.dumps(report,indent=2));print(json.dumps(report))
