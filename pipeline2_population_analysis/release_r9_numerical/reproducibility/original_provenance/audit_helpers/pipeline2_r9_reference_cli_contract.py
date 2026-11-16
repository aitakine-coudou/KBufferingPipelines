from pathlib import Path
import sys,tempfile,subprocess,json,os
import pandas as pd,numpy as np
sys.path.insert(0,str(Path.cwd()/'pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests'))
from test_population_reference_r9 import fixture
with tempfile.TemporaryDirectory(prefix='pipeline2_r9_reference_cli_') as td:
 t=Path(td);d=fixture();d.to_csv(t/'protocol.csv',index=False)
 c=d[d.ProtocolID.eq('10Hz_30s') & d.Metric.eq('PeakAmplitude')].copy();c['Metric']='RobustnessAbsSlope';c['Units']='dimensionless';c.to_csv(t/'challenge.csv',index=False)
 q=subprocess.run([sys.executable,'-B','pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/analyze_population_reference_r9.py','--protocol-input',str(t/'protocol.csv'),'--challenge-input',str(t/'challenge.csv'),'--output',str(t/'out'),'--bootstrap','100','--run-id','SYNTHETIC_CLI_CONTRACT'],capture_output=True,text=True)
 assert q.returncode==0,q.stderr
 status=json.loads((t/'out/STATUS.json').read_text());assert status['ProtocolSlots']==72 and status['Animals']==9
 e=pd.read_csv(t/'out/protocol_resilience_residuals.csv');assert len(e)==72 and not e.PhysicalCalibrationCertifiedByReference.any()
 v=pd.read_csv(t/'out/animal_vulnerability_slopes.csv');assert len(v)==18
 with np.load(t/'out/reference_uncertainty_draws.npz') as a:assert a['resilience'].shape==(100,72)
 again=subprocess.run([sys.executable,'-B','pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/analyze_population_reference_r9.py','--protocol-input',str(t/'protocol.csv'),'--output',str(t/'out'),'--bootstrap','100'],capture_output=True,text=True)
 assert again.returncode!=0 and 'Never overwrite' in again.stderr
 print(json.dumps(dict(Fixture='SYNTHETIC_CLI_CONTRACT',Files=len(list((t/'out').iterdir())),Slots=len(e),Animals=status['Animals'],VulnerabilityRows=len(v),NoOverwriteGuard='PASS',PhysicalFalse='PASS',TemporaryDirectoryOnly=True)))
