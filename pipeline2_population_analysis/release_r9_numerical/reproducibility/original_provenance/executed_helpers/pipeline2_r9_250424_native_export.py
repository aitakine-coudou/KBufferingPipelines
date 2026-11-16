from pathlib import Path
import sys,re,json
import numpy as np,pandas as pd
from scipy.signal import fftconvolve
root=Path.cwd();b=root/'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE';s=root/'pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts';sys.path[:0]=[str(s),str(b/'src')]
from kbuffer_full.local_trace import PatchMasterFile
r=Path(Path('/tmp/pipeline2_r9_current').read_text().strip());out=r/'additional_source_identity_evidence';z=np.load(r/'02_population_adjudicated/animals/Epileptic_ZT15_250424/selected_waveforms.npz');d=pd.read_csv(r/'02_population_adjudicated/animals/Epileptic_ZT15_250424/trial_features.csv');h=(r/'02_population_adjudicated/animals/Epileptic_ZT15_250424/history.txt').read_text();rows=[]
with PatchMasterFile(root/'Kabeer_data/Epileptic Experiment/ZT15/250424/slice2_VHC.dat') as p:
 for se in p[0]:
  count=int(se.hd['SeSeriesCount'])
  if len(se[0])<2:continue
  tr=se[0][1];fs=1/tr.hd['TrXInterval']
  if fs!=10000:continue
  for item in d[d.Domain.eq('VoltagePXP')&d.Region.eq('VH')].to_dict('records'):
   token=item['PXPWave'].split(':')[-1]
   if not re.search(r'Rename\s+\S+_1_'+str(count)+r'_1_2,'+re.escape(token)+r'(?=;|\s|$)',h):continue
   raw=tr.values();x=z[f"VoltagePXP__VH__{item['ProtocolID']}__{int(item['Repeat'])}"]
   sigma=np.sqrt(np.log(2))/(2*np.pi)*fs/10;radius=round(4*fs/100);lag=np.arange(-radius,radius+1);kernel=np.exp(-lag**2/(2*sigma*sigma));kernel/=kernel.sum();q=fftconvolve(np.pad(raw,(radius,radius),mode='edge'),kernel,mode='valid')
   for wi,idx in enumerate(np.array_split(np.arange(len(x)),5)):
    err=x[idx]-q[idx];offset=float(np.median(err));rows.append(dict(Wave=token,ProtocolID=item['ProtocolID'],Repeat=item['Repeat'],SeriesCount=count,Window=wi,Fs=fs,GaussianPhysicalCutoffHz=10,SigmaSamples=sigma,RadiusSamples=radius,FixedGain=1.,OffsetDiagnostic=offset,OffsetUsedInCalibration=False,ResidualRMSE=float(np.sqrt(np.mean((err-offset)**2))),ResidualMax=float(np.max(abs(err-offset))),Correlation=float(np.corrcoef(x[idx],q[idx])[0,1])))
pd.DataFrame(rows).to_csv(out/'250424_native_fixed_10Hz_export_checks.csv',index=False);print(pd.DataFrame(rows).groupby(['ProtocolID','Repeat']).agg(RMSE=('ResidualRMSE','max'),Max=('ResidualMax','max'),Corr=('Correlation','min'),OffsetRange=('OffsetDiagnostic',lambda v:v.max()-v.min())).to_string())
