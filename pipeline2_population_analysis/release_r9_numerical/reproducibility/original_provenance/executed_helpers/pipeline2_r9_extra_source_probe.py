from pathlib import Path
import sys,json,hashlib,re
import numpy as np,pandas as pd
root=Path.cwd();b=root/'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE';s=root/'pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts';sys.path[:0]=[str(s),str(b/'src')]
from extract_population_r9 import sha
from kbuffer_full.local_trace import PatchMasterFile
from kbuffer_full import pipeline as p
r=Path(Path('/tmp/pipeline2_r9_current').read_text().strip());out=r/'additional_source_identity_evidence';out.mkdir(exist_ok=False);rows=[];inputs=[];arraychecks=[]
for cond,zt,date in [('Control',8,'240312'),('Control',15,'240325'),('Epileptic',8,'250415'),('Epileptic',15,'250424')]:
 folder=root/'Kabeer_data'/f'{cond} Experiment/ZT{zt}/{date}';notes=list(folder.glob('Notebook*.docx'));(out/(date+'_notebook.txt')).write_text('\n'.join(p._read_docx_text(f) for f in notes))
 for f in notes:inputs.append(dict(Path=str(f),SHA256=sha(f),Role='NOTEBOOK',Animal=date))
 z=np.load(r/'02_population_adjudicated/animals'/f'{cond}_ZT{zt}_{date}'/'selected_waveforms.npz')
 feature=pd.read_csv(r/'02_population_adjudicated/animals'/f'{cond}_ZT{zt}_{date}'/'trial_features.csv')
 for datpath in folder.glob('*.dat'):
  region='DH' if 'DHC' in datpath.name else 'VH' if 'VHC' in datpath.name else None
  if region is None:continue
  if date in ('240312','240325','250415') and region!='DH':continue
  if date=='250424' and region!='VH':continue
  inputs.append(dict(Path=str(datpath),SHA256=sha(datpath),Role='ACQUISITION_IDENTITY_AND_FIXED_UNIT_GAIN',Animal=date))
  with PatchMasterFile(datpath) as dat:
   for gi,g in enumerate(dat):
    for se in g:
     count=int(se.hd['SeSeriesCount'])
     if (date in ('240312','240325') and count not in (16,20)) or (date=='250415' and count!=19):continue
     for swi,sw in enumerate(se):
      if swi>0:continue
      for ti,tr in enumerate(sw):
       if int(tr.hd['TrAdcChannel'])!=3:continue
       header={k:repr(v) for k,v in tr.hd.items() if any(t in k.lower() for t in ['scale','range','gain','zero','offset'])}
       rows.append(dict(Animal=date,Path=str(datpath),Group=gi+1,SeriesCount=count,SeriesLabel=str(se.hd['SeLabel']),Sweep=swi+1,TraceOrdinal=ti+1,ADC=tr.hd['TrAdcChannel'],Units=tr.value_unit(),SamplingHz=1/tr.hd['TrXInterval'],Header=json.dumps(header)))
       if date!='250424':continue
       # Tuple matches from recorded importer, without per-trial gain fitting.
       cand=feature[feature.Domain.eq('VoltagePXP')&feature.Region.eq('VH')]
       history=(r/'02_population_adjudicated/animals'/f'{cond}_ZT{zt}_{date}'/'history.txt').read_text()
       for item in cand.to_dict('records'):
        token=item['PXPWave'].split(':')[-1]
        if not re.search(r'Rename\s+\S+_1_'+str(count)+r'_1_2,'+re.escape(token)+r'(?=;|\s|$)',history):continue
        x=z[f"VoltagePXP__VH__{item['ProtocolID']}__{int(item['Repeat'])}"];raw=tr.values()
        if x.shape!=raw.shape:
         arraychecks.append(dict(Animal=date,Wave=token,ProtocolID=item['ProtocolID'],Repeat=item['Repeat'],SeriesCount=count,Status='SHAPE_MISMATCH',DATSamples=len(raw),PXPSamples=len(x)));continue
        for wi,idx in enumerate(np.array_split(np.arange(1,len(raw)),5)):
         # Differencing removes unknown additive zero. This comparison never
         # supplies a zero/reference or calibration gain to the analysis.
         dx=np.diff(x)[idx-1];dr=np.diff(raw)[idx-1];er=dx-dr
         arraychecks.append(dict(Animal=date,Wave=token,ProtocolID=item['ProtocolID'],Repeat=item['Repeat'],SeriesCount=count,Window=wi,Status='MATCHED_FIXED_UNIT_GAIN',FixedGain=1.,DerivativeRMSE=float(np.sqrt(np.mean(er*er))),DerivativeMaxError=float(np.max(abs(er))),RawDerivativeSD=float(np.std(dr)),Correlation=float(np.corrcoef(dx,dr)[0,1]),MeanCoordinateDifferenceDiagnostic=float(np.mean(x[idx]-raw[idx])),ZeroUsedForCalibration=False))
pd.DataFrame(rows).to_csv(out/'DAT_identity_headers.csv',index=False);pd.DataFrame(arraychecks).to_csv(out/'250424_fixed_unit_gain_checks.csv',index=False);pd.DataFrame(inputs).to_csv(out/'input_sha256.csv',index=False)
print(pd.DataFrame(rows).to_string(index=False));print(pd.DataFrame(arraychecks).groupby(['ProtocolID','Repeat']).agg(N=('Window','size'),DerivativeRMSE=('DerivativeRMSE','max'),Max=('DerivativeMaxError','max'),Corr=('Correlation','min')).to_string() if arraychecks else 'NOARRAYCHECKS')
