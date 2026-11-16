#!/usr/bin/env python3
"""Bounded read-only Smooth60 source review; no kernel search or admission edits."""
from pathlib import Path
import argparse,hashlib,json,re,struct,sys
import numpy as np,pandas as pd
from scipy import signal,stats
ROOT=Path(__file__).resolve().parents[3];BASE=ROOT/'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE'
sys.path.insert(0,str(BASE/'src'))
from kbuffer_full.applied_calibration import Journal
from kbuffer_full.igor_pxp_reader import iter_pxp
from kbuffer_full.local_trace import PatchMasterFile
from kbuffer_full.protocols import parse_standard_wave_name
from verify_231003_acquisition_mapping import export_filter
from extract_population_r9 import sha,source_identity

PRIMARY={'2.5Hz_40s','5Hz_20s','10Hz_10s','10Hz_30s'}


def documented_original_binomial(values,passes):
 """Explicit original binomial branch, not the unknown num>=50 default."""
 if not isinstance(passes,int) or passes<1:raise ValueError('Positive integer pass count required')
 kernel=stats.binom.pmf(np.arange(2*passes+1),2*passes,.5)
 return signal.convolve(np.pad(np.asarray(values,float),(passes,passes),mode='reflect'),kernel,mode='valid')


def comparison(predicted,stored):
 if predicted is None or predicted.shape!=stored.shape:return dict(StrictPassed=False,MaxAbsoluteError=np.nan,RMSE=np.nan,Samples=len(stored),ToleranceRtol=3e-6,ToleranceAtol=3e-6)
 err=np.asarray(predicted,float)-stored
 return dict(StrictPassed=bool(np.allclose(predicted,stored,rtol=3e-6,atol=3e-6)),MaxAbsoluteError=float(np.max(abs(err))),RMSE=float(np.sqrt(np.mean(err*err))),Samples=len(stored),ToleranceRtol=3e-6,ToleranceAtol=3e-6)


def main():
 ap=argparse.ArgumentParser();ap.add_argument('--output',type=Path,required=True);args=ap.parse_args();out=args.output;out.mkdir(exist_ok=False)
 folder=ROOT/'Kabeer_data/Control Experiment/ZT15/240325';path=folder/'240325_Experiment.pxp';waves={};metadata={};histories=[];parse_errors=[];text_records=[];recordtypes={}
 for rec in iter_pxp(path,include_unknown=True):
  typ=rec['type'];recordtypes[typ]=recordtypes.get(typ,0)+1
  if typ=='wave':
   w=rec['wave'];key=parse_standard_wave_name(w.name);a=np.asarray(w.data)
   if a.ndim==1 and a.size and np.issubdtype(a.dtype,np.number) and (key is not None or w.name.startswith('K_') or 'impulse' in w.name.lower()):
    waves[w.full_path]=a;metadata[w.full_path]=dict(Units=w.data_units,SamplingHz=1/w.axis_delta[0],AxisUnits=w.axis_units[0],Note=w.notes.decode(errors='replace'),Formula=w.formula.decode(errors='replace'))
  elif typ=='history':histories.append(rec['data'].decode('utf8',errors='replace'))
  elif typ in {'recreation','procedure'}:text_records.append(rec['data'].decode('utf8',errors='replace'))
  elif typ=='wave_error':parse_errors.append(rec)
 history='\n'.join(histories);(out/'original_history.txt').write_text(history);(out/'original_procedure_recreation.txt').write_text('\n'.join(text_records));(out/'parse_errors.json').write_text(json.dumps(parse_errors,indent=2,default=str))
 journal=Journal(history);journal.anchor(waves);journal.solve();arrays={};rows=[];lineages=[]
 targets=[]
 for full,a in waves.items():
  key=parse_standard_wave_name(full.split(':')[-1])
  if key is None or key.domain!='ExactHistoricalK' or key.protocol_id not in PRIMARY:continue
  targets.append(full)
  result=journal.reconstruct(full);cals=result['CalibrationEvents'];cal=cals[-1] if cals else None;pred=result['Values'];ops=[dict(NodeID=i,Line=journal.nodes[i].line,Kind=journal.nodes[i].kind,Command=journal.nodes[i].command,Metadata=journal.nodes[i].meta) for i in result.get('AncestorNodes',[]) if journal.nodes[i].kind!='READ']
  rows.append(dict(AnimalID='Control_ZT15_240325',Region=key.region,ProtocolID=key.protocol_id,Repeat=key.repeat,OutputWave=full,SourceIdentityMatchesOutput=bool(cal and source_identity(cal['InputNames'],key.region,key.protocol_id,key.repeat)),CalibrationExpression=cal['Expression'] if cal else '',InputNames=';'.join(cal['InputNames']) if cal else '',SmoothingHistory=';'.join('L'+str(x['Line'])+':'+x['Command'] for x in ops if x['Kind']=='SMOOTH'),Mode='DOCUMENTED_ORIGINAL_BINOMIAL60_BRANCH_THEN_ALL_RECORDED_BOX_OPERATIONS',ActualDefaultSmooth60KernelEstablished=False,HeldOutWave=full!='root:K_DH_10Hz10_1',PhysicalCalibrationAdmitted=False,**comparison(pred,a)))
  lineages.append(dict(OutputWave=full,CalibrationEvents=cals,Operations=ops,Origins=result.get('Origins',[]),Errors=result.get('Errors',[])))
  arrays[full+'__stored']=a
  if pred is not None:arrays[full+'__documented_original_branch']=pred
 # Independent acquisition check: only recorded import tuples, fixed R6 G9,
 # unity input gain and recorded voltage operations. No fitted offset or gain.
 datj=Journal(history);datj.observations={k.removeprefix('root:'):v for k,v in waves.items()};inputs=[];imports=[]
 for region,filename in [('DH','slice1_DHC.dat'),('VH','slice2_VHC.dat')]:
  datpath=folder/filename;inputs.append(dict(Path=str(datpath),SHA256=sha(datpath),Role='EXACT_RECORDED_DAT_VOLTAGE_IMPORT'))
  with PatchMasterFile(datpath) as dat:
   for i,node in enumerate(datj.nodes):
    name=node.meta.get('ImportName','');m=re.search(r'_(\d+)_(\d+)_(\d+)_(\d+)$',name)
    if node.kind!='READ' or not name.startswith(region) or not m or int(m[4])!=2:continue
    gi,count,sw,ch=map(int,m.groups());ss=[s for s in dat[gi-1] if int(s.hd['SeSeriesCount'])==count]
    if len(ss)!=1:raise ValueError('Import tuple notunique')
    tr=ss[0][sw-1][ch-1]
    if tr.value_unit()!='V' or not np.isclose(tr.hd['TrXInterval'],.01):raise ValueError('Recorded voltage input units/timebase conflict')
    datj.seed(i,export_filter(tr.values()).astype(np.float32),'DAT_FIXED_R6_G9_UNITY_GAIN_NO_FIT:'+str(datpath)+':'+name)
    imports.append(dict(NodeID=i,ImportName=name,Path=str(datpath),Group=gi,SeriesCount=count,AcquisitionLabel=str(ss[0].hd['SeLabel']),Sweep=sw,TraceOrdinal=ch,ADC=tr.hd['TrAdcChannel'],Units='V',SamplingHz=100,FixedGain=1.,OffsetFitted=False,Filter='ACCEPTED_R6_FIXED_G9'))
 datj.solve();voltage=[]
 for full,a in waves.items():
  key=parse_standard_wave_name(full.split(':')[-1])
  if key is None or key.domain!='VoltagePXP':continue
  name=full.removeprefix('root:');candidates=[s for s in datj.symbols if s.split(':')[-1]==name.split(':')[-1]];name=name if name in datj.symbols else candidates[0] if len(candidates)==1 else None
  pred=datj.nodes[datj.symbols[name]].value if name else None
  voltage.append(dict(Wave=full,ProtocolID=key.protocol_id,Region=key.region,Repeat=key.repeat,Role='ALL_PARAMETERS_FIXED;MULTIPLE_PROTOCOLS_AND_REPEATS_HELD_OUT',**comparison(pred,a)))
 # Bounded raw record inspection for the actual persistent runtime toggle.
 # Presence/absence is reported; absence does not prove its historical value.
 payload=path.read_bytes();toggle_offsets=[m.start() for m in re.finditer(b'v_doorigbinomsmooth',payload.lower())];del payload
 inventory=[]
 for name,a in waves.items():inventory.append(dict(Wave=name,Samples=len(a),SHA256=hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest(),**metadata[name]))
 inputs.append(dict(Path=str(path),SHA256=sha(path),Role='AUTHORITATIVE_PXP'))
 for note in folder.glob('Notebook*.docx'):inputs.append(dict(Path=str(note),SHA256=sha(note),Role='SOURCE_NOTEBOOK_NOT_CALIBRATION_TARGET'))
 pd.DataFrame(rows).to_csv(out/'per_wave_replay.csv',index=False);pd.DataFrame(voltage).to_csv(out/'held_out_voltage_checks.csv',index=False);pd.DataFrame(imports).to_csv(out/'recorded_acquisition_imports.csv',index=False);pd.DataFrame(inputs).to_csv(out/'input_sha256.csv',index=False);pd.DataFrame(inventory).to_csv(out/'preserved_sensor_wave_inventory.csv',index=False);(out/'lineage.json').write_text(json.dumps(lineages,indent=2,default=str));np.savez_compressed(out/'stored_and_documented_branch_candidates.npz',**arrays)
 assert len(rows)==16
 summary=dict(AnimalID='Control_ZT15_240325',PrimaryHistoricalWaves=16,SourceIdentityMatches=sum(x['SourceIdentityMatchesOutput'] for x in rows),DocumentedOriginalBinomialBranchStrictPass=sum(x['StrictPassed'] for x in rows),HeldOutOriginalBranchPass=sum(x['StrictPassed'] for x in rows if x['HeldOutWave']),VoltageChecks=len(voltage),FixedG9VoltageChecksStrictPass=sum(x['StrictPassed'] for x in voltage),PersistentOrigBinomToggleOccurrences=toggle_offsets,IndependentNum60MultipassBoxSpecificationFound=False,ArbitraryKernelSearchPerformed=False,AnyCoefficientGainOffsetFitted=False,PhysicalCalibrationAdmitted=False,PrimaryHistoricalAdmissionChanged=False,R10MeasurementCorrectionSupported=False,RecordTypes=recordtypes)
 (out/'STATUS.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2));print(pd.DataFrame(rows)[['OutputWave','StrictPassed','MaxAbsoluteError','RMSE']].to_string(index=False))

if __name__=='__main__':main()
