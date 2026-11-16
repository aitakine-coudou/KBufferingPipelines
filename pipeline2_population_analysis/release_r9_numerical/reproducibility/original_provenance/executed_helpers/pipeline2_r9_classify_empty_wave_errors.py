from pathlib import Path
import sys,struct,json,hashlib
import pandas as pd
root=Path.cwd();b=root/'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE';sys.path.insert(0,str(b/'src'))
from kbuffer_full.protocols import parse_standard_wave_name
r=Path(Path('/tmp/pipeline2_r9_current').read_text().strip());inputs=pd.read_csv(r/'02_population_adjudicated/input_sha256.csv');sources=inputs[inputs.Role.eq('AUTHORITATIVE_PXP')];rows=[]
for item in sources.to_dict('records'):
 path=Path(item['Path']);folders=['root']
 with path.open('rb') as f:
  while True:
   pos=f.tell();head=f.read(8)
   if not head:break
   rt,ver,n=struct.unpack('<Hhi',head);superseded=bool(rt&0x8000);rt&=0x7fff
   if not superseded and rt==9:folders.append(f.read(n).split(b'\0',1)[0].decode('utf8',errors='replace'));continue
   if not superseded and rt==10:
    if len(folders)>1:folders.pop()
   if not superseded and rt==3 and n==384:
    data=f.read(n);wver=struct.unpack_from('<h',data,0)[0]
    if wver!=5:continue
    points,typ=struct.unpack_from('<ih',data,76);name=data[92:124].split(b'\0',1)[0].decode('utf8',errors='replace');dims=struct.unpack_from('<iiii',data,132)
    rows.append(dict(AnimalID=item['AnimalID'],SourceFile=str(path),SourceSHA256=item['SHA256'],ByteOffset=pos,Folder=':'.join(folders),WaveName=name,WaveVersion=wver,Points=points,NumericType=typ,Dimensions=json.dumps(dims),PayloadBytes=n,RecordSHA256=hashlib.sha256(data).hexdigest(),RecognizedPrimaryName=parse_standard_wave_name(name) is not None,Classification='EMPTY_NUMERIC_LFP_WAVE;READER_EMPTY_DIMS_COUNT_DEFAULTS_TO1' if points==0 and dims==(0,0,0,0) and typ!=0 and folders[-1].lower() in {'lfp','lfps'} else 'REQUIRES_REVIEW'))
   else:f.seek(n,1)
d=pd.DataFrame(rows);assert len(d)==59;assert d.Classification.ne('REQUIRES_REVIEW').all();assert not d.RecognizedPrimaryName.any();d.to_csv(r/'provenance/PXP_PARSE_ERROR_CLASSIFICATION.csv',index=False)
summary=dict(TotalErrors=59,FilesWithErrors=d.AnimalID.nunique(),Reason="ValueError('buffer is smaller than requested size')",EmptyNumericWaves=59,AllDeclaredZeroPointsAndZeroDimensions=True,AllInLFPFolders=True,PrimaryStandardWaveNames=0,WaveNames=sorted(d.WaveName.unique()),Cause='Existing reader computes np.prod(()) == 1 and requests one numeric sample for a zero-point wave with no payload.',PrimaryKVoltageTrialIdentitiesPresent=704,StoredHistoricalIdentitiesPresent=700,KnownHistoricalMissingIdentities='250424_VH_5Hz_and_2p5Hz_repeat1_and2;neverstored',ReaderCodeChanged=False)
(r/'provenance/PXP_PARSE_ERROR_CLASSIFICATION.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2))
