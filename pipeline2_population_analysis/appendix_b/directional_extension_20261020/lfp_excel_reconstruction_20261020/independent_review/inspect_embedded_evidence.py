"""Read-only OOXML/ZIP structure check; no workbook recalc, waveforms or raw recording reads."""
from pathlib import Path
import csv,hashlib,json,re,zipfile,xml.etree.ElementTree as ET
ROOT=Path(__file__).resolve().parents[4]
OUT=Path(__file__).resolve().parent
P=ROOT/'Kabeer_data/Control Experiment/ZT3/231002/Pop_Spike Analysis 2.xlsx'
Z=ROOT/'Kabeer_data/Control Experiment/ZT3/231003.zip'
N={'m':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
manifest={'Workbook':str(P.relative_to(ROOT)),'WorkbookSHA256':hashlib.sha256(P.read_bytes()).hexdigest()}
with zipfile.ZipFile(P) as z:
 names=z.namelist();manifest['PackageMembers']=names
 manifest['AlgorithmCapablePackageMembers']=[x for x in names if re.search(r'vba|macro|oleObject|embedding|customXml|externalLink|connection',x,re.I)]
 wb=ET.fromstring(z.read('xl/workbook.xml'));manifest['DefinedNames']=[{'Name':n.attrib,'Definition':n.text} for n in wb.findall('m:definedNames/m:definedName',N)]
 manifest['SheetNames']=[x.attrib for x in wb.findall('m:sheets/m:sheet',N)]
 strings=[]
 if 'xl/sharedStrings.xml' in names:
  for si in ET.fromstring(z.read('xl/sharedStrings.xml')).findall('m:si',N):strings.append(''.join(t.text or '' for t in si.findall('.//m:t',N)))
 manifest['StringsWithMethodTerms']=[s for s in strings if re.search(r'PopSpike|function|integr|PSP|population|gain|PS |millivolt|volt|mV|peak|amplitude|onset|window',s,re.I)]
 formulas=[];cells=[]
 for name in names:
  if re.fullmatch(r'xl/worksheets/sheet\d+\.xml',name):
   tree=ET.fromstring(z.read(name))
   for c in tree.findall('.//m:c',N):
    v=c.find('m:v',N);s=v.text if v is not None else None
    if c.attrib.get('t')=='s' and s is not None:s=strings[int(s)]
    f=c.find('m:f',N)
    if s is not None or f is not None:cells.append({'Part':name,'Cell':c.attrib['r'],'Type':c.attrib.get('t'),'CachedValueOrText':s,'Formula':f.text if f is not None else None,'FormulaAttributes':json.dumps(f.attrib) if f is not None else None})
    if f is not None:formulas.append(cells[-1])
 manifest['FormulaCount']=len(formulas);manifest['DistinctFormulaStrings']=sorted(set(x['Formula'] or '' for x in formulas))
 manifest['WorksheetCellsExtracted']=len(cells)
 manifest['CommentsAndDrawings']=[x for x in names if re.search(r'comment|drawing|vml',x,re.I)]
 with (OUT/'sample_workbook_cells.csv').open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(cells[0]));w.writeheader();w.writerows(cells)
 with (OUT/'sample_workbook_formulas.csv').open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(cells[0]));w.writeheader();w.writerows(formulas)
 # Plaintextmethod-signature scan of alltextOOXMLmembers; notbinaryguessing.
 hits=[]
 for name in names:
  if name.endswith(('.xml','.rels','.vml')):
   text=z.read(name).decode('utf-8',errors='replace')
   for m in re.finditer(r'PopSpike|Function\s+\w+|Proc\s+\w+|\.ipf|XOP|Igor',text,re.I):hits.append({'Part':name,'Position':m.start(),'Excerpt':text[max(0,m.start()-90):m.end()+130]})
 manifest['AlgorithmSignatureHits']=hits
if Z.exists():
 with zipfile.ZipFile(Z) as z:
  manifest['NeighborArchive']={'Path':str(Z.relative_to(ROOT)),'SHA256':hashlib.sha256(Z.read_bytes()).hexdigest(),'Members':[{'Name':i.filename,'Bytes':i.file_size} for i in z.infolist()],'ProcedureCandidates':[i.filename for i in z.infolist() if re.search(r'\.(ipf|txt|xml|json|py|m|c|cpp|xop|docx)$|procedure|macro',i.filename,re.I)]}
assert hashlib.sha256(P.read_bytes()).hexdigest()==manifest['WorkbookSHA256']
(OUT/'embedded_evidence_inventory.json').write_text(json.dumps(manifest,indent=2)+'\n')
print(json.dumps(manifest,indent=2))
