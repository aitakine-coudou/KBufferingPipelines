"""Read-only formulas, cached cells and LFP candidate identities in seven XLSX files.

No workbook save, formula recalculation, waveform read, statistical test, or
source adjudication is performed. Original labels and conflicts are retained.
"""
from collections import Counter, defaultdict
import csv
import hashlib
import json
from pathlib import Path
import re
import zipfile
import xml.etree.ElementTree as ET
import posixpath

from openpyxl import load_workbook
from openpyxl.utils import get_column_letter

OUT=Path(__file__).resolve().parents[1]
ROOT=OUT.parents[3]
DATA=ROOT/'Kabeer_data'
AUTH=ROOT/'updated_handover/KABEER_RESOLVED_DATA_LEDGER_2026-10-13.csv'
PROTOCOLS={'10Hz10s':'10Hz_10s','10Hz30s':'10Hz_30s','5Hz20s':'5Hz_20s',
           '2,5Hz40s':'2.5Hz_40s','2.5Hz40s':'2.5Hz_40s',
           '100Hz1s':'100Hz_1s','100Hz':'100Hz_1s','100Hz 1s':'100Hz_1s'}
TRIAL=re.compile(r'(?P<region>DH|VH)_(?P<protocol>10Hz(?:10|30)s?|5Hz20s?|2[,. _]5Hz(?:20|40)s?)_(?P<repeat>[12])$',re.I)
SINGLE=re.compile(r'(?P<region>DH|VH)_single_(?P<phase>B4|AFT)_100Hz$',re.I)
ledger=list(csv.DictReader(AUTH.open()))
authority={(r['Condition'],r['ZT'],r['DateCode']):r for r in ledger}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write(name,rows):
    if not rows:
        (OUT/name).write_text('')
        return
    columns=list(dict.fromkeys(k for r in rows for k in r))
    with (OUT/name).open('w',newline='') as handle:
        writer=csv.DictWriter(handle,fieldnames=columns);writer.writeheader();writer.writerows(rows)


def date(value):
    value=str(value).strip() if value is not None else ''
    return value if re.fullmatch(r'\d{6}',value) else ''


def cohort(condition,zt,rawdate,region):
    r=authority.get((condition,str(zt),rawdate))
    if not r:
        return dict(AnimalID='',CohortStatus='NO_EXACT_AUTHORITATIVE_DATE_MATCH',RegionExpected='UNKNOWN')
    return dict(AnimalID=r['AnimalID'],CohortStatus='INCLUDED' if r['FinalPrimaryInclude']=='True' else 'EXCLUDED',
                RegionExpected=region in r['ExpectedRegions'].split(';'))


def numeric(value):
    if value is None:return ''
    try:return float(str(value).strip())
    except (TypeError,ValueError):return ''


allcells=[];formulas=[];sheets=[];structure=[];candidates=[];single=[];pspcells=[];notes=[]
paths=sorted(DATA.rglob('*.xlsx'))
for path in paths:
    before=digest(path);relative=str(path.relative_to(ROOT))
    condition='Epileptic' if '/Epileptic Experiment/' in '/'+relative else 'Control'
    zt=int(re.search(r'/ZT(3|8|15)/',relative).group(1))
    w=load_workbook(path,data_only=False,read_only=False)
    cached=load_workbook(path,data_only=True,read_only=False)
    ns={'x':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
    xml_cells={}
    with zipfile.ZipFile(path) as package:
        rels=ET.fromstring(package.read('xl/_rels/workbook.xml.rels'))
        targets={r.attrib['Id']:r.attrib['Target'] for r in rels}
        wbxml=ET.fromstring(package.read('xl/workbook.xml'))
        sheetpaths={}
        for sheet in wbxml.findall('x:sheets/x:sheet',ns):
            relation=sheet.attrib['{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id']
            target=targets[relation]
            sheetpaths[sheet.attrib['name']]=(target.lstrip('/') if target.startswith('/') else posixpath.normpath('xl/'+target))
        for sheet in w:
            element=ET.fromstring(package.read(sheetpaths[sheet.title]))
            for cell in element.findall('.//x:c',ns):
                val=cell.find('x:v',ns);formula=cell.find('x:f',ns)
                xml_cells[sheet.title,cell.attrib['r']]=dict(XMLType=cell.attrib.get('t','n'),
                    XMLValue=val.text if val is not None else '',
                    XMLFormula=formula.text if formula is not None else '')
    bookrecord=dict(Workbook=relative,SHA256=before,Bytes=path.stat().st_size,Condition=condition,ZT=zt,
        SheetNames=w.sheetnames,DefinedNames=[dict(Name=k,Text=v.attr_text) for k,v in w.defined_names.items()],
        Calculation=str(w.calculation),ExternalLinkCount=len(w._external_links),
        WorkbookSecurity=str(w.security),ReadOnlyInspection=True)
    for s in w:
        sr=dict(Workbook=relative,Sheet=s.title,State=s.sheet_state,MaxRow=s.max_row,MaxColumn=s.max_column,
                HiddenRows=[i for i,r in s.row_dimensions.items() if r.hidden],
                HiddenColumns=[k for k,c in s.column_dimensions.items() if c.hidden],
                MergedRanges=[str(x) for x in s.merged_cells.ranges],
                AutoFilter=s.auto_filter.ref,Tables=list(s.tables),
                PrintArea=str(s.print_area),PrintTitles=str(s.print_titles),Nonempty=0,FormulaCount=0)
        sr['SheetDefinedNames']=[dict(Name=k,Text=v.attr_text) for k,v in s.defined_names.items()]
        for row in s:
            for cell in row:
                if cell.value is None:continue
                sr['Nonempty']+=1
                value=cell.value;cv=cached[s.title][cell.coordinate].value
                rec=dict(Workbook=relative,WorkbookSHA256=before,Condition=condition,ZT=zt,Sheet=s.title,
                    Cell=cell.coordinate,Value=value,CachedValue=cv,Formula=value if cell.data_type=='f' else '',
                    DataType=cell.data_type,CachedType=cached[s.title][cell.coordinate].data_type,
                    NumberFormat=cell.number_format,SheetHidden=s.sheet_state!='visible',
                    RowHidden=bool(s.row_dimensions[cell.row].hidden),
                    ColumnHidden=bool(s.column_dimensions[cell.column_letter].hidden),
                    Comment=cell.comment.text if cell.comment else '',
                    Hyperlink=cell.hyperlink.target if cell.hyperlink else '')|xml_cells.get((s.title,cell.coordinate),{})
                allcells.append(rec)
                if cell.data_type=='f':
                    sr['FormulaCount']+=1;formulas.append(rec)
                if re.search(r'PSP|Population|Single|corPS|PS Analysis',s.title,re.I):
                    pspcells.append(rec)
                if isinstance(value,str) and re.search(r'artifact|blanking|PopSpike|\.ipf|integration window|per.pulse|sampling|unit|millivolt',value,re.I):
                    notes.append(rec)
        sheets.append(sr)
        # Explicit detailed trial labels. No row-ordinal trial assignment here.
        if s.title in {'LFP','Total Integral'} or (path.name=='Pop_Spike Analysis 2.xlsx' and s.title in {'Integral','Sheet2','PSP & PS'}):
            dateblocks={}
            for row in s:
                for c in row:
                    d=date(c.value)
                    if d:dateblocks[c.column]=(d,c.coordinate)
                for cell in row:
                    if not isinstance(cell.value,str):continue
                    label=cell.value.strip();match=TRIAL.search(label);sm=SINGLE.search(label)
                    if not match and not sm:continue
                    possible=[column for column in dateblocks if column<=cell.column]
                    current_date,datecell=dateblocks[max(possible)] if possible else ('','')
                    region=(match or sm).group('region').upper()
                    base=dict(Workbook=relative,WorkbookSHA256=before,Condition=condition,ZT=zt,
                        DateCode=current_date,DateCell=datecell,DateLabel=s[datecell].value if datecell else '',
                        Sheet=s.title,LabelCell=cell.coordinate,Label=cell.value,Region=region,
                        IdentityEvidence='EXPLICIT_DATE_BLOCK_AND_REGION_PROTOCOL_REPEAT_LABEL',
                        Units='NOT_DECLARED_IN_THIS_TABLE')|cohort(condition,zt,current_date,region)
                    if match:
                        raw=match.group('protocol');proto=raw.replace('s','').replace(',','.').replace('_','')
                        mapping={'10Hz10':'10Hz_10s','10Hz30':'10Hz_30s','5Hz20':'5Hz_20s','2.5Hz40':'2.5Hz_40s'}
                        proto=mapping.get(proto,'')
                        valuecell=s.cell(cell.row,cell.column+1)
                        candidates.append(base|dict(ProtocolLabel=raw,ProtocolID=proto,Repeat=int(match.group('repeat')),
                            Measurement='HISTORICAL_TOTAL_LFP_INTEGRAL_LABEL',ValueCell=valuecell.coordinate,
                            Value=valuecell.value,CachedValue=cached[s.title][valuecell.coordinate].value,
                            NumericValue=numeric(cached[s.title][valuecell.coordinate].value),
                            Formula=valuecell.value if valuecell.data_type=='f' else '',
                            ProtocolStatus='EXACT_LABEL' if proto else 'AMBIGUOUS_LABEL_2.5HZ20_NOT_FORCED_TO40',
                            IndependentTrialIdentityEstablished=False))
                    else:
                        for offset,metric in [(1,'PS'),(2,'PSP')]:
                            valuecell=s.cell(cell.row,cell.column+offset)
                            single.append(base|dict(ProtocolID='SINGLE_PULSE_'+sm.group('phase').upper()+'_100HZ',
                                Repeat='',Measurement=metric,ValueCell=valuecell.coordinate,Value=valuecell.value,
                                CachedValue=cached[s.title][valuecell.coordinate].value,
                                NumericValue=numeric(cached[s.title][valuecell.coordinate].value),
                                Formula=valuecell.value if valuecell.data_type=='f' else '',
                                Scope='SINGLE_PULSE_AMPLITUDE_NOT_TRAIN_INTEGRAL'))
        # Cohort protocol sheets state dates and regions, but repeat numbers are
        # row ordinals; they remain candidates pending detailed/history matches.
        if s.title in PROTOCOLS:
            counts=Counter()
            for row in range(4,s.max_row+1):
                d=date(s.cell(row,1).value)
                if not d:continue
                counts[d]+=1
                for region,col in [('DH',4),('VH',5)]:
                    cell=s.cell(row,col);cv=cached[s.title][cell.coordinate].value
                    candidates.append(dict(Workbook=relative,WorkbookSHA256=before,Condition=condition,ZT=zt,
                        DateCode=d,DateCell=f'A{row}',DateLabel=s.cell(row,1).value,Sheet=s.title,
                        LabelCell=f'{get_column_letter(col)}3',Label=s.cell(3,col).value,Region=region,
                        ProtocolLabel=s.title,ProtocolID=PROTOCOLS[s.title],Repeat=counts[d],
                        Measurement='TOTAL_LFP_INTEGRAL_PROTOCOL_TABLE',ValueCell=cell.coordinate,
                        Value=cell.value,CachedValue=cv,NumericValue=numeric(cv),
                        Formula=cell.value if cell.data_type=='f' else '',
                        IdentityEvidence='EXPLICIT_DATE_AND_REGION_PROTOCOL_HEADER_REPEAT_BY_ROW_ORDINAL',
                        ProtocolStatus='PROTOCOL_SHEET_EXPLICIT',Units='NOT_DECLARED_IN_THIS_TABLE',
                        StimCurrent=s.cell(row,2 if region=='DH' else 3).value,
                        IndependentTrialIdentityEstablished=False)|cohort(condition,zt,d,region))
    bookrecord['SHA256After']=digest(path);bookrecord['Unchanged']=before==bookrecord['SHA256After']
    structure.append(bookrecord);w.close();cached.close()

groups=defaultdict(list)
for r in candidates:
    if r['ProtocolID'] and r['NumericValue']!='':
        groups[(r['Condition'],r['ZT'],r['DateCode'],r['Region'],r['ProtocolID'],r['Repeat'])].append(r)
comparison=[]
for key,rows in groups.items():
    distinct=sorted(set(float(r['NumericValue']) for r in rows))
    if len(rows)>1:
        comparison.append(dict(zip(['Condition','ZT','DateCode','Region','ProtocolID','Repeat'],key))|
            dict(NRepresentations=len(rows),NDistinctValues=len(distinct),Values_JSON=json.dumps(distinct),
                 Status='MATCHING_REPRESENTATIONS' if len(distinct)==1 else 'CONFLICT_REQUIRES_WAVE_IDENTITY',
                 ExactCells_JSON=json.dumps([{k:r[k] for k in ['Workbook','Sheet','ValueCell','LabelCell','Label','NumericValue','IdentityEvidence']} for r in rows])))

for name,rows in [('all_nonempty_cells.csv',allcells),('formula_and_cached_cells.csv',formulas),
                  ('psp_ps_sheet_cells.csv',pspcells),('method_keyword_cells.csv',notes),
                  ('lfp_integral_candidates.csv',candidates),('single_ps_psp_candidates.csv',single),
                  ('duplicate_representation_comparison.csv',comparison)]:
    write(name,rows)
write('priority_231002_231003_10Hz30_candidates.csv',[r for r in candidates if r['Condition']=='Control' and
      r['ZT']==3 and r['DateCode'] in {'231002','231003'} and r['ProtocolID']=='10Hz_30s'])
write('sheet_inventory.csv',[{k:json.dumps(v) if isinstance(v,(list,dict)) else v for k,v in r.items()} for r in sheets])
(OUT/'workbook_structure.json').write_text(json.dumps(structure,indent=2,default=str)+'\n')
summary=dict(WorkbookCount=len(paths),AllOriginalChecksumsUnchanged=all(r['Unchanged'] for r in structure),
    Worksheets=len(sheets),HiddenSheets=[r for r in sheets if r['State']!='visible'],
    HiddenRowsOrColumns=[r for r in sheets if r['HiddenRows'] or r['HiddenColumns']],
    NonemptyCells=len(allcells),FormulaCells=len(formulas),IntegralCandidateRows=len(candidates),
    ExplicitSinglePSPSPRows=len(single),RepeatedIdentityGroups=len(comparison),
    ConflictingCandidateGroups=sum(r['NDistinctValues']>1 for r in comparison),
    RawRecordingsRead=0,WorkbookWrites=0,FormulaRecalculations=0,StatisticalTests=0,
    ScriptSHA256=digest(Path(__file__)),Inputs=[dict(Path=r['Workbook'],SHA256=r['SHA256']) for r in structure])
(OUT/'workbook_audit_manifest.json').write_text(json.dumps(summary,indent=2,default=str)+'\n')
print(json.dumps({k:v for k,v in summary.items() if k not in {'Inputs','HiddenRowsOrColumns'}},indent=2))
