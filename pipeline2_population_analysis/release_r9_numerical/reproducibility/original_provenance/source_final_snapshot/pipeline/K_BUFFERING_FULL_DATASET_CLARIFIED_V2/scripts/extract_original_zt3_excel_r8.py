"""Read-only original workbook extraction; no recalculation or workbook writes."""
from pathlib import Path
import json,csv,hashlib,argparse
from openpyxl import load_workbook

ROOT=Path(__file__).resolve().parents[3]
ap=argparse.ArgumentParser();ap.add_argument('--output',type=Path,required=True)
OUT=ap.parse_args().output
OUT.mkdir(exist_ok=False)
COHORT={'Control':['230925','230926','231002','231003','231010','240430','240502'],
        'Epileptic':['240319','240321','240403','240418','240516','250127']}
PATHS={'Control':ROOT/'Kabeer_data/Control Experiment/ZT3/ZT3_Experiment.xlsx',
       'Epileptic':ROOT/'Kabeer_data/Epileptic Experiment/ZT3/Pilocarpine_ZT3.xlsx'}
PROTOS={'10Hz10s':'10Hz_10s','10Hz30s':'10Hz_30s','5Hz20s':'5Hz_20s','2,5Hz40s':'2.5Hz_40s','2.5Hz40s':'2.5Hz_40s','100Hz1s':'100Hz_1s'}
SUMMARY={'10Hz_10s':(2,3),'10Hz_30s':(4,5),'5Hz_20s':(6,7),'2.5Hz_40s':(8,9),'100Hz_1s':(10,11)}
METRICS={'TotalPeak':('H','J','historical nominal mM'), 'DeltaPeakFixed3p5':('I','K','historical nominal mM'), 'TimeToPeak':('F','G','s'), 'TauDecay':('L','M','s')}
records=[];identities=[];uncertain=[];allcells=[];notes=[]

def datestr(v):
    return str(v).replace("'",'').strip() if v is not None else ''

def cellrecord(w,s,c,cond,date,reg,proto,rep,metric,role,unit,status='MATCHED_DATE_AND_PAIRED_ROW_ORDINAL'):
    a=w[s][c];b=cached[s][c]
    return {'Condition':cond,'ZT':3,'DateCode':date,'AnimalID':f'{cond}_ZT3_{date}', 'Region':reg,'ProtocolID':proto,'Repeat':rep,'Metric':metric,'Representation':role,'Workbook':str(PATHS[cond]),'WorkbookSHA256':hashlib.sha256(PATHS[cond].read_bytes()).hexdigest(),'Sheet':s,'Cell':c,'SourceValue':a.value,'CachedValue':b.value,'Formula':a.value if a.data_type=='f' else None,'ValueType':a.data_type,'ExcelNumberFormat':a.number_format,'Units':unit,'Missing':a.value is None,'TrialMatchingStatus':status,'PreBaScope':'preBa_only' if date in {'240430','240502'} else 'standard', 'PhysicalCalibrationValidated':False}

for cond,path in PATHS.items():
    w=load_workbook(path,data_only=False,read_only=False)
    cached=load_workbook(path,data_only=True,read_only=False)
    for s in w:
        for row in s:
            for c in row:
                if c.value is not None:
                    allcells.append({'Workbook':str(path),'Sheet':s.title,'Cell':c.coordinate,'Value':c.value,'CachedValue':cached[s.title][c.coordinate].value,'Formula':c.value if c.data_type=='f' else None})
    for sn,proto in PROTOS.items():
        if sn not in w:continue
        counts={}
        for r in range(4,w[sn].max_row+1):
            date=datestr(w[sn].cell(r,1).value)
            if date not in COHORT[cond]:continue
            counts[date]=counts.get(date,0)+1;rep=counts[date]
            for reg,ix in [('DH',0),('VH',1)]:
                if date=='240516' and reg=='DH':continue
                key={'Condition':cond,'ZT':3,'DateCode':date,'AnimalID':f'{cond}_ZT3_{date}','Region':reg,'ProtocolID':proto,'Repeat':rep,'Workbook':str(path),'ProtocolSheet':sn,'DateCell':f'A{r}','OriginalDateLabel':w[sn].cell(r,1).value,'MatchingEvidence':'Explicit date; two sequential rows per date; wave repeat correspondence requires source-history verification'}
                identities.append(key)
                for metric,cols in METRICS.items():
                    records.append(cellrecord(w,sn,f'{cols[ix]}{r}',cond,date,reg,proto,rep,metric,'protocol_sheet',cols[2]))
                # Protocol sheet lacks an independent measured baseline; the delta formula subtracts 3.5.
                records.append(cellrecord(w,sn,f'{"I" if reg=="DH" else "K"}{r}',cond,date,reg,proto,rep,'BaselineFixed3p5Definition','formula_precedent','historical nominal mM'))
                summaries=[('Peak Amp. K+' if cond=='Control' else 'Peak Amp K+','DeltaPeakFixed3p5'),('Time to Peak' if cond=='Control' else 'Peak Time','TimeToPeak'),('TAU Decay','TauDecay')]
                summaryrow=5+COHORT[cond].index(date)*2+(rep-1)
                col=SUMMARY[proto][ix]
                for ss,metric in summaries:
                    assert datestr(w[ss].cell(summaryrow,1).value)==date,(ss,summaryrow,date)
                    c=w[ss].cell(summaryrow,col)
                    records.append(cellrecord(w,ss,c.coordinate,cond,date,reg,proto,rep,metric,'metric_summary_sheet','historical nominal mM' if metric=='DeltaPeakFixed3p5' else 's'))
    # Undershoot rows have no explicit dates: never silently map Control M1–M8 to7animals.
    sn='Undershoot Analysis';start,end=(6,22) if cond=='Control' else (8,20)
    for r in range(start,end):
        label=w[sn].cell(r,5).value
        if label is None:continue
        for reg,timecol,relcol,ampcol in [('DH','F','G','J'),('VH','H','I','K')]:
            for metric,col,unit in [('UndershootTimeCoordinate',timecol,'s'),('UndershootTimeMinus60',relcol,'s'),('UndershootSignedDelta',ampcol,'historical nominal mM')]:
                uncertain.append({'Condition':cond,'Workbook':str(path),'Sheet':sn,'Cell':f'{col}{r}','OpaqueMouseRepeatLabel':label,'Region':reg,'Metric':metric,'Value':w[sn][f'{col}{r}'].value,'CachedValue':cached[sn][f'{col}{r}'].value,'Formula':w[sn][f'{col}{r}'].value if w[sn][f'{col}{r}'].data_type=='f' else None,'Units':unit,'TrialMatchingStatus':'UNRESOLVED_CONTROL_8_MOUSE_IDS_VS_7_INCLUDED' if cond=='Control' else 'ORDINAL_CANDIDATE_REQUIRES_HISTORY_CONFIRMATION'})

for name,data in [('all_workbook_cells',allcells),('trial_identifiers',identities),('trial_measurement_representations',records),('undershoot_opaque_labels',uncertain)]:
    (OUT/(name+'.json')).write_text(json.dumps(data,indent=2,default=str))
    if data:
        with (OUT/(name+'.csv')).open('w',newline='') as f:
            ww=csv.DictWriter(f,fieldnames=list(data[0]));ww.writeheader();ww.writerows(data)
primary=[r for r in identities if r['ProtocolID']!='100Hz_1s']
assert len(primary)==200 and len({(r['AnimalID'],r['Region'],r['ProtocolID'],r['Repeat']) for r in primary})==200
print(json.dumps({'all_cells':len(allcells),'trial_identities_primary':len(primary),'ancillary_100Hz':len(identities)-len(primary),'measurement_representations':len(records),'undershoot_opaque_records':len(uncertain),'output':str(OUT)},indent=2))
