"""Read-only checks of recorded cursor extrema against original Excel PS/PSP cells."""
from pathlib import Path
from decimal import Decimal
import csv
import hashlib
import json
import re
import numpy as np
from openpyxl import load_workbook

HERE = Path(__file__).resolve().parent
RUN = HERE.parent
WORKSPACE = RUN.parents[2]
WORKBOOK = WORKSPACE/'Kabeer_data/Control Experiment/ZT3/231002/Pop_Spike Analysis 2.xlsx'
INVENTORY = WORKSPACE/'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_applied_calibration_r6_20261015T191034Z/01_inventory'
sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()

def write_rows(path, rows):
    with path.open('w',newline='') as f:
        writer = csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

def stats_events(path):
    lines = path.read_text(errors='replace').splitlines()
    result = []
    for i,line in enumerate(lines):
        if 'WaveStats/R=[pcsr(A),pcsr(B)] ' not in line:
            continue
        name = line.split('WaveStats/R=[pcsr(A),pcsr(B)] ',1)[1].strip()
        block = '\n'.join(lines[i+1:i+7])
        fields = dict(re.findall(r'\b(V_\w+)\s*=\s*([+-]?[\d.]+(?:[eE][+-]?\d+)?)',block))
        needed = {'V_min','V_max','V_startRow','V_endRow'}
        if needed <= fields.keys():
            result.append(dict(WaveName=name,HistoryLine=i+1,**fields))
    return result

def main():
    initial_hash = sha(WORKBOOK)
    workbook = load_workbook(WORKBOOK,data_only=True,read_only=True)
    candidates = list(csv.DictReader((RUN/'workbook_audit/single_ps_psp_candidates.csv').open()))
    rows = []
    all_events = []
    for date in ['231002','231003']:
        history = INVENTORY/f'Control_ZT3_{date}'/'history.txt'
        events = stats_events(history)
        npz_path = RUN/'pxp_audit'/f'{date}_small_original_waves.npz'
        arrays = np.load(npz_path)
        metadata = {r['PXPWave']:r for r in csv.DictReader((RUN/'pxp_audit'/f'{date}_wave_metadata.csv').open())}
        for region in ['DH','VH']:
            for phase in ['B4','AFT']:
                name = f'{region}_single_{phase}_100Hz'
                found = [e for e in events if e['WaveName'] == name]
                assert len(found) == 1,(date,name,found)
                event = found[0]
                key = 'root:LFP:'+name
                alias_evidence = 'EXACT_FINAL_WAVE_NAME'
                if key not in arrays.files:
                    assert (date,name)==('231002','VH_single_AFT_100Hz')
                    assert 'Rename VH_single_AFT_100Hz,VH_single;' in history.read_text(errors='replace')
                    key = 'root:LFP:VH_single'
                    alias_evidence = 'RECORDED_RENAME_AT_HISTORY_LINE_2043'
                a = arrays[key].astype(np.float64)
                start,end = int(event['V_startRow']),int(event['V_endRow'])
                assert 0 <= start <= end < len(a)
                section = a[start:end+1]
                assert len(section)==int(event['V_npnts'])
                meta = metadata[key]
                for metric,field,actual,index in [('PS','V_min',float(section.min()),start+int(section.argmin())),('PSP','V_max',float(section.max()),start+int(section.argmax()))]:
                    matched = [r for r in candidates if r['DateCode']==date and r['Region']==region and r['ProtocolID']==f'SINGLE_PULSE_{phase}_100HZ' and r['Measurement']==metric]
                    assert len(matched)==1,matched
                    record = matched[0]
                    cell = workbook[record['Sheet']][record['ValueCell']]
                    value = Decimal(str(cell.value).strip())
                    tolerance = Decimal(1).scaleb(value.as_tuple().exponent)/2
                    measured = Decimal(str(actual))
                    printed = Decimal(event[field])
                    assert abs(measured-value) <= tolerance,(date,name,metric,actual,value,tolerance)
                    assert printed == value,(date,name,metric,printed,value)
                    rows.append(dict(AnimalID=f'Control_ZT3_{date}',Region=region,Phase=f'SINGLE_PULSE_{phase}_100HZ',Measurement=metric,
                        Workbook=str(WORKBOOK.relative_to(WORKSPACE)),Sheet=record['Sheet'],Cell=record['ValueCell'],ExcelValue=str(value),
                        PXPWave=key,ArraySHA256=meta['ArraySHA256'],HistoryFile=str(history.relative_to(WORKSPACE)),HistoryLine=event['HistoryLine'],
                        CursorStartIndex=start,CursorEndIndexInclusive=end,CursorStart_s=float(meta['AxisStart'])+start*float(meta['AxisDelta']),
                        CursorEnd_s=float(meta['AxisStart'])+end*float(meta['AxisDelta']),ExtremumIndex=index,ValueFromStoredArray=actual,
                        NominalPXPUnit=meta['Units'],PrintedHistoryValue=str(printed),AbsoluteError=str(abs(measured-value)),
                        HalfLastRecordedDecimal=str(tolerance),MatchesRecordedPrecision=True,WaveIdentityEvidence=alias_evidence,
                        NoFittedGain=True,NoNewFilter=True,NoWindowEstimated=True,Use='HISTORICAL_CONDITIONING_AMPLITUDE_AUDIT_ONLY'))
        # Keep all later, differently sized recorded cursor ranges for the same measurements.
        for event in events:
            if 'single' not in event['WaveName'].lower():
                continue
            all_events.append(dict(AnimalID=f'Control_ZT3_{date}',**event))
    workbook.close()
    assert len(rows)==16
    assert sha(WORKBOOK)==initial_hash
    # The same extrema were explicitly obtained with different later cursor windows.
    ambiguous=[]
    for r in rows:
        field='V_min' if r['Measurement']=='PS' else 'V_max'
        def same_identity(e):
            name=e['WaveName'].lower()
            phase_ok=('b4' in name) if '_B4_' in r['Phase'] else ('aft' in name)
            return name.startswith(r['Region'].lower()+'_') and phase_ok
        alternatives=[e for e in all_events if e['AnimalID']==r['AnimalID'] and same_identity(e) and Decimal(e[field])==Decimal(r['ExcelValue'])
                      and (int(e['V_startRow']),int(e['V_endRow']))!=(r['CursorStartIndex'],r['CursorEndIndexInclusive'])]
        assert alternatives,(r['AnimalID'],r['PXPWave'],r['Measurement'])
        ambiguous.append(dict(AnimalID=r['AnimalID'],Measurement=r['Measurement'],ExcelCell=r['Cell'],ExcelValue=r['ExcelValue'],
            FirstCursorRange_JSON=json.dumps([r['CursorStartIndex'],r['CursorEndIndexInclusive']]),
            AlternativeRecordedEvents_JSON=json.dumps(alternatives),UniqueWindowIdentifiableFromAmplitude=False))
    write_rows(HERE/'single_ps_psp_reproduction.csv',rows)
    write_rows(HERE/'recorded_single_pulse_cursor_events.csv',all_events)
    write_rows(HERE/'same_amplitude_different_recorded_windows.csv',ambiguous)
    result=dict(OriginalWorkbookSHA256=initial_hash,OriginalWorkbookUnchanged=True,PSPSPMeasurementsChecked=16,
        MatchesOriginalExcelAndRecordedHistory=16,StoredArraysReproduceAllWithinRecordedDecimalPrecision=True,
        MeasurementsWithDifferentRecordedWindowsGivingSameExtremum=len(ambiguous),
        MaxAbsoluteError=max(float(r['AbsoluteError']) for r in rows),NewWindowOrGainFits=0,NewFilters=0,
        CurrentTrainIntegralAdmission=False,Scope='Two ControlZT3 dates; before/after100Hz single-pulse conditioning amplitudes, not train integrals',
        ScriptSHA256=sha(__file__))
    (HERE/'single_pulse_validation.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))

if __name__=='__main__':
    main()
