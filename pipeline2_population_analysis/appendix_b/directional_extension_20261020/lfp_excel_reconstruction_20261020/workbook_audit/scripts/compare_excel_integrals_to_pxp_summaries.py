"""Compare recorded decimal values with existing PXP array sums; no fits/tests.

The tolerance is half the final decimal place written in the detailed Excel
cell, used solely as a recorded-rounding check, never instrument accuracy.
The 2.5-Hz labels remain explicitly disputed: Excel says 20, PXP says 40 s.
"""
import csv
from decimal import Decimal
import hashlib
import json
from pathlib import Path
import re

OUT=Path(__file__).resolve().parents[1]
PXP=OUT.parent/'pxp_audit/standard_integral_array_summaries.csv'
EXCEL=OUT/'lfp_integral_candidates.csv'
rows=list(csv.DictReader(EXCEL.open()))
rows=[r for r in rows if r['Workbook'].endswith('Pop_Spike Analysis 2.xlsx') and
      r['Sheet']=='Integral' and r['DateCode'] in {'231002','231003'} and r['NumericValue']!='']
summaries=list(csv.DictReader(PXP.open()))
pattern=re.compile(r'(?P<region>DH|VH)_(?P<protocol>10Hz10|10Hz30|5Hz20|2_5Hz40)_(?P<repeat>[12])_lfp(?P<kind>_PSP integral| integral)$')
results=[]
for x in rows:
    raw=x['ProtocolLabel'].replace(',','.').replace('s','')
    # This is an explicitly labelled candidate comparison, not a correction of
    # the historical Excel duration label or admission into current inference.
    expected={'10Hz10':'10Hz10','10Hz30':'10Hz30','5Hz20':'5Hz20','2.5Hz20':'2_5Hz40'}[raw]
    matches=[]
    for p in summaries:
        match=pattern.search(p['PXPWave'])
        if not match or p['AnimalID']!=x['AnimalID']:continue
        if match['region']==x['Region'] and match['protocol']==expected and match['repeat']==x['Repeat']:
            matches.append((p,match))
    if len(matches)!=2:
        raise ValueError(f'Expected one full and one PSP-only summary: {x}')
    recorded=Decimal(str(x['Value']).strip())
    quantum=Decimal(1).scaleb(recorded.as_tuple().exponent)
    tolerance=quantum/2
    for p,match in matches:
        exact=Decimal(p['SumFloat64']);delta=exact-recorded
        kind='PSP_ONLY_NEGATIVE_CONTROL' if match['kind'].startswith('_PSP') else 'FULL_COMBINED_INTEGRAL'
        results.append(dict(AnimalID=x['AnimalID'],Condition=x['Condition'],ZT=x['ZT'],DateCode=x['DateCode'],
            Region=x['Region'],ExcelProtocolLabel=x['ProtocolLabel'],Repeat=x['Repeat'],
            ProtocolLabelStatus='EXCEL_20S_VS_PXP_40S_LABEL_CONFLICT_NOT_SILENTLY_CORRECTED' if raw=='2.5Hz20' else 'EXACT_PROTOCOL_LABEL',
            Workbook=x['Workbook'],Sheet=x['Sheet'],DateCell=x['DateCell'],LabelCell=x['LabelCell'],ValueCell=x['ValueCell'],
            ExcelRecordedValueText=x['Value'],ExcelValueType='RECORDED_CELL_TEXT_NUMERIC_STRING',
            RecordedDecimalQuantum=str(quantum),HalfLastDecimalTolerance=str(tolerance),
            ToleranceMeaning='RECORDED_DECIMAL_ROUNDING_ONLY_NOT_INSTRUMENT_ACCURACY',
            PXPWave=p['PXPWave'],IntegralKind=kind,NIntegralEntries=p['N'],
            SumFloat64=p['SumFloat64'],PXPArraySHA256=p['ArraySHA256'],
            SignedDifference=str(delta),AbsoluteDifference=str(abs(delta)),
            RelativeDifference=str(delta/recorded) if recorded else '',
            MatchesRecordedRounding=abs(delta)<=tolerance,
            GainFitted=False,WaveformsProcessed=False,PhysicalUnitsEstablished=False,
            Admission='HISTORICAL_SUM_REPRODUCTION_ONLY_NOT_NEURONAL_COVARIATE_ADMISSION'))
with (OUT/'excel_pxp_integral_sum_comparison.csv').open('w',newline='') as handle:
    writer=csv.DictWriter(handle,fieldnames=list(results[0]));writer.writeheader();writer.writerows(results)
full=[r for r in results if r['IntegralKind']=='FULL_COMBINED_INTEGRAL']
psp=[r for r in results if r['IntegralKind']=='PSP_ONLY_NEGATIVE_CONTROL']
summary=dict(DetailedExcelTrials=len(rows),FullIntegralComparisons=len(full),PSPOnlyComparisons=len(psp),
    FullIntegralRoundingMatches=sum(r['MatchesRecordedRounding'] for r in full),
    PSPOnlyRoundingMatches=sum(r['MatchesRecordedRounding'] for r in psp),
    FullIntegralMismatches=[r for r in full if not r['MatchesRecordedRounding']],
    ExactProtocolLabelFullComparisons=sum(r['ProtocolLabelStatus']=='EXACT_PROTOCOL_LABEL' for r in full),
    Disputed2p5HzDurationComparisons=sum(r['ProtocolLabelStatus']!='EXACT_PROTOCOL_LABEL' for r in full),
    NoFittedScaleFactors=True,NoIntegrationWindowsEstimated=True,NoStatisticalInference=True,
    Inputs=[dict(Path=str(p),SHA256=hashlib.sha256(p.read_bytes()).hexdigest()) for p in [EXCEL,PXP]],
    ScriptSHA256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
(OUT/'excel_pxp_integral_sum_comparison.json').write_text(json.dumps(summary,indent=2)+'\n')
print(json.dumps(summary,indent=2))
