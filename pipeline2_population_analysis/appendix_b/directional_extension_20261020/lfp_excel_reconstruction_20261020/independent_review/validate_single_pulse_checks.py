"""Independent16-cell amplitude/recorded-window check on exported small arrays."""
from pathlib import Path
from decimal import Decimal
import csv,json,hashlib
import numpy as np
OUT=Path(__file__).resolve().parent;BASE=OUT.parent
records=list(csv.DictReader((BASE/'single_pulse_audit/single_ps_psp_reproduction.csv').open()))
alts=list(csv.DictReader((BASE/'single_pulse_audit/same_amplitude_different_recorded_windows.csv').open()))
cells={(r['Part'],r['Cell']):r for r in csv.DictReader((OUT/'sample_workbook_cells.csv').open())}
rows=[]
for r in records:
 date=r['AnimalID'].rsplit('_',1)[-1]
 with np.load(BASE/'pxp_audit'/f'{date}_small_original_waves.npz') as z:a=z[r['PXPWave']].astype(float)
 lo,hi=int(r['CursorStartIndex']),int(r['CursorEndIndexInclusive'])
 m=float(a[lo:hi+1].min() if r['Measurement']=='PS' else a[lo:hi+1].max())
 cell=cells['xl/worksheets/sheet4.xml',r['Cell']];v=Decimal(cell['CachedValueOrText'].strip())
 tol=Decimal(1).scaleb(v.as_tuple().exponent)/2
 assert abs(Decimal(str(m))-v)<=tol and m==float(r['ValueFromStoredArray'])
 assert Decimal(r['PrintedHistoryValue'])==v
 alt=next(x for x in alts if x['AnimalID']==r['AnimalID'] and x['ExcelCell']==r['Cell'])
 viable=[]
 for event in json.loads(alt['AlternativeRecordedEvents_JSON']):
  start,end=int(event['V_startRow']),int(event['V_endRow'])
  if 0<=start<=end<len(a):
   val=float(a[start:end+1].min() if r['Measurement']=='PS' else a[start:end+1].max())
   if val==m:viable.append(dict(AlternativeName=event['WaveName'],Start=start,End=end,ArrayExtremum=val))
 assert viable,(r['AnimalID'],r['Cell'])
 rows.append(dict(AnimalID=r['AnimalID'],Cell=r['Cell'],Measurement=r['Measurement'],PrimaryWave=r['PXPWave'],ExcelValue=str(v),MeasuredValue=m,OriginalRecordedRange=[lo,hi],DifferentRecordedBoundsAppliedToSameStoredArray=viable,MatchesExcelRecordedPrecision=True,MultipleWindowsSameArraySameExtremum=True))
assert len(rows)==16
(OUT/'independent_single_pulse_checks.json').write_text(json.dumps({'Measurements':16,'MatchesWithinRecordedPrecision':16,'MatchesPrintedHistory':16,'SameStoredArrayAdmitsMultipleRecordedBoundChoicesWithIdenticalExtremum':16,'Rows':rows,'Passed':True},indent=2)+'\n')
print('PASS:16 originalExcel extrema;16 printedhistory values;16 same-array alternatewindow equivalences.')
