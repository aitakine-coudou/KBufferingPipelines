"""Independently compare existing per-pulse integrals with original typed cells.
Reads only small exported integral arrays and workbook XML extraction, no raw signals.
"""
from pathlib import Path
from decimal import Decimal
import csv,hashlib,json
import numpy as np
import pandas as pd
OUT=Path(__file__).resolve().parent;BASE=OUT.parent;PXP=BASE/'pxp_audit'
cells={(r['Part'],r['Cell']):r for r in csv.DictReader((OUT/'sample_workbook_cells.csv').open())}
# Independent explicit labels/coordinates, not parsed file-name or ordinal guessing.
targets=[('231002','DH',1,'B4'),('231002','VH',1,'E4'),('231002','DH',2,'B5'),('231002','VH',2,'E5'),('231003','VH',1,'B16'),('231003','DH',1,'E16'),('231003','VH',2,'B17'),('231003','DH',2,'E17')]
rows=[];summary=pd.read_csv(PXP/'standard_integral_array_summaries.csv',float_precision='round_trip')
for date,region,repeat,cell in targets:
 npz=PXP/f'{date}_small_original_waves.npz'
 with np.load(npz) as z:
  leaf=f'{region}_10Hz30_{repeat}_lfp integral'
  name=next(k for k in z.files if k.split(':')[-1]==leaf)
  a=z[name];psp=z[name.replace('_lfp integral','_lfp_PSP integral')]
  assert a.ndim==1 and len(a)==300 and np.isfinite(a).all()
  total=float(np.sum(a,dtype=np.float64));psptotal=float(np.sum(psp,dtype=np.float64))
  stat=summary[(summary.AnimalID=='Control_ZT3_'+date)&summary.PXPWave.eq(name)].iloc[0]
  assert total==stat.SumFloat64 and len(a)==stat.N
  arrsha=hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest();assert arrsha==stat.ArraySHA256
  c=cells['xl/worksheets/sheet1.xml',cell]
  text=c['CachedValueOrText'];reference=Decimal(text)
  # These particular eight cells have direct recorded short decimal values,
  # without long binary-serialization tails. This is export rounding, not QC.
  assert len(reference.as_tuple().digits)<=7
  quantum=Decimal(1).scaleb(reference.as_tuple().exponent)
  half=float(quantum/2)
  error=total-float(reference)
  rows.append(dict(DateCode=date,Region=region,Repeat=repeat,WorkbookSheet='Integral',WorkbookCell=cell,WorkbookRecordedValue=text,FullIntegralArray=name,NPulses=len(a),NativePerPulseIntegralSum=total,PSPOnlyIntegralSum=psptotal,AbsoluteDiscrepancy=abs(error),RecordedDecimalHalfStep=half,WithinRecordedRounding=abs(error)<=half,PSPOnlyWithinRecordedRounding=abs(psptotal-float(reference))<=half,TrapezoidOverPulseIndex=float(np.trapezoid(a.astype(float))),ScaleFactor=1.,UnitEvidence='SAME_NUMERICAL_HISTORICAL_SCALE;PHYSICAL_UNIT_NOT_ASSIGNED_FROM_NUMERICAL_MATCH',ArraySHA256=arrsha))
assert all(r['WithinRecordedRounding'] for r in rows)
assert not any(r['PSPOnlyWithinRecordedRounding'] for r in rows)
with (OUT/'independent_10Hz30_excel_sum_checks.csv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
report={'MatchedStandardTrials':len(rows),'FullIntegralSumsWithinRecordedRounding':sum(r['WithinRecordedRounding'] for r in rows),'PSPOnlySumsWithinRecordedRounding':sum(r['PSPOnlyWithinRecordedRounding'] for r in rows),'NoGainFit':True,'NoReintegration':True,'PhysicalUnitsCertifiedByThisCheck':False,'MaximumAbsoluteExcelDiscrepancy':max(r['AbsoluteDiscrepancy'] for r in rows),'AllArrayIdentitiesAndFloat64SumsMatchExport':True}
(OUT/'independent_10Hz30_excel_sum_checks.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
