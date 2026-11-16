"""Independent direct-array validation of24exact-label and8qualified comparisons."""
from pathlib import Path
from decimal import Decimal
import csv,json,hashlib
import numpy as np
OUT=Path(__file__).resolve().parent;BASE=OUT.parent
cells={(r['Part'],r['Cell']):r for r in csv.DictReader((OUT/'sample_workbook_cells.csv').open())}
other=list(csv.DictReader((BASE/'workbook_audit/excel_pxp_integral_sum_comparison.csv').open()))
protocols=[('10Hz10',2,14,100,False),('10Hz30',4,16,300,False),('5Hz20',6,18,100,False),('2_5Hz40',8,20,100,True)]
rows=[]
for date in ['231002','231003']:
 with np.load(BASE/'pxp_audit'/f'{date}_small_original_waves.npz') as waves:
  for protocol,row2,row3,pulses,conflict in protocols:
   start=row2 if date=='231002' else row3
   for repeat in [1,2]:
    row=start+repeat-1
    for region in ['DH','VH']:
     col='B' if (date=='231002' and region=='DH') or (date=='231003' and region=='VH') else 'E'
     labelcol='A' if col=='B' else 'D';cell=f'{col}{row}'
     label=cells['xl/worksheets/sheet1.xml',f'{labelcol}{row}']['CachedValueOrText']
     expectedlabel=f'{region}_{protocol if not conflict else "2,5Hz20"}_{repeat}'
     assert label==expectedlabel,(label,expectedlabel)
     text=cells['xl/worksheets/sheet1.xml',cell]['CachedValueOrText'];ref=Decimal(text)
     quantum=Decimal(1).scaleb(ref.as_tuple().exponent);half=quantum/2
     for kind,suffix in [('FULL_COMBINED_INTEGRAL',' integral'),('PSP_ONLY_NEGATIVE_CONTROL','_PSP integral')]:
      leaf=f'{region}_{protocol}_{repeat}_lfp{suffix}'
      name=next(k for k in waves.files if k.split(':')[-1]==leaf);a=waves[name]
      assert a.shape==(pulses,) and np.isfinite(a).all()
      total=float(np.sum(a,dtype=np.float64));delta=Decimal(str(total))-ref;match=abs(delta)<=half
      q=next(r for r in other if r['AnimalID']=='Control_ZT3_'+date and r['PXPWave']==name and r['ValueCell']==cell)
      assert q['IntegralKind']==kind and float(q['SumFloat64'])==total
      assert Decimal(q['HalfLastDecimalTolerance'])==half
      assert (q['MatchesRecordedRounding']=='True')==match
      assert (q['ProtocolLabelStatus']!='EXACT_PROTOCOL_LABEL')==conflict
      assert hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()==q['PXPArraySHA256']
      rows.append(dict(DateCode=date,Region=region,Protocol=protocol,Repeat=repeat,ExcelCell=cell,ExcelLabel=label,ExcelRecordedValue=text,FullOrPSP=kind,PerPulseN=pulses,DirectFloat64Sum=total,HalfWrittenDecimalStep=str(half),WithinWrittenRounding=match,ProtocolDurationConflict=conflict,IdentityScope='QUALIFIED_LABEL_CONFLICT_ONLY' if conflict else 'EXPLICIT_PROTOCOL_LABEL_NUMERICAL_MATCH'))
full=[r for r in rows if r['FullOrPSP']=='FULL_COMBINED_INTEGRAL'];psp=[r for r in rows if r['FullOrPSP']=='PSP_ONLY_NEGATIVE_CONTROL']
assert len(full)==len(psp)==32
assert sum(r['WithinWrittenRounding'] for r in full)==32
assert sum(r['WithinWrittenRounding'] for r in psp)==0
assert sum(not r['ProtocolDurationConflict'] for r in full)==24
assert sum(r['ProtocolDurationConflict'] for r in full)==8
with (OUT/'independent_32_integral_checks.csv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
report={'FullNumericalRoundingMatches':32,'ExactProtocolLabelSubset':24,'Qualified20vs40SecondLabelConflictSubset':8,'PSPOnlyNumericalRoundingMatches':0,'TotalArrayComparisons':64,'DirectArraySumsAndArrayIdentitiesAgreeWithOtherAgent':True,'NoFittedGains':True,'NoPhysicalUnitsOrCovariateAdmissionClaim':True,'Passed':True}
(OUT/'independent_32_integral_checks.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
