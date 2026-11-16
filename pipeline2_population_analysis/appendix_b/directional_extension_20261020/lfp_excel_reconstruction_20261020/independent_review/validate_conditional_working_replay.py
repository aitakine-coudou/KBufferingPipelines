"""Independent checks of two preserved450-point working states, not PS detection."""
from pathlib import Path
import csv,json
import numpy as np
OUT=Path(__file__).resolve().parent;P=OUT.parent/'pxp_audit'
bounds=list(csv.DictReader((P/'preserved_working_state_active_bounds.csv').open()))
reports=list(csv.DictReader((P/'preserved_working_state_replay_checks.csv').open()))
rows=[]
for date in ['231002','231003']:
 with np.load(P/f'{date}_small_original_waves.npz') as z:
  copy=z['root:LFP:copy'].astype(float);stored=z['root:LFP:intermidiate'].astype(float);psp=z['root:LFP:PSPwave'].astype(float)
  # Independentfilterform:tenpassesofthree-pointbinomialinsteadofdirect21tapconvolution.
  smooth=copy.copy()
  for _ in range(10):
   x=np.pad(smooth,(1,1),mode='reflect');smooth=(x[:-2]+2*x[1:-1]+x[2:])/4
  full=smooth.copy();bridge=smooth.copy()
  active=[r for r in bounds if str(r['DateCode'])==date]
  for r in active:
   a,b=float(r['StartIndex']),float(r['EndIndex']);points=np.arange(int(np.ceil(a)),int(b)+1)
   line=np.interp(points,[a,b],[smooth[int(a)],smooth[int(b)]])
   full[points]=2*line-smooth[points];bridge[points]=line
  sign=np.sign(full);sign[sign==0]=1
  full=full*sign;bridge=bridge*sign
  exported=np.genfromtxt(P/f'{date}_450point_replay.csv',delimiter=',',names=True)
  np.testing.assert_allclose(smooth,exported['Binomial10Candidate_V'],rtol=0,atol=2e-18)
  np.testing.assert_allclose(full,exported['ConditionalFullReplay_V'],rtol=0,atol=2e-18)
  np.testing.assert_allclose(bridge,exported['ConditionalPSPReplay_V'],rtol=0,atol=2e-18)
  # Stricttoleranceisretained;bothhistoricalworkingreplaysremainfailed.
  strict=bool(np.all(np.isclose(full,stored,rtol=1e-10,atol=1e-12)))
  assert not strict
  r=next(q for q in reports if q['DateCode']==date)
  assert r['StrictNumericalFullPass']=='False' and r['StandardBiologicalTrial']=='False' and r['GeneralPSDetectorRecovered']=='False'
  target=r['FinalWorkingCall']
  name=next(n for n in z.files if n.endswith(target+' integral'))
  pspname=next(n for n in z.files if n.endswith(target+'_PSP integral'))
  np.testing.assert_array_equal(z['root:LFP:integral wave'],z[name])
  meta={q['PXPWave']:q for q in csv.DictReader((P/f'{date}_wave_metadata.csv').open())}
  for name0 in ['copy','intermidiate','PSPwave']:
   q=meta['root:LFP:'+name0];assert q['Units']=='V' and q['AxisUnits']=='s' and float(q['AxisDelta'])==.0001
  dt=.0001
  area=lambda x:float((x[0]/2+x[1:-1].sum()+x[-1]/2)*dt)
  af,ap=area(stored),area(psp)
  assert abs(af-float(r['StoredFullArea_Vs']))<1e-20 and abs(ap-float(r['StoredPSPArea_Vs']))<1e-20
  ef,ep=af-float(z[name][-1]),ap-float(z[pspname][-1])
  assert abs(ef-float(r['StoredFullAreaError_Vs']))<1e-20 and abs(ep-float(r['StoredPSPAreaError_Vs']))<1e-20
  rows.append(dict(DateCode=date,FinalDoseCall=target,ActiveBounds=len(active),SampleN=len(copy),IndependentEquivalentFilterAndBridgeReplayAgreesWithExport=True,StrictFullReplayPassed=strict,MaxFullError_V=float(np.max(np.abs(full-stored))),MaxPSPError_V=float(np.max(np.abs(bridge-psp))),StoredFullAreaMinusLastIntegral_Vs=ef,StoredPSPAreaMinusLastIntegral_Vs=ep,GenericIntegralWaveExactlyMatchesDoseArray=True,WorkingWaveRecordedUnits='V;timeaxis_s;dt0.0001',IdentifiedGeneralPSDetector=False,StandardTrialAdmission=False))
(OUT/'independent_conditional_working_replay_checks.json').write_text(json.dumps({'TwoFinalDoseStatesChecked':2,'NoRawSignalsRead':True,'NoNewBoundsOrGainFitted':True,'StrictFailuresPreserved':2,'Rows':rows,'NumericalValidationPassed':True},indent=2)+'\n')
print(json.dumps(rows,indent=2))
