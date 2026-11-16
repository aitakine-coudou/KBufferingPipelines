"""Deterministic protocol-family addendum fixtures; no raw I/O or inference."""
from pathlib import Path
import sys
import numpy as np,pandas as pd
import pytest
ROOT=Path(__file__).resolve().parents[3];sys.path.insert(0,str(ROOT/'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src'))
from kbuffer_full.population_analysis_r9 import MODEL_SPECS
from kbuffer_full.challenge_slopes import _fit
try:
 from kbuffer_full.equal_pulse_r9a import calculate_equal100
except ImportError:
 calculate_equal100=None

EQUAL=('2.5Hz_40s','5Hz_20s','10Hz_10s')

def fixture(missing=None):
 ident=dict(Domain='VoltagePXP',Condition='Control',ZT=3,DateCode='230925',AnimalID='Control_ZT3_230925',Region='DH')
 variables=list(dict.fromkeys(v for pair in MODEL_SPECS.values() for v in pair));protocols=[];e=[];fits=[]
 for i,pid in enumerate(EQUAL+('10Hz_30s',)):
  x=2.**i;values=dict(PeakAmplitude=x,EF_AccumulationOverClearance=x**-1 if i<3 else 4.,AccumulationRate_25_75=x,ClearanceRate_75_25=x*x,T1e_Direct_s=x*x,BuskilaAccumulationRate_10_90=x,BuskilaClearanceRate_90_10=x*x)
  for metric in variables:
   unit='s' if metric=='T1e_Direct_s' else 'dimensionless' if metric=='EF_AccumulationOverClearance' else 'V' if metric=='PeakAmplitude' else 'V/s'
   e.append(ident|dict(ProtocolID=pid,Repeat=1,Metric=metric,Value=values[metric],Eligible=pid!=missing,Units=unit,Reason='SYNTHETIC_PASS' if pid!=missing else 'SYNTHETIC_MISSING',PhysicalAdmission=False))
  for model,(xx,yy) in MODEL_SPECS.items():
   valid=pid!=missing
   protocols.append(ident|dict(ProtocolID=pid,Model=model,Units='V',NEligibleTrials=int(valid),RepeatIDsUsed='1' if valid else '',ExtensionUsable=valid,StrictEvokedSelected=valid,SelectedSourceTypes='PXP_RAW_FALLBACK',SourceScaleID='SYNTHETIC_COMMON_V',SourceIdentityVerified=valid,HistoricalTransformationSupported=False,PhysicalCalibrationValidated=False,CalibrationValid=False,SourceChannelValidated=True,CommonVoltageCoordinateVerified=True,**{xx:values[xx] if valid else np.nan,yy:values[yy] if valid else np.nan}))
 p=pd.DataFrame(protocols)
 for model,(x,y) in MODEL_SPECS.items():
  q=p[p.Model.eq(model)&p.ExtensionUsable].copy();fits.append(ident|_fit(q,model,x,y))
 return p,pd.DataFrame(e),pd.DataFrame(fits)


def run(*args,**kw):
 assert calculate_equal100 is not None,'equal-pulse module required'
 return calculate_equal100(*args,**kw)


def test_exact_positive_negative_slopes_and_intercept():
 p,e,m=fixture();out=run(p,e,m);f=out['animal_equal100_challenge_fits'].set_index('Model')
 assert len(f)==6 and f.FitStatus.eq('ESTIMATED').all() and f.NProtocolPoints.eq(3).all()
 assert f.loc['Robustness','SignedSlope']==pytest.approx(-1.)
 assert f.loc['Robustness','RobustnessAbsSlope']==pytest.approx(1.)
 assert f.loc['ClearanceAmplitude','SignedSlope']==pytest.approx(2.)
 assert f.loc['ClearanceAmplitude','CenteredIntercept']==pytest.approx(2*np.log(2.))
 assert f.loc['ClearanceAmplitude','InterceptAtReference']==pytest.approx(0.)
 assert f.ResidualDF.eq(1).all()


def test_missing_equal_protocol_cannot_be_replaced_by_30s():
 p,e,m=fixture(missing='5Hz_20s');f=run(p,e,m)['animal_equal100_challenge_fits']
 assert len(f)==6 and not f.FitStatus.eq('ESTIMATED').any()
 assert f.NProtocolPoints.eq(2).all() and f.MissingEqual100Protocols.str.contains('5Hz_20s').all()
 assert f.SignedSlope.isna().all()


def test_duplicate_protocol_does_not_count_as_third_point():
 p,e,m=fixture(missing='5Hz_20s')
 with pytest.raises(ValueError,match='Duplicate'):run(pd.concat([p,p.iloc[[0]]]),e,m)


def test_source_helper_true_cannot_substitute_for_actual_trial_evidence():
 p,e,m=fixture();e.loc[e.ProtocolID.eq('5Hz_20s')&e.Metric.eq('PeakAmplitude'),'Eligible']=False
 with pytest.raises(ValueError,match='trial'):run(p,e,m)


def test_model_common_trial_ids_and_aggregates_must_match_frozen_evidence():
 p,e,m=fixture();p.loc[(p.Model=='Robustness')&(p.ProtocolID=='5Hz_20s'),'RepeatIDsUsed']='1;2'
 with pytest.raises(ValueError,match='trial'):run(p,e,m)
 p,e,m=fixture();p.loc[(p.Model=='Robustness')&(p.ProtocolID=='5Hz_20s'),'PeakAmplitude']=3.
 with pytest.raises(ValueError,match='aggregate'):run(p,e,m)


def test_leave30out_equivalence_and_same_technical_selection():
 p,e,m=fixture();o=run(p,e,m);q=o['leave30out_equivalence']
 assert len(q)==6 and q.All4MixedFit.eq(True).all() and q.EquivalentWithinTolerance.eq(True).all()
 c=o['mixed_vs_equal100'];assert c.SameEqual100TechnicalIDs.eq(True).all();r=c[c.Model=='Robustness'].iloc[0]
 assert r.MixedMinusEqualSignedSlope==pytest.approx(r.MixedSignedSlope-r.Equal100SignedSlope)


def test_two_point_deletions_are_only_diagnostics():
 p,e,m=fixture();d=run(p,e,m)['two_point_deletion_diagnostics']
 assert len(d)==18 and not d.SupportedFit.any() and d.DiagnosticOnly.all()
 assert d.NProtocolPoints.eq(2).all() and d.ResidualDF.eq(0).all()
 assert d.SlopeCI95Low.isna().all()


def test_one_trial_technical_uncertainty_not_fabricated_or_tuple_failure():
 p,e,m=fixture();d=run(p,e,m)['technical_sensitivity']
 assert len(d)==6 and d.Status.eq('NO_REPEAT_BASED_UNCERTAINTY_IDENTIFIABLE').all()
 assert d.TechnicalSlopeQ025.isna().all()
 p,e,m=fixture(missing='5Hz_20s');d=run(p,e,m)['technical_sensitivity']
 assert d.Status.eq('POINT_FIT_NOT_ESTIMABLE').all()


def test_100hz_or_unknown_domain_and_physical_claim_never_enter():
 p,e,m=fixture();bad=p.iloc[[0]].copy();bad['ProtocolID']='100Hz_1s'
 with pytest.raises(ValueError,match='protocol'):run(pd.concat([p,bad]),e,m)
 p,e,m=fixture();p['PhysicalCalibrationValidated']=True
 with pytest.raises(ValueError,match='physical'):run(p,e,m)


def test_input_tables_unchanged_and_eight_trait_names_unchanged():
 p,e,m=fixture();before=[x.copy(deep=True) for x in [p,e,m]];o=run(p,e,m)
 for a,b in zip([p,e,m],before):pd.testing.assert_frame_equal(a,b)
 t=o['challenge_metric_long'];assert len(t)==8 and t.Units.eq('dimensionless').all()
 assert 'Robustness_RobustnessAbsSlope' in set(t.Metric)
 assert t.ProtocolID.eq('MULTI_PROTOCOL').all()


def test_exact_two_repeat_bootstrap_and_common_geometric_ef():
 p,e,m=fixture();e2=e.copy();e2['Repeat']=2;e2['Value']*=1.2;e=pd.concat([e,e2],ignore_index=True)
 p['NEligibleTrials']=2;p['RepeatIDsUsed']='1;2'
 for model,(x,y) in MODEL_SPECS.items():
  for metric in dict.fromkeys([x,y]):
   p.loc[p.Model.eq(model),metric]*=np.sqrt(1.2) if metric=='EF_AccumulationOverClearance' else 1.1
 m=pd.DataFrame([{k:g.iloc[0][k] for k in ['Domain','Condition','ZT','DateCode','AnimalID','Region']}|_fit(g,model,*MODEL_SPECS[model]) for model,g in p.groupby('Model')])
 o=run(p,e,m);d=o['technical_sensitivity']
 assert d.Status.eq('ESTIMATED_CONDITIONAL_TECHNICAL_SENSITIVITY').all()
 assert d.NRepeatInformativeProtocols.eq(3).all() and d.NExactBootstrapStates.eq(27).all()
 assert not d.BiologicalCI.any() and (d.TechnicalSlopeQ975>=d.TechnicalSlopeQ025).all()


def test_required_boolean_unknown_is_rejected_and_missing_row_is_explicit():
 p,e,m=fixture();p['ExtensionUsable']=p.ExtensionUsable.astype(object);p.loc[0,'ExtensionUsable']=None
 with pytest.raises(ValueError,match='ExtensionUsable'):run(p,e,m)
 p,e,m=fixture(missing='5Hz_20s');p=p[~p.ProtocolID.eq('5Hz_20s')]
 f=run(p,e,m)['animal_equal100_challenge_fits']
 assert f.MissingEqual100Protocols.eq('5Hz_20s').all() and f.NProtocolPoints.eq(2).all()


def test_only_300_pulse_rows_cannot_supply_any_equal100_point():
 p,e,m=fixture();p=p[p.ProtocolID.eq('10Hz_30s')];e.loc[e.ProtocolID.isin(EQUAL),'Eligible']=False
 m=pd.DataFrame([{k:g.iloc[0][k] for k in ['Domain','Condition','ZT','DateCode','AnimalID','Region']}|_fit(g,model,*MODEL_SPECS[model]) for model,g in p.groupby('Model')])
 f=run(p,e,m)['animal_equal100_challenge_fits']
 assert f.NProtocolPoints.eq(0).all() and f.ProtocolsUsed.eq('').all() and f.SignedSlope.isna().all()
