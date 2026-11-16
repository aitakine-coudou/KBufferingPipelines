from pathlib import Path
import sys
import numpy as np,pandas as pd,pytest
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src'))
from kbuffer_full.population_analysis_r9 import expected_protocols,aggregate_population,joint_model_protocols,challenge_fits,validate_population_eligibility

def fixture(metric='PeakAmplitude',value=2.,rep=1,eligible=True,proto='10Hz_30s',**kw):
    r=dict(Condition='Control',ZT=3,DateCode='230926',AnimalID='Control_ZT3_230926',Region='DH',ProtocolID=proto,Repeat=rep,Domain='VoltagePXP',Metric=metric,Value=value,Eligible=eligible,Units='dimensionless' if metric=='EF_AccumulationOverClearance' else 's' if metric.endswith('_s') else 'V',EligibilityStatus='ESTIMATED' if eligible else 'INELIGIBLE',Reason='TEST_VALID' if eligible else 'TEST_FAILED',SourceType='PXP_RAW_FALLBACK',SourceScaleID='PXP:230926:DH:V',PhysicalCalibrationValidated=False,CalibrationValid=False,SourceIdentityVerified=True,CommonVoltageCoordinateVerified=True,SourceChannelValidated=True)
    r.update(kw);return r

def test_expected_slots_exact45_with_date_alias_and_single_regions():
    x=expected_protocols();assert len(x)==704 and x.AnimalID.nunique()==45
    assert not x.AnimalID.isin(['Control_ZT3_250401','Epileptic_ZT8_240515']).any()
    assert x.AnimalID.eq('Epileptic_ZT15_250402').any()
    assert not ((x.AnimalID=='Epileptic_ZT3_240516')&(x.Region=='DH')).any()
    assert not ((x.AnimalID=='Epileptic_ZT8_250128')&(x.Region=='VH')).any()

def test_one_valid_trial_and_explicit_missing_slots():
    e=pd.DataFrame([fixture(value=2),fixture(value=100,rep=2,eligible=False)])
    a=aggregate_population(e,e);q=a[a.AnimalID.eq('Control_ZT3_230926')&a.Region.eq('DH')&a.ProtocolID.eq('10Hz_30s')].iloc[0]
    assert q.Value==2 and q.NTrials==1 and q.RepeatIDsUsed=='1'
    assert len(a)==352 and a.AnimalID.nunique()==45 and a.Eligible.sum()==1
    assert a.loc[~a.Eligible,'Value'].isna().all() and a.loc[~a.Eligible,'MissingReason'].str.len().gt(0).all()

def test_ef_uses_geometric_not_arithmetic_technical_mean():
    e=pd.DataFrame([fixture('EF_AccumulationOverClearance',1),fixture('EF_AccumulationOverClearance',9,rep=2)])
    a=aggregate_population(e,e);assert a[a.Eligible].Value.iloc[0]==pytest.approx(3.)

def test_model_variables_cannot_come_from_disjoint_technical_trials():
    e=pd.DataFrame([fixture(),fixture('T1e_Direct_s',5,eligible=False),fixture(value=3,rep=2,eligible=False),fixture('T1e_Direct_s',8,rep=2)])
    p=joint_model_protocols(e,e.drop_duplicates(['AnimalID','Region','ProtocolID','Repeat']),('PeakAmplitude','T1e_Direct_s'),'HealthyRecoveryReference')
    assert not p.ExtensionUsable.any() and p.NEligibleTrials.eq(0).all()

@pytest.mark.parametrize('changes',[{'AnimalID':'Control_ZT3_250401','DateCode':'250401'},{'ProtocolID':'100Hz_1s'},{'Repeat':1.5},{'Domain':'HistoricalAppliedK','Units':'mM'},{'Eligible':'unknown'}])
def test_contamination_rejected_before_aggregation(changes):
    with pytest.raises(ValueError):validate_population_eligibility(pd.DataFrame([fixture(**changes)]))

def test_model_known_log_law_and_three_distinct_protocol_rule():
    es=[];tr=[]
    for p,x in zip(['2.5Hz_40s','5Hz_20s','10Hz_10s'],[1.,2.,4.]):
        tr.append(fixture(proto=p))
        for metric,v in [('PeakAmplitude',x),('EF_AccumulationOverClearance',3*x*x),('ClearanceRate_75_25',2*x**.5),('AccumulationRate_25_75',x),('T1e_Direct_s',4*x),('BuskilaClearanceRate_90_10',x),('BuskilaAccumulationRate_10_90',x)]:
            es.append(fixture(metric,v,proto=p,Units='s' if metric.endswith('_s') else 'dimensionless' if metric=='EF_AccumulationOverClearance' else 'V'))
    _,fits=challenge_fits(pd.DataFrame(es),pd.DataFrame(tr));q=fits[(fits.Model=='Robustness')&(fits.AnimalID=='Control_ZT3_230926')&(fits.Region=='DH')]
    assert q.SignedSlope.iloc[0]==pytest.approx(2.) and q.RobustnessAbsSlope.iloc[0]==pytest.approx(2.)
    assert q.NProtocolPoints.iloc[0]==3

def test_joint_repeat_bootstrap_preserves_exact_paired_power_law():
    from kbuffer_full.population_analysis_r9 import technical_challenge_uncertainty
    es=[];tr=[]
    # Both responses are perfectly proportional to their same-trial predictor.
    # Independent predictor/response resampling would spuriously vary slopes.
    for p,x in zip(['2.5Hz_40s','5Hz_20s','10Hz_10s'],[1.,3.,9.]):
        for rep,mult in [(1,1.),(2,1.2)]:
            tr.append(fixture(proto=p,rep=rep))
            for metric,value in [('PeakAmplitude',x*mult),('ClearanceRate_75_25',2*x*mult)]:
                es.append(fixture(metric,value,proto=p,rep=rep))
    e=pd.DataFrame(es)
    f=pd.DataFrame([dict(Domain='VoltagePXP',Condition='Control',ZT=3,DateCode='230926',AnimalID='Control_ZT3_230926',Region='DH',Model='ClearanceAmplitude',FitStatus='ESTIMATED',ProtocolsUsed='2.5Hz_40s;5Hz_20s;10Hz_10s',SignedSlope=1.)])
    u=technical_challenge_uncertainty(e,f).iloc[0]
    assert u.NExactBootstrapStates==27 and u.NRepeatInformativeProtocols==3
    assert u.TechnicalSlopeQ025==pytest.approx(1.) and u.TechnicalSlopeQ975==pytest.approx(1.)
    assert u.TechnicalSignChangeProbability==0 and not u.BiologicalCI

def test_metric_lineage_uses_trace_metadata_not_empty_optional_eligibility_column():
    import importlib.util,json
    path=Path(__file__).resolve().parents[1]/'scripts/analyze_population_r9.py'
    spec=importlib.util.spec_from_file_location('population_driver_r9',path);driver=importlib.util.module_from_spec(spec);spec.loader.exec_module(driver)
    e=pd.DataFrame([fixture(SourceDecision=np.nan)])
    t=e.drop(columns=['Metric','Value','Eligible','EligibilityStatus','Reason']).copy()
    t['SourceDecision']='AUTHORIZED_ACQUISITION_RECOVERY';t['SourceFile']='synthetic_acquisition.dat';t['SourceSHA256']='a'*64
    t['CalibrationExpression']='RECORDED_EXPRESSION'
    a=driver.selected_provenance(aggregate_population(e,t),e,t)
    lineage=json.loads(a.loc[a.Eligible,'SelectedTrialProvenance_JSON'].iloc[0])[0]
    assert lineage['SourceDecision']=='AUTHORIZED_ACQUISITION_RECOVERY'
    assert lineage['SourceFile']=='synthetic_acquisition.dat' and lineage['CalibrationExpression']=='RECORDED_EXPRESSION'
