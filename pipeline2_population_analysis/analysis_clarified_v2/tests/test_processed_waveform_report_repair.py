"""Synthetic contracts for the bounded processed-waveform report repair."""
from pathlib import Path
import sys
import numpy as np
import pytest
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src'))
from kbuffer_full import pipeline as p
from kbuffer_full.processed_waveform_report_repair import process_frozen_trial,array_sha,public_name,compare_features


def fixture(tmp_path,domain='VoltagePXP'):
 t=np.arange(20000)/100.;a=np.clip((t-30)/30,0,1)*np.exp(-np.maximum(t-60,0)/17)
 y=.2+.0015*t+.12*a+.0001*np.sin(2*np.pi*11*t);y[1200]+=.25
 cfg=p.make_config(tmp_path,tmp_path,30,'10Hz_30s');feat=p.feature_row(t,y,cfg)
 row={public_name(k,domain):v for k,v in feat.items()}
 row.update(Domain=domain,PXPFile=str(tmp_path/'x/y/z/test.pxp'),ProtocolID='10Hz_30s',SourceWaveSHA256=array_sha(y))
 return t,y,row,cfg


def test_capture_is_actual_unchanged_producer_state(tmp_path):
 t,y,row,cfg=fixture(tmp_path);original=p.analyze_k_trace
 arrays,features,regression,config=process_frozen_trial(t,y,row,tmp_path)
 _,direct=original(t,y,cfg,cutoff_hz=cfg.butter_lowpass_hz)
 np.testing.assert_array_equal(arrays['processed_response'],direct['analysis_trace'])
 np.testing.assert_array_equal(arrays['baseline_relative_before_analysis_filter'],direct['raw_baseline_corrected'])
 np.testing.assert_allclose(arrays['deglitched_input_signal']-arrays['baseline_drift_estimate'],direct['raw_baseline_corrected'],rtol=0,atol=1e-15)
 assert regression.StrictAgreement.all() and config['HistoricalSmoothingReapplications']==0
 assert p.analyze_k_trace is original and features['BaselineDriftCorrected']


def test_display_only_median_is_not_the_feature_processing_state(tmp_path):
 t,y,row,cfg=fixture(tmp_path);a,_,_,_=process_frozen_trial(t,y,row,tmp_path)
 mask=(t>=cfg.baseline_start_s)&(t<=cfg.baseline_end_s)
 old_display=y-np.median(y[mask])
 assert np.max(np.abs(old_display-a['processed_response']))>.1
 assert not np.allclose(old_display,a['processed_response'],rtol=1e-10,atol=1e-12)


def test_exact_hash_and_feature_mismatch_rejected_without_changing_recipe(tmp_path):
 t,y,row,cfg=fixture(tmp_path);original=p.analyze_k_trace
 with pytest.raises(ValueError,match='SourceWaveSHA256'):process_frozen_trial(t,y+.01,row,tmp_path)
 row['PeakAmplitude']*=1.001
 with pytest.raises(AssertionError,match='PeakAmplitude'):process_frozen_trial(t,y,row,tmp_path)
 assert p.analyze_k_trace is original


def test_all_historical_features_keep_public_units_and_exact_flags(tmp_path):
 t,y,row,cfg=fixture(tmp_path,'HistoricalAppliedK');a,f,r,c=process_frozen_trial(t,y,row,tmp_path)
 assert 'BaselineValue_hKU' in f and 'BaselineValue_sensorV' not in f
 assert r.StrictAgreement.all() and set(r.ComparisonType)>={'NUMERICAL','EXACT_BOOLEAN','EXACT_MISSINGNESS'}
 assert np.array_equal(a['accepted_input_signal'],y)


def test_exact_missingness_and_boolean_not_relaxed(tmp_path):
 t,y,row,cfg=fixture(tmp_path);row['BaselineDriftCorrected']=False
 with pytest.raises(AssertionError,match='BaselineDriftCorrected'):process_frozen_trial(t,y,row,tmp_path)
 t,y,row,cfg=fixture(tmp_path);name=next(k for k,v in row.items() if v is None);row[name]=0
 with pytest.raises(AssertionError,match=name):process_frozen_trial(t,y,row,tmp_path)


def test_optional_qc_text_csv_roundtrip_only_not_required_flags():
 q=compare_features({'AutomatedQCFlags':''},{'AutomatedQCFlags':np.nan},'VoltagePXP')
 assert q.StrictAgreement.all() and q.ComparisonType.eq('CSV_EMPTY_OPTIONAL_QC_TEXT').all()
 q=compare_features({'PrimaryUsableAutomated':True},{'PrimaryUsableAutomated':np.nan},'VoltagePXP')
 assert not q.StrictAgreement.any()
 q=compare_features({'TauDecay_s':None},{'TauDecay_s':0},'VoltagePXP')
 assert not q.StrictAgreement.any()


def test_reuse_captured_state_matches_actual_producer_without_filter_rerun(tmp_path,monkeypatch):
 t,y,row,cfg=fixture(tmp_path);a,f,r,c=process_frozen_trial(t,y,row,tmp_path)
 def forbidden(*args,**kwargs):raise AssertionError('Must not rerun completed expensive preprocessing')
 monkeypatch.setattr(p.analyze_k_trace.__globals__['ndimage'],'median_filter',forbidden)
 b,ff,rr,cc=process_frozen_trial(t,y,row,tmp_path,captured_arrays=a)
 assert rr.StrictAgreement.all() and cc['IntermediateStateReuse']
 for name in a:np.testing.assert_array_equal(a[name],b[name])


def test_reuse_requires_exact_intermediate_inputs(tmp_path):
 t,y,row,cfg=fixture(tmp_path);a,_,_,_=process_frozen_trial(t,y,row,tmp_path)
 a['baseline_relative_before_analysis_filter']=a['baseline_relative_before_analysis_filter']+.001
 with pytest.raises(ValueError,match='filter input'):process_frozen_trial(t,y,row,tmp_path,captured_arrays=a)
