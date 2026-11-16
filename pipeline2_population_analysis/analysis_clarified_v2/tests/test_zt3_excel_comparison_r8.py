"""Deterministic definition contracts, independent of recordings or Excel targets."""
from pathlib import Path
import sys
import numpy as np
import pytest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from audit_zt3_excel_comparison_r8 import history_measurements,fit_decay,identity,safe_relative

def test_history_peak_and_tau_are_separate_measurements():
    history=('\ufffdWaveStats/R=[pcsr(A),pcsr(B)] K_DH_10Hz30_2\n'
             '  V_maxloc=40.48; V_min=3.53965; V_max=4.87198;\n'
             '  V_startRow=2570; V_endRow=9722;\n'
             '\ufffdCurveFit/M=2/W=0 exp_XOffset, K_DH_10Hz30_2[6054,9722]/D\n'
             '  W_coef={3.5453,0.88046,8.0858}\n  tau =8.0858\n')
    events=history_measurements(history)
    assert len(events)==2
    assert events[0]['V_max']==4.87198
    assert events[1]['RecordedTau']==8.0858
    assert events[1]['Start']==6054 and events[1]['End']==9722
    assert all(e['ProtocolID']=='10Hz_30s' and e['Repeat']==2 for e in events)

def test_negative_original_tau_is_preserved_not_made_positive():
    e=history_measurements('\ufffdCurveFit/M=2/W=0 exp_XOffset, K_VH_2_5Hz40_2[7000,8000]/D\n tau=-23070\n')[0]
    assert e['RecordedTau']==-23070

def test_preserved_smoothing_copy_is_same_identity():
    k=identity('root:K_VH_10Hz10_2_smth')
    assert (k.region,k.protocol_id,k.repeat)==('VH','10Hz_10s',2)
    assert identity('fit_K_VH_10Hz10_2') is None

@pytest.mark.parametrize('baseline,amplitude,tau',[(3.56,1.4,6.2),(7.1,.05,12.4),(-.3,2.,2.5)])
def test_decay_feature_recovers_offset_model_on_fixed_synthetic_window(baseline,amplitude,tau):
    t=np.arange(12000)/100
    y=baseline+amplitude*np.exp(-t/tau)
    actual,sse,status=fit_decay(y,100,9000)
    assert status=='NUMERICAL_FIT'
    assert actual==pytest.approx(tau,rel=1e-6)
    assert sse<1e-12

def test_absent_window_and_zero_reference_remain_unavailable():
    tau,sse,status=fit_decay(np.arange(10.),2,50)
    assert np.isnan(tau) and np.isnan(sse) and status=='WINDOW_UNAVAILABLE'
    assert np.isnan(safe_relative(1.,0.))
    assert safe_relative(4.,2.)==1.
