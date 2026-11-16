import pandas as pd
import pytest
from stage339.engine import replay_acceptance_stability


def rows(peak_shift=0.0, strict=True, predictive=True):
    return pd.DataFrame([{
        "operator_id":"O1","sid":"S1","current":50,
        "simulation_ok":True,"physical":True,
        "expected_strict":strict,"expected_predictive":predictive,
        "expected_nfeatures":7,
        "peak_depolarization_mV":1.0+peak_shift,
    }])


def test_numeric_feature_drift_does_not_change_first_layer_decision():
    old=rows(0.0); fresh=rows(0.25)
    a=replay_acceptance_stability(fresh,old)
    assert a.stable_first_layer.all()


def test_acceptance_boundary_crossing_is_not_stable():
    old=rows(0.0,strict=True,predictive=True)
    fresh=rows(0.0,strict=False,predictive=True)
    a=replay_acceptance_stability(fresh,old)
    assert not a.stable_first_layer.all()


def test_missing_seven_feature_scope_is_not_stable():
    old=rows();fresh=rows();fresh["expected_nfeatures"]=6
    a=replay_acceptance_stability(fresh,old)
    assert not a.stable_first_layer.all()
