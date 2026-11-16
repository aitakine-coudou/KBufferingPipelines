from pathlib import Path
p=Path('pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_population_extraction_r9.py')
p.write_text('''"""Synthetic population-extraction contracts; no recording reads."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import pytest
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src'))
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from test_zt3_metric_eligibility import fixture
from kbuffer_full.metric_eligibility import metric_eligibility
from kbuffer_full.historical_zt3 import historical_metric_eligibility

def test_explicit_other_zt_scope_uses_same_rules():
    a=metric_eligibility(fixture())
    for zt in (8,15):
        b=metric_eligibility(fixture(ZT=zt),allowed_zts=(3,8,15))
        pd.testing.assert_frame_equal(a.drop(columns='ZT'),b.drop(columns='ZT'))

def test_default_scope_and_unknown_zt_stay_rejected():
    with pytest.raises(ValueError,match='ZT3'):metric_eligibility(fixture(ZT=8))
    with pytest.raises(ValueError):metric_eligibility(fixture(ZT=7),allowed_zts=(3,8,15))

def test_historical_explicit_scope_does_not_certify_physical():
    d=fixture(ZT=15,Domain='HistoricalAppliedK',Units='hKU',HistoricalTransformationReproduced=True,
        DerivedTransformationVerified=False,SourceIdentityVerified=True,PhysicalCalibrationValidated=False,
        CalibrationValid=False,SourceDecision='REPRODUCED_RECORDED_PROCESSING')
    e=historical_metric_eligibility(d,allowed_zts=(3,8,15))
    assert e.Eligible.all() and not e.PhysicalAdmission.any()
    d['PhysicalCalibrationValidated']=True
    with pytest.raises(ValueError):historical_metric_eligibility(d,allowed_zts=(3,8,15))

def test_population_source_contracts():
    from extract_population_r9 import select_candidates, source_identity, duplicate_identity_blocks
    class K:
        domain='ExactHistoricalK';region='DH';protocol_id='10Hz_10s';repeat=1
    key=K()
    a=np.arange(10.)
    chosen,why=select_candidates(['root:K_DH_10Hz10_1','root:OLD:K_DH_10Hz10_1'],key)
    assert chosen=='root:K_DH_10Hz10_1' and why=='UNIQUE_ROOT_OUTPUT'
    assert select_candidates(['root:A:K_DH_10Hz10_1','root:B:K_DH_10Hz10_1'],key)[0] is None
    assert source_identity(['DH_10Hz10_1_K'],'DH','10Hz_10s',1)
    assert not source_identity(['DH_10Hz10_2_K'],'DH','10Hz_10s',1)
    assert not source_identity(['DH_10Hz10_1_K','DH_10Hz10_2_K'],'DH','10Hz_10s',1)
    assert duplicate_identity_blocks([('A','DH','10Hz_10s',1,a),('A','DH','10Hz_10s',2,a)])=={('A','DH','10Hz_10s',2)}

def test_not_reproduced_is_not_historical_eligibility():
    d=fixture(ZT=8,Domain='HistoricalAppliedK',Units='hKU',HistoricalTransformationReproduced=False,
       DerivedTransformationVerified=False,SourceIdentityVerified=True,PhysicalCalibrationValidated=False,
       CalibrationValid=False,SourceDecision='UNRESOLVED')
    e=historical_metric_eligibility(d,allowed_zts=(3,8,15))
    assert not e.Eligible.any() and e.Value.notna().any()
''')
