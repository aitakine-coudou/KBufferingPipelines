"""Synthetic population-extraction contracts; no recording reads."""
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


def test_unique_history_output_folder_relocation():
    from extract_population_r9 import resolve_history_output
    from kbuffer_full.applied_calibration import Journal
    j=Journal("Duplicate/O DH_10Hz10_1_K,K_DH_10Hz10_1\nK_DH_10Hz10_1=3.5+DH_10Hz10_1_K")
    assert resolve_history_output('root:RawData:K_DH_10Hz10_1',j)==('K_DH_10Hz10_1','UNIQUE_LEAF_HISTORY_FOLDER_RELOCATION')
    assert resolve_history_output('root:missing',j)==(None,'NO_UNIQUE_HISTORY_OUTPUT')

def test_recursive_quoted_rename_channel_identity():
    from extract_population_r9 import rename_imports
    h="Rename DH_2_5Hz40s_1_1_18_1_2,'DH_2.5Hz40s_1_K';\nRename 'DH_2.5Hz40s_1_K',DH_2_5Hz40s_1_K"
    assert 'DH_2_5Hz40s_1_1_18_1_2' in rename_imports('DH_2_5Hz40s_1_K',h)


def test_final_voltage_lineage_cannot_use_original_rename_after_overwrite():
    from extract_population_r9 import voltage_source_evidence
    from kbuffer_full.applied_calibration import Journal
    from kbuffer_full.protocols import WaveKey
    h="waves: VH_10Hz10s_1_1_6_1_2\nRename VH_10Hz10s_1_1_6_1_2,VH_10Hz10s_1_K\nwaves: VH_10Hz10s_2_1_12_1_2\nRename VH_10Hz10s_2_1_12_1_2,VH_10Hz10s_2_K\nVH_10Hz10s_1_K=VH_10Hz10s_2_K/10"
    j=Journal(h)
    key=WaveKey('VoltagePXP','VH','10Hz_10s',1)
    md={'root:VH_10Hz10s_1_K':dict(Units='V',AxisUnits='s',SamplingHz=100)}
    assert not voltage_source_evidence('root:VH_10Hz10s_1_K',key,md,h,j)['SourceVerified']


def test_explicit_protocol_and_repeat_crosswalk_requires_acquisition_header():
    from build_population_source_extensions_r9 import crosswalk_identity
    row=dict(DateCode='240312',Region='DH',ProtocolID='5Hz_20s',Repeat=1)
    hd=pd.DataFrame([dict(Animal='240312',SeriesCount=16,SeriesLabel='5Hz20sec',Group=1,Sweep=1,TraceOrdinal=2,ADC=3,Units='V',Path='synthetic.dat')])
    assert crosswalk_identity(row,hd)['AcquisitionSeriesCount']==16
    hd['SeriesLabel']='5Hz40sec'
    assert crosswalk_identity(row,hd) is None


def test_shape_invariance_requires_actual_finite_endpoint_agreement():
    from build_population_source_extensions_r9 import shape_invariance
    a=dict(EF_AccumulationOverClearance=2.,TauDecay_s=10.)
    b=dict(EF_AccumulationOverClearance=2.,TauDecay_s=10.01)
    e=pd.DataFrame(shape_invariance(a,b)).set_index('Metric')
    assert e.loc['EF_AccumulationOverClearance','InvariantWithinR7Tolerance']
    assert not e.loc['TauDecay_s','InvariantWithinR7Tolerance']
    assert not e.loc['T1e_Direct_s','InvariantWithinR7Tolerance']


def test_qualified_shape_candidate_never_enters_primary_ingress():
    from kbuffer_full.ingress import admit_rows
    d=fixture(Domain='QualifiedHistoricalCandidate',Units='hKU',StrictEvokedSelected=True,ExtensionUsable=True,
        HistoricalTransformationReproduced=False,DerivedTransformationVerified=True,SourceIdentityVerified=True,
        SourceVerified=False,HistoricalTransformationSupported=False,PhysicalCalibrationValidated=False,CalibrationValid=False)
    with pytest.raises(ValueError,match='domain'):admit_rows(d)
    with pytest.raises(ValueError,match='Domain'):metric_eligibility(d,analysis_domain='HistoricalAppliedK',allowed_zts=(3,8,15))
