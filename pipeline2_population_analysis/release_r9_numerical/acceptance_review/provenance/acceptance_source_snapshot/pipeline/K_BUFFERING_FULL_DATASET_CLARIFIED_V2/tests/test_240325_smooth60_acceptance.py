"""Data-independent documented-branch and unchanged-assertion contracts."""
from pathlib import Path
import sys
import numpy as np
import pytest
ROOT=Path(__file__).resolve().parents[3]
sys.path[:0]=[str(ROOT/'pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts'),str(ROOT/'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src')]
from audit_240325_smooth60_acceptance import documented_original_binomial,comparison

def test_original_binomial_one_pass_has_documented_three_point_kernel():
 a=np.zeros(17);a[8]=1.;b=documented_original_binomial(a,1)
 np.testing.assert_allclose(b[7:10],[.25,.5,.25],atol=1e-15);assert abs(b.sum()-1)<1e-15

def test_repeated_documented_original_branch_is_not_box_parameter_fitting():
 a=np.zeros(401);a[200]=1.;b=documented_original_binomial(a,60)
 assert abs(b.sum()-1)<1e-14
 assert abs(np.dot((np.arange(401)-200.)**2,b)-30.)<1e-12

def test_unchanged_replay_assertion_rejects_visible_discrepancy():
 assert comparison(np.ones(10),np.ones(10))['StrictPassed']
 assert not comparison(np.ones(10)+1e-4,np.ones(10))['StrictPassed']
 assert comparison(None,np.ones(10))['StrictPassed'] is False
 assert comparison(np.ones(10),np.ones(10))['ToleranceRtol']==3e-6
 assert comparison(np.ones(10),np.ones(10))['ToleranceAtol']==3e-6

def test_no_missing_or_arbitrary_pass_setting():
 with pytest.raises(ValueError):documented_original_binomial([1.,2.,3.],0)
