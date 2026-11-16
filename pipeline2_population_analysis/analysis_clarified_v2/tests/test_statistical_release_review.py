"""Independent small analytical oracles; never read experimental recordings."""
from pathlib import Path
import importlib.util
from itertools import combinations,product
import math

import numpy as np
import pandas as pd
import pytest

SCRIPT=Path(__file__).resolve().parents[1]/'scripts/review_statistical_release.py'
SPEC=importlib.util.spec_from_file_location('review_statistical_release',SCRIPT)
release=importlib.util.module_from_spec(SPEC);SPEC.loader.exec_module(release)
from kbuffer_full.population_inference_r9 import (
    _adjust,_ci,_contrast,_repeat_anova,bootstrap_linear_cells,label_permutation,signflip)


def test_holm_bh_known_exact_adjustments_and_declared_missing_hypotheses():
    p=np.array([.01,.04,.03])
    np.testing.assert_allclose(_adjust(p,'HOLM'),[.03,.06,.06],atol=1e-15)
    np.testing.assert_allclose(_adjust(p,'BH_FDR'),[.03,.04,.04],atol=1e-15)
    np.testing.assert_allclose(release.adjusted_independent([.01,.04,np.nan],'HOLM'),[.03,.08,np.nan],equal_nan=True)
    np.testing.assert_allclose(release.adjusted_independent([.01,.04,np.nan],'BH_FDR'),[.03,.06,np.nan],equal_nan=True)


def test_independent_six_allocation_and_four_sign_nulls():
    a=np.array([0.,1.]);b=np.array([2.,3.])
    assert label_permutation(a,b)['PValue']==pytest.approx(1/3)
    assert label_permutation(a,b)['PermutationDraws']==6
    assert signflip([1.,3.])['PValue']==pytest.approx(.5)
    assert signflip([1.,3.])['PermutationDraws']==4


def test_permutation_exact_oracle_uses_direct_means_not_production_subset_sums():
    a=np.array([1.,4.,8.]);b=np.array([3.,9.])
    pooled=np.r_[a,b];obs=abs(a.mean()-b.mean());distribution=[]
    for group in combinations(range(5),3):
        complement=[i for i in range(5) if i not in group]
        distribution.append(abs(pooled[list(group)].mean()-pooled[complement].mean()))
    expected=sum(value>=obs-1e-12 for value in distribution)/10
    assert label_permutation(a,b)['PValue']==expected
    for scale in [2.**-50,1.,2.**30]:
        assert signflip(np.array([1.,-2.,5.])*scale)['PValue']==signflip([1.,-2.,5.])['PValue']


def test_bootstrap_explicit_draws_give_exact_percentile_interval():
    indices=np.array([[0,0],[0,1],[1,0],[1,1]])
    values=bootstrap_linear_cells([np.array([1.,3.])],[1.],draws=4,indices=indices)
    np.testing.assert_allclose(values,[1.,2.,2.,3.],atol=0)
    np.testing.assert_allclose(_ci(values),[1.075,2.925],atol=1e-14)


def test_two_cell_effect_standardization_and_cliff_have_independent_values():
    identity=dict(Domain='HistoricalAppliedK',ProtocolID='10Hz_30s',Metric='PeakAmplitude',Units='hKU')
    row=_contrast(identity,'CONDITION',[np.array([2.,4.,6.]),np.array([1.,2.,3.])],[1,-1],
        ['E','C'],[['e1','e2','e3'],['c1','c2','c3']],bootstrap=23,seed=17,permutations=10,exact_limit=100000)
    assert row['Estimate']==2.
    assert row['StandardizedEffect']==pytest.approx(.8*2/math.sqrt(2.5))
    assert row['CliffsDelta']==pytest.approx(2/3)


def test_geometric_effect_and_interval_are_transformed_once():
    identity=dict(Domain='HistoricalAppliedK',ProtocolID='10Hz_30s',Metric='EF_AccumulationOverClearance',Units='dimensionless')
    row=_contrast(identity,'CONDITION',[np.log([2.,8.]),np.log([1.,4.])],[1,-1],
        ['E','C'],[['e1','e2'],['c1','c2']],bootstrap=53,seed=17,permutations=10,exact_limit=100000)
    assert row['Estimate']==pytest.approx(math.log(2))
    assert row['Ratio']==pytest.approx(2.)
    assert row['RatioCI95Low']==pytest.approx(math.exp(row['CI95Low']))
    assert row['RatioCI95High']==pytest.approx(math.exp(row['CI95High']))


def test_balanced_icc_matches_manual_one_way_anova():
    # Three independent animals with repeats [1,2], [3,4], [5,6].
    within,between,n0,icc=_repeat_anova([2,2,2],[1.5,3.5,5.5],[.5,.5,.5])
    assert within==.5 and between==8. and n0==2.
    assert icc==pytest.approx(15/17)


def test_reference_low_refit_intervals_are_not_unconditionally_accepted():
    f=pd.DataFrame(dict(Difference=[.2,.3,np.nan,.1],CI95Low=[.1,np.nan,np.nan,-.1],
                       BootstrapValidDraws=[2460,0,0,19000],BootstrapRequestedDraws=[20000]*4,PValue=[np.nan]*4))
    out=release.reference_acceptance(f)
    assert out.AcceptanceClass.tolist()==['CONDITIONAL_INTERVAL_LOW_REFIT_FRACTION',
        'DESCRIPTIVE_POINT_ONLY_LOW_N','NON_ESTIMABLE','ACCEPTED_WITH_QUALIFICATIONS_CONDITIONAL_REFERENCE_INTERVAL']
    assert out.ValidRefitFraction.iloc[0]==pytest.approx(.123)


def test_stability_detects_effect_reversal_even_if_all_tests_nonsignificant():
    keys=dict(Domain='HistoricalAppliedK',ProtocolID='10Hz_30s',Metric='EF_AccumulationOverClearance',Units='dimensionless',
              ZT=3,ZT_A=np.nan,ZT_B=np.nan,Condition='Epileptic-Control',Region='VH',ContrastType='CONDITION',Contrast='test')
    main=pd.DataFrame([keys|dict(Estimate=.1,AdjustedP=1.)])
    sensitivity=pd.DataFrame([keys|dict(Estimate=-.2,AdjustedP=1.,Sensitivity='source')])
    loo=pd.DataFrame([keys|dict(FullEstimate=.1,OmissionEstimate=-.1,Change=-.2,OmittedAnimal='a')])
    raw,sens,influence=release.stability_tables(main,sensitivity,loo)
    assert bool(raw.SignReversal.iloc[0]) and sens.NSignReversals.iloc[0]==1
    assert sens.MaxAbsEffectChange.iloc[0]==pytest.approx(.3)
    assert influence.NDirectionReversals.iloc[0]==1
    assert influence.MaxAbsOmissionChange.iloc[0]==pytest.approx(.2)
