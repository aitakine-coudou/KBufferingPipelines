"""Animal hierarchy and finite-sample contracts for the R9 inference layer."""
from itertools import combinations, product

import numpy as np
import pandas as pd
import pytest

from kbuffer_full.population_inference_r9 import (
    analyze_population, bootstrap_linear_cells, challenge_to_long,
    cross_zt_model_sensitivity, label_permutation, signflip,
    technical_repeatability, validate_animal_metrics,
)


def fixture(metric='PeakAmplitude'):
    rows = []
    for zt in (3, 8, 15):
        for condition, disease in [('Control', 0.), ('Epileptic', 4.)]:
            for animal in range(3):
                for region, regional in [('DH', 0.), ('VH', 2.)]:
                    value = animal + disease + regional + zt / 10
                    rows.append(dict(Domain='HistoricalAppliedK', Condition=condition,
                                     ZT=zt, AnimalID=f'{condition}_{zt}_{animal}',
                                     Region=region, ProtocolID='10Hz_30s', Metric=metric,
                                     Value=np.exp(value/10) if metric.startswith('EF_') else value,
                                     Units='dimensionless' if metric.startswith('EF_') else 'hKU',
                                     Eligible=True, NTrials=2, RepeatIDsUsed='1;2',
                                     MissingReason=''))
    return pd.DataFrame(rows)


def test_duplicate_animal_metric_rejected_without_averaging():
    q = fixture()
    with pytest.raises(ValueError, match='Duplicate animal'):
        validate_animal_metrics(pd.concat([q, q.iloc[:1]]))


def test_required_eligibility_is_strict():
    for invalid in [None, 'maybe']:
        q = fixture(); q['Eligible'] = q.Eligible.astype(object); q.loc[0, 'Eligible'] = invalid
        with pytest.raises(ValueError, match='Eligible'):
            validate_animal_metrics(q)


def test_same_animal_across_zt_is_not_assumed_independent():
    q = fixture(); q.loc[q.ZT.eq(8), 'AnimalID'] = q.loc[q.ZT.eq(8), 'AnimalID'].str.replace('_8_', '_3_')
    with pytest.raises(ValueError, match='Condition/ZT'):
        validate_animal_metrics(q)


def test_eligible_nonfinite_and_nonpositive_ef_are_rejected():
    q = fixture(); q.loc[0, 'Value'] = np.nan
    with pytest.raises(ValueError, match='finite'):
        validate_animal_metrics(q)
    q = fixture('EF_AccumulationOverClearance'); q.loc[0, 'Value'] = 0
    with pytest.raises(ValueError, match='positive EF'):
        validate_animal_metrics(q)


def test_vectorized_bootstrap_is_the_same_estimator_for_explicit_draws():
    cells = [np.array([1., 4., 8.]), np.array([10., 13.])]
    indices = np.array([[0, 1, 2, 0, 1], [2, 2, 1, 1, 1], [0, 0, 0, 1, 0]])
    actual = bootstrap_linear_cells(cells, [1., -1.], draws=3, seed=1, indices=indices)
    expected = [cells[0][i[:3]].mean()-cells[1][i[3:]].mean() for i in indices]
    np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-15)


def test_exact_labels_match_manual_enumeration_and_seed_is_deterministic():
    a, b = np.array([1., 3., 7.]), np.array([8., 10.])
    pooled = np.r_[a, b]; obs = abs(a.mean()-b.mean()); values = []
    for idx in combinations(range(5), 3):
        mask = np.zeros(5, dtype=bool); mask[list(idx)] = True
        values.append(abs(pooled[mask].mean()-pooled[~mask].mean()))
    result = label_permutation(a, b, seed=7)
    assert result['PValue'] == np.mean(np.array(values) >= obs-1e-15)
    assert result['PermutationMode'] == 'EXACT_ALL_LABEL_ALLOCATIONS'
    assert result['PermutationDraws'] == 10
    r1 = label_permutation(a, b, exact_limit=1, permutations=137, seed=87)
    r2 = label_permutation(a, b, exact_limit=1, permutations=137, seed=87)
    assert r1 == r2
    assert r1['PermutationMode'] == 'MONTE_CARLO_PLUS_ONE'


def test_exact_paired_signflips_match_manual_enumeration():
    d = np.array([1., -2., 4.])
    expected = np.mean([abs(np.mean(d*np.array(s))) >= abs(d.mean())-1e-15
                        for s in product((-1., 1.), repeat=3)])
    result = signflip(d, seed=3)
    assert result['PValue'] == expected
    assert result['PermutationDraws'] == 8


def test_paired_regions_use_only_complete_animals_and_keep_marginal_single_region():
    q = fixture(); mask = q.ZT.eq(3) & q.Condition.eq('Control') & q.Region.eq('VH')
    idx = q[mask].index[0]; q.loc[idx, ['Value', 'Eligible', 'NTrials', 'MissingReason']] = [np.nan, False, 0, 'REGION_UNMEASURED']
    out = analyze_population(q, bootstrap=137, seed=11, permutations=137, bayes_draws=0)
    c = out['contrasts']; p = c[c.ContrastType.eq('PAIRED_REGION') & c.ZT.eq(3) & c.Condition.eq('Control')].iloc[0]
    assert p.N_A == 2 and p.N_B == 0
    assert p.Estimate == pytest.approx(2.)
    assert p.PermutationDraws == 4
    groups = out['group_summaries']; dh = groups[groups.ZT.eq(3) & groups.Condition.eq('Control') & groups.Region.eq('DH')].iloc[0]
    assert dh.NAnimals == 3
    assert len(out['animal_metrics']) == len(q)
    missing = out['missingness']; assert missing.NMissing.sum() == 1


def test_technical_repeats_cannot_inflate_biological_n_or_cross_strata():
    q = fixture('EF_AccumulationOverClearance')
    trials = pd.concat([q.assign(Repeat=1), q.assign(Repeat=2, Value=q.Value*2)], ignore_index=True)
    out = analyze_population(q, trial_metrics=trials, bootstrap=137, seed=11, bayes_draws=0)
    assert out['group_summaries'].NAnimals.eq(3).all()
    assert len(out['technical_repeatability']) == 12
    tech = out['technical_repeatability']; assert tech.NRepeatAnimals.eq(3).all()
    np.testing.assert_allclose(tech.WithinUnitSD, np.log(2)/np.sqrt(2), rtol=2e-15, atol=0)
    assert tech.TechnicalScale.eq('LOG_EF').all()
    with pytest.raises(ValueError, match='Duplicate technical'):
        technical_repeatability(pd.concat([trials, trials.iloc[:1]]), bootstrap=10)


def test_zero_eligible_group_is_explicit_not_dropped():
    q = fixture(); mask = q.ZT.eq(8) & q.Condition.eq('Epileptic') & q.Region.eq('DH')
    q.loc[mask, ['Value', 'Eligible', 'NTrials', 'MissingReason']] = [np.nan, False, 0, 'KINETIC_QC_FAIL']
    out = analyze_population(q, bootstrap=57, bayes_draws=0)
    row = out['group_summaries']
    row = row[row.ZT.eq(8) & row.Condition.eq('Epileptic') & row.Region.eq('DH')].iloc[0]
    assert row.NAnimals == 0 and row.NExpectedAnimalRows == 3
    assert np.isnan(row.Mean) and row.Status == 'NOT_ESTIMABLE_NO_VALID_ANIMALS'
    c = out['contrasts']; r = c[c.ZT.eq(8) & c.Region.eq('DH') & c.ContrastType.eq('CONDITION')].iloc[0]
    assert r.Status == 'NOT_ESTIMABLE_EMPTY_CELL'


def test_interaction_signs_and_cross_zt_independence_are_correct():
    q = fixture()
    affected = q.Condition.eq('Epileptic') & q.ZT.eq(15) & q.Region.eq('VH')
    q.loc[affected, 'Value'] += 5
    out = analyze_population(q, bootstrap=137, seed=3, bayes_draws=0)
    c = out['contrasts']; t = c[c.ContrastType.eq('CONDITION_REGION_ZT') & c.ZT_A.eq(3) & c.ZT_B.eq(15)].iloc[0]
    assert t.Estimate == pytest.approx(5.)
    assert t.NAnimalsContributing == 12
    assert t.PMethod == 'CENTERED_STRATIFIED_ANIMAL_BOOTSTRAP_INTERACTION_APPROXIMATE'
    assert t.PermutationMode == 'NOT_APPLICABLE_INTERACTION_NULL_IS_NOT_RAW_LABEL_EXCHANGEABILITY'
    assert 'paired' in t.AnalysisUnit.lower()
    assert t.BootstrapStrata == 'Control@ZT3;Epileptic@ZT3;Control@ZT15;Epileptic@ZT15'


def test_primary_holm_family_has_15_tests_and_secondary_is_separate():
    q = pd.concat([fixture('EF_AccumulationOverClearance'), fixture()], ignore_index=True)
    out = analyze_population(q, bootstrap=137, seed=3, bayes_draws=0)
    c = out['contrasts']; primary = c[c.MultiplicityFamily.eq('PRIMARY_10HZ30_EF_15_WITHIN_ZT_CONTRASTS')]
    assert len(primary) == 15 and primary.FamilySizeDeclared.eq(15).all()
    assert primary.AdjustmentMethod.eq('HOLM').all()
    assert (primary.AdjustedP >= primary.PValue-1e-15).all()
    secondary = c[~c.index.isin(primary.index)]
    assert secondary.AdjustmentMethod.eq('BH_FDR').all()
    assert not secondary.MultiplicityFamily.eq(primary.MultiplicityFamily.iloc[0]).any()
    assert out['multiplicity_families'].NDeclaredTests.sum() == len(c)


def test_model_mean_ci_and_biological_prediction_interval_are_distinct():
    out = analyze_population(fixture('EF_AccumulationOverClearance'), bootstrap=137, bayes_draws=0)
    s = out['group_summaries'].iloc[0]
    assert s.InferenceScale == 'LOG_EF'
    q = fixture('EF_AccumulationOverClearance')
    values = q[q.ZT.eq(s.ZT) & q.Condition.eq(s.Condition) & q.Region.eq(s.Region)].Value
    assert s.GeometricMean == pytest.approx(np.exp(np.log(values).mean()))
    assert s.PI95Low < s.MeanCI95Low < s.MeanCI95High < s.PI95High
    assert 'new animal' in s.PredictionIntervalMeaning.lower()


def test_challenge_mapping_counts_one_animal_fit_not_protocol_points():
    fits = fixture().drop(columns=['Metric', 'Value', 'Units', 'Eligible', 'ProtocolID'])
    fits['Model'] = 'Robustness'; fits['SignedSlope'] = -0.4
    fits['RobustnessAbsSlope'] = 0.4; fits['LogEF_SD_AcrossProtocols'] = 0.2
    fits['FitStatus'] = 'ESTIMATED'; fits['NProtocolPoints'] = 4
    q = challenge_to_long(fits)
    assert len(q) == len(fits)*3
    assert q.NTrials.eq(0).all()
    assert q.ProtocolID.eq('MULTI_PROTOCOL').all()
    assert q.Eligible.all()
    assert q.Metric.eq('Robustness_SignedSlope').sum() == len(fits)


def test_all_declared_tests_stay_in_holm_denominator_when_a_primary_cell_is_missing():
    q = fixture('EF_AccumulationOverClearance')
    mask = q.ZT.eq(3) & q.Condition.eq('Control') & q.Region.eq('DH')
    q.loc[mask, ['Value', 'Eligible', 'NTrials', 'MissingReason']] = [np.nan, False, 0, 'NOT_MEASURED']
    out = analyze_population(q, bootstrap=57, bayes_draws=0)
    c = out['contrasts']; p = c[c.MultiplicityFamily.eq('PRIMARY_10HZ30_EF_15_WITHIN_ZT_CONTRASTS')]
    valid = p.PValue.dropna().sort_values()
    expected = np.minimum(1., np.maximum.accumulate(valid.to_numpy()*(15-np.arange(len(valid)))))
    np.testing.assert_allclose(p.loc[valid.index, 'AdjustedP'], expected)
    assert p.FamilySizeDeclared.eq(15).all()
    assert p.PValue.isna().sum() == 3


def test_missing_optional_bad_repeat_never_enters_repeatability():
    q = fixture(); t = pd.concat([q.assign(Repeat=1), q.assign(Repeat=2, Value=q.Value+100)], ignore_index=True)
    t.loc[t.Repeat.eq(2), 'Eligible'] = False
    technical, pairs = technical_repeatability(t, bootstrap=57)
    assert technical.NRepeatAnimals.eq(0).all()
    assert technical.WithinUnitSD.isna().all() and pairs.empty


def test_negative_icc_is_retained_and_no_cross_stratum_technical_imputation():
    q = fixture(); t = pd.concat([q.assign(Repeat=1), q.assign(Repeat=2, Value=q.Value+100)], ignore_index=True)
    # Deliberately give one stratum no valid technical pair.
    absent = t.Condition.eq('Control') & t.ZT.eq(3) & t.Region.eq('VH') & t.Repeat.eq(2)
    t.loc[absent, 'Eligible'] = False
    out = analyze_population(q, trial_metrics=t, bootstrap=57, bayes_draws=0)
    tech = out['technical_repeatability']
    assert tech[tech.NRepeatAnimals.eq(3)].ICC.lt(0).all()
    variance = out['biological_variance_decomposition']
    row = variance[variance.Condition.eq('Control') & variance.ZT.eq(3) & variance.Region.eq('VH')].iloc[0]
    assert np.isnan(row.TechnicalTrialVariance) and np.isnan(row.MoM_BiologicalSD)


def test_exact_variance_test_matches_direct_calculation():
    a, b = np.array([1., 2., 6.]), np.array([8., 10., 14.])
    x = np.r_[a, b]; eps = np.finfo(float).eps
    obs = abs(np.log((a.var(ddof=1)+eps)/(b.var(ddof=1)+eps)))
    vals = []
    for idx in combinations(range(len(x)), len(a)):
        keep = np.zeros(len(x), bool); keep[list(idx)] = True
        vals.append(abs(np.log((x[keep].var(ddof=1)+eps)/(x[~keep].var(ddof=1)+eps))))
    result = label_permutation(a, b, statistic='variance')
    assert result['PValue'] == np.mean(np.asarray(vals) >= obs-1e-15)


def test_fixed_seed_outputs_do_not_depend_on_input_row_order():
    q = fixture('EF_AccumulationOverClearance')
    a = analyze_population(q, bootstrap=57, seed=12, bayes_draws=0)
    b = analyze_population(q.sample(frac=1, random_state=7), bootstrap=57, seed=12, bayes_draws=0)
    pd.testing.assert_frame_equal(a['contrasts'], b['contrasts'])
    pd.testing.assert_frame_equal(a['group_summaries'], b['group_summaries'])


def test_orphan_trial_and_wrong_units_are_not_silently_used_for_repeatability():
    q = fixture(); t = q.assign(Repeat=1)
    t.loc[0, 'AnimalID'] = 'ORPHAN'
    with pytest.raises(ValueError, match='Orphan'):
        analyze_population(q, trial_metrics=t, bootstrap=57, bayes_draws=0)
    t = q.assign(Repeat=1); t.loc[0, 'Units'] = 'mM'
    with pytest.raises((ValueError, pd.errors.MergeError)):
        analyze_population(q, trial_metrics=t, bootstrap=57, bayes_draws=0)


def test_leave_one_animal_out_removes_whole_paired_contribution():
    q = fixture(); affected = q.Condition.eq('Epileptic') & q.ZT.eq(3) & q.Region.eq('VH')
    q.loc[q[affected].index[0], 'Value'] += 9
    out = analyze_population(q, bootstrap=57, bayes_draws=0)
    loo = out['leave_one_animal_out']
    r = loo[loo.ContrastType.eq('CONDITION_REGION') & loo.ZT.eq(3) & loo.OmittedAnimal.eq('Epileptic_3_0')].iloc[0]
    assert r.FullEstimate == pytest.approx(3.)
    assert r.OmissionEstimate == pytest.approx(0.)
    assert r.Change == pytest.approx(-3.)


def test_cross_zt_sensitivity_preserves_complete_pairs_and_clusters():
    q = validate_animal_metrics(fixture())
    q.loc[0, 'Eligible'] = False
    models = cross_zt_model_sensitivity(q)
    paired = models[models.Model.eq('PAIRED_DV_HC3_SENSITIVITY')]
    marginal = models[models.Model.eq('MARGINAL_ANIMAL_CLUSTER_SENSITIVITY')]
    assert paired.NAnimals.eq(17).all()
    assert marginal.NAnimals.eq(18).all()
    assert marginal.NRows.eq(35).all()
    assert paired.PMethod.str.contains('SENSITIVITY_NOT_EXACT').all()


def test_exact_observed_allocation_is_counted_real_t50_metadata_regression():
    # Frozen R9 animal-level scalar metadata only; no recording fixture.
    control = np.array([26.36953505550456, 23.93872878108603, 26.738438488095053,
                        25.90960052687482, 27.492359333506826, 28.798055699649694,
                        25.476819525760888])
    epileptic = np.array([14.61284437079058, 23.484597359460437, 19.64665749361638,
                         22.93794182344221, 22.349560993958725, 20.081334076930887])
    result = label_permutation(epileptic, control)
    assert result['PermutationDraws'] == 1716
    assert result['PValue'] == pytest.approx(1/1716, rel=0, abs=1e-16)


@pytest.mark.parametrize('power', [-20, 0, 20])
@pytest.mark.parametrize('offset', [-1024., 0., 1024.])
def test_exact_label_statistic_is_translation_and_scale_stable(power, offset):
    a = np.array([1., 2., 6.]); b = np.array([8., 10., 14.])
    for statistic in ['mean', 'variance']:
        expected = label_permutation(a, b, statistic=statistic)['PValue']
        result = label_permutation((a+offset)*2.**power, (b+offset)*2.**power, statistic=statistic)
        assert result['PValue'] >= 1/result['PermutationDraws']
        assert result['PValue'] == pytest.approx(expected, rel=0, abs=1e-15)
