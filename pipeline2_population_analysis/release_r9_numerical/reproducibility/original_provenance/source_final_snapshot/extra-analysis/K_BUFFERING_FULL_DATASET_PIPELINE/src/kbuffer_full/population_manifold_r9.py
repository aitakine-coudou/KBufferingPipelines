"""Exploratory original three-feature healthy distance with nested exclusion.

The existing robust scaling + LedoitWolf estimator and its features are kept.
The reference-derived resilience feature is recomputed inside every outer
animal-out fold; a held-out animal cannot influence training residuals. Inner
recovery models contain N_Control-2 animals and are exactly ZT/region/protocol
matched. This nested residual is explicitly different from the main R9
resilience estimate, which has only one reference exclusion layer.
"""
from __future__ import annotations

import json
import numpy as np
import pandas as pd
from sklearn.covariance import LedoitWolf

from .ingress import strict_bool
from .population_reference_r9 import _fit, _qualified_domain

KEYS = ['Domain', 'Condition', 'ZT', 'AnimalID', 'Region']
FEATURES = ['LogEF', 'NestedResilienceResidual', 'LogExposurePerPeak']


def _prediction(target, models):
    if not models or any(fit['Status'] != 'ESTIMATED' for fit in models):
        return np.nan, 'NOT_ESTIMABLE_INNER_RECOVERY_REFERENCE'
    x = float(target.LogLoad)
    tolerance = 64*np.finfo(float).eps*max(1., abs(x))
    if any(not fit['LoadLogMin']-tolerance <= x <= fit['LoadLogMax']+tolerance for fit in models):
        return np.nan, 'NOT_ESTIMABLE_NESTED_REFERENCE_LOAD_OUTSIDE_SUPPORT'
    return float(np.mean([fit['Intercept']+fit['Slope']*x for fit in models])-target.LogT1e), 'ESTIMATED'


def nested_healthy_manifold(animal_protocol_long, reference_residuals):
    """Return all animal-region states and every target/outer-fold diagnostic.

    No healthy distance is produced when its empirical three-dimensional
    training vector distribution is rank deficient or has fewer than four
    independent complete animals. All required healthy outer folds must work
    for an Epileptic target; unsupported folds are not selectively dropped.
    """
    a = animal_protocol_long.copy()
    a = a[a.ProtocolID.eq('10Hz_30s') & a.Metric.isin(['EF_AccumulationOverClearance', 'PositiveExposurePerPeak_s'])]
    if a.duplicated(KEYS+['Metric']).any():
        raise ValueError('Duplicate primary manifold feature identity')
    a['Eligible'] = [strict_bool(v, field='Eligible') for v in a.Eligible]
    a['Value'] = pd.to_numeric(a.Value, errors='coerce').where(a.Eligible)
    raw = a.pivot(index=KEYS, columns='Metric', values='Value').reset_index()
    raw = raw.rename(columns={'EF_AccumulationOverClearance': 'EF', 'PositiveExposurePerPeak_s': 'ExposurePerPeak'})
    d = reference_residuals[reference_residuals.ProtocolID.eq('10Hz_30s')][KEYS+['LogLoad', 'LogT1e']].copy()
    if d.duplicated(KEYS).any():
        raise ValueError('Duplicate primary recovery-reference identity')
    d = d.merge(raw, on=KEYS, how='left', validate='one_to_one').reset_index(drop=True)
    for name in ['EF', 'ExposurePerPeak']:
        d.loc[~(np.isfinite(d[name]) & d[name].gt(0)), name] = np.nan
    d['LogEF'], d['LogExposurePerPeak'] = np.log(d.EF), np.log(d.ExposurePerPeak)
    d['HealthyManifoldDistance'] = np.nan
    d['ManifoldStatus'] = 'NOT_ESTIMABLE_TARGET_FEATURE_MISSING'
    d['NControlRecoveryReferenceAnimals'] = 0
    d['NRequiredOuterFolds'] = 0
    d['NValidOuterFolds'] = 0
    d['MinimumCompleteTrainingVectors'] = 0
    d['MaximumCompleteTrainingVectors'] = 0
    d['NestedResilienceResidual'] = np.nan
    d['OuterDistanceMin'], d['OuterDistanceMax'] = np.nan, np.nan
    folds = []
    for key, q in d.groupby(['Domain', 'ZT', 'Region'], sort=True):
        ctrl = q[q.Condition.eq('Control') & q.LogLoad.notna() & q.LogT1e.notna()].copy()
        control_ids = ctrl.AnimalID.tolist()
        d.loc[q.index, 'NControlRecoveryReferenceAnimals'] = len(ctrl)
        outer_models = {}
        for outer in control_ids:
            allowed = ctrl[ctrl.AnimalID.ne(outer)].copy()
            allowed['NestedResilienceResidual'] = np.nan
            inner = {}
            for inner_omission in allowed.AnimalID:
                train = allowed[allowed.AnimalID.ne(inner_omission)]
                inner[inner_omission] = _fit(train.LogLoad.to_numpy(float), train.LogT1e.to_numpy(float))
            for idx, training_target in allowed.iterrows():
                value, state = _prediction(training_target, [inner[training_target.AnimalID]])
                allowed.loc[idx, 'NestedResilienceResidual'] = value
            complete = allowed.dropna(subset=FEATURES)
            training_ids = complete.AnimalID.tolist()
            state, model = 'NOT_ESTIMABLE_FEWER_THAN_4_COMPLETE_TRAINING_VECTORS', None
            center = scale = location = covariance = inverse = None
            rank = 0
            if len(complete) >= len(FEATURES)+1:
                values = complete[FEATURES].to_numpy(float)
                center = np.median(values, axis=0)
                scale = np.median(np.abs(values-center), axis=0)*1.4826
                fallback = values.std(axis=0, ddof=1)
                scale = np.where(scale > 0, scale, fallback)
                if np.isfinite(scale).all() and (scale > 64*np.finfo(float).eps).all():
                    standardized = (values-center)/scale
                    rank = int(np.linalg.matrix_rank(standardized-standardized.mean(axis=0)))
                    if rank == len(FEATURES):
                        fitted = LedoitWolf().fit(standardized)
                        location, covariance = fitted.location_, fitted.covariance_
                        if np.linalg.eigvalsh(covariance).min() > 0:
                            inverse = np.linalg.inv(covariance)
                            state = 'ESTIMATED'
                            model = (center, scale, location, inverse)
                        else:
                            state = 'NOT_ESTIMABLE_COVARIANCE_NOT_POSITIVE_DEFINITE'
                    else:
                        state = 'NOT_ESTIMABLE_TRAINING_VECTOR_RANK_DEFICIENT'
                else:
                    state = 'NOT_ESTIMABLE_TRAINING_FEATURE_NO_VARIATION'
            outer_models[outer] = dict(Allowed=allowed, Inner=inner, CompleteTrainingIDs=training_ids,
                                      Model=model, State=state, Rank=rank, Center=center, Scale=scale,
                                      Location=location, Covariance=covariance)
        for idx, target in q.iterrows():
            if not np.isfinite([target.LogEF, target.LogExposurePerPeak, target.LogLoad, target.LogT1e]).all():
                continue
            required = [target.AnimalID] if target.Condition == 'Control' else control_ids
            d.loc[idx, 'NRequiredOuterFolds'] = len(required)
            if not required or any(outer not in outer_models for outer in required):
                d.loc[idx, 'ManifoldStatus'] = 'NOT_ESTIMABLE_NO_MATCHED_CONTROL_REFERENCE'
                continue
            distances, residuals, states, ns = [], [], [], []
            for outer in required:
                fold = outer_models[outer]
                residual, residual_state = _prediction(target, list(fold['Inner'].values()))
                state = residual_state if residual_state != 'ESTIMATED' else fold['State']
                distance = np.nan
                if state == 'ESTIMATED':
                    center, scale, location, inverse = fold['Model']
                    vector = np.array([target.LogEF, residual, target.LogExposurePerPeak])
                    delta = (vector-center)/scale-location
                    distance = float(np.sqrt(delta@inverse@delta))
                distances.append(distance); residuals.append(residual); states.append(state)
                ns.append(len(fold['CompleteTrainingIDs']))
                folds.append(dict(Domain=key[0], ZT=key[1], Region=key[2], TargetAnimalID=target.AnimalID,
                                  TargetCondition=target.Condition, OuterOmittedAnimalID=outer,
                                  RecoveryReferenceAllowedAnimalIDsJSON=json.dumps(fold['Allowed'].AnimalID.tolist()),
                                  CompleteTrainingAnimalIDsJSON=json.dumps(fold['CompleteTrainingIDs']),
                                  NCompleteTrainingVectors=len(fold['CompleteTrainingIDs']),
                                  InnerTrainingAnimalsPerRecoveryFit=max(len(ctrl)-2, 0), TrainingVectorRank=fold['Rank'],
                                  CovarianceReferenceStatus=fold['State'], NestedRecoveryStatus=residual_state,
                                  NestedTargetResilience=residual, OuterDistance=distance, FoldStatus=state,
                                  TrainingFeatureCenterJSON=json.dumps(fold['Center'].tolist() if fold['Center'] is not None else None),
                                  TrainingCovarianceJSON=json.dumps(fold['Covariance'].tolist() if fold['Covariance'] is not None else None)))
            d.loc[idx, 'NValidOuterFolds'] = sum(s == 'ESTIMATED' for s in states)
            d.loc[idx, 'MinimumCompleteTrainingVectors'], d.loc[idx, 'MaximumCompleteTrainingVectors'] = min(ns), max(ns)
            if all(s == 'ESTIMATED' for s in states):
                d.loc[idx, 'HealthyManifoldDistance'] = float(np.median(distances))
                d.loc[idx, 'NestedResilienceResidual'] = float(np.mean(residuals))
                d.loc[idx, 'OuterDistanceMin'], d.loc[idx, 'OuterDistanceMax'] = min(distances), max(distances)
                d.loc[idx, 'ManifoldStatus'] = 'ESTIMATED_EXPLORATORY_NESTED_REFERENCE_DISTANCE'
            else:
                d.loc[idx, 'ManifoldStatus'] = next(s for s in states if s != 'ESTIMATED')
    d['Features'] = '|'.join(FEATURES)
    d['Method'] = 'Original robust median/MAD scaling + LedoitWolf; nested outer/inner animal exclusion'
    d['TargetOuterFoldSummary'] = 'Control own outer fold; Epileptic median across all equally sized healthy outer folds'
    d['UncertaintyStatus'] = 'EXPLORATORY_POINT_DISTANCE; outer fold spread is not a biological confidence interval'
    d['CovarianceInterpretation'] = 'CONDITIONAL_EXPLORATORY; overlapping inner reference fits induce feature dependence'
    d['PhysicalCalibrationCertified'] = False
    d['DomainInterpretation'] = d.Domain.map(_qualified_domain)
    return d, pd.DataFrame(folds)
