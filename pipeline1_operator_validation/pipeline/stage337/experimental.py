from __future__ import annotations

import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
from patsy import build_design_matrices, dmatrix
from sklearn.covariance import LedoitWolf

from .common import (CONTRASTS, CURRENTS, GROUPS, SIGNATURES, ContractError,
                     atomic_json, csv, normalized_experimental, read, require, seal)


def gee_slopes(data: pd.DataFrame, feature: str):
    """Same Gaussian GEE mean model and working-correlation fallback as source script.

    Never executes the original notebook-style script at import. Conditions are
    independent groups; only the six sweeps within a cell form one cluster.
    """
    d = data.loc[np.isfinite(pd.to_numeric(data[feature], errors='coerce'))].copy()
    require(d.cluster.nunique() >= 10, f'Too few files for numeric sweep GEE: {feature}')
    require(set(zip(d.q, d.r)) == set(GROUPS), f'A condition/region lacks finite {feature}')
    # This exactly matches centering performed BEFORE feature-wise missing deletion.
    d['sweep_num_c'] = d.sweep_index - data.sweep_index.mean()
    d['region'] = pd.Categorical(d.r, ['DH', 'VH'])
    d['condition'] = pd.Categorical(d.q.map({'CONTROL':'control','MFA':'MFA','BARIUM':'MFA_BA'}),
                                    ['control','MFA','MFA_BA'])
    formula = f'Q("{feature}") ~ C(region) * C(condition) * sweep_num_c'
    # Build the RHS design metadata ourselves through the public Patsy API.
    # statsmodels <=0.14 exposed this metadata as result.model.data.design_info,
    # but statsmodels 0.15 no longer guarantees that private attribute.
    # The explicit template preserves the exact formula coding while remaining
    # stable across statsmodels versions.
    rhs_formula = 'C(region) * C(condition) * sweep_num_c'
    design_template = dmatrix(rhs_formula, d, return_type='dataframe')
    design_info = design_template.design_info
    result = None; messages = []
    for cov, name in [(sm.cov_struct.Exchangeable(), 'exchangeable'),
                      (sm.cov_struct.Independence(), 'independence')]:
        try:
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter('always')
                fit = smf.gee(formula, groups='cluster', data=d,
                              family=sm.families.Gaussian(), cov_struct=cov).fit()
            messages.extend(str(w.message) for w in caught)
            require(bool(getattr(fit, 'converged', True)), 'GEE did not converge')
            require(np.isfinite(fit.params).all(), 'GEE coefficients not finite')
            require(np.linalg.matrix_rank(fit.model.exog) == fit.model.exog.shape[1], 'GEE design rank deficient')
            require(list(fit.model.exog_names) == list(design_template.columns),
                    'Patsy/statsmodels design-column mismatch; refusing to construct contrasts.')
            result = fit; correlation = name; break
        except Exception as e: messages.append(f'{name}: {type(e).__name__}: {e}')
    require(result is not None, f'GEE failed for {feature}: {messages[-3:]}')
    vectors = []
    for q, r in GROUPS:
        q_label = {'CONTROL':'control', 'MFA':'MFA', 'BARIUM':'MFA_BA'}[q]
        new = pd.DataFrame({'region':[r,r], 'condition':[q_label,q_label], 'sweep_num_c':[0.,1.]})
        design = np.asarray(build_design_matrices([design_info], new)[0], dtype=float)
        vectors.append(design[1] - design[0])
    vectors = np.asarray(vectors)
    slopes = vectors @ np.asarray(result.params)
    return slopes, vectors, result, {'working_correlation':correlation, 'n_rows':len(d),
                                     'n_cells':d.cluster.nunique(), 'warnings':messages}


def contrast(slopes: np.ndarray, name: str) -> np.ndarray:
    """... × 6 group slopes -> ... × [delta_DH, delta_VH, DH_minus_VH]."""
    a, b = CONTRASTS[name]
    dh = slopes[..., GROUPS.index((b, 'DH'))] - slopes[..., GROUPS.index((a, 'DH'))]
    vh = slopes[..., GROUPS.index((b, 'VH'))] - slopes[..., GROUPS.index((a, 'VH'))]
    return np.stack([dh, vh, dh-vh], axis=-1)


def per_cell_slopes(d: pd.DataFrame, feature: str):
    out = {}
    for key, group in d.groupby(['q', 'r'], sort=False):
        pivot = group.pivot(index='cell', columns='current', values=feature).reindex(columns=CURRENTS)
        x = np.arange(1., 7.); x -= x.mean()
        require(np.isfinite(pivot.to_numpy()).all(), f'Incomplete feature {feature} in cell-slope shortcut')
        out[key] = (pivot.to_numpy() @ x) / (x @ x)
    return out


def experiment(config, root: Path):
    d = normalized_experimental(read(Path(config['experimental_features'])))
    csv(d, root/'experimental_cells.csv.gz')
    B = int(config['bootstrap_reps']); seed = int(config['random_seed']); alpha = config['alpha']
    rng = np.random.default_rng(seed)
    groups = {g: d.loc[d.q.eq(g[0]) & d.r.eq(g[1])].copy() for g in GROUPS}
    cell_ids = {g: sorted(groups[g].cell.unique()) for g in GROUPS}
    require(all(len(ids)>=3 for ids in cell_ids.values()), 'At least 3 independent cells per group required.')
    draws = {g:rng.integers(0, len(cell_ids[g]), size=(B, len(cell_ids[g]))) for g in GROUPS}
    # Exactly the same group-wise draws are used across ALL signature features.
    np.savez_compressed(root/'experimental_resample_schedule.npz', **{f'g{i}':draws[g] for i,g in enumerate(GROUPS)})
    boot = np.full((B, len(GROUPS), len(SIGNATURES)), np.nan)
    observed = np.full((len(GROUPS), len(SIGNATURES)), np.nan)
    audit = []; gee_rows = []; slope_rows = []
    for fi, f in enumerate(SIGNATURES):
        print(f'  Experimental signature {f}', flush=True)
        try:
            obs, vectors, fit, info = gee_slopes(d, f)
            observed[:, fi] = obs
        except Exception as e:
            if fi == 0: raise
            audit.append({'feature':f,'status':'UNAVAILABLE','reason':str(e)}); continue
        for j,g in enumerate(GROUPS):
            slope_rows.append({'feature':f,'condition':g[0],'region':g[1], 'slope_per_sweep':obs[j],
                               'slope_per_nA':obs[j]/25., **{k:v for k,v in info.items() if k!='warnings'}})
        for name in CONTRASTS:
            cv = contrast(vectors.T, name).T  # 3 x n_parameters
            for k, label in enumerate(('delta_DH','delta_VH','delta_DH_minus_VH')):
                test = fit.t_test(cv[k]); ci = np.asarray(test.conf_int()).reshape(-1)
                gee_rows.append({'contrast':name,'feature':f,'component':label,
                                 'estimate':float(np.asarray(test.effect).item()),
                                 'se':float(np.asarray(test.sd).item()), 'p_wald':float(np.asarray(test.pvalue).item()),
                                 'wald_ci_low':ci[0],'wald_ci_high':ci[1], 'working_correlation':info['working_correlation'],
                                 'q_original_family':'NOT_RECOMPUTED_FOR_THIS_SELECTED_FEATURE_SUBSET'})
        if np.isfinite(d[f]).all():
            cells = per_cell_slopes(d, f)
            analytic = np.array([cells[g].mean() for g in GROUPS])
            require(np.allclose(obs, analytic, rtol=1e-6, atol=1e-7), 'Balanced-profile GEE/mean-cell-slope equivalence failed.')
            for gi,g in enumerate(GROUPS):
                boot[:,gi,fi] = cells[g][draws[g]].mean(axis=1)
            audit.append({'feature':f,'status':'PASS','method':'complete_balanced_profiles_exact_GEE_mean_shortcut',
                          'valid_bootstrap_draws':B,'missing_rows':0, **info})
        else:
            # Incomplete plateau levels must not be filled from peak or stim-end.
            # Refit the actual original GEE on each independently resampled cell set.
            cell_blocks = {g:[groups[g].loc[groups[g].cell.eq(cid)] for cid in cell_ids[g]] for g in GROUPS}
            failures = []; fallback_count = 0
            for b in range(B):
                blocks = []
                for gi,g in enumerate(GROUPS):
                    for j, k in enumerate(draws[g][b]):
                        block = cell_blocks[g][int(k)].copy()
                        block['cluster'] = f'{g[0]}|{g[1]}|draw{j}'
                        blocks.append(block)
                try:
                    fitted, _, _, inf = gee_slopes(pd.concat(blocks, ignore_index=True), f)
                    boot[b,:,fi] = fitted
                    fallback_count += inf['working_correlation']=='independence'
                except Exception as e:
                    failures.append({'replicate':b,'error':str(e)})
            nvalid = int(np.isfinite(boot[:,:,fi]).all(axis=1).sum())
            audit.append({'feature':f,'status':'PASS' if nvalid>=.8*B else 'LOW_BOOTSTRAP_VALIDITY',
                          'method':'stratified_independent_cell_resample_original_GEE_refit',
                          'valid_bootstrap_draws':nvalid, 'missing_rows':int(d[f].isna().sum()),
                          'bootstrap_independence_fallbacks':int(fallback_count), 'failed_draws':failures, **info})
    np.savez_compressed(root/'experimental_bootstrap.npz', slopes=boot, observed=observed,
                        groups=np.array(GROUPS), features=np.array(SIGNATURES))
    csv(pd.DataFrame(slope_rows), root/'experimental_slopes.csv')
    csv(pd.DataFrame(gee_rows), root/'experimental_GEE_contrasts.csv')
    atomic_json(audit, root/'experimental_fit_audit.json')
    targets=[]; joint={}
    for name in CONTRASTS:
        for fi,f in enumerate(SIGNATURES):
            draws_c = contrast(boot[:,:,fi], name)
            point = contrast(observed[:,fi], name)
            valid = np.isfinite(draws_c).all(axis=1)
            vals = draws_c[valid]
            if len(vals) < max(50, int(.8*B)):
                for k,comp in enumerate(('delta_DH','delta_VH','delta_DH_minus_VH')):
                    targets.append({'contrast':name,'feature':f,'component':comp,'estimate':point[k],
                                    'status':'UNAVAILABLE_BOOTSTRAP','n_valid_draws':len(vals)})
                continue
            for k,comp in enumerate(('delta_DH','delta_VH','delta_DH_minus_VH')):
                lo,hi=np.quantile(vals[:,k], [alpha/2, 1-alpha/2])
                targets.append({'contrast':name,'feature':f,'component':comp,'estimate':point[k],
                                'bootstrap_ci_low':lo,'bootstrap_ci_high':hi,
                                'bootstrap_sd':np.std(vals[:,k],ddof=1), 'status':'AVAILABLE',
                                'supported_sign':1 if lo>0 else (-1 if hi<0 else 0),
                                'n_valid_draws':len(vals), 'units':'feature_units_per_sweep'})
        # Sensitivity vector contains THREE correlated feature DDs, NOT the linearly
        # redundant [delta_DH, delta_VH, DD] for one feature.
        vals = np.column_stack([contrast(boot[:,:,fi],name)[:,2] for fi in range(3)])
        valid = np.isfinite(vals).all(axis=1)
        if valid.sum() >= max(50, int(.8*B)):
            v=vals[valid]; cov=LedoitWolf().fit(v).covariance_
            point=np.array([contrast(observed[:,fi],name)[2] for fi in range(3)])
            centered=v-point
            inv=np.linalg.pinv(cov)
            dist=np.sqrt(np.maximum(0, np.einsum('ij,jk,ik->i',centered,inv,centered)))
            joint[name]={'status':'AVAILABLE','features':list(SIGNATURES[:3]),'mean':point.tolist(),
                         'covariance':cov.tolist(),'rank':int(np.linalg.matrix_rank(cov)),
                         'condition_number':float(np.linalg.cond(cov)),
                         'bootstrap_distance_quantile':float(np.quantile(dist,1-alpha)),
                         'quantile':1-alpha, 'n_valid_draws':int(valid.sum()),
                         'interpretation':'bootstrap mean-contrast compatibility sensitivity, not individual-cell predictive region'}
        else: joint[name]={'status':'UNAVAILABLE_INCOMPLETE_SENSITIVITY_FEATURES','n_valid_draws':int(valid.sum())}
    csv(pd.DataFrame(targets), root/'experimental_signature_targets.csv')
    atomic_json(joint, root/'experimental_multivariate_sensitivity.json')
    seal(root,'experiment',[root/n for n in ['experimental_cells.csv.gz','experimental_bootstrap.npz','experimental_signature_targets.csv','experimental_multivariate_sensitivity.json','experimental_slopes.csv','experimental_GEE_contrasts.csv']])
    return {'stage':'experiment','status':'PASS','n_cells':d.cluster.nunique(),
            'n_observations':len(d),'bootstrap_reps':B,'sweep_units':'1 through 6; mV/sweep, not mV/nA',
            'conditions_independent':True,'multivariate_status':{k:v['status'] for k,v in joint.items()}}
