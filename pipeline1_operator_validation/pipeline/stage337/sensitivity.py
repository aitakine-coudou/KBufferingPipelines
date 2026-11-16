from __future__ import annotations

import json
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
from patsy import build_design_matrices

from .common import *


def model_gee_contrast(rows,base,feature):
    """Descriptive exact-form GEE for secondary features with conditional missingness.

    Unlike the conservative all-six scalar summary used in initial screening, this
    mirrors the original feature-wise finite-row GEE. No model p-value is used.
    """
    target=rows.q.iloc[0]
    b=base.loc[base.sid.isin(rows.sid)].copy();b['q']='CONTROL'
    g=pd.concat([b[['sid','r','current',feature,'q']],rows[['sid','r','current',feature,'q']]],ignore_index=True)
    g[feature]=pd.to_numeric(g[feature],errors='coerce')
    g['x']=g.current.map(dict(zip(CURRENTS,np.arange(1.,7.)-3.5)))
    expected=2*6*g.sid.nunique();g=g.loc[np.isfinite(g[feature])].copy()
    require(set(zip(g.q,g.r))=={(q,r) for q in ['CONTROL',target] for r in ['DH','VH']},'Missing finite group in secondary model GEE')
    for cov in [sm.cov_struct.Exchangeable(),sm.cov_struct.Independence()]:
        try:
            with warnings.catch_warnings():
                warnings.simplefilter('ignore')
                fit=smf.gee(f'Q("{feature}") ~ C(r) * C(q) * x',groups='sid',data=g,
                            family=sm.families.Gaussian(),cov_struct=cov).fit()
            require(getattr(fit,'converged',True),'Nonconverged GEE')
            require(np.linalg.matrix_rank(fit.model.exog)==fit.model.exog.shape[1],'Rank-deficient secondary GEE')
            vals={}
            for q in ['CONTROL',target]:
                for r in ['DH','VH']:
                    nd=pd.DataFrame({'r':[r,r],'q':[q,q],'x':[0.,1.]})
                    X=np.asarray(build_design_matrices([fit.model.data.design_info],nd)[0])
                    vals[q,r]=float((X[1]-X[0])@fit.params)
            dh=vals[target,'DH']-vals['CONTROL','DH'];vh=vals[target,'VH']-vals['CONTROL','VH']
            return np.array([dh,vh,dh-vh]),{'n_rows':len(g),'expected_rows':expected,'n_sources':g.sid.nunique(),
                     'working_correlation':type(cov).__name__,'conditional_missingness':len(g)<expected}
        except Exception as e: err=e
    raise ContractError(f'Model secondary GEE unavailable: {err}')


def finalists_sensitivity(root):
    rows=read(root/'finalist_current_rows.csv.gz');base=read(root/'baseline_canonical.csv.gz')
    targets=read(root/'experimental_signature_targets.csv');joint=json.loads((root/'experimental_multivariate_sensitivity.json').read_text())
    records=[];mv=[]
    for cand,g in rows.groupby('candidate_id'):
        q=g.q.iloc[0];contrast='CONTROL_to_'+q;dds=[]
        for f in SIGNATURES:
            try:
                value,info=model_gee_contrast(g,base,f)
                for j,comp in enumerate(['delta_DH','delta_VH','delta_DH_minus_VH']):
                    tt=targets.loc[targets.contrast.eq(contrast)&targets.feature.eq(f)&targets.component.eq(comp)]
                    t=tt.iloc[0] if len(tt) else {}
                    ok=t.get('status')=='AVAILABLE' and t['bootstrap_ci_low']<=value[j]<=t['bootstrap_ci_high']
                    records.append({'candidate_id':cand,'contrast':contrast,'feature':f,'component':comp,
                                    'model_GEE_estimate':value[j],'interval_compatible':bool(ok),'status':'AVAILABLE',
                                    'role':'sensitivity_only_no_primary_rank_change',**info})
                if f in SIGNATURES[:3]:dds.append(value[2])
            except Exception as e:
                if f in SIGNATURES[:3]:dds.append(np.nan)
                records.append({'candidate_id':cand,'contrast':contrast,'feature':f,'status':'NOT_EVALUABLE','reason':str(e)})
        j=joint.get(contrast,{})
        if j.get('status')=='AVAILABLE' and len(dds)==3 and np.isfinite(dds).all():
            z=np.array(dds)-j['mean'];dist=float(np.sqrt(max(0,z@np.linalg.pinv(j['covariance'],rcond=1e-10)@z)))
            mv.append({'candidate_id':cand,'status':'AVAILABLE_SENSITIVITY','distance':dist,
                       'threshold':j['bootstrap_distance_quantile'],'compatible':dist<=j['bootstrap_distance_quantile'],
                       'interpretation':'Three feature DDs with bootstrap shrinkage covariance; conditional plateau missingness preserved.'})
        else:mv.append({'candidate_id':cand,'status':'NOT_EVALUABLE','compatible':False})
    csv(pd.DataFrame(records),root/'finalists_secondary_original_form_GEE.csv')
    csv(pd.DataFrame(mv),root/'finalists_multivariate_signature_sensitivity.csv')
    return {'stage':'sensitivity','status':'PASS','n_contrast_components':len(records),'n_candidates':len(mv),
            'primary_ranking_changed':False,'missing_plateau_imputed':False}
