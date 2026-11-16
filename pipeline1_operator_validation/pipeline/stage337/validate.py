from __future__ import annotations

import json
from pathlib import Path
import numpy as np
import pandas as pd
from .common import *


def validate(root,stage):
    out={'stage':stage,'status':'PASS'}
    if stage=='preflight':
        c=json.loads((root/'contract.json').read_text());b=read(root/'baseline_canonical.csv.gz');s=read(root/'sources_frozen.csv')
        require(len(b)==6*len(s),'Baseline row count wrong');require(c['upstream_results_read_only'],'Wrong contract')
        out.update(n_sources=len(s),n_baseline_profiles=len(b),n_inputs=len(c['inputs']))
    elif stage=='experiment':
        d=read(root/'experimental_signature_targets.csv');p=d.loc[d.feature.eq(SIGNATURES[0])]
        require(len(p)==9 and p.status.eq('AVAILABLE').all(),'Three peak contrasts × three components required')
        z=np.load(root/'experimental_bootstrap.npz');s=z['slopes'];obs=z['observed']
        # Group-order dependency was fixed in the implementation and stored in the file.
        from .experimental import contrast
        a=contrast(s[:,:,0],'CONTROL_to_MFA');b=contrast(s[:,:,0],'MFA_to_BARIUM');c=contrast(s[:,:,0],'CONTROL_to_BARIUM')
        require(np.allclose(a+b,c,equal_nan=True,atol=1e-12),'Experimental total/incremental contrast identity failed')
        require(np.isfinite(s[:,:,0]).all(),'Primary bootstrap has nonfinite draws')
        out.update(n_targets=len(d),n_primary_bootstrap_draws=len(s))
    elif stage=='rescore':
        audit=json.loads((root/'scan_audit.json').read_text());counts=0
        for a in audit:
            p=read(Path(a['cache_profiles']));pts=read(Path(a['cache_points']))
            require(not p.duplicated(['key','sid']).any(),'Duplicate source profiles')
            require(len(p)==a['n_profiles'] and pts.key.nunique()==a['n_points'],'Rescore checkpoint shape wrong')
            require(p.strict_n.between(0,6).all() and p.predictive_n.between(0,6).all(),'Invalid current counts')
            for f in SIGNATURES:
                require(f'delta_{f}' in p,'Missing source-change metric')
            counts+=len(p)
        out.update(n_source_profiles=counts,n_raw_files=len(audit))
    elif stage=='hypotheses':
        d=read(root/'hypothesis_summary.csv');require(len(d)>0,'No candidates')
        require(not d.candidate_id.duplicated().any(),'Candidate IDs duplicate')
        require(set(d.lane)=={'strict','predictive'},'Both lanes required')
        require((~bools(d.classifier_used_in_ranking)).all(),'Classifier must not determine primary ranking')
        for lane,g in d.groupby('lane'):
            require(g.balanced_ge6.between(0,1).all(),'Bad coverage fractions')
        out.update(n_candidates=len(d),n_hypotheses=d.hypothesis.nunique())
    elif stage=='review':
        d=read(root/'finalist_source_evidence.csv');fm=read(root/'figure_manifest.csv')
        for r in fm.itertuples():
            require(Path(r.path).is_file(),f'Missing figure: {r.path}')
            require(sha(Path(r.path))==r.sha256,'Figure hash changed')
        require((~bools(d.classifier_influenced_primary_acceptance)).all(),'Classifier affected primary acceptance')
        out.update(n_source_profiles=len(d),n_figures=len(fm),human_visual_review_complete=False)
    elif stage=='sensitivity':
        d=read(root/'finalists_secondary_original_form_GEE.csv');m=read(root/'finalists_multivariate_signature_sensitivity.csv')
        require(len(d)>0 and len(m)>0,'No sensitivity outputs')
        out.update(n_components=len(d),n_evaluable_multivariate=int(m.status.eq('AVAILABLE_SENSITIVITY').sum()))
    elif stage=='ray-loso':
        d=read(root/'ray_source_LOSO_detail.csv');require(len(d)>0,'No held-source outputs')
        require(d.held_expected_accepted_count.between(0,6).all(),'Invalid held-out acceptance counts')
        require(not d.duplicated(['source','lane','condition','hypothesis']).any(),'Duplicate held-source decisions')
        out.update(n_evaluations=len(d))
    elif stage=='sequential':
        d=read(root/'sequential_predictions.csv.gz');a=read(root/'sequential_contrast_identity_audit.csv')
        require(np.nanmax(a.contrast_identity_error)<1e-9,'Model contrast identity failed')
        require(0 in pd.to_numeric(d.incremental_gki_factor).unique(),'Exact-zero Kir is missing')
        require((root/'locked_MFA.json').exists(),'No MFA lock')
        failures=int((~bools(d.simulation_ok)).sum())
        out.update(n_predictions=len(d),n_failures=failures,status='PASS' if failures==0 else 'COMPLETED_WITH_FAILURES')
    elif stage=='report':
        p=root/'REVIEW_REPORT.md';require(p.exists() and p.stat().st_size>1000,'Review report missing')
        out.update(scientific_hypothesis_supported='NOT_INFERRED_FROM_SOFTWARE_PASS')
    else:raise ContractError(f'Unsupported validation stage {stage}')
    return out
