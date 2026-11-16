from __future__ import annotations

import json
import pickle
from pathlib import Path
import numpy as np
import pandas as pd

from .common import *


def find_unique(root, name):
    hits = [p.resolve() for p in Path(root).rglob(name) if p.is_file() and '__MACOSX' not in p.parts]
    hits = sorted(set(hits))
    require(len(hits)==1, f'Expected exactly one {name} below {root}; found {hits}. Set the explicit path in the new sidecar before preflight.')
    return hits[0]


def make_config(base_path: Path, out_path: Path, run_name='stage337_acceptance_signature', bootstrap_reps=2000):
    base_path=base_path.resolve(strict=True); base=json.loads(base_path.read_text())
    old=Path(base['output_dir']).expanduser().resolve(strict=True)
    pipe=base_path.parent.parent
    require((pipe/'stage33').is_dir(), 'Base config should be under the existing pipeline/configs folder.')
    require(not out_path.exists(), f'Refusing to overwrite {out_path}')
    datasets={}
    summary=old/'stage33_sobol_convergence_run_summary.json'
    if summary.exists():
        ns=Path(json.loads(summary.read_text()).get('checkpoint_namespace','__missing__')).expanduser()
        if ns.is_dir(): datasets['convergence']={'files':[str(p.resolve()) for p in sorted(ns.glob('job_*.csv.gz'))],
                                               'role':'global_fixed_design', 'sequential':False}
    if not datasets.get('convergence',{}).get('files'):
        hits=[p for p in (old/'checkpoints').glob('sobol_convergence_*') if list(p.glob('job_*.csv.gz'))]
        if len(hits)==1: datasets['convergence']={'files':[str(p.resolve()) for p in sorted(hits[0].glob('job_*.csv.gz'))],
                                                 'role':'global_fixed_design','sequential':False}
    for ds, candidates, role in [
        ('mfa_ray',['stage33_ds_MFA_sensitivity_ray_predictions.csv.gz'],'fixed_ray_full_panel'),
        ('old_mfa',['stage33_ds_exact_old_MFA_predictions.csv.gz'],'historical_reference'),
        ('pilot',['stage33_operator_predictions_pilot_primary_final.csv.gz',
                  'stage33_operator_predictions_pilot_primary.csv.gz'],'adaptive_pilot_resubstitution'),
    ]:
        p=next((old/'tables'/n for n in candidates if (old/'tables'/n).is_file()),None)
        if p: datasets[ds]={'files':[str(p.resolve())], 'role':role, 'sequential':False}
    require(datasets, 'No known saved predictions found; no analysis will invent model results.')
    # Classifier is retained as a descriptive overlay. Absence is explicitly marked.
    classifiers=sorted((old/'tables').glob('stage33_ds*bootstrap_source_profiles.csv'))
    panel=read(old/'tables'/'stage33_realized_core_source_manifest.csv')
    totals=panel.expected_phenotype.astype(str).str.upper().value_counts().to_dict()
    for ds,spec in datasets.items():
        spec['expected_sources_per_region'] = ({'DH':int(base.get('operator_convergence_sources_per_phenotype',4)),
                                              'VH':int(base.get('operator_convergence_sources_per_phenotype',4))}
                                              if ds=='convergence' else totals)
    tracehits=sorted(set(p.resolve() for p in Path(base['stage2_results']).rglob('complete_kpump_downsampled_traces.csv.gz')))
    c={'version':VERSION,'base_config':str(base_path),'input_results':str(old),
       'pipeline_root':str(pipe),'output_dir':str(old/run_name),
       'experimental_features':str(find_unique(base['stage2_results'],'complete_kpump_features_by_cell_sweep.csv')),
       'uncertainty_registry':str(find_unique(base['stage2_results'],'complete_uncertainty_registry.pkl')),
       'source_manifest':str(old/'tables'/'stage33_realized_core_source_manifest.csv'),
       'baseline_profiles':str(old/'tables'/'stage33_frozen_source_current_profiles.csv'),
       'classifier_profile_files':[str(p.resolve()) for p in classifiers],
       'original_signature_script':str(pipe.parent/'source_scripts'/'astro_kpump_atf_analysis.py'),
       'datasets':datasets, 'currents_na':list(CURRENTS),'experimental_conditions_independent':True,
       'experimental_traces':str(tracehits[0]) if len(tracehits)==1 else None,
       'primary_feature':SIGNATURES[0],'sensitivity_features':list(SIGNATURES[1:]),
       'bootstrap_reps':int(bootstrap_reps),'random_seed':337,'alpha':.05,
       'lanes':['strict','predictive'],'pair_pool_per_region':128,'direction_cosine_min':.98,
       'bootstrap_classifier_support':.95,'qc_candidates_per_dataset_lane_hypothesis':1,
       'model_missingness_policy':'legacy_finite_subspace_mahalanobis_with_nfeatures_report',
       'signature_status_policy':'ensemble_mean_compatibility_not_individual_cell_CI',
       'peak_three_components_required':True,'operator_geometry':{'Pkgap_factor':[.10,1.],
           'alpha_s_factor':[.30,1.], 'rho_alpha_factor':[.30,1.], 'gate_midpoint_shift_mM':[0.,50.],
           'gate_slope_factor':[.25,1.], 'gki_factor':[.001,1.]},
       'dt_ms':float(base.get('simulation_dt_ms',20.)),
       'incremental_gki_factors':[0.,1e-6,1e-5,1e-4,.001,.01,.1,1.],
       'bootstrap_signature_feature_family':'peak primary; others prespecified sensitivities, no new BH claims',
       'posthoc_extension_notice':'New planned analysis after inspecting prior outputs, not an independent confirmatory dataset.'}
    atomic_json(c,out_path)
    return c


def registry(path):
    # Read only locally trusted pipeline pickle. Never unpickle untrusted remote content.
    with Path(path).open('rb') as f: raw=pickle.load(f)
    reg={}
    for k,v in raw.items():
        if not (isinstance(k,tuple) and len(k)==3): continue
        q=condition(k[0]); r=region(k[2]); cur=int(k[1])
        reg[(q,cur,r)]=v
    for q in ('CONTROL','MFA','BARIUM'):
        for r in (('POOLED',) if q=='CONTROL' else ('DH','VH')):
            for cur in CURRENTS:
                require((q,cur,r) in reg, f'Missing covariance scope {q}/{cur}/{r}')
                e=reg[q,cur,r]
                require(tuple(e.get('feature_names',[]))==FEATURES, 'Seven-feature order must match the saved registry, not be guessed.')
                require(np.asarray(e['cov']).shape==(7,7), 'Covariance shape is not 7 x 7')
                require(np.isfinite(e['cov']).all() and np.isfinite(e['center']).all(),'Registry covariance/center invalid')
                for t in ('acceptance_threshold_primary','acceptance_threshold_cv'):
                    require(np.isfinite(e.get(t,np.nan)) and e[t]>0, f'Missing/invalid {t} for {q}/{cur}/{r}')
    return reg


def source_panel(path):
    d=read(path)
    sid=resolve_columns(d,['source_configuration_id','configuration_id'],'source ID')
    r=resolve_columns(d,['expected_phenotype'],'fixed phenotype')
    require(d[sid].notna().all(), 'Source identifiers must not be missing.')
    d['sid']=d[sid].astype(str);d['r']=d[r].map(region)
    require(not d.sid.duplicated().any(), 'Source IDs not unique')
    require(set(d.r)=={'DH','VH'}, 'Both strict phenotypes must be present')
    require('intrinsic_parameter_hash' in d and d.intrinsic_parameter_hash.notna().all() and not d.intrinsic_parameter_hash.duplicated().any(), 'Intrinsic hashes missing or duplicated')
    require((d.coverage_tier=='CORE_6_OF_6').all(), 'Non-Core rows in primary panel')
    for flag in ['physical_pass_all_currents','profile_gate_policy_pass','profile_mechanism_consistent','profile_structural_all_six']:
        require(flag in d, f'Source eligibility flag missing: {flag}')
        require(bools(d[flag]).all(), f'Non-strict source in primary manifest: {flag}')
    return d


def baseline(path, sources):
    raw=read(path);d=pd.DataFrame(index=raw.index)
    d['sid']=raw[resolve_columns(raw,['source_configuration_id','configuration_id'],'baseline source ID')].astype(str)
    d['current']=current_values(raw[resolve_columns(raw,['target_current_na','current_na'],'baseline current')])
    d=d.loc[d.sid.isin(sources.sid)].copy();raw=raw.loc[d.index]
    d['r']=d.sid.map(sources.set_index('sid').r)
    require(not d.duplicated(['sid','current']).any(),'Duplicate frozen source/current baseline profiles')
    require(d.current.isin(CURRENTS).all(),'Unexpected baseline current')
    require(set(d.sid)==set(sources.sid) and d.groupby('sid').current.nunique().eq(6).all(),'Incomplete frozen baseline profiles')
    for f in set(FEATURES+SIGNATURES): d[f]=feature(raw,f,required=f==SIGNATURES[0])
    require(np.isfinite(d[SIGNATURES[0]]).all(),'Frozen CONTROL peak feature missing; do not substitute a different numerical baseline.')
    for f in ('Kbath_middle_mM','epsilon_effective_stim'):
        require(f in raw, f'Frozen external stimulation coordinate missing: {f}')
        d[f]=pd.to_numeric(raw[f],errors='raise')
    return d


def normalize_predictions(raw, sources, dataset):
    d=pd.DataFrame(index=raw.index)
    sid=resolve_columns(raw,['source_configuration_id','configuration_id'],'prediction source ID')
    d['sid']=raw[sid].astype(str)
    require(d.sid.isin(sources.sid).all(),f'{dataset}: prediction contains sources outside the strict panel')
    d['r']=d.sid.map(sources.set_index('sid').r)
    if 'expected_phenotype' in raw:
        require(raw.expected_phenotype.map(region).eq(d.r).all(),'Prediction phenotype differs from frozen source registry')
    d['current']=current_values(raw[resolve_columns(raw,['target_current_na','current_na'],'current')])
    require(d.current.isin(CURRENTS).all(),'Unexpected prediction current')
    d['q']=raw[resolve_columns(raw,['target_condition','condition'],'target condition')].map(condition)
    require(d.q.isin(['MFA','BARIUM']).all(),'Prediction table must contain drug endpoints only')
    d['family']=raw[resolve_columns(raw,['operator_family'],'operator family')].astype(str)
    d['point']=raw[resolve_columns(raw,['operator_point_id'],'operator point ID')].astype(str)
    d['dataset']=dataset
    # Point key never pools different Monte-Carlo scrambles unless their IDs actually agree.
    d['key']=[hashlib.sha256(f'{dataset}|{q}|{fam}|{pt}'.encode()).hexdigest()[:24]
              for q,fam,pt in zip(d.q,d.family,d.point)]
    require('simulation_ok' in raw, 'simulation_ok must be recorded; do not assume success.')
    d['simulation_ok']=bools(raw.simulation_ok)
    require('physical_sanity_pass' in raw or not d.simulation_ok.any(),
            'physical_sanity_pass is missing on successful rows; no fabricated physical acceptance.')
    d['physical']=bools(raw.get('physical_sanity_pass',pd.Series(False,index=raw.index))) & d.simulation_ok
    for f in set(FEATURES+SIGNATURES):d[f]=feature(raw,f,required=f in FEATURES)
    for param in PARAMS:
        # Inactive coordinates are identity by definition, active ones must exist.
        active=('Pkgap' in str(d.family.iloc[0]) and param=='Pkgap_factor')
        active |= any(tag in ' '.join(d.family) for tag in {'alpha_s_factor':['alphaS'],'rho_alpha_factor':['rhoAlpha'],
                      'gate_midpoint_shift_mM':['T50'],'gate_slope_factor':['kappa'],'gki_factor':['gki']}.get(param,[]))
        if param not in raw:
            require(not active, f'Missing active operator coordinate {param}')
            d[param]=DEFAULTS[param]
        else: d[param]=pd.to_numeric(raw[param],errors='raise')
        require(np.isfinite(d[param]).all(), f'Nonfinite operator coordinate {param}')
    for name in ['lambda','lambda_value','sensitivity_lambda','operator_lambda']:
        if name in raw: d['lambda']=pd.to_numeric(raw[name],errors='coerce');break
    for name in ['expected_region_normalized_distance','expected_region_accepted']:
        if name in raw:d['legacy_'+name]=raw[name]
    return d


def preflight(c, config_path, root):
    src=source_panel(Path(c['source_manifest']));b=baseline(Path(c['baseline_profiles']),src)
    exp=normalized_experimental(read(Path(c['experimental_features'])))
    reg=registry(Path(c['uncertainty_registry']))
    inputs=[('base_config',c['base_config']),('experiment',c['experimental_features']),('registry',c['uncertainty_registry']),
            ('sources',c['source_manifest']),('baseline',c['baseline_profiles'])]
    script=Path(c['original_signature_script'])
    if script.is_file():
        code=script.read_text(errors='replace')
        for token in ['fit_numeric_sweep_gee_feature','C(region) * C(condition) * sweep_num_c','Exchangeable','_slope_contrast_vector']:
            require(token in code, f'Original statistical script does not match expected definition: {token}')
        inputs.append(('original_source_script',script))
    schemas=[]
    for ds,spec in c['datasets'].items():
        require(spec['files'],f'Empty dataset {ds}')
        require(len(set(spec['files']))==len(spec['files']),f'Duplicate input paths: {ds}')
        for path in spec['files']:
            p=Path(path);require(p.is_file(),f'Missing {p}')
            raw=read(p,nrows=12);norm=normalize_predictions(raw,src,ds)
            schemas.append({'dataset':ds,'path':str(p),'n_columns':len(raw.columns),
                            'physical_flag': 'physical_sanity_pass' in raw,
                            **{f:f in raw or f'V_{f}' in raw for f in SIGNATURES}})
            inputs.append((f'predictions:{ds}',p))
    if c.get('experimental_traces'):
        require(Path(c['experimental_traces']).is_file(),'Experimental trace table is missing')
        inputs.append(('experimental_traces',c['experimental_traces']))
    for mod in ['stage33/runtime.py','stage31/model_variant.py','astrodeg/model.py','astrodeg/metrics.py','stage3/coordinates.py']:
        m=Path(c['pipeline_root'])/mod
        if m.is_file():inputs.append(('simulation_code',m))
    for p in c['classifier_profile_files']:
        require(Path(p).is_file(),f'Classifier file missing: {p}');inputs.append(('classifier',p))
    root.mkdir(parents=True,exist_ok=True)
    freeze_contract(c,config_path,root,inputs)
    csv(pd.DataFrame(schemas),root/'input_schema_inventory.csv')
    csv(b,root/'baseline_canonical.csv.gz')
    csv(src,root/'sources_frozen.csv')
    csv(exp.groupby(['q','r']).agg(n_cells=('cell','nunique'),n_rows=('cell','size')).reset_index(),root/'experimental_group_counts.csv')
    missing=[]
    for f in SIGNATURES:
        for (q,r),g in exp.groupby(['q','r']):
            missing.append({'feature':f,'condition':q,'region':r,'n_rows':len(g),
                            'n_missing':int(g[f].isna().sum()),'n_cells_with_finite':g.loc[g[f].notna(),'cell'].nunique()})
    csv(pd.DataFrame(missing),root/'experimental_missingness.csv')
    radii=[]
    for (q,cur,r),e in reg.items():
        radii.append({'condition':q,'current_na':cur,'region':r,'strict_radius':e['acceptance_threshold_primary'],
                      'predictive_radius':e['acceptance_threshold_cv'],
                      'predictive_contains_strict':e['acceptance_threshold_cv']>=e['acceptance_threshold_primary']})
    csv(pd.DataFrame(radii),root/'acceptance_radii.csv')
    return {'stage':'preflight','status':'PASS','n_primary_sources':len(src),'phenotypes':src.r.value_counts().to_dict(),
            'baseline_rows':len(b),'datasets':{k:len(v['files']) for k,v in c['datasets'].items()},
            'source_statistics_script_verified':script.is_file(),
            'n_inputs_hashed':len(inputs),'output_dir':str(root)}
