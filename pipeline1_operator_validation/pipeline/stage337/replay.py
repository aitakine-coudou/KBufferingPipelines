from __future__ import annotations

import importlib
import json
import signal
from contextlib import contextmanager
from pathlib import Path
import numpy as np
import pandas as pd

from .common import *
from .inputs import source_panel, baseline, registry, normalize_predictions
from .scoring import profiles, point_regions, acceptance
from .hypotheses import evaluate_pairs,pairs_for_points,target_map,rank


def installed_runtime():
    try: m=importlib.import_module('stage33.runtime')
    except Exception as e:raise ContractError(f'Cannot load installed stage33.runtime: {e}') from e
    for name in ('simulate_metrics','set_stimulation','apply_effective_operator'):
        require(callable(getattr(m,name,None)),f'Installed runtime lacks {name}')
    return m


@contextmanager
def deadline(seconds=120):
    old=signal.getsignal(signal.SIGALRM)
    def timeout(*_):raise TimeoutError(f'Simulation exceeded {seconds} seconds')
    signal.signal(signal.SIGALRM,timeout);signal.alarm(seconds)
    try:yield
    finally:signal.alarm(0);signal.signal(signal.SIGALRM,old)


def locked_candidate(root,candidate_id):
    check_seal(root,'hypotheses')
    c=read(root/'candidate_registry.csv.gz')
    match=c.loc[c.candidate_id.eq(candidate_id)]
    require(len(match)==1,'Candidate ID not unique or absent in new acceptance-first registry')
    return match.iloc[0]


def operator_maps(candidate):
    return {r:{p:float(candidate[f'{r}_{p}']) for p in PARAMS} for r in ('DH','VH')}


def lock_mfa(cfg,root,candidate_id):
    c=locked_candidate(root,candidate_id)
    require(c.DH_q=='MFA' and c.VH_q=='MFA','Sequential lock requires an MFA mapping.')
    mapping=operator_maps(c)
    require(all(abs(mapping[r]['gki_factor']-1)<1e-12 for r in mapping),'MFA stage must not change gKir before incremental barium.')
    payload={'version':VERSION,'candidate_id':candidate_id,'lane':c.lane,
             'hypothesis':c.hypothesis,'dataset':c.dataset,'mapping':mapping,
             'families':{'DH':c.DH_family,'VH':c.VH_family},
             'point_ids':{'DH':c.DH_point,'VH':c.VH_point},
             'input_candidate_registry_sha256':sha(root/'candidate_registry.csv.gz'),
             'source_manifest_sha256':sha(Path(cfg['source_manifest'])),
             'stimulation_profiles_sha256':sha(Path(cfg['baseline_profiles'])),
             'interpretation':'Frozen DIAGNOSTIC MFA mapping; not automatically validated or signature-compatible.',
             'new_operator_selection_allowed_after_barium':False}
    p=root/'locked_MFA.json'
    if p.exists():require(json.loads(p.read_text())==payload,'MFA already locked differently. Use a new versioned run, not a replacement.')
    else:atomic_json(payload,p)
    return {'stage':'lock-mfa','status':'LOCKED_DIAGNOSTIC_MAPPING','candidate_id':candidate_id,
            'peak_signature_compatible':bool(c.peak_compatible),'balanced_6of6_fraction':c.balanced_ge6}


def simulate_one(runtime, source, stim, op, condition_name, cfg, *, after=None):
    params=runtime.set_stimulation(source,float(stim.Kbath_middle_mM),float(stim.epsilon_effective_stim))
    params=runtime.apply_effective_operator(params,op)
    if after is not None:
        params=runtime.apply_effective_operator(params,{'gki_factor':float(after)})
    with deadline():sim,metrics=runtime.simulate_metrics(params,condition_name,int(stim.current),float(cfg['dt_ms']))
    require(isinstance(metrics,dict),'Runtime metrics are not a dictionary')
    return sim,metrics


def _trace_table(sim,metrics,sid,r,q,cur,point):
    d=sim['details'];require('t_s' in d and 'V' in d,'Unexpected runtime trajectory schema')
    baseline_v=metrics.get('V_baseline_mV',metrics.get('baseline_mV',np.nan))
    onset=metrics.get('onset_s',np.nan)
    require(np.isfinite(baseline_v) and np.isfinite(onset),'Need recorded baseline voltage and onset for honest trace alignment')
    return pd.DataFrame({'sid':sid,'r':r,'q':q,'current':cur,'point':point,
                         't_s':d['t_s'],'V_mV':d['V'],'relative_t_s':np.asarray(d['t_s'])-onset,
                         'depolarization_mV':np.asarray(d['V'])-baseline_v})


def trace_audit(cfg,root,candidate_id,resume=False):
    c=locked_candidate(root,candidate_id);maps=operator_maps(c);rt=installed_runtime()
    src=source_panel(Path(cfg['source_manifest']));b=baseline(Path(cfg['baseline_profiles']),src)
    rows=read(root/'finalist_current_rows.csv.gz')
    rows=rows.loc[rows.candidate_id.eq(candidate_id)]
    require(len(rows)>0,'Build review first so every reference prediction is explicitly available.')
    cache=root/'trace_audit'/candidate_id;cache.mkdir(parents=True,exist_ok=True)
    comparisons=[];traces=[];errors=[]
    for _,s in src.loc[src.sid.isin(rows.sid)].iterrows():
        for _,st in b.loc[b.sid.eq(s.sid)].iterrows():
            ref=rows.loc[rows.sid.eq(s.sid)&rows.current.eq(st.current)]
            require(len(ref)==1,'Missing/duplicate reference trajectory')
            for q,op in [('CONTROL',DEFAULTS),(ref.q.iloc[0],maps[s.r])]:
                token=hashlib.sha256(f'{s.sid}|{st.current}|{q}'.encode()).hexdigest()[:20]
                tp=cache/(token+'.csv.gz');mp=cache/(token+'.json')
                if resume and tp.exists() and mp.exists():
                    md=json.loads(mp.read_text());t=read(tp)
                else:
                    try:
                        sim,md=simulate_one(rt,s.to_dict(),st,op,q,cfg)
                        t=_trace_table(sim,md,s.sid,s.r,q,int(st.current),ref.point.iloc[0])
                        csv(t,tp);atomic_json(md,mp)
                    except Exception as e:
                        errors.append({'sid':s.sid,'current':int(st.current),'condition':q,'error':f'{type(e).__name__}: {e}'});continue
                traces.append(t)
                new=feature(pd.DataFrame([md]),SIGNATURES[0],required=True).iloc[0]
                old=st[SIGNATURES[0]] if q=='CONTROL' else ref[SIGNATURES[0]].iloc[0]
                comparisons.append({'sid':s.sid,'current':int(st.current),'q':q,'peak_original':old,'peak_replay':new,
                                    'absolute_difference':abs(new-old),'numerically_reproduced':bool(np.isclose(new,old,rtol=1e-5,atol=1e-6))})
    require(traces,'No valid replay trajectories')
    csv(pd.concat(traces,ignore_index=True),cache/'model_trajectories.csv.gz')
    csv(pd.DataFrame(comparisons),cache/'replay_comparison.csv')
    atomic_json(errors,cache/'simulation_errors.json')
    plot_trace_overlay(cfg,root,cache,candidate_id)
    return {'stage':'trace-audit','status':'REPLAY_MISMATCH_REVIEW_REQUIRED' if errors or not pd.DataFrame(comparisons).numerically_reproduced.all() else 'REPLAY_COMPLETE_VISUAL_REVIEW_REQUIRED',
            'candidate_id':candidate_id,'n_condition_source_current_replays':len(comparisons),'n_errors':len(errors),
            'old_metrics_not_overwritten':True}


def plot_trace_overlay(cfg,root,cache,candidate_id):
    from .review import savefig
    import matplotlib.pyplot as plt
    model=read(cache/'model_trajectories.csv.gz')
    exp=read(root/'experimental_cells.csv.gz')
    table=cfg.get('experimental_traces');raw=read(Path(table)) if table else pd.DataFrame()
    if len(raw):
        raw['q']=raw[resolve_columns(raw,['condition'],'trace condition')].map(condition)
        raw['r']=raw[resolve_columns(raw,['region'],'trace region')].map(region)
        raw['cell']=raw[resolve_columns(raw,['cell_id','file_id','file'],'trace cell')].astype(str)
        raw['current']=pd.to_numeric(raw[resolve_columns(raw,['current_na'],'trace current')]).astype(int)
        vcol=resolve_columns(raw,['Vm_mV','V_mV'],'experimental voltage')
        meta=exp[['q','r','cell','current','baseline_mV','stim_onset_s']]
        raw=raw.merge(meta,on=['q','r','cell','current'],how='left',validate='many_to_one')
        require(raw[['baseline_mV','stim_onset_s']].notna().all().all(),'Cannot align experimental traces to recorded baseline/onset')
        raw['relative_t_s']=pd.to_numeric(raw.t_s)-raw.stim_onset_s
        raw['depolarization_mV']=pd.to_numeric(raw[vcol])-raw.baseline_mV
    for (sid,q),g in model.groupby(['sid','q']):
        r=g.r.iloc[0];fig,axs=plt.subplots(2,3,figsize=(12,7))
        for cur,ax in zip(CURRENTS,axs.flat):
            if len(raw):
                e=raw.loc[raw.q.eq(q)&raw.r.eq(r)&raw.current.eq(cur)]
                for _,cell in e.groupby('cell'):ax.plot(cell.relative_t_s,cell.depolarization_mV,alpha=.2,linewidth=.7)
            m=g.loc[g.current.eq(cur)];ax.plot(m.relative_t_s,m.depolarization_mV,linewidth=1.8,label='Model')
            ax.set_title(f'{cur} nA');ax.set_xlabel('Time relative to stimulation onset (s)');ax.set_ylabel('Baseline-relative mV')
        fig.suptitle(f'{q}-{r} | {sid}\nIndependent experimental cells (faint); no individual before/after pairing')
        p=cache/'figures'/f'{hashlib.sha256(sid.encode()).hexdigest()[:12]}_{q}.png';savefig(fig,p)


def sequential(cfg,root,resume=False):
    lockpath=root/'locked_MFA.json';require(lockpath.is_file(),'Lock one MFA candidate before sequential analysis.')
    lock=json.loads(lockpath.read_text())
    require(lock['input_candidate_registry_sha256']==sha(root/'candidate_registry.csv.gz'),'Candidate registry changed after MFA lock.')
    require(lock['stimulation_profiles_sha256']==sha(Path(cfg['baseline_profiles'])),'Stimulation changed after lock.')
    rt=installed_runtime();src=source_panel(Path(cfg['source_manifest']));b=baseline(Path(cfg['baseline_profiles']),src)
    cache=root/'sequential_cache';cache.mkdir(exist_ok=True)
    rows=[];errors=[]
    for _,s in src.iterrows():
        op=lock['mapping'][s.r];family=lock['families'][s.r]
        for _,st in b.loc[b.sid.eq(s.sid)].iterrows():
            for q,gamma in [('MFA',None)]+[('BARIUM',float(x)) for x in cfg['incremental_gki_factors']]:
                point=f'locked_MFA__{s.r}' if q=='MFA' else f'locked_MFA_then_Ba_{gamma:.12g}__{s.r}'
                token=hashlib.sha256(f'{lock["candidate_id"]}|{s.sid}|{st.current}|{point}'.encode()).hexdigest()[:24]
                cp=cache/(token+'.json')
                total={**op,'gki_factor':op['gki_factor']*(gamma if gamma is not None else 1.)}
                r={'source_configuration_id':s.sid,'expected_phenotype':s.r,'target_current_na':int(st.current),
                   'target_condition':q,'operator_family':family,'operator_point_id':point,
                   'incremental_gki_factor':gamma if gamma is not None else 1.,**total}
                if resume and cp.exists():r=json.loads(cp.read_text())
                else:
                    try:
                        _,metrics=simulate_one(rt,s.to_dict(),st,op,q,cfg,after=gamma)
                        r.update(metrics);r['simulation_ok']=True
                    except Exception as e:
                        r.update({'simulation_ok':False,'physical_sanity_pass':False,'error':f'{type(e).__name__}: {e}'})
                        errors.append(r)
                    atomic_json(r,cp)
                rows.append(r)
        print('  Sequential audit source',s.sid,flush=True)
    raw=pd.DataFrame(rows);csv(raw,root/'sequential_predictions.csv.gz')
    reg=registry(Path(cfg['uncertainty_registry']));d=acceptance(normalize_predictions(raw,src,'locked_sequential'),reg)
    p,enriched=profiles(d,b);pts=point_regions(p)
    csv(p,root/'sequential_source_profiles.csv');csv(enriched,root/'sequential_current_rows.csv.gz')
    targets=target_map(root);joint=json.loads((root/'experimental_multivariate_sensitivity.json').read_text())
    results=[];increments=[];identity=[];joint_rows=[]
    for gamma in cfg['incremental_gki_factors']:
        names={r:f'locked_MFA_then_Ba_{float(gamma):.12g}__{r}' for r in ['DH','VH']}
        g=pts.loc[pts.point.isin(names.values())].copy()
        require(len(g)==2,'Expected one DH and one VH summary per incremental gKir factor.')
        mid=pts.loc[pts.q.eq('MFA')]
        inc=g.copy()
        for r in ['DH','VH']:
            m=mid.loc[mid.r.eq(r)].iloc[0]
            for f in SIGNATURES:
                # Delta(B-C) - Delta(M-C) = Delta(B-M), from the SAME model sources.
                inc.loc[inc.r.eq(r),'delta_'+f]=g.loc[g.r.eq(r),'delta_'+f]-float(m['delta_'+f])
        for lane in cfg['lanes']:
            total=evaluate_pairs(pairs_for_points(g.loc[g.r.eq('DH')],g.loc[g.r.eq('VH')]),targets,lane,'CONTROL_to_BARIUM',joint)
            add=evaluate_pairs(pairs_for_points(inc.loc[inc.r.eq('DH')],inc.loc[inc.r.eq('VH')]),targets,lane,'MFA_to_BARIUM',joint)
            total['incremental_gki_factor']=gamma;add['incremental_gki_factor']=gamma
            results.append(total);increments.append(add)
        # Per-source same-current acceptance of both MFA and final Barium, not just final state.
        finals=d.loc[d.point.isin(names.values())]
        mids=d.loc[d.q.eq('MFA')]
        z=finals.merge(mids[['sid','current','expected_strict','expected_predictive']],on=['sid','current'],suffixes=('','__M'),validate='one_to_one')
        for (sid,r),sg in z.groupby(['sid','r']):
            joint_rows.append({'incremental_gki_factor':gamma,'sid':sid,'phenotype':r,
                               'strict_sequential_count':int((sg.expected_strict&sg.expected_strict__M).sum()),
                               'predictive_sequential_count':int((sg.expected_predictive&sg.expected_predictive__M).sum())})
        # Algebra is audited at each source and feature using endpoint feature values.
        for _,s in src.iterrows():
            bb=b.loc[b.sid.eq(s.sid)].sort_values('current')
            mm=d.loc[d.sid.eq(s.sid)&d.q.eq('MFA')].sort_values('current')
            ff=finals.loc[finals.sid.eq(s.sid)].sort_values('current')
            for f in SIGNATURES:
                a=ff[f].to_numpy();m=mm[f].to_numpy();cc=bb[f].to_numpy();mask=np.isfinite(a)&np.isfinite(m)&np.isfinite(cc)
                error=float(np.max(np.abs((a[mask]-cc[mask])-((m[mask]-cc[mask])+(a[mask]-m[mask]))))) if mask.any() else np.nan
                identity.append({'sid':s.sid,'feature':f,'incremental_gki_factor':gamma,'n_finite':int(mask.sum()),'contrast_identity_error':error})
    csv(pd.concat(results,ignore_index=True),root/'sequential_TOTAL_CONTROL_to_BARIUM.csv')
    csv(pd.concat(increments,ignore_index=True),root/'sequential_INCREMENTAL_MFA_to_BARIUM.csv')
    csv(pd.DataFrame(joint_rows),root/'sequential_joint_acceptance.csv')
    csv(pd.DataFrame(identity),root/'sequential_contrast_identity_audit.csv')
    atomic_json(errors,root/'sequential_errors.json')
    return {'stage':'sequential','status':'COMPLETED_WITH_FAILURES' if not bools(raw.simulation_ok).all() else 'PASS',
            'n_predictions':len(raw),'n_sources':len(src),'final_signature_reference':'CONTROL_to_BARIUM',
            'incremental_reference':'MFA_to_BARIUM_SECONDARY','pharmacology_implementation':'parameter-operator composition, not simulated longitudinal drug application in one continuous trace'}
