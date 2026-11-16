from __future__ import annotations

import json
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

from .common import *
from .inputs import registry, source_panel, baseline, normalize_predictions
from .scoring import acceptance, load_profiles_for_keys


def classifier_rows(cfg):
    """Optional exact-key adapter. Classifier evidence cannot select an operator."""
    frames=[];audit=[]
    for path in cfg['classifier_profile_files']:
        d=read(Path(path));mapping={}
        aliases={'sid':['source_configuration_id','source_id','sid'],
                 'point':['operator_point_id','point_id'], 'q':['target_condition','condition'],
                 'classifier':['classifier'], 'weighting':['profile_weighting'],
                 'prob':['bootstrap_expected_region_probability','expected_region_probability'],
                 'q05':['bootstrap_profile_margin_q05','bootstrap_margin_q05'],
                 'abstain':['bootstrap_profile_abstain','profile_abstain']}
        for k,v in aliases.items():mapping[k]=resolve_columns(d,v,k,required=False)
        mandatory=['sid','point','q','classifier','prob','q05','abstain']
        if any(mapping[k] is None for k in mandatory):
            audit.append({'path':path,'status':'SCHEMA_NOT_EVALUABLE','mapping':mapping});continue
        x=pd.DataFrame({k:d[col] for k,col in mapping.items() if col is not None})
        x.q=x.q.map(condition);x['sid']=x.sid.astype(str);x['point']=x.point.astype(str)
        x.classifier=x.classifier.astype(str).str.upper().str.replace('SHRINKAGE_','',regex=False)
        if 'weighting' in x:
            equal=x.weighting.astype(str).str.lower().isin(['equal','equal_current','equal_currents','equal_profile'])
            # Unknown weighting is never silently selected as the primary classifier.
            x=x.loc[equal].copy()
        x['prob']=pd.to_numeric(x.prob,errors='coerce');x['q05']=pd.to_numeric(x.q05,errors='coerce');x['abstain']=bools(x.abstain)
        frames.append(x);audit.append({'path':path,'status':'AVAILABLE','n_equal_weight_rows':len(x),'mapping':mapping})
    return (pd.concat(frames,ignore_index=True) if frames else pd.DataFrame()),audit


def attach_classifier(cfg, rows):
    cl,audit=classifier_rows(cfg);out=[]
    for _,r in rows.iterrows():
        record=r.to_dict()
        for classifier in ['LDA','QDA']:
            matches=cl.loc[cl.sid.eq(r.sid)&cl.point.eq(r.point)&cl.q.eq(r.q)&cl.classifier.eq(classifier)] if len(cl) else pd.DataFrame()
            unique=matches[['prob','q05','abstain']].drop_duplicates() if len(matches) else matches
            if len(unique)!=1:
                record[f'{classifier}_status']='NOT_AVAILABLE' if len(unique)==0 else 'AMBIGUOUS_DUPLICATE'
                record[f'{classifier}_supported']=False;continue
            v=unique.iloc[0]
            good=bool(v.prob>=cfg['bootstrap_classifier_support'] and v.q05>0 and not v.abstain)
            record[f'{classifier}_status']='SUPPORTED' if good else 'NOT_STRONGLY_SUPPORTED'
            record[f'{classifier}_supported']=good;record[f'{classifier}_probability']=v.prob
        record['regional_super_match']=bool(record.get('LDA_supported',False) and r.source_6of6 and r.cohort_peak_signature_compatible)
        record['both_classifiers_super_match']=bool(record['regional_super_match'] and record.get('QDA_supported',False))
        record['classifier_influenced_primary_acceptance']=False
        out.append(record)
    return pd.DataFrame(out),audit


def selected_current_rows(cfg,root,choices):
    """Retrieve every source/current for each finalist, not only favourable rows."""
    sources=source_panel(Path(cfg['source_manifest']));reg=registry(Path(cfg['uncertainty_registry']))
    outputs=[]
    for ds,cg in choices.groupby('dataset'):
        desired=set(cg.DH_key)|set(cg.VH_key)
        allraw=[]
        for path in cfg['datasets'][ds]['files']:
            raw=read(Path(path));d=normalize_predictions(raw,sources,ds)
            d=d.loc[d.key.isin(desired)].copy()
            if len(d):allraw.append(acceptance(d,reg))
        require(allraw,f'No raw finalists found for {ds}')
        data=pd.concat(allraw,ignore_index=True)
        for _,c in cg.iterrows():
            a=data.loc[(data.r.eq('DH')&data.key.eq(c.DH_key))|(data.r.eq('VH')&data.key.eq(c.VH_key))].copy()
            a['candidate_id']=c.candidate_id;a['lane']=c.lane;a['hypothesis']=c.hypothesis
            a['cohort_peak_signature_compatible']=c.peak_compatible
            outputs.append(a)
    return pd.concat(outputs,ignore_index=True) if outputs else pd.DataFrame()


def savefig(fig,path):
    path.parent.mkdir(parents=True,exist_ok=True);fig.tight_layout();fig.savefig(path,dpi=145,bbox_inches='tight');plt.close(fig)


def build_review(cfg,root):
    check_seal(root,'experiment');check_seal(root,'hypotheses')
    choices=pd.concat([read(root/'hypothesis_summary.csv'),read(root/'signature_compatible_alternatives.csv')],ignore_index=True).drop_duplicates('candidate_id')
    current=selected_current_rows(cfg,root,choices)
    return render_review_rows(cfg,root,current,choices,data_root=root)


def render_review_rows(cfg,root,current,choices,*,data_root):
    root.mkdir(parents=True,exist_ok=True)
    csv(current,root/'finalist_current_rows.csv.gz')
    exp=read(data_root/'experimental_cells.csv.gz');targets=read(data_root/'experimental_signature_targets.csv')
    reg=registry(Path(cfg['uncertainty_registry']));base=read(data_root/'baseline_canonical.csv.gz')
    tasks=[];file_manifest=[]; rendered={}
    for (candidate,sid),g in current.groupby(['candidate_id','sid']):
        g=g.sort_values('current');require(len(g)==6,'QC requires complete current profile')
        r=g.r.iloc[0];q=g.q.iloc[0];lane=g.lane.iloc[0]
        e=exp.loc[exp.q.eq(q)&exp.r.eq(r)];b=base.loc[base.sid.eq(sid)].sort_values('current')
        plotkey=hashlib.sha256(f'{g.dataset.iloc[0]}|{g.key.iloc[0]}|{sid}'.encode()).hexdigest()[:24]
        if plotkey not in rendered:
            fig,axes=plt.subplots(3,3,figsize=(14,10))
            for f,ax in zip(FEATURES,axes.flat):
                for cell,cells in e.groupby('cell'):ax.plot(cells.current,cells[f],alpha=.25,linewidth=.8)
                centers=[];strict=[];predictive=[]
                j=FEATURES.index(f)
                for cur in CURRENTS:
                    en=reg[q,cur,r];centers.append(float(en['center'][j]));sd=np.sqrt(en['cov'][j,j])
                    strict.append(sd*en['acceptance_threshold_primary']);predictive.append(sd*en['acceptance_threshold_cv'])
                m=np.array(centers);s=np.array(strict);p=np.array(predictive)
                ax.fill_between(CURRENTS,m-p,m+p,alpha=.09,label='Predictive ellipsoid projection')
                ax.fill_between(CURRENTS,m-s,m+s,alpha=.16,label='Strict ellipsoid projection')
                ax.plot(CURRENTS,m,'--',label='Experimental center')
                ax.plot(g.current,g[f],marker='o',linewidth=1.8,label='Model endpoint')
                ax.set_title(f,fontsize=9);ax.set_xlabel('Current (nA)')
                missing=g[f].isna()
                if missing.any():ax.text(.02,.96,'Missing feature values: not fabricated',transform=ax.transAxes,va='top',fontsize=7)
            # Within-source model shift compared to INDEPENDENT experimental group means.
            f=SIGNATURES[0];ax=axes.flat[7]
            ec=exp.loc[exp.q.eq('CONTROL')&exp.r.eq(r)].groupby('current')[f].mean()
            em=e.groupby('current')[f].mean()
            ax.plot(CURRENTS,(em-ec).reindex(CURRENTS),marker='s',label='Independent-group mean contrast')
            ax.plot(g.current,g[f].to_numpy()-b[f].to_numpy(),marker='o',label='Model within-source contrast')
            ax.set_title('Peak change relative to CONTROL');ax.set_xlabel('Current (nA)');ax.set_ylabel('mV');ax.legend(fontsize=7)
            ax=axes.flat[8];ax.axis('off')
            text=(f'{r} | {q}\nsource {sid}\noperator {g.point.iloc[0]}\n'
                  f'Strict: {int(g.expected_strict.sum())}/6\nPredictive: {int(g.expected_predictive.sum())}/6\n'
                  f'Predictive-only currents: {int(g.predictive_only.sum())}\n'
                  'Cohort signature is reported separately in the evidence table.\n'
                  'Faint curves: independent experimental cells.\n'
                  'Shading: coordinate projections of ellipsoids,\nNOT simultaneous 7-D acceptance bands.\n'
                  'Missing feature values are flagged.\n'
                  'No experimental before/after cell pairing.')
            ax.text(0,1,text,va='top',fontsize=8)
            axes.flat[0].legend(fontsize=6,loc='best')
            fig.suptitle(f'{q}-{r} | {sid} | {g.family.iloc[0]} | {g.point.iloc[0]}',fontsize=10)
            filename=f'{plotkey}.png';p=root/'figures'/'source_qc'/filename
            savefig(fig,p);file_manifest.append({'path':str(p),'sha256':sha(p)})
            rendered[plotkey]=p
        else:
            p=rendered[plotkey]
        accepted=g[f'expected_{lane}'];p_only=int(g.predictive_only.sum())
        tasks.append({'candidate_id':candidate,'dataset':g.dataset.iloc[0],'sid':sid,'r':r,'q':q,
                      'point':g.point.iloc[0],'lane':lane,'strict_n':int(g.expected_strict.sum()),
                      'predictive_n':int(g.expected_predictive.sum()),'source_6of6':bool(accepted.all()),
                      'cohort_peak_signature_compatible':bool(g.cohort_peak_signature_compatible.iloc[0]),
                      'predictive_only_currents':p_only,'min_nfeatures':int(g.expected_nfeatures.min()),
                      'qc_required':bool(p_only>0 or g.expected_nfeatures.min()<7),
                      'feature_figure':str(p),'feature_figure_sha256':sha(p),
                      'visual_decision':'PENDING','reviewer':'','reason':'','trace_review':'NOT_RUN'})
    tasks=pd.DataFrame(tasks)
    enriched,claudit=attach_classifier(cfg,tasks)
    csv(enriched,root/'finalist_source_evidence.csv')
    atomic_json(claudit,root/'classifier_adapter_audit.json')
    # Template never overwritten after manual review.
    template=root/'visual_review_decisions.csv'
    if not template.exists(): csv(tasks,template)
    csv(pd.DataFrame(file_manifest),root/'figure_manifest.csv')
    # Compact signature plot uses all three components (peak only primary).
    for (ds,q,lane),g in choices.groupby(['dataset','DH_q','lane']):
        g=g.sort_values('hypothesis');fig,axs=plt.subplots(1,3,figsize=(14,4))
        target='CONTROL_to_'+q
        for ax,comp in zip(axs,['delta_DH','delta_VH','delta_DH_minus_VH']):
            t=targets.loc[targets.contrast.eq(target)&targets.feature.eq(SIGNATURES[0])&targets.component.eq(comp)]
            if len(t) and t.status.iloc[0]=='AVAILABLE':
                t=t.iloc[0];ax.axhspan(t.bootstrap_ci_low,t.bootstrap_ci_high,alpha=.15,label='Experimental cell-bootstrap mean CI')
                ax.axhline(t.estimate,linestyle='--')
            ax.scatter(np.arange(len(g)),g['peak_'+comp]);ax.set_xticks(np.arange(len(g)),g.hypothesis,rotation=60,ha='right',fontsize=7)
            ax.set_title(comp);ax.set_ylabel('mV / sweep');ax.legend(fontsize=6)
        fig.suptitle(f'{ds} | {q} | {lane}: peak population contrasts (not individual-cell intervals)')
        p=root/'figures'/f'signature_{ds}_{q}_{lane}.png';savefig(fig,p)
        file_manifest.append({'path':str(p),'sha256':sha(p)})
    csv(pd.DataFrame(file_manifest),root/'figure_manifest.csv')
    return {'stage':'review','status':'REVIEW_REQUIRED','n_source_figures':len(tasks),'n_predictive_only_reviews':int(tasks.qc_required.sum()),
            'classifier_inputs_kept':len(cfg['classifier_profile_files']),
            'accepted_overlap_is_pass':True,'manual_review_template':str(template)}


def finalize_visual_review(root,decisions_path):
    evidence=read(root/'finalist_source_evidence.csv');dec=read(Path(decisions_path)).fillna('')
    keys=['candidate_id','sid']
    require(not dec.duplicated(keys).any(),'Duplicate visual review decisions')
    for col in ['visual_decision','reviewer','reason','feature_figure_sha256']:
        require(col in dec,f'Missing review field {col}')
    keep=dec[keys+['visual_decision','reviewer','reason','feature_figure_sha256']]
    out=evidence.drop(columns=['visual_decision','reviewer','reason']).merge(keep,on=keys,how='left',suffixes=('','__review'),validate='one_to_one')
    require(out['feature_figure_sha256'].eq(out['feature_figure_sha256__review']).all(),'Reviews refer to different figure versions.')
    completed=out.visual_decision.isin(['PASS','REJECT']) & out.reviewer.fillna('').ne('') & out.reason.fillna('').ne('')
    out['qc_complete']=completed
    out['qc_pass']=completed & out.visual_decision.eq('PASS')
    out['regional_super_match_reviewed']=bools(out.regional_super_match) & (~bools(out.qc_required) | out.qc_pass)
    # Do not delete rejected sources or refit operator. They remain in denominators.
    out['review_status']=np.where(out.qc_required & ~completed,'REVIEW_PENDING',
                         np.where(completed & ~out.qc_pass,'QC_REJECT_RETAINED_IN_DENOMINATOR','REVIEW_RECORDED_OR_NOT_REQUIRED'))
    csv(out,root/'finalist_source_evidence_reviewed.csv')
    return {'stage':'finalize-review','status':'REVIEW_PENDING' if (out.qc_required & ~completed).any() else 'REVIEW_RECORDED',
            'n_required_pending':int((out.qc_required & ~completed).sum()),
            'n_rejected':int((completed & ~out.qc_pass).sum()),'operator_retuned':False,'sources_dropped':False}


def build_sequential_review(cfg,root):
    """Same visual safeguards for final sequential endpoints, without new ODE calls."""
    from .hypotheses import rank
    require((root/'locked_MFA.json').is_file(), 'No locked MFA mapping.')
    total=read(root/'sequential_TOTAL_CONTROL_to_BARIUM.csv')
    # Retain each lane's best coverage mapping and its best peak-compatible
    # alternative. The MFA map remains frozen; only the declared gKir grid differs.
    leaders=rank(total).groupby('lane',sort=False).head(1)
    compatible=rank(total.loc[bools(total.peak_compatible)]).groupby('lane',sort=False).head(1)
    choices=pd.concat([leaders,compatible],ignore_index=True).drop_duplicates(['lane','incremental_gki_factor'])
    choices['dataset']='locked_sequential'
    choices['hypothesis']=['LOCKED_MFA_PLUS_GKIR_'+format(v,'.8g') for v in choices.incremental_gki_factor]
    choices['candidate_id']=[hashlib.sha256(f'sequential|{r.lane}|{r.incremental_gki_factor:.12g}|{r.DH_key}|{r.VH_key}'.encode()).hexdigest()[:24] for r in choices.itertuples()]
    data=read(root/'sequential_current_rows.csv.gz');parts=[]
    for _,c in choices.iterrows():
        g=data.loc[(data.r.eq('DH')&data.key.eq(c.DH_key))|(data.r.eq('VH')&data.key.eq(c.VH_key))].copy()
        require(len(g)>0,'Sequential finalist rows missing')
        g['candidate_id']=c.candidate_id;g['lane']=c.lane;g['hypothesis']=c.hypothesis
        g['cohort_peak_signature_compatible']=bool(c.peak_compatible);parts.append(g)
    dest=root/'sequential_qc'
    csv(choices,dest/'candidate_registry.csv')
    out=render_review_rows(cfg,dest,pd.concat(parts,ignore_index=True),choices,data_root=root)
    out['stage']='sequential-review';out['new_ODE_simulations']=0
    return out
