"""Control-only reference recovery, graded perturbations, and state-preserving restoration."""
from pathlib import Path
import json,itertools,warnings
import numpy as np,pandas as pd
from scipy.integrate import trapezoid
from scipy.spatial.distance import cdist,pdist,squareform
from scipy.stats import spearmanr
from analyse_profiles import ROOT,O,IDS,REG,BLOCKS,fit_ruler,vectors,slope,trace
from simulation import COORD,features

def design_matrix(df,loads,relative=False):
    amp=df.amplitude.to_numpy(float)
    if relative:amp=amp/df.reference_amplitude.to_numpy(float)
    return np.column_stack([np.ones(len(df)),np.log(amp),(df.region=='VH').astype(float).to_numpy()]+[(df.load==l).astype(float).to_numpy() for l in loads[1:]])

def main():
    d=pd.read_csv(O/'analysis_features.csv');main=d[d.series=='main'];rulers=json.loads((O/'frozen_distance_rulers.json').read_text())
    # Conditional recovery: reference model is fit only to CONTROL cells, leaving the evaluated model out.
    refrows=[];coef=[];vul=[]
    for arm in ['common','calibrated']:
        data=main[main.arm==arm].copy();base=data[(data.condition=='CONTROL')&(data.formulation=='cumulative')];loads=sorted(base.load.unique())
        refload=10. if arm=='common' else loads[0]
        refs=base[base.load==refload].set_index('mid').amplitude
        data['reference_amplitude']=data.mid.map(refs)
        for relative in [False,True]:
            for mid in IDS:
                train=data[(data.condition=='CONTROL')&(data.formulation=='cumulative')&(data.mid!=mid)&data.t1e.gt(0)&data.amplitude.gt(0)].copy()
                train=train[train.reference_amplitude.gt(0)] if relative else train
                test=data[(data.mid==mid)&data.t1e.gt(0)&data.amplitude.gt(0)].copy()
                test=test[test.reference_amplitude.gt(0)] if relative else test
                if len(train)<10 or not len(test):continue
                X=design_matrix(train,loads,relative);Y=np.log(train.t1e.to_numpy());b,res,rank,sv=np.linalg.lstsq(X,Y,rcond=None)
                pred=design_matrix(test,loads,relative)@b
                coef.append({'arm':arm,'reference':'relative_control_amplitude' if relative else 'absolute_amplitude','held_out_model':mid,'n_training_rows':len(train),
                  'n_training_models':train.mid.nunique(),'rank':int(rank),'n_columns':X.shape[1],'condition_number':float(sv[0]/sv[-1]),'training_RMSE_logt1e':float(np.sqrt(np.mean((X@b-Y)**2))),'coefficients':json.dumps(b.tolist())})
                for (_,r),pr in zip(test.iterrows(),pred):
                    rg=train[(train.region==r.region)&(train.load==r.load)]
                    xa=(np.log(rg.amplitude/rg.reference_amplitude) if relative else np.log(rg.amplitude)).to_numpy();xv=np.log(r.amplitude/r.reference_amplitude) if relative else np.log(r.amplitude)
                    lo=float(xa.min()) if len(xa) else np.nan;hi=float(xa.max()) if len(xa) else np.nan
                    refrows.append({'arm':arm,'formulation':r.formulation,'condition':r.condition,'mid':mid,'region':r.region,'load':r.load,
                      'reference':'relative_control_amplitude' if relative else 'absolute_amplitude','reference_load':refload,'n_training_models':train.mid.nunique(),
                      'observed_t1e':r.t1e,'predicted_log_t1e':float(pr),'recovery_residual':float(pr-np.log(r.t1e)),
                      'log_amplitude':float(np.log(r.amplitude)),'log_reference_normalized_amplitude':float(np.log(r.amplitude/r.reference_amplitude)) if r.reference_amplitude>0 else np.nan,
                      'within_training_same_region_load_amplitude':bool(len(xa) and lo-1e-10<=xv<=hi+1e-10),
                      'training_x_min':lo,'training_x_max':hi,'scope':'Model-CONTROL conditional recovery, not experimental healthy resilience'})
    rf=pd.DataFrame(refrows);rf.to_csv(O/'model_reference_recovery.csv',index=False);pd.DataFrame(coef).to_csv(O/'model_reference_fits.csv',index=False)
    for key,g in rf.groupby(['arm','formulation','condition','mid','reference']):
        for support in ['all_with_flags','within_support_only']:
            gg=g if support=='all_with_flags' else g[g.within_training_same_region_load_amplitude]
            b,r2,n=slope(gg.log_amplitude,gg.recovery_residual)
            vul.append(dict(zip(['arm','formulation','condition','mid','reference'],key),region=g.region.iloc[0],support=support,n_valid=n,vulnerability=-b,
                residual_load_slope=b,R2=r2,mean_recovery_residual=float(gg.recovery_residual.mean()) if len(gg) else np.nan,n_extrapolated=int((~g.within_training_same_region_load_amplitude).sum())))
    pd.DataFrame(vul).to_csv(O/'model_reference_vulnerability.csv',index=False)
    # Grades preserve original baseline metric and include fixed endpoint conditions.
    graded=d[(d.arm=='common')&(d.formulation=='cumulative')&d.series.isin(['main','graded_mfa','graded_kir'])].copy();loads=sorted(graded.load.unique());gr=[]
    for block,cols in BLOCKS.items():
        white=np.array(rulers['common_'+block]['white']);base=graded[graded.condition=='CONTROL'];basevec=vectors(base,cols,white,loads)
        for (series,cond),g in graded.groupby(['series','condition']):
            v=vectors(g,cols,white,loads)
            for mid in IDS:
                common=mid in v and mid in basevec
                gr.append({'block':block,'series':series,'condition':cond,'mid':mid,'region':REG[mid],
                    'mfa_lambda':g.mfa_lambda.iloc[0],'gamma':g.gamma.iloc[0],'complete_profile':common,
                    'profile_distance':float(np.linalg.norm(v[mid]-basevec[mid])) if common else np.nan})
    pd.DataFrame(gr).to_csv(O/'graded_perturbation_profiles.csv',index=False)
    # Same endpoints can miss a sampled loop/excursion. EF graded curves available in per-record exports.
    # Baseline-compatible and mechanism-separated pairs: thresholds fixed from baseline alone.
    base=main[(main.arm=='common')&(main.formulation=='cumulative')&(main.condition=='CONTROL')]
    cols=BLOCKS['burden'];ww=np.array(rulers['common_burden']['white']);v=vectors(base,cols,ww,loads)
    # Three realized mechanism coordinates standardized at each coordinate using baseline ensemble.
    mcols=['DF','DI','gate_mean'];x=base[mcols].to_numpy();scale=np.std(x,axis=0);scale=np.where(scale>1e-12,scale,1.)
    mv={mid:base[base.mid==mid].set_index('load').loc[loads,mcols].to_numpy().ravel()/np.tile(scale,len(loads))/np.sqrt(len(loads)*3) for mid in IDS}
    prs=[]
    qvec={q:vectors(main[(main.arm=='common')&(main.formulation=='cumulative')&(main.condition==q)],cols,ww,loads) for q in ['CONTROL','MFA','MFA_BA']}
    for i,j in itertools.combinations(IDS,2):
        rec={'model_a':i,'model_b':j,'pair_type':REG[i] if REG[i]==REG[j] else 'DH_VH','K_distance_control':float(np.linalg.norm(v[i]-v[j])),
          'mechanism_distance_control':float(np.linalg.norm(mv[i]-mv[j]))}
        for q in ['MFA','MFA_BA']:
            if i in qvec[q] and j in qvec[q]:
                rec['K_distance_'+q]=float(np.linalg.norm(qvec[q][i]-qvec[q][j]))
                rec['change_vector_distance_'+q]=float(np.linalg.norm((qvec[q][i]-v[i])-(qvec[q][j]-v[j])))
                rec['K_expansion_'+q]=rec['K_distance_'+q]-rec['K_distance_control']
        prs.append(rec)
    pairs=pd.DataFrame(prs);kt=pairs.K_distance_control.quantile(.25);mt=pairs.mechanism_distance_control.quantile(.5)
    pairs['baseline_matched_mechanism_separated']=(pairs.K_distance_control<=kt)&(pairs.mechanism_distance_control>=mt)
    pairs.to_csv(O/'baseline_matched_pair_response.csv',index=False)
    tol=[]
    for qk in [.1,.25,.5]:
        for qm in [.5,.75]:
            mask=(pairs.K_distance_control<=pairs.K_distance_control.quantile(qk))&(pairs.mechanism_distance_control>=pairs.mechanism_distance_control.quantile(qm))
            for q in ['MFA','MFA_BA']:
                z=pairs[mask];tol.append({'baseline_K_quantile':qk,'baseline_mechanism_quantile':qm,'condition':q,'n_pairs':len(z),'n_crossregion':int(z.pair_type.eq('DH_VH').sum()),
                   'median_signed_K_expansion':float(z['K_expansion_'+q].median()) if len(z) else np.nan,'median_change_vector_distance':float(z['change_vector_distance_'+q].median()) if len(z) else np.nan})
    pd.DataFrame(tol).to_csv(O/'baseline_pair_threshold_sensitivity.csv',index=False)
    (O/'baseline_pair_selection.json').write_text(json.dumps({'K_upper_distance':kt,'mechanism_lower_distance':mt,'n_selected':int(pairs.baseline_matched_mechanism_separated.sum()),
          'rule':'bottom quartile baseline burden-K distance AND upper half baseline realized-mechanism distance, selected before drug effects; descriptive relative categories only','mechanism_features':mcols,'scale':scale.tolist()},indent=2))
    # Sham-specific evoked differences preserve raw outcome; do not replace primary features.
    shams={}
    for _,r in d[d.series=='sham'].iterrows():shams[(r.arm,r.formulation,r.condition,r.mid,r.load)]=r
    shamrows=[]
    for _,r in main.iterrows():
        key=(r.arm,r.formulation,r.condition,r.mid,0. if r.arm=='common' else r.load);sr=shams[key]
        tr=trace(r);ss=trace(sr);tr['evoked_Ko']=tr.Ko-np.interp(tr.t_s,ss.t_s,ss.Ko)
        f=features(tr,r.to_dict(),series='evoked_Ko',baseline=0.)
        shamrows.append({k:r[k] for k in ['record_id','arm','formulation','condition','mid','region','load']}|{k:f[k] for k in ['amplitude','AUC','residual','rise','t1e','EF','phi']}|{'sham_end':sr.end,'sham_baseline':sr.baseline,'sham_drift':sr.residual})
    sh=pd.DataFrame(shamrows);sh.to_csv(O/'sham_adjusted_features.csv',index=False)
    # Paired sham-corrected scalar changes, all twenty remain in denominator.
    sb=sh[sh.condition=='CONTROL'];sj=sh.merge(sb,on=['arm','formulation','mid','region','load'],suffixes=('','_control'),validate='many_to_one')
    for f in ['amplitude','AUC','residual','t1e','phi']:sj['delta_'+f]=sj[f]-sj[f+'_control']
    sj.to_csv(O/'sham_adjusted_paired_effects.csv',index=False)
    # Recovery after genuine restoration: compare to common CONTROL trajectory, no state reset.
    blookup=main[(main.arm=='common')&(main.formulation=='cumulative')&(main.condition=='CONTROL')].set_index(['mid','load'])
    restor=[];selected_traces=[]
    for _,r in d[d.series.isin(['restore','persistent_onset'])].iterrows():
        ctrl=blookup.loc[(r.mid,r.load)];a=trace(r);b=trace(ctrl);err=a.Ko.to_numpy()-np.interp(a.t_s,b.t_s,b.Ko);amp=max(float(ctrl.amplitude),1e-4)
        t=a.t_s.to_numpy();mask=t>=r.duration_s;tr=t[mask]-r.duration_s;ar=np.abs(err[mask])/amp
        row={k:r[k] for k in ['arm','formulation','series','condition','mid','region','load','record_id']}
        row.update(end_error_mM=float(err[-1]),max_postrestoration_error_mM=float(np.max(np.abs(err[mask]))),
            integrated_postrestoration_error_mM_s=float(trapezoid(np.abs(err[mask]),tr)),control_evoked_amplitude=amp,
            Ka_end_error=float(a.Ka.iloc[-1]-b.Ka.iloc[-1]),T_end_error=float(a['T'].iloc[-1]-b['T'].iloc[-1]),V_end_error=float(a.V.iloc[-1]-b.V.iloc[-1]))
        for tolx in [.01,.05,.1]:
            bad=np.flatnonzero(ar>tolx)
            if not len(bad):ret=0.
            elif bad[-1]==len(ar)-1:ret=np.nan
            else:
                j=bad[-1];ret=float(tr[j]+(tolx-ar[j])*(tr[j+1]-tr[j])/(ar[j+1]-ar[j]))
            row[f'return_stays_{int(tolx*100)}pct_s']=ret
        restor.append(row)
        if r.mid in ['D1','D2','D3','V1']:
            for ts,ek in zip(t,err):selected_traces.append({'series':r.series,'condition':r.condition,'mid':r.mid,'region':r.region,'load':r.load,'t_s':ts,'Ko_error_mM':ek,'relative_error':ek/amp})
    pd.DataFrame(restor).to_csv(O/'state_preserving_restoration.csv',index=False)
    pd.DataFrame(selected_traces).to_csv(O/'restoration_example_differences.csv.gz',index=False,compression='gzip')
    # Model-level scalar summary, exact population-2 fit objects remain absent.
    status={'experimental_healthy_reference':'NOT_SUPPLIED; experimental ResilienceResidual and Vulnerability NOT calculated',
       'model_reference':'CONTROL-only leave-one-model-out OLS, absolute amplitude main and relative CONTROL reference-load sensitivity; extrapolation flagged',
       'reference_fit_objects_required':['saved healthy models/design coding','baseline and extraction QC rules','protocol correspondence and calibrated concentration domain'],
       'conditional_MFA_membership':'not applied in this study; all20 original CONTROL-qualified cells simulated',
       'basin_stability':'not computed; no attractor perturbation probability asserted',
       'restoration':'finite-time return toward matching unperturbed trajectory, not proof of asymptotic return of the full cumulative state'}
    (O/'scope_and_missing_references.json').write_text(json.dumps(status,indent=2))
    print('Model-reference, graded, matched-pair, sham and restoration analyses complete.',flush=True)

if __name__=='__main__':
    with warnings.catch_warnings():warnings.simplefilter('ignore',RuntimeWarning);main()
