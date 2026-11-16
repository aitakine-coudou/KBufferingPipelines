"""Always-observable waveform distances and explicitly sham-adjusted kinetic sensitivity.
These are secondary reports; they do not replace original K(t), change selection or
impute a missing fractional recovery from an absolute concentration trace.
"""
import json
import numpy as np,pandas as pd
from scipy.integrate import trapezoid
from scipy.spatial.distance import pdist,squareform
from analyse_profiles import ROOT,O,IDS,REG,fit_ruler,vectors,energy,slope,trace

def main():
    sh=pd.read_csv(O/'sham_adjusted_features.csv')
    rows=[];shsl=[];sources=[];rules={}
    cols=['log_amplitude','log_rise','log_t1e','log_AUC','residual']
    for nm,src in zip(cols[:-1],['amplitude','rise','t1e','AUC']):sh[nm]=np.log(np.where(sh[src]>0,sh[src],np.nan))
    for arm in ['common','calibrated']:
        a=sh[sh.arm==arm];base=a[(a.formulation=='cumulative')&(a.condition=='CONTROL')];ll=sorted(base.load.unique())
        rr=fit_ruler(base,cols);rules[arm]=rr;ww=np.array(rr['white'])
        for form in a.formulation.unique():
            aa=a[a.formulation==form];vv={q:vectors(aa[aa.condition==q],cols,ww,ll) for q in ['CONTROL','MFA','MFA_BA']}
            for q in ['MFA','MFA_BA']:
                for mid in IDS:
                    good=mid in vv[q] and mid in vv['CONTROL']
                    rows.append({'arm':arm,'formulation':form,'condition':q,'mid':mid,'region':REG[mid],'complete_six':good,
                       'sham_adjusted_recovery_distance':float(np.linalg.norm(vv[q][mid]-vv['CONTROL'][mid])) if good else np.nan})
            for (q,mid),g in aa.groupby(['condition','mid']):
                bp,rp,np_=slope(np.log(np.where(g.amplitude>0,g.amplitude,np.nan)),g.phi)
                # Nominal excess source for shared comparison; actual calibration product requires table join.
                bi,ri,ni=slope(np.log(.1*(g.load-4.8)),g.phi) if arm=='common' else (np.nan,np.nan,0)
                shsl.append({'arm':arm,'formulation':form,'condition':q,'mid':mid,'region':REG[mid],'b_EF_peak':bp,'abs_b_EF_peak':abs(bp),'n':np_,'R2':rp,'b_EF_input':bi,'abs_b_EF_input':abs(bi)})
    pd.DataFrame(rows).to_csv(O/'sham_adjusted_six_profile_displacement.csv',index=False)
    pd.DataFrame(shsl).to_csv(O/'sham_adjusted_robustness.csv',index=False)
    (O/'sham_adjusted_rulers.json').write_text(json.dumps(rules,indent=2))
    # Continuous waveform RMS: integrate on a fixed grid, no high-dimensional covariance estimate.
    d=pd.read_csv(O/'analysis_features.csv');m=d[d.series=='main'];shams=d[d.series=='sham'];wr=[];group=[];pairs=[];scaleinfo={}
    for arm in ['common','calibrated']:
        aa=m[(m.arm==arm)&(m.formulation=='cumulative')];ll=sorted(aa.load.unique());h=float(aa.horizon_s.iloc[0]);grid=np.linspace(0,h,721)
        # Trapezoidal quadrature and equal loading weights for vectors whose Euclidean norm is time-RMS.
        wt=np.ones(len(grid));wt[[0,-1]]=.5;wt=wt/wt.sum()/len(ll)
        vals={};unscaled={};records={}
        for (q,mid),g in aa.groupby(['condition','mid']):
            curves=[]
            for level in ll:
                row=g[g.load==level].iloc[0];tr=trace(row);curves.append(np.interp(grid,tr.t_s,tr.Ko)-row.baseline)
                if mid in ['D1','D2','D3','V1'] and level in [15.,25.,100.,175.]:
                    for t,x in zip(grid,curves[-1]):records.setdefault('rows',[]).append({'arm':arm,'condition':q,'mid':mid,'region':REG[mid],'load':level,'t_s':t,'baseline_subtracted_Ko':x})
            unscaled[q,mid]=np.asarray(curves)
        # Weighted average of within-region pointwise baseline variances.
        var=np.zeros((len(ll),len(grid)))
        for r in ['DH','VH']:
            arr=np.asarray([unscaled['CONTROL',mid] for mid in IDS if REG[mid]==r]);var+=.5*arr.var(axis=0)
        scale=float(np.sqrt(np.sum(var*wt)));scale=max(scale,1e-10);scaleinfo[arm]={'K_scale_mM':scale,'time_grid_points':len(grid),'horizon_s':h,'definition':'CONTROL equal-region/load mean pointwise variance, time-averaged; one frozen scalar per arm'}
        for key,x in unscaled.items():vals[key]=(x*np.sqrt(wt)/scale).ravel()
        for q in ['CONTROL','MFA','MFA_BA']:
            x=[vals[q,mid] for mid in IDS if REG[mid]=='DH'];y=[vals[q,mid] for mid in IDS if REG[mid]=='VH'];group.append({'arm':arm,'condition':q,'contrast':'DH_vs_VH','energy':energy(x,y)})
            for i,j in __import__('itertools').combinations(IDS,2):
                pairs.append({'arm':arm,'condition':q,'model_a':i,'model_b':j,'pair_type':REG[i] if REG[i]==REG[j] else 'DH_VH','wave_distance':float(np.linalg.norm(vals[q,i]-vals[q,j]))})
            if q=='CONTROL':continue
            for mid in IDS:wr.append({'arm':arm,'condition':q,'mid':mid,'region':REG[mid],'wave_RMS_distance':float(np.linalg.norm(vals[q,mid]-vals['CONTROL',mid])),'K_scale_mM':scale})
        if records:pd.DataFrame(records['rows']).to_csv(O/f'waveform_examples_{arm}.csv.gz',index=False,compression='gzip')
    pd.DataFrame(wr).to_csv(O/'whole_waveform_profile_displacement.csv',index=False);pd.DataFrame(group).to_csv(O/'whole_waveform_distribution_distance.csv',index=False);pd.DataFrame(pairs).to_csv(O/'whole_waveform_pairwise.csv',index=False)
    (O/'whole_waveform_scale.json').write_text(json.dumps(scaleinfo,indent=2));print('Secondary sham and whole-waveform sensitivities complete',flush=True)
if __name__=='__main__':main()
