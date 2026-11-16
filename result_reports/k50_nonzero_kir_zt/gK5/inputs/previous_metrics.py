"""Transparent model-waveform counterpart of the HANDOFF metric definitions.
This is not a claim to reproduce Kabeer's full extractor: baseline/fit window and
QC implementation were not included in the handoff. Every convention is declared.
"""
import numpy as np
from scipy.integrate import trapezoid


def crossing(t,x,level,direction,start=None,end=None):
    t=np.asarray(t);x=np.asarray(x)
    mask=np.ones(len(t),bool)
    if start is not None:mask &= t>=start
    if end is not None:mask &= t<=end
    tt=t[mask];xx=x[mask]
    if len(tt)<2:return np.nan
    good=(xx[:-1]<level)&(xx[1:]>=level) if direction=='up' else (xx[:-1]>level)&(xx[1:]<=level)
    ids=np.flatnonzero(good)
    if not len(ids):return np.nan
    j=ids[0]
    return float(tt[j]+(level-xx[j])*(tt[j+1]-tt[j])/(xx[j+1]-xx[j]))


def waveform_metrics(df,series='Ko',on_s=30.,baseline=None):
    t=df.t_s.to_numpy();x=df[series].to_numpy()
    pre=(t>=-5)&(t<0)
    b=float(np.mean(x[pre])) if baseline is None else float(baseline)
    post=t>=0;tt=t[post];xx=x[post]
    i=int(np.argmax(xx));tp=float(tt[i]);pk=float(xx[i]);a=pk-b
    y=xx-b
    out={'baseline_mM':b,'initial_mM':float(xx[0]),'peak_absolute_mM':pk,
         'K_peak_mM':a,'t_peak_s':tp,'end_absolute_mM':float(xx[-1]),
         'baseline_drift_last5s_mM':float(x[pre][-1]-x[pre][0]) if pre.sum()>1 else np.nan,
         'AUC_positive_mM_s':float(trapezoid(np.maximum(y,0),tt)),
         'AUC_signed_mM_s':float(trapezoid(y,tt)),
         'undershoot_mM':float(max(0,b-np.min(xx[tt>=on_s]))) if (tt>=on_s).any() else np.nan}
    for key in ['RiseTime_25_75_s','DecayTime_75_25_s','RiseRate_mM_per_s','ClearanceRate_mM_per_s',
                'EF','t1e_from_peak_s','tau_logfit_75_25_s','tau_logfit_R2','rise25_s','rise75_s','decay75_s','decay25_s']:
        out[key]=np.nan
    out['metric_status']='NO_POSITIVE_EVOCATION'
    out['decay_starts_during_drive']=False;out['peak_at_end']=bool(i==len(tt)-1)
    if a<=1e-4:return out
    r25=crossing(tt,xx,b+.25*a,'up',end=tp)
    r75=crossing(tt,xx,b+.75*a,'up',end=tp)
    d75=crossing(tt,xx,b+.75*a,'down',start=tp)
    d25=crossing(tt,xx,b+.25*a,'down',start=tp)
    de=crossing(tt,xx,b+a/np.e,'down',start=tp)
    out.update(rise25_s=r25,rise75_s=r75,decay75_s=d75,decay25_s=d25,
               decay_starts_during_drive=bool(np.isfinite(d75) and d75<on_s))
    if np.isfinite(de):out['t1e_from_peak_s']=de-tp
    if np.isfinite(r25) and np.isfinite(r75) and r75>r25:
        out['RiseTime_25_75_s']=r75-r25;out['RiseRate_mM_per_s']=.5*a/(r75-r25)
    if np.isfinite(d75) and np.isfinite(d25) and d25>d75:
        out['DecayTime_75_25_s']=d25-d75;out['ClearanceRate_mM_per_s']=.5*a/(d25-d75)
        fit=(tt>=d75)&(tt<=d25)&(y>0)
        if fit.sum()>=4:
            xf=tt[fit];yf=np.log(y[fit]);sl,ic=np.polyfit(xf-xf[0],yf,1)
            fit_y=ic+sl*(xf-xf[0]);ss=np.sum((yf-yf.mean())**2)
            out['tau_logfit_R2']=float(1-np.sum((yf-fit_y)**2)/ss) if ss>0 else np.nan
            out['tau_logfit_75_25_s']=float(-1/sl) if sl<0 else np.nan
    if np.isfinite(out['RiseRate_mM_per_s']) and np.isfinite(out['ClearanceRate_mM_per_s']):
        out['EF']=out['RiseRate_mM_per_s']/out['ClearanceRate_mM_per_s']
        out['metric_status']='COMPLETE'
    elif not np.isfinite(out['RiseRate_mM_per_s']):out['metric_status']='RISE_CROSSING_UNRESOLVED'
    else:out['metric_status']='DECAY_CROSSING_NOT_OBSERVED'
    return out


def dynamical_summary(d,meta):
    p=d[d.t_s>=0];w=d[(d.t_s>=0)&(d.t_s<=30)]
    # Derivative at onset takes new on field; derivative at 30 uses post-field for finite drives.
    before=d.iloc[np.argmin(abs(d.t_s.to_numpy()-29.9))]
    after=d.iloc[np.argmin(abs(d.t_s.to_numpy()-30.1))]
    out={**meta,**waveform_metrics(d,on_s=meta['on_ms']/1000),
       'Ko30_mM':float(np.interp(30,d.t_s,d.Ko)),
       'Ka30_mM':float(np.interp(30,d.t_s,d.Ka)),
       'T30_mM':float(np.interp(30,d.t_s,d['T'])),
       'gate30':float(np.interp(30,d.t_s,d.gate)),
       'gate_max0_30':float(w.gate.max()),'gate_end':float(p.gate.iloc[-1]),
       'dKo_before30_mM_per_s':float(before.dKo*1000),
       'dKo_after30_mM_per_s':float(after.dKo*1000),
       'Jt_before30_mM_per_s':float(before.Jt*1000),
       'Js_before30_mM_per_s':float(before.Js*1000),
       'dKa_end_mM_per_s':float(p.dX.iloc[-1]*1000),
       'dKo_end_mM_per_s':float(p.dKo.iloc[-1]*1000),
       'net_bath_before30_mM_per_s':float(before.source*1000),
       'ECS_uptake_before30_mM_per_s':float(before.beta*before.Jt*1000)}
    for threshold,label in [(.5,'half'),(.75,'three_quarters')]:
        if float(p.gate.iloc[0])>=threshold:gt=0.
        else:gt=crossing(p.t_s,p.gate,threshold,'up')
        out[f'gate_{label}_first_s']=gt
    out['all_within_screening_bounds']=meta['event']=='none'
    return out
