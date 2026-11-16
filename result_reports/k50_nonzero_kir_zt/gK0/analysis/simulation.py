"""Fixed-model, matched-input experiments around the supplied archived equations.
The archived model source is not edited. All times within integration are ms.
"""
from __future__ import annotations
from pathlib import Path
import sys,json,hashlib,dataclasses,math
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp, trapezoid
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'reference_code'))
from astrodeg.model import ModelOptions,row_params,components,KA0,KO0,SIGMA,F,rhs
from astrodeg.config import PROTOCOL_MS
DESIGN=json.loads((ROOT/'DESIGN.json').read_text())
COORD=pd.read_csv(ROOT/'inputs/model_coordinates.csv')
RAW=pd.read_csv(ROOT/'inputs/model_cells.csv').set_index('sid')
PROFILES=pd.read_csv(ROOT/'inputs/control_profiles.csv')
SID=dict(zip(COORD.display_id,COORD.sid));REG=dict(zip(COORD.display_id,COORD.phenotype))
OP=DESIGN['main_shared_MFA'];KEEP=['t_s','V','X','Ko','T','S','Ka','gate','Jt','Js','IKir','IK','Igap','Ileak','source','dKo','dX','dT','beta','Kbath']
SIG=hashlib.sha256((ROOT/'DESIGN.json').read_bytes()+(ROOT/'reference_code/astrodeg/model.py').read_bytes()+Path(__file__).read_bytes()).hexdigest()
CUR=[50,75,100,125,150,175]

def params(mid,formulation,lam=0.,gamma=1.):
    row=RAW.loc[SID[mid]].to_dict()
    if not 0.<float(gamma)<=1.: raise ValueError('Kir fraction must be strictly positive and at most one')
    row['g_k_a']=float(DESIGN['passive_gK_native'])
    # Effective spatial intervention: absolute alpha_s factor at fixed gt;
    # rho factor, if nonunit, is represented geometrically at fixed product.
    row['d']=float(row['d'])*float(OP['Pkgap_factor'])**lam
    rho=float(OP['rho_alpha_factor'])**lam
    row['gs']=float(row['gs'])*float(OP['alpha_s_factor'])**lam*math.sqrt(rho)
    row['gt']=float(row['gt'])/math.sqrt(rho)
    row['zth']=float(row['zth'])+lam*float(OP['gate_midpoint_shift_mM'])
    row['zs']=float(row['zs'])*float(OP['gate_slope_factor'])**lam
    row['gki']=float(row['gki'])*gamma
    opts=ModelOptions(coordinates='Y',lambda_s_per_s=0. if formulation=='cumulative' else 1./7200.,
      residual_r0=0.,recruitment_loading='original_signed',constant_bath_mM=KO0)
    return row_params(row,'CONTROL',175,opts)

def experiment(j):
    p=params(j['mid'],j['formulation'],j['mfa_lambda'],j['gamma'])
    ctrl=params(j['mid'],j['formulation'],0.,1.)
    if j['arm']=='calibrated':
        g=PROFILES[(PROFILES.source_configuration_id==SID[j['mid']])&(PROFILES.target_current_na==j['load'])].iloc[0]
        B=float(g.Kbath_middle_mM);eps_on=float(g.epsilon_effective_stim);eps0=float(p['eps'])
        _,on,off,end=PROTOCOL_MS['CONTROL'];prep=on;duration=off-on;horizon=end-on
        if float(p['wo_middle'])!=1.:raise ValueError('This wrapper requires fixed beta; retained source differs')
    else:
        B=float(j['load']) if j['load'] else KO0;eps_on=eps0=0.1/1000.;prep=20000.;duration=30000.;horizon=180000.
    return p,ctrl,dict(bath=B,eps0=eps0,eps_on=eps_on,prep=prep,duration=duration,horizon=horizon)

def comp(y,p,bath,eps):
    V,X,K,T=map(float,y);beta=p['wa']/p['wo']
    c=components([V,T,X-T,K-KO0+beta*X],0.,p)
    c['source']=eps*(bath-K);c['dKo']=c['source']-beta*c['Jt'];c['dY']=c['source']-beta*c['Js'];c['Kbath']=bath
    return c

def events():
    def Ka_high(t,y):return KA0+y[1]-400.
    def Ka_low(t,y):return KA0+y[1]-50.
    def Ko_high(t,y):return y[2]-30.
    def Ko_low(t,y):return y[2]-.5
    def voltage(t,y):return min(y[0]+150.,50.-y[0])
    for f,d in [(Ka_high,1),(Ka_low,-1),(Ko_high,1),(Ko_low,-1),(voltage,-1)]:f.terminal=True;f.direction=d
    return [Ka_high,Ka_low,Ko_high,Ko_low,voltage]

def integrate(p,y0,t0,t1,bath,eps,dt=100.,method='LSODA',tight=False):
    counter=[0]
    def fun(t,y):
        counter[0]+=1
        if counter[0]>250000:raise RuntimeError('RHS evaluation budget exceeded')
        c=comp(y,p,bath,eps);return np.array([c['dV'],c['dX'],c['dKo'],c['dT']])
    ts=np.arange(t0,t1,dt);ts=np.r_[ts,t1]
    sol=solve_ivp(fun,(t0,t1),y0,t_eval=ts,method=method,rtol=1e-10 if tight else 1e-8,
        atol=1e-12 if tight else 1e-10,max_step=100. if tight else 250.,events=events(),dense_output=True)
    if not sol.success:raise RuntimeError(sol.message)
    event='none'
    for f,tt,yy in zip(events(),sol.t_events,sol.y_events):
        if len(tt):
            event=f.__name__
            if not len(sol.t) or tt[0]>sol.t[-1]:sol.t=np.r_[sol.t,tt[0]];sol.y=np.column_stack([sol.y,yy[0]])
            break
    return sol,event

def simulate(j,method='LSODA',tight=False,dt=100.):
    p,ctrl,e=experiment(j)
    # Main condition-specific preparations; transient tests share CONTROL preparation.
    prep_p=ctrl if j['series'] in ['restore','persistent_onset'] else p
    segs=[];y=np.array([-89.,0.,KO0,0.]);event='none';nfev=0
    sol,event=integrate(prep_p,y,-e['prep'],0.,KO0,e['eps0'],dt,method,tight);segs.append((sol,prep_p,KO0,e['eps0']));nfev+=sol.nfev
    if event=='none':
        bath=KO0 if j['series']=='sham' else e['bath']
        sol,event=integrate(p,sol.y[:,-1],0.,e['duration'],bath,e['eps_on'],dt,method,tight);segs.append((sol,p,bath,e['eps_on']));nfev+=sol.nfev
    if event=='none':
        rec_p=ctrl if j['series']=='restore' else p
        sol,event=integrate(rec_p,sol.y[:,-1],e['duration'],e['horizon'],KO0,e['eps0'],dt,method,tight);segs.append((sol,rec_p,KO0,e['eps0']));nfev+=sol.nfev
    rows=[]
    for sol,pp,B,ep in segs:
        for t,yy in zip(sol.t,sol.y.T):
            c=comp(yy,pp,B,ep);c['t_s']=t/1000.;rows.append({k:c[k] for k in KEEP})
    d=pd.DataFrame(rows).drop_duplicates('t_s',keep='last').sort_values('t_s').reset_index(drop=True)
    m={**j,'sid':SID[j['mid']],'region':REG[j['mid']], 'bath_mM':e['bath'],'eps_on_per_s':e['eps_on']*1000.,'eps_baseline_per_s':e['eps0']*1000.,
       'source_product_mM_per_s':e['eps_on']*e['bath']*1000.,'excess_source_mM_per_s':e['eps_on']*(e['bath']-KO0)*1000.,
       'prep_s':e['prep']/1000.,'duration_s':e['duration']/1000.,'horizon_s':e['horizon']/1000.,'actual_end_s':float(d.t_s.iloc[-1]),
       'event':event,'nfev':nfev,'solver':method,'tight':tight,'output_step_ms':dt,'simulation_signature':SIG}
    return d,m

def cross(t,x,level,direction,start=None,end=None):
    keep=np.ones(len(t),bool)
    if start is not None:keep&=t>=start
    if end is not None:keep&=t<=end
    t,x=t[keep],x[keep]
    if len(t)<2:return np.nan
    good=(x[:-1]<level)&(x[1:]>=level) if direction=='up' else (x[:-1]>level)&(x[1:]<=level)
    ix=np.flatnonzero(good)
    if not len(ix):return np.nan
    i=ix[0];return float(t[i]+(level-x[i])*(t[i+1]-t[i])/(x[i+1]-x[i]))

def features(d,m,series='Ko',baseline=None):
    t=d.t_s.to_numpy();k=d[series].to_numpy();pre=(t>=-5)&(t<0);pos=t>=0;tt=t[pos];kk=k[pos]
    b=float(np.mean(k[pre])) if baseline is None else float(baseline)
    ix=int(np.argmax(kk));peak=float(kk[ix]);tp=float(tt[ix]);amp=peak-b;dur=m['duration_s']
    o={'baseline':b,'absolute_peak':peak,'amplitude':amp,'peak_time':tp,'end':float(kk[-1]),'residual':float(kk[-1]-b),
       'AUC':float(trapezoid(np.maximum(kk-b,0),tt)),'AUC_signed':float(trapezoid(kk-b,tt)),
       'undershoot':float(max(0.,b-kk[tt>=dur].min())) if any(tt>=dur) else np.nan,
       'baseline_drift':float(k[pre][-1]-k[pre][0]) if sum(pre)>1 else np.nan,'window_complete':m['event']=='none' and abs(m['actual_end_s']-m['horizon_s'])<1e-6,
       'peak_at_end':ix==len(tt)-1}
    for f in ['rise','decay','t1e','t1e_raw','R','C','C90','EF','phi','tau','tau_R2','r25','r75','d75','d25','d90','d10'] :o[f]=np.nan
    o['EF_status']='NO_POSITIVE_EVOCATION';o['t1e_status']='NO_POSITIVE_EVOCATION'
    if amp>1e-4 and not o['peak_at_end']:
        r25=cross(tt,kk,b+.25*amp,'up',end=tp);r75=cross(tt,kk,b+.75*amp,'up',end=tp)
        d75=cross(tt,kk,b+.75*amp,'down',start=tp);d25=cross(tt,kk,b+.25*amp,'down',start=tp)
        d90=cross(tt,kk,b+.9*amp,'down',start=tp);d10=cross(tt,kk,b+.1*amp,'down',start=tp)
        te=cross(tt,kk,b+amp/np.e,'down',start=tp)
        o.update(r25=r25,r75=r75,d75=d75,d25=d25,d90=d90,d10=d10)
        if np.isfinite(r25+r75) and r75>r25:o['rise']=r75-r25;o['R']=.5*amp/o['rise']
        if np.isfinite(te):o['t1e_raw']=te-tp
        o['t1e_status']='MISSING_RETURN' if not np.isfinite(te) else 'PREOFFSET' if te<dur-1e-8 else 'AVAILABLE'
        if o['t1e_status']=='AVAILABLE':o['t1e']=te-tp
        o['EF_status']='MISSING_RISE' if not np.isfinite(o['rise']) else 'MISSING_RETURN'
        if np.isfinite(d75+d25) and d25>d75:
            o['EF_status']='PREOFFSET' if d75<dur-1e-8 else 'AVAILABLE'
            if o['EF_status']=='AVAILABLE':
                o['decay']=d25-d75;o['C']=.5*amp/o['decay']
                if np.isfinite(o['R']):o['EF']=o['R']/o['C'];o['phi']=float(np.log(o['EF']))
                fit=(tt>=d75)&(tt<=d25)&(kk>b)
                if sum(fit)>=4:
                    xx=tt[fit];yy=np.log(kk[fit]-b);slope,ic=np.polyfit(xx-xx[0],yy,1);den=float(np.sum((yy-yy.mean())**2));res=np.sum((yy-(ic+slope*(xx-xx[0])))**2)
                    o['tau_R2']=1-res/den if den>0 else np.nan;o['tau']=-1/slope if slope<0 else np.nan
        if np.isfinite(d90+d10) and d10>d90 and d90>=dur-1e-8:o['C90']=.8*amp/(d10-d90)
    elif o['peak_at_end'] and amp>1e-4:o['EF_status']=o['t1e_status']='PEAK_AT_WINDOW_END'
    if not o['window_complete']:
        o['EF_status']=o['t1e_status']='TRUNCATED'
        for f in ['rise','decay','t1e','R','C','C90','EF','phi','tau']:o[f]=np.nan
    active=d[(d.t_s>=0)&(d.t_s<=dur)]
    for name in ['Jt','Js','IKir','Igap']:
        vals=active[name].to_numpy();ttt=active.t_s.to_numpy()
        o[name+'_abs']=float(trapezoid(np.abs(vals),ttt))
        o[name+'_pos']=float(trapezoid(np.maximum(vals,0),ttt))
    o['gate_mean']=float(trapezoid(active.gate,active.t_s)/(active.t_s.iloc[-1]-active.t_s.iloc[0])) if len(active)>1 else np.nan
    o['gate_max']=float(active.gate.max());o['gate_end']=float(d.gate.iloc[-1]);o['Ka_end']=float(d.Ka.iloc[-1]);o['X_end']=float(d.X.iloc[-1]);o['T_end']=float(d['T'].iloc[-1])
    o['ecs_balance_error']=float(np.max(np.abs(d.dKo-(d.source-d.beta*d.Jt))))
    o['cell_balance_error']=float(np.max(np.abs(d.dX-(d.Jt-d.Js))))
    o['DF']=float(np.log10((o['Jt_pos']+1e-15)/(o['Js_pos']+1e-15)))
    o['DI']=float(np.log10((o['IKir_abs']+1e-15)/(o['Igap_abs']+1e-15)))
    if np.isfinite(o['d75']+o['d25']) and o['d25']>o['d75']:
        t1,t2=o['d75'],o['d25'];mask=(d.t_s>t1)&(d.t_s<t2);grid=np.r_[t1,d.t_s[mask],t2]
        up=np.interp(grid,d.t_s,d.beta*d.Jt*1000.);ex=-np.interp(grid,d.t_s,d.source*1000.)
        o['recovery_local_removal']=float(trapezoid(up,grid));o['recovery_exchange_removal']=float(trapezoid(ex,grid))
        total=o['recovery_local_removal']+o['recovery_exchange_removal'];o['recovery_local_fraction']=o['recovery_local_removal']/total if abs(total)>1e-10 else np.nan
    return o

def job_id(j):
    text=json.dumps({**j,'signature':SIG},sort_keys=True)
    return hashlib.sha256(text.encode()).hexdigest()[:20]

def job(mid,arm,form,load,condition,series='main',lam=None,gamma=None):
    if lam is None:lam=0. if condition=='CONTROL' else 1.
    if gamma is None:gamma=float(DESIGN['barium_gamma']) if condition=='MFA_BA' else 1.
    d={'mid':mid,'arm':arm,'formulation':form,'load':float(load),'condition':condition,'series':series,'mfa_lambda':float(lam),'gamma':float(gamma)}
    d['record_id']=job_id(d);return d

def design_jobs():
    jobs=[]
    for mid in COORD.display_id:
        for form in ['cumulative','generic7200']:
            for condition in ['CONTROL','MFA','MFA_BA']:
                jobs.append(job(mid,'common',form,0,condition,'sham'))
                for B in DESIGN['common_input']['bath_mM']:jobs.append(job(mid,'common',form,B,condition))
        for condition in ['CONTROL','MFA','MFA_BA']:
            for cur in CUR:
                jobs.append(job(mid,'calibrated','cumulative',cur,condition))
                jobs.append(job(mid,'calibrated','cumulative',cur,condition,'sham'))
        for B in DESIGN['common_input']['bath_mM']:
            for lam in [.25,.5,.75]:jobs.append(job(mid,'common','cumulative',B,f'MFA_{lam:g}','graded_mfa',lam,1.))
            for ga in [.6,.3,.03,.01]:jobs.append(job(mid,'common','cumulative',B,f'KIR_{ga:g}','graded_kir',1.,ga))
        for B in [15.,25.]:
            for condition in ['MFA','MFA_BA']:
                for series in ['restore','persistent_onset']:jobs.append(job(mid,'common','cumulative',B,condition,series))
    return jobs
