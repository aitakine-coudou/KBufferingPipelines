"""Read-only protocol wrapper around the supplied archived astrodeg.model.
Native model time is milliseconds. All new summaries also carry explicit seconds.
No intrinsic parameter, equation, volume, conductance, or gate is refitted.
"""
from pathlib import Path
import sys, math
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(R/'reference_code'))
from astrodeg.model import ModelOptions,row_params,components,rhs,jacobian,KA0,KO0,F,SIGMA
INVENTORY=pd.read_csv(R/'sources/terminal_model_inventory.csv')
RAW=pd.read_csv(R/'sources/model_cells.csv').set_index('sid')
SID=dict(zip(INVENTORY.display_id,INVENTORY.sid))


def parameters(display_id,eps_per_s=1.,tau_s=np.inf):
    row=RAW.loc[SID[display_id]].to_dict();row['eps']=eps_per_s/1000.
    o=ModelOptions(coordinates='Y',lambda_s_per_s=0 if np.isinf(tau_s) else 1./tau_s,
      constant_bath_mM=KO0,residual_r0=0.,recruitment_loading='original_signed')
    return row_params(row,'CONTROL',175,o)


def component(y,p,bath):
    """Exact physical-coordinate rearrangement at FIXED beta.
    y=(V,X,Ko,T); reconstruct S=X-T and Y=Ko-KO0+beta*X.
    The only replacement is the externally declared bath in the reservoir flux.
    """
    V,X,K,T=map(float,y);b=p['wa']/p['wo']
    c=components([V,T,X-T,K-KO0+b*X],0.,p)
    c['source']=p['eps']*(float(bath)-K)
    c['Kbath']=float(bath)
    c['dKo']=c['source']-b*c['Jt']
    c['dY']=c['source']-b*c['Js']
    c['R_ECS']=c['dKo'];c['R_cell']=c['dX']
    return c


def derivative(t,y,p,bath_func):
    c=component(y,p,bath_func(t))
    return [c['dV'],c['dX'],c['dKo'],c['dT']]


def events():
    def ka_upper(t,y):return KA0+y[1]-400.
    def ka_lower(t,y):return KA0+y[1]-50.
    def ko_upper(t,y):return y[2]-30.
    def ko_lower(t,y):return y[2]-.5
    def voltage(t,y):return min(y[0]+150.,50.-y[0])
    for f,di in [(ka_upper,1),(ka_lower,-1),(ko_upper,1),(ko_lower,-1),(voltage,-1)]:
        f.terminal=True;f.direction=di
    return [ka_upper,ka_lower,ko_upper,ko_lower,voltage]


def solve_segment(p,y0,t0,t1,bath_func,times,method='LSODA',tight=False):
    tt=np.asarray(times);tt=tt[(tt>=t0)&(tt<=t1)]
    if not len(tt) or tt[0]>t0:tt=np.r_[t0,tt]
    if tt[-1]<t1:tt=np.r_[tt,t1]
    sol=solve_ivp(lambda t,y:derivative(t,y,p,bath_func),(t0,t1),np.asarray(y0,float),
       method=method,t_eval=tt,rtol=1e-10 if tight else 1e-8,atol=1e-12 if tight else 1e-10,
       max_step=100. if tight else 250.,events=events(),dense_output=True)
    if not sol.success:raise RuntimeError(sol.message)
    ev='none';te=None
    for f,ts,ys in zip(events(),sol.t_events,sol.y_events):
        if len(ts):
            ev=f.__name__;te=float(ts[0])
            if len(sol.t)==0 or te>sol.t[-1]:
                sol.t=np.r_[sol.t,te];sol.y=np.column_stack([sol.y,ys[0]])
            break
    return sol,ev


def run_protocol(display_id,bath=25.,eps_per_s=1.,tau_s=np.inf,kind='pulse',on_ms=30000.,
                 horizon_ms=180000.,prep_ms=20000.,method='LSODA',tight=False,dt_ms=50.,
                 drive_tau_ms=10000.,y0=None):
    """Finite-duration stimulus is a timing-matched INPUT HYPOTHESIS, not recovered K release.
    kind: pulse (rectangular), sustained, no_load, frontloaded (equal dose), backloaded.
    All inputs start at t=0 after an explicitly declared shared 20 s preparation.
    For shaped arms a continuous release is represented by B(t)=KO0+q(t)/epsilon.
    """
    p=parameters(display_id,eps_per_s,tau_s)
    if y0 is None:
        pre,ev=solve_segment(p,[-89.,0.,KO0,0.],-prep_ms,0.,lambda t:KO0,
                            np.arange(-prep_ms,.5*dt_ms,dt_ms),method,tight)
        if ev!='none':raise RuntimeError('Preparation hit '+ev)
        ystart=pre.y[:,-1]
        records=[(pre,lambda t:KO0)]
    else:
        ystart=np.asarray(y0);records=[]
    amp=bath-KO0
    if kind=='no_load':bfun=lambda t:KO0
    elif kind in ('pulse','sustained'):bfun=lambda t:bath
    elif kind=='frontloaded':
        norm=on_ms/(drive_tau_ms*(-np.expm1(-on_ms/drive_tau_ms)))
        bfun=lambda t:KO0+amp*norm*np.exp(-t/drive_tau_ms)
    elif kind=='backloaded':
        norm=on_ms/(drive_tau_ms*(-np.expm1(-on_ms/drive_tau_ms)))
        bfun=lambda t:KO0+amp*norm*np.exp(-(on_ms-t)/drive_tau_ms)
    else:raise ValueError(kind)
    mid=horizon_ms if kind in ('sustained','no_load') else on_ms
    st,ev=solve_segment(p,ystart,0.,mid,bfun,np.arange(0,mid+.5*dt_ms,dt_ms),method,tight)
    records.append((st,bfun))
    if ev=='none' and mid<horizon_ms:
        rec,ev=solve_segment(p,st.y[:,-1],mid,horizon_ms,lambda t:KO0,
                   np.arange(mid,horizon_ms+.5*dt_ms,dt_ms),method,tight)
        records.append((rec,lambda t:KO0))
    rows=[]
    for seg,fun in records:
        for t,y in zip(seg.t,seg.y.T):
            c=component(y,p,fun(t));c['t_ms']=float(t);c['t_s']=float(t)/1000.
            c['q_excess_mM_per_s']=p['eps']*(fun(t)-KO0)*1000
            rows.append(c)
    d=pd.DataFrame(rows).drop_duplicates('t_ms',keep='last').sort_values('t_ms').reset_index(drop=True)
    d['display_id']=display_id;d['sid']=SID[display_id]
    d['phenotype']=INVENTORY.set_index('display_id').loc[display_id,'r']
    d['kind']=kind;d['bath_target_mM']=bath;d['eps_per_s']=eps_per_s;d['tau_s']=tau_s
    d['event']=ev
    meta=dict(display_id=display_id,sid=SID[display_id],phenotype=d.phenotype.iloc[0],kind=kind,
      bath_target_mM=bath,eps_per_s=eps_per_s,tau_s=tau_s,on_ms=on_ms,prep_ms=prep_ms,
      requested_end_ms=horizon_ms,end_ms=float(d.t_ms.iloc[-1]),event=ev,
      nfev=sum(s.nfev for s,_ in records),solver=method,tight=tight)
    return d,meta
