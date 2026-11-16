#!/usr/bin/env python3
from __future__ import annotations
import sys,json,warnings
from pathlib import Path
import numpy as np,pandas as pd
from scipy.integrate import odeint
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'src'))
from dataio import load_representatives,source_module
from model import *
from numerics import fd_jac,integrate
FIG=ROOT/'figures';TAB=ROOT/'tables'
amc=source_module();reps=load_representatives();p0=params_from_row(reps[reps.representative_label=='open/spatial'].iloc[0],amc)
p=replace(p0,t_on_ms=20000.0,t_off_ms=40000.0,end_ms=70000.0)

def map_cycle(z,tau,mid=None):
 pp=p if mid is None else replace(p,Kbath_mid=float(mid));lam=0 if tau is None else 1/tau
 with warnings.catch_warnings():
  warnings.simplefilter('ignore')
  zz=odeint(lambda x,t:original_rhs_Y(t,x,pp,lambda_s_per_s=lam),np.asarray(z,float),[0,pp.t_on_ms,pp.t_off_ms,pp.end_ms],rtol=2e-7,atol=2e-9,mxstep=10000)
 return zz[-1]

def iterate(tau,nmax,tol=1e-5):
 z=np.array([-89,0,0,0],float);rows=[]
 for k in range(nmax):
  zn=map_cycle(z,tau);rn=float(np.linalg.norm(zn-z));rows.append(dict(iteration=k+1,return_norm=rn,V=zn[0],T=zn[1],S=zn[2],Y=zn[3]));z=zn
  if tau is not None and rn<tol:break
 return z,pd.DataFrame(rows)

hist=[];fixed={};floq=[]
settings=[(None,80),(300,220)]
for tau,nmax in settings:
 z,h=iterate(tau,nmax);h['tau_s']='original' if tau is None else str(tau);hist.append(h);fixed[tau]=z
 if tau is not None:
  M=fd_jac(lambda zz:map_cycle(zz,tau),z,rel=2e-5);mu=np.linalg.eigvals(M);floq.append(dict(tau_s=tau,spectral_radius=float(np.max(np.abs(mu))),fixed_residual=float(np.linalg.norm(map_cycle(z,tau)-z)),iterations=len(h),multipliers_real=json.dumps(np.real(mu).tolist()),multipliers_imag=json.dumps(np.imag(mu).tolist())))
 print(tau,len(h),h.return_norm.iloc[-1],flush=True)
histdf=pd.concat(hist,ignore_index=True);histdf.to_csv(TAB/'poincare_iteration_history.csv',index=False);fl=pd.DataFrame(floq);fl.to_csv(TAB/'poincare_floquet_multipliers.csv',index=False)
fig,axs=plt.subplots(1,3,figsize=(14,4.5))
for tau,g in histdf.groupby('tau_s',sort=False):
 axs[0].semilogy(g.iteration,g.return_norm,label=tau);axs[1].plot(g.iteration,g['T'],label=tau);axs[2].plot(g.iteration,g['S'],label=tau)
axs[0].set(title='Return-map convergence',xlabel='Repeated trial',ylabel='$||P(x)-x||$');axs[1].set(title='$T$ at cycle boundary',xlabel='Trial');axs[2].set(title='$S$ at cycle boundary',xlabel='Trial');axs[0].legend();fig.tight_layout();fig.savefig(FIG/'poincare_repeated_stimulation_convergence.png',dpi=190);plt.close(fig)
fig,ax=plt.subplots(figsize=(6,5))
for _,r in fl.iterrows():
 mu=np.array(json.loads(r.multipliers_real))+1j*np.array(json.loads(r.multipliers_imag));ax.scatter(np.real(mu),np.imag(mu),label=f"{r.tau_s:g}s")
th=np.linspace(0,2*np.pi,300);ax.plot(np.cos(th),np.sin(th),'k--');ax.set_aspect('equal');ax.set(xlabel='Re $\\mu$',ylabel='Im $\\mu$',title='Floquet multipliers');ax.legend();fig.tight_layout();fig.savefig(FIG/'poincare_floquet_multipliers.png',dpi=190);plt.close(fig)
# orbit display
for tau in [300]:
 tt=np.arange(0,p.end_ms+40,40);z=integrate(lambda t,z,pp:original_rhs_Y(t,z,pp,lambda_s_per_s=1/tau),fixed[tau],tt,args=(p,),rtol=3e-8,atol=2e-10);d=pd.DataFrame([details_Y(ti,zi,p,lambda_s_per_s=1/tau) for ti,zi in zip(tt,z)])
 fig,axs=plt.subplots(3,1,figsize=(9,8),sharex=True);axs[0].plot(tt/1000,d.V);axs[1].plot(tt/1000,d.Ko);axs[2].plot(tt/1000,d.Js);axs[0].set_ylabel('$V_a$');axs[1].set_ylabel('$K_o$');axs[2].set_ylabel('$J_s$');axs[2].set_xlabel('Time (s)');fig.suptitle(f'Periodic pump response, $\\tau_s={tau}$ s');fig.tight_layout();fig.savefig(FIG/f'poincare_periodic_orbit_tau{tau}.png',dpi=190);plt.close(fig)
# theoretical six-level round map
levels=[6.4,7.23,8.2,9.5,10.1,10.5];z=np.array([-89,0,0,0],float);rounds=[]
for r in range(80):
 z0=z.copy()
 for kb in levels:z=map_cycle(z,300,kb)
 rounds.append(dict(round=r+1,return_norm=float(np.linalg.norm(z-z0)),V=z[0],T=z[1],S=z[2],Y=z[3]))
 if rounds[-1]['return_norm']<1e-5:break
pd.DataFrame(rounds).to_csv(TAB/'six_level_round_map_history.csv',index=False)
print(fl.to_string(index=False),flush=True)
