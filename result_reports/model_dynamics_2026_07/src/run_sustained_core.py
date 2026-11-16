#!/usr/bin/env python3
from __future__ import annotations
import sys,json
from pathlib import Path
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'src'))
from dataio import load_representatives,source_module
from model import *
from numerics import *
FIG=ROOT/'figures';TAB=ROOT/'tables'
amc=source_module();reps=load_representatives();row=reps[reps.representative_label=='open/spatial'].iloc[0];p=params_from_row(row,amc)

def seeds_global():
 for V in [-100,-80,-65]:
  for X in [-10,20,100,220]:
   for J in [-.01,.005,.03]: yield [V,X,J]

roots_rows=[];Kvals=np.linspace(3,15,33);taus=[30,300,7200];prev={t:[] for t in taus}
for tau in taus:
 lam=1/tau
 for kb in Kvals:
  fun=lambda u:ness_reduced_residual(u,p,kb,lam)
  seeds=list(prev[tau])+list(seeds_global())
  roots=multistart_roots(fun,seeds,res_tol=3e-7)
  phys=[]
  for u in roots:
   z,d=ness_state_from_reduced(u,p,kb,lam)
   if d['Ka']>0 and d['Ko']>0 and -180<d['V']<30 and -250<d['X']<600 and abs(d['J'])<3: phys.append(u)
  phys=dedupe_roots(phys,1e-4);prev[tau]=phys
  for ri,u in enumerate(sorted(phys,key=lambda x:x[1])):
   z,d=ness_state_from_reduced(u,p,kb,lam)
   J4=fd_jac(lambda zz:original_rhs_Y(0,zz,p,constant_bath=kb,lambda_s_per_s=lam),z,rel=2e-6);ev=np.linalg.eigvals(J4)
   roots_rows.append(dict(tau_s=tau,Kbath=kb,root_index=ri,**d,residual=float(np.linalg.norm(fun(u))),max_real=float(np.max(np.real(ev))),max_imag=float(np.max(np.abs(np.imag(ev)))),stable=bool(np.max(np.real(ev))<0),eig_real=json.dumps(np.real(ev).tolist()),eig_imag=json.dumps(np.imag(ev).tolist())))
 print('tau',tau,'done',flush=True)
rootsdf=pd.DataFrame(roots_rows);rootsdf.to_csv(TAB/'sustained_ness_all_roots.csv',index=False)

# Track roots by nearest X at consecutive K values (simple branch labels).
tracked=[]
for tau,sub in rootsdf.groupby('tau_s'):
 next_id=0;prev_list=[]
 for kb,g in sub.groupby('Kbath',sort=True):
  g=g.sort_values('X');assigned=[]
  for _,r in g.iterrows():
   if prev_list:
    j=int(np.argmin([abs(r.X-q['X']) for q in prev_list]));bid=prev_list[j]['id']
   else:bid=next_id;next_id+=1
   if bid in assigned:bid=next_id;next_id+=1
   assigned.append(bid);d=r.to_dict();d['branch_id']=bid;tracked.append(d)
  prev_list=[{'id':bid,'X':float(r.X)} for bid,(_,r) in zip(assigned,g.iterrows())]
trackdf=pd.DataFrame(tracked);trackdf.to_csv(TAB/'sustained_ness_tracked.csv',index=False)

fig,axs=plt.subplots(1,3,figsize=(15,4.8))
for (tau,bid),g in trackdf.groupby(['tau_s','branch_id']):
 g=g.sort_values('Kbath');style='-' if g.stable.mean()>.5 else '--';lab=f'{tau:g}s b{bid}'
 axs[0].plot(g.Kbath,g.V,style,label=lab);axs[1].plot(g.Kbath,g.X,style);axs[2].plot(g.Kbath,g.J,style)
axs[0].set(xlabel='$K_{bath}$ (mM)',ylabel='$V_a^*$ (mV)',title='Stationary voltage');axs[1].set(xlabel='$K_{bath}$',ylabel='$X^*$ (mM)',title='Intracellular loading');axs[2].set(xlabel='$K_{bath}$',ylabel='$J^*$',title='Source-to-syncytium throughput');axs[0].legend(fontsize=6,ncol=2);fig.tight_layout();fig.savefig(FIG/'sustained_ness_branches.png',dpi=190);plt.close(fig)
fig,ax=plt.subplots(figsize=(8,4.8))
for tau in taus:
 c=rootsdf[rootsdf.tau_s==tau].groupby('Kbath').size();ax.step(c.index,c.values,where='mid',label=f'$\\tau_s={tau:g}$ s')
ax.set(xlabel='$K_{bath}$ (mM)',ylabel='Number of isolated roots',title='All-root enumeration');ax.legend();fig.tight_layout();fig.savefig(FIG/'sustained_ness_root_count.png',dpi=190);plt.close(fig)
fig,axs=plt.subplots(1,2,figsize=(11,4.8))
for tau in taus:
 g=trackdf[(trackdf.tau_s==tau)&(trackdf.branch_id==0)].sort_values('Kbath');axs[0].plot(g.Kbath,g['T'],label=f'T, {tau:g}s');axs[0].plot(g.Kbath,g['S'],'--',label=f'S, {tau:g}s');axs[1].plot(g.Kbath,g.max_real,label=f'{tau:g}s')
axs[0].set(xlabel='$K_{bath}$',ylabel='Pathway states',title='Hidden allocation states');axs[1].axhline(0,lw=.8);axs[1].set(xlabel='$K_{bath}$',ylabel='max Re eigenvalue',title='Linear stability');axs[0].legend(fontsize=7,ncol=2);axs[1].legend();fig.tight_layout();fig.savefig(FIG/'sustained_ness_hidden_states.png',dpi=190);plt.close(fig)

# Pseudo-arclength on a branch segment.
g=trackdf[(trackdf.tau_s==300)&(trackdf.branch_id==0)].sort_values('Kbath')
if len(g)>=3:
 a,b=g.iloc[0],g.iloc[1];lam=1/300;u0=np.array([a.V,a.X,a.J,a.Kbath]);u1=np.array([b.V,b.X,b.J,b.Kbath]);F=lambda u:ness_reduced_residual(u[:3],p,u[3],lam)
 pts=pseudo_arclength(F,u0,u1,n_steps=80,ds=np.linalg.norm(u1-u0));pa=pd.DataFrame(pts,columns=['V','X','J','Kbath']);pa.to_csv(TAB/'pseudo_arclength_tau300.csv',index=False)
 fig,ax=plt.subplots(figsize=(7.5,5));ax.plot(g.Kbath,g.V,'o',ms=3,label='all-root branch');ax.plot(pa.Kbath,pa.V,'-',label='pseudo-arclength');ax.set(xlabel='$K_{bath}$',ylabel='$V_a^*$',title='Pseudo-arclength verification');ax.legend();fig.tight_layout();fig.savefig(FIG/'pseudo_arclength_tau300.png',dpi=190);plt.close(fig)


print('CORE_DONE',len(rootsdf),flush=True)
