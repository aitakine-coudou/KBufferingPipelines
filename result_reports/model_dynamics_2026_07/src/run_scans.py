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
amc=source_module();reps=load_representatives();p=params_from_row(reps[reps.representative_label=='open/spatial'].iloc[0],amc)

def compact_seeds(prev=None):
 s=[]
 if prev is not None:s.append(prev)
 for V in [-100,-82,-68]:
  for X in [-10,20,100]:
   for J in [-.005,.005,.025]:s.append([V,X,J])
 return s

# Biophysical interventions at sustained source
kb0=11;lam=1/300
scenarios={'Control':{},'Weak gap coupling':{'dgap_factor':.1},'Strong gap coupling':{'dgap_factor':3},'Kir blockade':{'gkir_factor':.02},'High Kir':{'gkir_factor':2},'Closed redistribution gate':{'force_gate':0},'Residual recruitment':{'r0':.05},'Passive K conductance':{'gk_add':1.0}}
rows=[]
for name,kw in scenarios.items():
 fun=lambda u:ness_reduced_residual(u,p,kb0,lam,**kw);rs=multistart_roots(fun,compact_seeds(),res_tol=5e-7)
 for i,u in enumerate(rs):
  z,d=ness_state_from_reduced(u,p,kb0,lam)
  if d['Ka']<=0 or d['Ko']<=0:continue
  J4=fd_jac(lambda zz:original_rhs_Y(0,zz,p,constant_bath=kb0,lambda_s_per_s=lam,**kw),z);ev=np.linalg.eigvals(J4)
  rows.append(dict(scenario=name,root=i,**d,max_real=float(np.max(np.real(ev))),stable=bool(np.max(np.real(ev))<0)))
 print(name,len(rs),flush=True)
sc=pd.DataFrame(rows);sc.to_csv(TAB/'sustained_biophysical_scenarios.csv',index=False)
fig,axs=plt.subplots(1,3,figsize=(14,4.8))
if len(sc):
 d=sc.sort_values(['scenario','root']);x=np.arange(len(d));axs[0].bar(x,d.V);axs[1].bar(x,d.Ko);axs[2].bar(x,d.J)
 for ax in axs:ax.set_xticks(x);ax.set_xticklabels(d.scenario,rotation=65,ha='right',fontsize=7)
 axs[0].set_ylabel('$V_a^*$');axs[1].set_ylabel('$K_o^*$');axs[2].set_ylabel('$J^*$')
fig.tight_layout();fig.savefig(FIG/'sustained_biophysical_scenarios.png',dpi=190);plt.close(fig)

# Selected branch scans
scanrows=[]
for scan,values in [('dgap_factor',np.logspace(-2,1,35)),('gkir_factor',np.logspace(-2,1,35)),('r0',np.linspace(0,.2,31)),('tau_s',np.logspace(1,4,35))]:
 prev=np.array([-70,20,.002])
 for val in values:
  kw={};tau=300
  if scan=='tau_s':tau=float(val)
  else:kw[scan]=float(val)
  lm=1/tau;fun=lambda u:ness_reduced_residual(u,p,kb0,lm,**kw);rs=multistart_roots(fun,compact_seeds(prev),res_tol=5e-7)
  if not rs:continue
  u=min(rs,key=lambda q:np.linalg.norm(q-prev));prev=u;z,d=ness_state_from_reduced(u,p,kb0,lm);J4=fd_jac(lambda zz:original_rhs_Y(0,zz,p,constant_bath=kb0,lambda_s_per_s=lm,**kw),z);ev=np.linalg.eigvals(J4)
  scanrows.append(dict(scan=scan,value=float(val),**d,max_real=float(np.max(np.real(ev))),stable=bool(np.max(np.real(ev))<0)))
 print('scan',scan,'done',flush=True)
scan=pd.DataFrame(scanrows);scan.to_csv(TAB/'sustained_parameter_scans_selected_branch.csv',index=False)
fig,axs=plt.subplots(2,2,figsize=(12,9))
for ax,(name,g) in zip(axs.ravel(),scan.groupby('scan')):
 ax.plot(g.value,g.V);ax2=ax.twinx();ax2.plot(g.value,g.X,'--');ax.set(title=name,xlabel=name,ylabel='$V_a^*$');ax2.set_ylabel('$X^*$')
 if name!='r0':ax.set_xscale('log')
fig.tight_layout();fig.savefig(FIG/'sustained_parameter_scans_selected_branch.png',dpi=190);plt.close(fig)
fig,ax=plt.subplots(figsize=(8,5))
for name,g in scan.groupby('scan'):
 if name!='r0':ax.plot(g.value,g.max_real,label=name)
ax.axhline(0,lw=.8);ax.set_xscale('log');ax.set(xlabel='Parameter value',ylabel='max Re eigenvalue',title='Stability of selected stationary branch');ax.legend();fig.tight_layout();fig.savefig(FIG/'sustained_parameter_scan_stability.png',dpi=190);plt.close(fig)

# Candidate crossings from tracked branches
track=pd.read_csv(TAB/'sustained_ness_tracked.csv');cross=[]
for (tau,bid),g in track.groupby(['tau_s','branch_id']):
 g=g.sort_values('Kbath');x=g.Kbath.to_numpy();y=g.max_real.to_numpy();im=g.max_imag.to_numpy()
 for i in range(len(g)-1):
  if y[i]*y[i+1]<0:
   pc=x[i]+(x[i+1]-x[i])*(-y[i])/(y[i+1]-y[i]);cross.append(dict(tau_s=tau,branch_id=bid,Kbath_estimate=pc,imag_near_crossing=max(im[i],im[i+1]),classification='complex-pair candidate' if max(im[i],im[i+1])>1e-8 else 'real-eigenvalue candidate'))
pd.DataFrame(cross).to_csv(TAB/'candidate_stability_crossings.csv',index=False)
print('DONE',len(sc),len(scan),len(cross),flush=True)
