#!/usr/bin/env python3
from __future__ import annotations
import sys,json
from pathlib import Path
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import jax
jax.config.update('jax_enable_x64',True)
import jax.numpy as jnp
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'src'))
from dataio import load_representatives,source_module
from model import *
from numerics import *
FIG=ROOT/'figures';TAB=ROOT/'tables'
amc=source_module();reps=load_representatives();params={r.representative_label:params_from_row(r,amc) for _,r in reps.iterrows()}

# Family B transverse spectrum as the hidden allocation q varies.
rows=[]
for label,p in params.items():
 z0,kb=family_state_G(p,'B',0)
 for q in np.linspace(-100,180,141):
  z=z0+q*neutral_v0_G(p)
  J=fd_jac(lambda x:original_rhs_G(0,x,p,constant_bath=kb),z,rel=1e-6);tev=transverse_eigs(J,neutral_v0_G(p));rows.append(dict(label=label,q=q,max_transverse_real=float(np.max(np.real(tev))),min_transverse_abs=float(np.min(np.abs(tev))),gate=float(sigmoid(z[1],p))))
fb=pd.DataFrame(rows);fb.to_csv(TAB/'family_B_normal_hyperbolicity_scan.csv',index=False)
fig,axs=plt.subplots(1,2,figsize=(11,4.7))
for label,g in fb.groupby('label'):
 axs[0].plot(g.q,g.max_transverse_real,label=label);axs[1].plot(g.q,g.gate,label=label)
axs[0].axhline(0,lw=.8);axs[0].set(xlabel='allocation coordinate $q$',ylabel='max transverse Re eigenvalue',title='Family B normal hyperbolicity');axs[1].set(xlabel='$q$',ylabel='$\\chi(T)$',title='Gate along the equilibrium line');axs[0].legend(fontsize=6);fig.tight_layout();fig.savefig(FIG/'family_B_normal_hyperbolicity_scan.png',dpi=190);plt.close(fig)

# JAX Jacobian validation for regularized NESS roots.
p=params['open/spatial']
def jax_rhs(z,kb,lam):
 V,T,S,Y=z;X=T+S;Ko=p.Ko0-p.beta*X+Y;Ka=p.Ka0+X;EK=25.7*jnp.log(Ko/Ka);dv=V-EK
 It=p.gkir*jnp.sqrt(Ko)*dv/(1+jnp.exp(dv/19.2))+p.gk*dv
 phi=.04*(V-p.Vs);ratio=jnp.where(jnp.abs(phi)<1e-6,-1-phi/2-phi**2/12,phi/jnp.expm1(-phi))
 Ig=p.Pgap*p.F*ratio*(Ka*jnp.exp(-phi)-p.Ka0);Il=p.gl*(V-p.Vl);chi=1/(1+jnp.exp((p.zth-T)*p.zs));Jt=-p.at*It;Js=p.aS*X*chi*Ig
 return jnp.array([-(It+Il+Ig)/p.Cm,Jt+lam*S,-Js-lam*S,p.eps*(kb-Ko)-p.beta*Js])
ness=pd.read_csv(TAB/'sustained_ness_all_roots.csv');val=[]
for _,r in ness.sample(min(25,len(ness)),random_state=20260727).iterrows():
 z=np.array([r.V,r['T'],r['S'],r.Y],float);lam=1/float(r.tau_s);kb=float(r.Kbath)
 Jj=np.array(jax.jacfwd(lambda zz:jax_rhs(zz,kb,lam/1000.0))(jnp.array(z)))
 Jf=fd_jac(lambda zz:original_rhs_Y(0,zz,p,constant_bath=kb,lambda_s_per_s=lam),z,rel=2e-6)
 val.append(dict(tau_s=r.tau_s,Kbath=kb,relative_frobenius_error=float(np.linalg.norm(Jj-Jf)/(np.linalg.norm(Jj)+1e-30)),max_abs_error=float(np.max(np.abs(Jj-Jf)))))
pd.DataFrame(val).to_csv(TAB/'jax_fd_jacobian_validation.csv',index=False)

# Root-count transition intervals (candidate folds, not formal classifications).
counts=ness.groupby(['tau_s','Kbath']).size().reset_index(name='n_roots');trans=[]
for tau,g in counts.groupby('tau_s'):
 g=g.sort_values('Kbath');a=g.to_dict('records')
 for x,y in zip(a[:-1],a[1:]):
  if x['n_roots']!=y['n_roots']:trans.append(dict(tau_s=tau,Kbath_left=x['Kbath'],Kbath_right=y['Kbath'],roots_left=x['n_roots'],roots_right=y['n_roots'],interpretation='candidate saddle-node interval or missed/root-domain transition'))
pd.DataFrame(trans).to_csv(TAB/'root_count_transition_intervals.csv',index=False)

# Relaxation singular limit and eigenvalue scaling.
scan=pd.read_csv(TAB/'sustained_parameter_scans_selected_branch.csv');g=scan[scan.scan=='tau_s'].sort_values('value')
fig,axs=plt.subplots(1,2,figsize=(11,4.7));axs[0].loglog(g.value,np.abs(g['S']),label='$|S^*|$');axs[0].loglog(g.value,np.abs(g['T']),label='$|T^*|$');axs[0].set(xlabel='$\\tau_s$ (s)',ylabel='Hidden-state magnitude',title='Singular long-memory limit');axs[0].legend();axs[1].semilogx(g.value,g.max_real);axs[1].axhline(0,lw=.8);axs[1].set(xlabel='$\\tau_s$ (s)',ylabel='max Re eigenvalue',title='Slow mode approaches neutrality');fig.tight_layout();fig.savefig(FIG/'relaxation_singular_limit.png',dpi=190);plt.close(fig)

# Switch-direction arrows for all piecewise scenarios from the existing rotation table.
rot=pd.read_csv(TAB/'piecewise_switch_vector_rotations.csv');r=rot[rot.projection=='VKo'].copy();fig,ax=plt.subplots(figsize=(8.5,4.8));ax.barh(r.scenario,r.angle_degrees);ax.set(xlabel='Angle between pre-switch and pump-on vector (degrees)',title='Immediate vector-field redirection at pump onset');fig.tight_layout();fig.savefig(FIG/'piecewise_switch_direction_scenarios.png',dpi=190);plt.close(fig)

# Summary JSON
summary={
 'max_jax_fd_relative_error':float(pd.DataFrame(val).relative_frobenius_error.max()),
 'family_B_scan_max_transverse':float(fb.max_transverse_real.max()),
 'family_B_scan_min_transverse':float(fb.max_transverse_real.min()),
 'n_root_count_transitions':len(trans),
}
(TAB/'refinement_summary.json').write_text(json.dumps(summary,indent=2));print(summary)
