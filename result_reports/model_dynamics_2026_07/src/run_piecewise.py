#!/usr/bin/env python3
from __future__ import annotations
import sys, json, math, warnings
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.optimize import root, brentq
from scipy.linalg import eigvals
from sklearn.preprocessing import StandardScaler
from sklearn.decomposition import PCA

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from dataio import load_representatives, source_module
from model import *
from numerics import *

FIG=ROOT/'figures'; TAB=ROOT/'tables'; DATA=ROOT/'data'; LOG=ROOT/'logs'
for d in [FIG,TAB,DATA,LOG]: d.mkdir(exist_ok=True,parents=True)

amc=source_module(); reps=load_representatives()
params={r.representative_label:params_from_row(r,amc) for _,r in reps.iterrows()}
reps.to_csv(DATA/'selected_representative_parameters.csv',index=False)
reps.to_csv(TAB/'selected_configurations.csv',index=False)

# ---------- utility ----------
def details_array(t,z,p,**kwargs):
    rows=[]
    for ti,zi in zip(t,z): rows.append(details_Y(ti,zi,p,**kwargs))
    return pd.DataFrame(rows)

def tgrid(p,dt=20.0): return np.arange(0,p.end_ms+dt,dt)

def sim_original_G(p,dt=20.0,**kw):
    t=tgrid(p,dt); z=integrate(original_rhs_G,[-89,0,0,0],t,args=(p,),**kw)
    return t,z

def sim_Y(p,dt=20.0,z0=None,**kw):
    t=tgrid(p,dt); z=integrate(original_rhs_Y,[-89,0,0,0] if z0 is None else z0,t,args=(p,),**kw)
    return t,z,details_array(t,z,p,**kw)

# ---------- architecture schematics ----------
fig,ax=plt.subplots(figsize=(11,5.2)); ax.axis('off')
boxes=[(0.05,0.36,0.18,0.28,'K source / bath\n$K_{bath}(t)$'),(0.30,0.36,0.18,0.28,'Local ECS\n$K_o$'),(0.56,0.36,0.18,0.28,'Astrocyte\n$V_a, K_a$'),(0.82,0.36,0.15,0.28,'Syncytium\n$V_s,K_{s0}$')]
for x,y,w,h,txt in boxes:
    ax.add_patch(plt.Rectangle((x,y),w,h,fill=False,lw=2)); ax.text(x+w/2,y+h/2,txt,ha='center',va='center',fontsize=12)
ax.annotate('',(0.30,0.50),(0.23,0.50),arrowprops=dict(arrowstyle='<->',lw=2)); ax.text(.265,.55,'diffusion',ha='center')
ax.annotate('',(0.56,0.50),(0.48,0.50),arrowprops=dict(arrowstyle='<->',lw=2)); ax.text(.52,.55,'$I_{Kir}+I_{K,a}$',ha='center')
ax.annotate('',(0.82,0.50),(0.74,0.50),arrowprops=dict(arrowstyle='<->',lw=2)); ax.text(.78,.58,'$I_{K,gap}$ electrical',ha='center')
ax.annotate('',(0.82,0.28),(0.68,0.28),arrowprops=dict(arrowstyle='->',lw=2)); ax.text(.75,.18,'delayed effective redistribution\n$J_s=\\alpha_s X\\chi(T)I_{K,gap}$',ha='center')
ax.text(.50,.88,'Biological hypothesis: immediate electrical coupling, local storage first, delayed long-range redistribution',ha='center',fontsize=13,fontweight='bold')
fig.tight_layout(); fig.savefig(FIG/'model_architecture_schematic.png',dpi=190); plt.close(fig)

fig,ax=plt.subplots(figsize=(10,4.8)); ax.axis('off')
ax.text(.05,.72,r'Original: $(T,S,G)$',fontsize=15,fontweight='bold')
ax.text(.05,.58,r'$X=T+S,\quad K_o=K_{o0}-\beta T+G$',fontsize=14)
ax.annotate('',(.58,.60),(.38,.60),arrowprops=dict(arrowstyle='->',lw=2)); ax.text(.48,.66,r'$Y=G+\beta S$',ha='center',fontsize=13)
ax.text(.63,.72,r'Transformed: $(T,S,Y)$',fontsize=15,fontweight='bold')
ax.text(.63,.58,r'$X=T+S,\quad K_o=K_{o0}-\beta X+Y$',fontsize=14)
ax.text(.05,.31,r'Neutral allocation at $\lambda_s=0$:',fontsize=13)
ax.text(.05,.18,r'$(T,S,G)\mapsto(T+q,S-q,G+\beta q)$, or $(T,S,Y)\mapsto(T+q,S-q,Y)$',fontsize=14)
ax.text(.63,.31,r'Regularization:',fontsize=13)
ax.text(.63,.18,r'$\dot T=J_t+\lambda_sS,\quad\dot S=-J_s-\lambda_sS$',fontsize=14)
fig.tight_layout(); fig.savefig(FIG/'coordinate_transformation_schematic.png',dpi=190); plt.close(fig)

# ---------- GHK identity ----------
p=params['open/spatial']; K0=p.Ka0
Vs=np.linspace(p.Vs-25,p.Vs+25,401)
fig,ax=plt.subplots(figsize=(8.4,5.2))
for X in [0,5,20,60]:
    Ig=[currents(V,X,4.8,p)[2] for V in Vs]
    ax.plot(Vs,Ig,label=f'X={X:g} mM')
ax.axvline(p.Vs,ls='--',lw=1); ax.axhline(0,lw=.8)
ax.set(xlabel='$V_a$ (mV)',ylabel='$I_{K,gap}$ (model current units)',title='GHK gap current: electrical coupling survives at zero loading')
ax.legend(); fig.tight_layout(); fig.savefig(FIG/'ghk_gap_current_decomposition.png',dpi=190); plt.close(fig)
rows=[]
for V in np.linspace(p.Vs-20,p.Vs+20,81):
    Ig=currents(V,0,4.8,p)[2]
    ident=p.Pgap*p.F*0.04*(V-p.Vs)*p.Ka0
    rows.append(dict(V=V,Ig_direct=Ig,Ig_identity=ident,abs_error=abs(Ig-ident)))
pd.DataFrame(rows).to_csv(TAB/'ghk_X0_identity_check.csv',index=False)

# ---------- original analytical families/Jacobians ----------
famrows=[]
for label,p in params.items():
    for fam in ['A','B']:
        z,Kb=family_state_G(p,fam,0.0)
        fun=lambda x: original_rhs_G(0,x,p,constant_bath=Kb,r0=0,lambda_s_per_s=0)
        J=fd_jac(fun,z,rel=1e-6); ev=np.linalg.eigvals(J); tev=transverse_eigs(J,neutral_v0_G(p)); jv=np.linalg.norm(J@neutral_v0_G(p))
        V,T,S,G=z; X=T+S; Ko=p.Ko0-p.beta*T+G; It,Il,Ig,EK,Ka=currents(V,X,Ko,p)
        famrows.append(dict(label=label,family=fam,V=V,Kbath=Kb,X=X,Ka=Ka,Ko=Ko,Ig=Ig,Il=Il,Jv0_norm=jv,
                            eig_real=json.dumps(np.real(ev).tolist()),eig_imag=json.dumps(np.imag(ev).tolist()),
                            transverse_max_real=float(np.max(np.real(tev))),transverse_stable=bool(np.max(np.real(tev))<0)))
famdf=pd.DataFrame(famrows); famdf.to_csv(TAB/'original_equilibrium_families_jacobian.csv',index=False)
fig,ax=plt.subplots(figsize=(9,5.3))
for fam,mark in [('A','o'),('B','s')]:
    d=famdf[famdf.family==fam]; ax.scatter(d.Kbath,d.V,s=75,marker=mark,label=f'Family {fam}')
    for _,r in d.iterrows(): ax.annotate(r.label,(r.Kbath,r.V),xytext=(4,4),textcoords='offset points',fontsize=7)
ax.set(xlabel='$K_{bath}$ supporting family (mM)',ylabel='$V_a^*$ (mV)',title='Original model: special-bath equilibrium families'); ax.legend();fig.tight_layout();fig.savefig(FIG/'original_equilibrium_families.png',dpi=190);plt.close(fig)
fig,ax=plt.subplots(figsize=(8.2,5.2))
for i,r in famdf.iterrows():
    ev=np.array(json.loads(r.eig_real))+1j*np.array(json.loads(r.eig_imag)); ax.scatter(np.real(ev),np.imag(ev),label=f"{r.label} {r.family}",s=45)
ax.axvline(0,lw=.8); ax.set(xlabel='Real eigenvalue',ylabel='Imaginary eigenvalue',title='Original equilibrium spectra (exact neutral mode included)'); ax.legend(fontsize=6,ncol=2);fig.tight_layout();fig.savefig(FIG/'original_family_eigenvalue_spectra.png',dpi=190);plt.close(fig)

# ---------- piecewise: coordinate equivalence and regularization ----------
rec=[]; allcurves=[]
for label,p in params.items():
    t=tgrid(p,40)
    zG=integrate(original_rhs_G,[-89,0,0,0],t,args=(p,),rtol=2e-8,atol=1e-10)
    zY=integrate(original_rhs_Y,[-89,0,0,0],t,args=(p,),rtol=2e-8,atol=1e-10)
    zGY=np.array([G_to_Y(z,p) for z in zG])
    maxerr=float(np.max(np.abs(zGY-zY)))
    d0=details_array(t,zY,p,r0=0,lambda_s_per_s=0)
    zr=integrate(original_rhs_Y,[-89,0,0,0],t,args=(p,),rtol=2e-8,atol=1e-10)
    # correct kwargs through wrapper for tau 7200 s
    zr=integrate(lambda tt,zz,pp: original_rhs_Y(tt,zz,pp,r0=0,lambda_s_per_s=1/7200),[-89,0,0,0],t,args=(p,),rtol=2e-8,atol=1e-10)
    dr=details_array(t,zr,p,r0=0,lambda_s_per_s=1/7200)
    rec.append(dict(label=label,coord_transform_max_error=maxerr,V_rmse_tau7200=float(np.sqrt(np.mean((d0.V-dr.V)**2))),Ko_rmse_tau7200=float(np.sqrt(np.mean((d0.Ko-dr.Ko)**2))),X_rmse_tau7200=float(np.sqrt(np.mean((d0.X-dr.X)**2)))))
    allcurves.append((label,t,d0,dr))
pd.DataFrame(rec).to_csv(TAB/'piecewise_recovery_validation.csv',index=False)
fig,axs=plt.subplots(3,2,figsize=(12,10),sharex=False); axs=axs.ravel()
for ax,(label,t,d0,dr) in zip(axs,allcurves):
    ax.plot(t/1000,d0.V,label='original $\\lambda_s=0$',lw=1.7);ax.plot(t/1000,dr.V,'--',label='$\\tau_s=7200$ s',lw=1.2)
    ax.set_title(label);ax.set_xlabel('Time (s)');ax.set_ylabel('$V_a$ (mV)')
axs[0].legend(fontsize=8);fig.tight_layout();fig.savefig(FIG/'piecewise_original_vs_regularized_all_configs.png',dpi=190);plt.close(fig)

# residual/tau sensitivity on open/spatial and barium
sens=[]
for label in ['open/spatial','VH-like big n_func']:
    p=params[label];t=tgrid(p,40)
    zref=integrate(original_rhs_Y,[-89,0,0,0],t,args=(p,)); dref=details_array(t,zref,p)
    for tau in [300,1800,7200]:
        for r0 in [0,1e-4,.01,.05,.2]:
            lam=1/tau
            z=integrate(lambda tt,zz,pp: original_rhs_Y(tt,zz,pp,r0=r0,lambda_s_per_s=lam),[-89,0,0,0],t,args=(p,));d=details_array(t,z,p,r0=r0,lambda_s_per_s=lam)
            sens.append(dict(label=label,tau_s=tau,r0=r0,V_rmse=float(np.sqrt(np.mean((d.V-dref.V)**2))),Ko_rmse=float(np.sqrt(np.mean((d.Ko-dref.Ko)**2))),peak_V=float(d.V.max()),spatial_integral=float(np.trapezoid(np.abs(d.Js),t/1000))))
sensdf=pd.DataFrame(sens);sensdf.to_csv(TAB/'piecewise_limit_residual_sensitivity.csv',index=False)
fig,axs=plt.subplots(1,2,figsize=(11,4.6))
for label,ax in zip(['open/spatial','VH-like big n_func'],axs):
    dd=sensdf[sensdf.label==label]
    for tau,g in dd.groupby('tau_s'):ax.plot(g.r0,g.V_rmse,marker='o',label=f'$\\tau_s$={tau:g} s')
    ax.set(xlabel='$r_0$',ylabel='Voltage RMSE from original (mV)',title=label);ax.legend(fontsize=8)
fig.tight_layout();fig.savefig(FIG/'piecewise_limit_residual_sensitivity.png',dpi=190);plt.close(fig)

# ---------- intervention scenarios + vector fields ----------
p=params['open/spatial'];t=tgrid(p,25)
scenarios={
 'Control':dict(r0=0,lambda_s_per_s=1/7200),
 'Gap block':dict(r0=0,lambda_s_per_s=1/7200,dgap_factor=0.02),
 'Kir block':dict(r0=0,lambda_s_per_s=1/7200,gkir_factor=0.02),
 'Closed redistribution gate':dict(r0=0,lambda_s_per_s=1/7200,force_gate=0),
 'Residual recruitment':dict(r0=0.05,lambda_s_per_s=1/7200),
 'Original unregularized':dict(r0=0,lambda_s_per_s=0),
}
scmet=[]; scen_data={}
for name,kw in scenarios.items():
    z=integrate(lambda tt,zz,pp: original_rhs_Y(tt,zz,pp,**kw),[-89,0,0,0],t,args=(p,));d=details_array(t,z,p,**kw);scen_data[name]=(z,d)
    scmet.append(dict(scenario=name,peak_V=float(d.V.max()),peak_Ko=float(d.Ko.max()),final_V=float(d.V.iloc[-1]),final_Ko=float(d.Ko.iloc[-1]),local_integral=float(np.trapezoid(np.abs(d.Jt),t/1000)),spatial_integral=float(np.trapezoid(np.abs(d.Js),t/1000)),gate_max=float(d.chi.max())))
pd.DataFrame(scmet).to_csv(TAB/'piecewise_scenario_metrics.csv',index=False)
fig,axs=plt.subplots(3,1,figsize=(10,10),sharex=True)
for name,(z,d) in scen_data.items():
    axs[0].plot(t/1000,d.V,label=name);axs[1].plot(t/1000,d.Ko,label=name);axs[2].plot(t/1000,d.Js,label=name)
axs[0].set_ylabel('$V_a$ (mV)');axs[1].set_ylabel('$K_o$ (mM)');axs[2].set_ylabel('$J_s$');axs[2].set_xlabel('Time (s)');axs[0].legend(fontsize=7,ncol=2);fig.tight_layout();fig.savefig(FIG/'piecewise_scenario_timeseries.png',dpi=190);plt.close(fig)

# vector field conditional atlas around control trajectory at baseline and pump-on slices
control_z,control_d=scen_data['Control']
idxs=[np.argmin(abs(t-(p.t_on_ms-500))),np.argmin(abs(t-(p.t_on_ms+5000))),np.argmin(abs(t-(p.t_off_ms+3000)))]
phase_names=['pre-switch','pump-on','recovery']
fig,axs=plt.subplots(2,3,figsize=(15,8))
rotrows=[]
for j,(idx,phase) in enumerate(zip(idxs,phase_names)):
    zc=control_z[idx];dc=control_d.iloc[idx]
    # V-Ko conditional slice at fixed X,S, derive Y from Ko
    Vgrid=np.linspace(dc.V-8,dc.V+8,17); Kgrid=np.linspace(max(.5,dc.Ko-2),dc.Ko+2,17);VV,KK=np.meshgrid(Vgrid,Kgrid);U=np.zeros_like(VV);W=np.zeros_like(VV)
    for ii in range(VV.shape[0]):
      for jj in range(VV.shape[1]):
        V=float(VV[ii,jj]);Ko=float(KK[ii,jj]);X=float(dc.X);S=float(dc['S']);T=X-S;Y=Ko-p.Ko0+p.beta*X
        rhs=original_rhs_Y(float(t[idx]),[V,T,S,Y],p,r0=0,lambda_s_per_s=1/7200)
        U[ii,jj]=rhs[0];W[ii,jj]=-p.beta*(rhs[1]+rhs[2])+rhs[3]
    norm=np.hypot(U,W);axs[0,j].quiver(VV,KK,U/(norm+1e-12),W/(norm+1e-12),norm,cmap='viridis');axs[0,j].plot(dc.V,dc.Ko,'ro');axs[0,j].set(title=phase,xlabel='$V_a$',ylabel='$K_o$')
    # X-S plane fixed V,Ko
    Xg=np.linspace(max(-5,dc.X-15),dc.X+20,17);Sg=np.linspace(dc['S']-20,dc['S']+20,17);XX,SS=np.meshgrid(Xg,Sg);UX=np.zeros_like(XX);US=np.zeros_like(XX)
    for ii in range(XX.shape[0]):
      for jj in range(XX.shape[1]):
        X=float(XX[ii,jj]);S=float(SS[ii,jj]);T=X-S;Y=float(dc.Ko)-p.Ko0+p.beta*X
        rhs=original_rhs_Y(float(t[idx]),[float(dc.V),T,S,Y],p,r0=0,lambda_s_per_s=1/7200)
        UX[ii,jj]=rhs[1]+rhs[2];US[ii,jj]=rhs[2]
    norm2=np.hypot(UX,US);axs[1,j].quiver(XX,SS,UX/(norm2+1e-12),US/(norm2+1e-12),norm2,cmap='plasma');axs[1,j].plot(dc.X,dc['S'],'ro');axs[1,j].set(xlabel='$X=\\Delta K_a$',ylabel='$S=\\Delta K_{a,s}$')
fig.tight_layout();fig.savefig(FIG/'piecewise_vector_field_atlas.png',dpi=190);plt.close(fig)

# switch vector rotation at onset for scenarios
for name,kw in scenarios.items():
    # same state just before switch from that scenario
    z,d=scen_data[name];idx=np.argmin(abs(t-(p.t_on_ms-25)));state=z[idx]
    fminus=original_rhs_Y(p.t_on_ms-1,state,p,**kw);fplus=original_rhs_Y(p.t_on_ms+1,state,p,**kw)
    for projection,inds in [('full',[0,1,2,3]),('VKo',None),('XS',None)]:
        if projection=='full':a=fminus;b=fplus
        elif projection=='VKo':
            a=np.array([fminus[0],-p.beta*(fminus[1]+fminus[2])+fminus[3]]);b=np.array([fplus[0],-p.beta*(fplus[1]+fplus[2])+fplus[3]])
        else:a=np.array([fminus[1]+fminus[2],fminus[2]]);b=np.array([fplus[1]+fplus[2],fplus[2]])
        c=float(np.dot(a,b)/(np.linalg.norm(a)*np.linalg.norm(b)+1e-30));angle=float(np.degrees(np.arccos(np.clip(c,-1,1))))
        rotrows.append(dict(scenario=name,projection=projection,angle_degrees=angle,norm_before=float(np.linalg.norm(a)),norm_after=float(np.linalg.norm(b))))
pd.DataFrame(rotrows).to_csv(TAB/'piecewise_switch_vector_rotations.csv',index=False)

# ---------- structural neutral-direction pulse observability ----------
p=params['open/spatial'];zA,KbA=family_state_G(p,'A',0);zAY=G_to_Y(zA,p)
# use protocol from family A baseline but same relative pulse elevation as representative
qvals=np.linspace(-15,15,9);obs=[];fig,axs=plt.subplots(3,1,figsize=(9,9),sharex=True)
for q in qvals:
    z0=zAY+q*neutral_v0_Y(p);tt=tgrid(p,30)
    z=integrate(original_rhs_Y,z0,tt,args=(p,));d=details_array(tt,z,p)
    obs.append(dict(q=q,V_peak=float(d.V.max()),Ko_peak=float(d.Ko.max()),spatial_integral=float(np.trapezoid(np.abs(d.Js),tt/1000)),final_T=float(d['T'].iloc[-1]),final_S=float(d['S'].iloc[-1])))
    axs[0].plot(tt/1000,d.V,label=f'q={q:g}');axs[1].plot(tt/1000,d.chi);axs[2].plot(tt/1000,d.Js)
axs[0].set_ylabel('$V_a$');axs[1].set_ylabel('$\\chi(T)$');axs[2].set_ylabel('$J_s$');axs[2].set_xlabel('Time (s)');axs[0].legend(fontsize=7,ncol=3);fig.tight_layout();fig.savefig(FIG/'structural_neutral_direction_pulse_sensitivity.png',dpi=190);plt.close(fig)
pd.DataFrame(obs).to_csv(TAB/'structural_neutral_direction_pulse_sensitivity.csv',index=False)

# ---------- biological/parameter degeneracy: three CONTROL125 configs ----------
labels=['recruited-then-closed','partial/intermediate','open/spatial'];deg=[];curves={}
for label in labels:
    p=params[label];tt=tgrid(p,25);z=integrate(original_rhs_Y,[-89,0,0,0],tt,args=(p,));d=details_array(tt,z,p);curves[label]=(tt,d)
    deg.append(dict(label=label,V_peak=float(d.V.max()),Ko_peak=float(d.Ko.max()),local_integral=float(np.trapezoid(np.abs(d.Jt),tt/1000)),spatial_integral=float(np.trapezoid(np.abs(d.Js),tt/1000)),gate_max=float(d.chi.max())))
pd.DataFrame(deg).to_csv(TAB/'biological_parameter_degeneracy_metrics.csv',index=False)
pairs=[]
for i,a in enumerate(labels):
 for b in labels[i+1:]:
    ta,da=curves[a]; tb,db=curves[b]; n=min(len(da),len(db))
    pairs.append(dict(
        a=a,b=b,
        V_RMSE=float(np.sqrt(np.mean((da.V.values[:n]-db.V.values[:n])**2))),
        Ko_RMSE=float(np.sqrt(np.mean((da.Ko.values[:n]-db.Ko.values[:n])**2)))
    ))
pd.DataFrame(pairs).to_csv(TAB/'biological_parameter_degeneracy_pairwise.csv',index=False)
fig,axs=plt.subplots(3,1,figsize=(9,9),sharex=True)
for label,(tt,d) in curves.items():axs[0].plot(tt/1000,d.V,label=label);axs[1].plot(tt/1000,d.Jt,label=label);axs[2].plot(tt/1000,d.Js,label=label)
axs[0].set_ylabel('$V_a$');axs[1].set_ylabel('$J_t$');axs[2].set_ylabel('$J_s$');axs[2].set_xlabel('Time (s)');axs[0].legend(fontsize=8);fig.tight_layout();fig.savefig(FIG/'biological_parameter_degeneracy_control125.png',dpi=190);plt.close(fig)


print('PIECEWISE_ANALYSIS_DONE',flush=True)
