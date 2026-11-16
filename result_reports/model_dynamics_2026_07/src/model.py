from __future__ import annotations
from dataclasses import dataclass, replace
from typing import Callable
import math
import numpy as np
from scipy.special import expit

EPS=1e-12

@dataclass(frozen=True)
class Params:
    label:str
    experiment:str
    current_na:int
    Cm:float; gkir:float; gk:float; gl:float; Vl:float; Vs:float
    wa:float; wo:float; eps:float; eps_middle:float
    Pk:float; dgap:float; F:float; Ka0:float; Ko0:float
    gt:float; gs:float; Sigma:float; zth:float; zs:float
    Kbath_mid:float; t_on_ms:float; t_off_ms:float; end_ms:float

    @property
    def beta(self): return self.wa/self.wo
    @property
    def at(self): return self.gt*self.Sigma/(self.wa*self.F)
    @property
    def aS(self): return self.gs*self.Sigma/(self.wa*self.F)
    @property
    def Pgap(self): return self.Pk*self.dgap


def params_from_row(row, amc=None) -> Params:
    """Construct parameters from one merged optimization row.

    The full uploaded package is used when available. The direct-row fallback keeps
    the delivered pipeline self-contained for the six bundled representatives.
    """
    if amc is not None:
        pdict=amc.build_paramdict(str(row["experiment"]),int(row["current_na"]),row)
        A=pdict["Astrocyte"]; E=pdict["external"]
        times=np.asarray(E["K_bath"]["time"],float)
        end=50030.0 if str(row["experiment"])=="CONTROL" else 72994.0
        return Params(label=str(row["representative_label"]),experiment=str(row["experiment"]),current_na=int(row["current_na"]),
            Cm=float(A["Cm_a"]),gkir=float(A["g_kir"]),gk=float(A.get("g_k_a",0.0)),gl=float(A["gl_a"]),Vl=float(A["Va_l"]),Vs=float(A["Va_s"]),
            wa=float(A["w_a"]),wo=float(E["w_o"]),eps=float(E["epsilon"]),eps_middle=float(E.get("epsilon_middle",1.0)),
            Pk=float(A["P_k"]),dgap=float(A["d_gap"]),F=float(A["F"]),Ka0=float(A["K_a0"]),Ko0=float(E["K_o0"]),
            gt=float(A["gama_t"]),gs=float(A["gama_s"]),Sigma=float(A["Sig_a"]),zth=float(A["Z_th"]),zs=float(A["Z_s"]),
            Kbath_mid=float(E["K_bath"]["value"][1]),t_on_ms=float(times[1]),t_off_ms=float(times[2]),end_ms=end)
    experiment=str(row["experiment"]); times={"CONTROL":(11173.0,31173.0,50030.0),"MFA":(21140.0,41140.0,72994.0),"BARIUM":(21140.0,41140.0,72994.0)}[experiment]
    return Params(label=str(row["representative_label"]),experiment=experiment,current_na=int(row["current_na"]),
        Cm=float(row["ca"]),gkir=float(row["gki"]),gk=0.0,gl=float(row["gl_a"]),Vl=float(row["Va_l"]),Vs=float(row["Va_s"]),
        wa=float(row.get("w_a",2000.0)),wo=float(row["wo"]),eps=float(row["eps"]),eps_middle=float(row.get("eps_middle",1.0)),
        Pk=float(row["pk"]),dgap=float(row["d"]),F=96485.0,Ka0=135.0,Ko0=4.8,gt=float(row["gt"]),gs=float(row["gs"]),Sigma=1600.0,
        zth=float(row["zth"]),zs=float(row["zs"]),Kbath_mid=float(row["K_bath_value_middle"]),t_on_ms=times[0],t_off_ms=times[1],end_ms=times[2])


def stable_phi_ratio(phi: float|np.ndarray) -> float|np.ndarray:
    """phi/(exp(-phi)-1), including the removable limit at phi=0."""
    x=np.asarray(phi,dtype=float)
    out=np.empty_like(x)
    m=np.abs(x)<1e-6
    # -1 - phi/2 - phi^2/12 + phi^4/720
    out[m]=-1.0-x[m]/2.0-x[m]**2/12.0+x[m]**4/720.0
    out[~m]=x[~m]/np.expm1(-x[~m])
    return float(out) if out.ndim==0 else out


def sigmoid(T:float, p:Params, r0:float=0.0, gate_scale:float=1.0, force_gate:float|None=None) -> float:
    if force_gate is not None: return float(force_gate)
    base=float(expit((T-p.zth)*p.zs))
    return float(np.clip(r0+(1-r0)*base,0,1)*gate_scale)


def currents(V:float,X:float,Ko:float,p:Params,dgap_factor:float=1.0,gkir_factor:float=1.0,gk_add:float=0.0):
    Ka=p.Ka0+X
    if Ka<=0 or Ko<=0 or not np.isfinite(Ka+Ko):
        return (np.nan,)*5
    EK=25.7*math.log(Ko/Ka)
    dv=V-EK
    IKir=p.gkir*gkir_factor*math.sqrt(Ko)*dv/(1.0+math.exp(float(np.clip(dv/19.2,-700,700))))
    IK=(p.gk+gk_add)*dv
    phi=0.04*(V-p.Vs)
    # algebraically stable GHK: P F [Ka*exp(-phi)*phi/(exp(-phi)-1) - K0*phi/(exp(-phi)-1)]
    ratio=stable_phi_ratio(phi)
    Ig=p.Pgap*dgap_factor*p.F*ratio*(Ka*math.exp(float(np.clip(-phi,-700,700)))-p.Ka0)
    Il=p.gl*(V-p.Vl)
    return IKir+IK,Il,Ig,EK,Ka


def bath_value(t_ms:float,p:Params,constant:float|None=None):
    if constant is not None: return float(constant),p.eps
    if t_ms<p.t_on_ms: return p.Ko0,p.eps
    if t_ms<p.t_off_ms: return p.Kbath_mid,p.eps*p.eps_middle
    return p.Ko0,p.eps


def original_rhs_G(t,z,p:Params,constant_bath=None,r0=0.0,lambda_s_per_s=0.0,
                   compensated=False,dgap_factor=1.0,gkir_factor=1.0,force_gate=None,gk_add=0.0):
    V,T,S,G=map(float,z); X=T+S
    Kb,eps=bath_value(t,p,constant_bath)
    Ko=p.Ko0-p.beta*T+G
    It,Il,Ig,EK,Ka=currents(V,X,Ko,p,dgap_factor,gkir_factor,gk_add)
    chi=sigmoid(T,p,r0,force_gate=force_gate)
    Jt=-p.at*It
    Js=p.aS*X*chi*Ig
    lam=lambda_s_per_s/1000.0
    if compensated:
        dT=Jt+lam*S; dS=-Js-lam*S; dG=eps*(Kb-Ko)+p.beta*lam*S
    else:
        dT=Jt; dS=-Js-lam*S; dG=eps*(Kb-Ko)
    dV=-(It+Il+Ig)/p.Cm
    return np.array([dV,dT,dS,dG],float)


def original_rhs_Y(t,z,p:Params,constant_bath=None,r0=0.0,lambda_s_per_s=0.0,
                   dgap_factor=1.0,gkir_factor=1.0,force_gate=None,gk_add=0.0):
    """Latest transformed formulation. States (V,T,S,Y)."""
    V,T,S,Y=map(float,z); X=T+S
    Kb,eps=bath_value(t,p,constant_bath)
    Ko=p.Ko0-p.beta*X+Y
    It,Il,Ig,EK,Ka=currents(V,X,Ko,p,dgap_factor,gkir_factor,gk_add)
    chi=sigmoid(T,p,r0,force_gate=force_gate)
    Jt=-p.at*It
    Js=p.aS*X*chi*Ig
    lam=lambda_s_per_s/1000.0
    return np.array([-(It+Il+Ig)/p.Cm,Jt+lam*S,-Js-lam*S,eps*(Kb-Ko)-p.beta*Js],float)


def details_Y(t,z,p:Params,constant_bath=None,r0=0.0,lambda_s_per_s=0.0,
              dgap_factor=1.0,gkir_factor=1.0,force_gate=None,gk_add=0.0):
    V,T,S,Y=map(float,z); X=T+S
    Kb,eps=bath_value(t,p,constant_bath)
    Ko=p.Ko0-p.beta*X+Y
    It,Il,Ig,EK,Ka=currents(V,X,Ko,p,dgap_factor,gkir_factor,gk_add)
    chi=sigmoid(T,p,r0,force_gate=force_gate)
    Jt=-p.at*It; Js=p.aS*X*chi*Ig
    rhs=original_rhs_Y(t,z,p,constant_bath,r0,lambda_s_per_s,dgap_factor,gkir_factor,force_gate,gk_add)
    return dict(V=V,T=T,S=S,Y=Y,X=X,Ka=Ka,Ko=Ko,EK=EK,It=It,Il=Il,Ig=Ig,chi=chi,Jt=Jt,Js=Js,Kbath=Kb,eps=eps,
                dV=rhs[0],dT=rhs[1],dS=rhs[2],dY=rhs[3],dX=rhs[1]+rhs[2],dKo=-p.beta*(rhs[1]+rhs[2])+rhs[3])


def G_to_Y(zG,p):
    V,T,S,G=np.asarray(zG,float)
    return np.array([V,T,S,G+p.beta*S])

def Y_to_G(zY,p):
    V,T,S,Y=np.asarray(zY,float)
    return np.array([V,T,S,Y-p.beta*S])


def family_A(p:Params):
    # X=0, It=0 -> V=EK, Ko=Kb. Solve Il+Ig=0.
    from scipy.optimize import brentq
    def f(V):
        Ig=p.Pgap*p.F*0.04*(V-p.Vs)*p.Ka0 # identity at X=0
        return p.gl*(V-p.Vl)+Ig
    V=brentq(f,-160,20)
    Kb=p.Ka0*math.exp(V/25.7)
    return V,Kb,0.0


def family_B(p:Params):
    # It=0, Il=0 -> V=Vl; Ig=0 fixes Ka; Ko=Kb from dG=0.
    V=p.Vl
    phi=0.04*(V-p.Vs)
    Ka=p.Ka0*math.exp(phi)
    X=Ka-p.Ka0
    Kb=Ka*math.exp(V/25.7)
    return V,Kb,X


def family_state_G(p:Params,family:str,q:float=0.0):
    if family=='A': V,Kb,X=family_A(p)
    else: V,Kb,X=family_B(p)
    T=q; S=X-q; G=Kb-p.Ko0+p.beta*T
    return np.array([V,T,S,G]),Kb


def neutral_v0_G(p): return np.array([0.0,1.0,-1.0,p.beta])
def neutral_v0_Y(p): return np.array([0.0,1.0,-1.0,0.0])


def ness_reduced_residual(u,p:Params,Kbath:float,lambda_s_per_s:float,r0:float=0.0,
                          dgap_factor:float=1.0,gkir_factor:float=1.0,force_gate=None,gk_add:float=0.0):
    """u=(V,X,J), constant-source stationary-throughput equations."""
    V,X,J=map(float,u)
    lam=lambda_s_per_s/1000.0
    if lam<=0: return np.array([1e6,1e6,1e6])
    Ko=Kbath-p.beta*J/p.eps
    T=X+J/lam
    It,Il,Ig,EK,Ka=currents(V,X,Ko,p,dgap_factor,gkir_factor,gk_add)
    if not np.isfinite(It+Il+Ig): return np.array([1e6,1e6,1e6])
    chi=sigmoid(T,p,r0,force_gate=force_gate)
    Jt=-p.at*It
    Js=p.aS*X*chi*Ig
    return np.array([It+Il+Ig,Jt-J,Js-J],float)


def ness_state_from_reduced(u,p,Kbath,lambda_s_per_s):
    V,X,J=map(float,u); lam=lambda_s_per_s/1000.0
    S=-J/lam; T=X-S; Ko=Kbath-p.beta*J/p.eps; Y=Ko-p.Ko0+p.beta*X
    return np.array([V,T,S,Y]),dict(V=V,X=X,J=J,T=T,S=S,Y=Y,Ko=Ko,Ka=p.Ka0+X)
