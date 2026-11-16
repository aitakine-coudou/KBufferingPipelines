from __future__ import annotations
from dataclasses import dataclass
from typing import Mapping,Any
import math,warnings
import numpy as np
from scipy.integrate import solve_ivp, odeint
from scipy.optimize import root
from scipy.special import expit,exprel
from .config import NOMINAL_KBATH,PROTOCOL_MS
F=96485.;KA0=135.;KO0=4.8;SIGMA=1600.
@dataclass(frozen=True)
class ModelOptions:
 coordinates:str="G";lambda_s_per_s:float=0.;residual_r0:float=0.;recruitment_loading:str="original_signed";loading_scale_mM:float=5.;constant_bath_mM:float|None=None;use_nominal_kbath:bool=False;gap_multiplier:float=1.;pkgap_multiplier:float=1.;kir_multiplier:float=1.;gk_multiplier:float=1.;gs_multiplier:float=1.;gt_multiplier:float=1.;kbath_middle_override:float|None=None;epsilon_stim_override:float|None=None
def row_params(row:Mapping[str,Any],experiment=None,current_na=None,options=None):
 o=options or ModelOptions();exp=str(experiment or row.get("experiment","CONTROL")).upper();cur=int(current_na or row.get("current_na",125));p=dict(row);sw=p.get("switching_function","sigmoid")
 if not isinstance(sw,str):raise ValueError(f"undecoded switching_function={sw!r}")
 kb=(float(o.kbath_middle_override) if o.kbath_middle_override is not None else (NOMINAL_KBATH[cur] if o.use_nominal_kbath else float(p.get("K_bath_value_middle",NOMINAL_KBATH[cur]))))
 def finiteval(k,d):
  try:v=float(p.get(k,d));return v if np.isfinite(v) else d
  except:return d
 base_pk=finiteval("pk",3e-5);base_d=finiteval("d",1.)*o.gap_multiplier
 return {"experiment":exp,"current_na":cur,"Cm":finiteval("ca",400.),"gkir":finiteval("gki",1.)*o.kir_multiplier,"gk":finiteval("g_k_a",0.)*o.gk_multiplier,"gl":finiteval("gl_a",.01),"Vl":finiteval("Va_l",-70.),"Vs":finiteval("Va_s",-90.),"wa":finiteval("w_a",2000.),"wo":finiteval("wo",1500.),"wo_middle":finiteval("wo_middle",1.),"eps":finiteval("eps",1e-3),"eps_middle":finiteval("eps_middle",1.),"Pk":base_pk,"d":base_d,"Pkgap":base_pk*base_d*o.pkgap_multiplier,"gt":finiteval("gt",6.)*o.gt_multiplier,"gs":finiteval("gs",6.5)*o.gs_multiplier,"zth":finiteval("zth",.2),"zs":finiteval("zs",.05),"switch":sw,"hill_n":finiteval("hill_coefficient",2.),"hill_Kd":finiteval("K_d",1.),"kb_mid":kb,"options":o}
def protocol(t,p):
 o=p["options"]
 if o.constant_bath_mM is not None:return float(o.constant_bath_mM),p["eps"],p["wo"]
 _,on,off,_=PROTOCOL_MS[p["experiment"]];i=0 if t<on else (1 if t<off else 2);eps_eff=(float(o.epsilon_stim_override) if (i==1 and o.epsilon_stim_override is not None) else p["eps"]*(p["eps_middle"] if i==1 else 1));return (KO0,p["kb_mid"],KO0)[i],eps_eff,p["wo"]*(p["wo_middle"] if i==1 else 1)
def gap_kernel(phi,Ka,Ks0=KA0):return -((Ka*math.exp(float(np.clip(-phi,-700,700))))-Ks0)/float(exprel(-phi))
def gate(T,p,r0=0):
 if p["switch"]=="sigmoid":b=float(expit((T-p["zth"])*p["zs"]));d=p["zs"]*b*(1-b)
 elif p["switch"]=="tanh":u=(T-p["zth"])*p["zs"];th=math.tanh(float(np.clip(u,-350,350)));b=.5*(1+th);d=.5*p["zs"]*(1-th*th)
 elif p["switch"]=="hill":x=max(T,0);n=p["hill_n"];kd=p["hill_Kd"];den=kd**n+x**n;b=x**n/den if den>0 else 0;d=n*kd**n*x**(n-1)/den**2 if x>0 and den>0 else 0
 else:raise ValueError(p["switch"])
 return r0+(1-r0)*b,(1-r0)*d
def load_factor(X,o):
 if o.recruitment_loading=="original_signed":return X
 if o.recruitment_loading=="no_X":return 1.
 xp=.5*(X+math.sqrt(X*X+1e-8))
 if o.recruitment_loading=="positive_part":return xp
 if o.recruitment_loading=="saturating_positive":return o.loading_scale_mM*xp/(o.loading_scale_mM+xp)
 raise ValueError(o.recruitment_loading)
def components(state,t,p):
 V,T,S,Q=map(float,state);X=T+S;Ka=KA0+X;kb,eps,wo=protocol(t,p);beta=p["wa"]/wo;o=p["options"]
 if o.coordinates=="G":G=Q;Y=G+beta*S;Ko=KO0-beta*T+G
 elif o.coordinates=="Y":Y=Q;G=Y-beta*S;Ko=KO0-beta*X+Y
 else:raise ValueError(o.coordinates)
 physical=bool(np.isfinite([V,T,S,Q,Ka,Ko]).all() and Ka>0 and Ko>0);Kae=max(Ka,1e-9);Koe=max(Ko,1e-9);EK=25.7*math.log(Koe/Kae);dv=V-EK
 IKir=p["gkir"]*math.sqrt(Koe)*dv/(1+math.exp(float(np.clip(dv/19.2,-700,700))));IK=p["gk"]*dv;phi=.04*(V-p["Vs"]);Igap=p["Pkgap"]*F*gap_kernel(phi,Kae,KA0);Il=p["gl"]*(V-p["Vl"]);chi,dchi=gate(T,p,o.residual_r0);L=load_factor(X,o);R=L*chi;ct=p["gt"]*SIGMA/(p["wa"]*F);cs=p["gs"]*SIGMA/(p["wa"]*F);Jt=-ct*(IKir+IK);Js=cs*R*Igap;source=eps*(kb-Ko);lam=o.lambda_s_per_s/1000;dV=-(IKir+IK+Il+Igap)/p["Cm"]
 if o.coordinates=="G":dT=Jt+lam*S;dS=-Js-lam*S;dQ=source+beta*lam*S
 else:dT=Jt+lam*S;dS=-Js-lam*S;dQ=source-beta*Js
 dX=dT+dS;dKo=source-beta*Jt;dY=source-beta*Js;dg=dchi*dT
 return {"V":V,"T":T,"S":S,"G":G,"Y":Y,"X":X,"Ka":Ka,"Ko":Ko,"EK":EK,"Kbath":kb,"IKir":IKir,"IK":IK,"Igap":Igap,"Ileak":Il,"gate":chi,"gate_deriv":dchi,"loading":L,"R":R,"Jt":Jt,"Js":Js,"source":source,"beta":beta,"dV":dV,"dT":dT,"dS":dS,"d4":dQ,"dX":dX,"dKo":dKo,"dY":dY,"dgate":dg,"physical":float(physical)}
def rhs(t,y,p):
 c=components(y,t,p);return np.array([c["dV"],c["dT"],c["dS"],c["d4"]])
def initial(p,q=0):return np.array([-89.,q,-q,(p["wa"]/p["wo"])*q if p["options"].coordinates=="G" else 0.])
def simulate(row,options=None,current_na=None,experiment=None,dt_ms=25.,q_v0=0.,duration_ms=None):
 p=row_params(row,experiment,current_na,options);duration_ms=PROTOCOL_MS[p["experiment"]][3] if duration_ms is None else duration_ms;t=np.arange(0,float(duration_ms)+.5*dt_ms,dt_ms);t=t[t<=duration_ms]
 if not len(t) or t[-1]<duration_ms:t=np.r_[t,float(duration_ms)]
 with warnings.catch_warnings():
  warnings.simplefilter("ignore")
  y=odeint(lambda yy,tt:rhs(tt,yy,p),initial(p,q_v0),t,rtol=1e-7,atol=1e-9,mxstep=5000,hmax=max(20.,20*dt_ms))
 if not np.isfinite(y).all():raise RuntimeError("non-finite ODE solution")
 # Hard safety limits prevent invalid numerical continuations from entering the accepted set.
 if np.nanmax(np.abs(y[:,1:]))>1e5 or np.nanmin(y[:,0])<-250 or np.nanmax(y[:,0])>150:raise RuntimeError("state safety boundary exceeded")
 class _Sol:pass
 sol=_Sol();sol.y=y.T;sol.t=t
 keys=list(components(sol.y[:,0],sol.t[0],p));d={k:np.empty(len(sol.t)) for k in keys}
 for i in range(len(sol.t)):
  c=components(sol.y[:,i],float(sol.t[i]),p)
  for k in keys:d[k][i]=c[k]
 d["t_ms"]=sol.t;d["t_s"]=sol.t/1000
 return {"state":sol.y.T,"details":d,"params":p,"physical":bool(np.all(d["physical"]>.5))}
def jacobian(fun,x,rel=1e-6):
 x=np.asarray(x,float);f=np.asarray(fun(x));J=np.empty((len(f),len(x)))
 for j in range(len(x)):
  h=rel*max(1,abs(x[j]));a=x.copy();b=x.copy();a[j]+=h;b[j]-=h;J[:,j]=(fun(a)-fun(b))/(2*h)
 return J
def find_equilibrium(row,options,guess=None):
 if options.constant_bath_mM is None:raise ValueError("constant bath required")
 p=row_params(row,options=options);guess=initial(p) if guess is None else np.asarray(guess,float);sol=root(lambda y:rhs(0,np.asarray(y),p),guess,method="hybr",tol=1e-10);c=components(sol.x,0,p);res=float(np.linalg.norm(rhs(0,sol.x,p)));J=jacobian(lambda y:rhs(0,y,p),sol.x);eig=np.linalg.eigvals(J);ok=bool(sol.success and res<1e-7 and c["physical"]>.5)
 return {"success":ok,"state":sol.x,"components":c,"residual_norm":res,"jacobian":J,"eigenvalues":eig,"message":str(sol.message)}

def simulate_safe(row,options=None,current_na=None,experiment=None,dt_ms=25.,q_v0=0.,duration_ms=None,max_nfev=50000,method="DOP853"):
 """Bounded pure-Python-step simulation for extreme perturbation grids.

 It is slower than odeint on ordinary configurations but cannot remain trapped
 indefinitely in a pathological LSODA/ODEPACK call. The RHS raises once the
 evaluation budget or a hard physical/numerical boundary is exceeded.
 """
 p=row_params(row,experiment,current_na,options);duration_ms=PROTOCOL_MS[p["experiment"]][3] if duration_ms is None else duration_ms
 t=np.arange(0,float(duration_ms)+.5*dt_ms,dt_ms);t=t[t<=duration_ms]
 if not len(t) or t[-1]<duration_ms:t=np.r_[t,float(duration_ms)]
 counter={"n":0}
 def bounded_rhs(tt,yy):
  counter["n"]+=1
  if counter["n"]>int(max_nfev):raise RuntimeError("RHS evaluation budget exceeded")
  if not np.isfinite(yy).all() or np.nanmax(np.abs(yy[1:]))>1e5 or yy[0]<-250 or yy[0]>150:raise RuntimeError("state safety boundary exceeded")
  c=components(yy,tt,p)
  if c["Ka"]<=1e-6 or c["Ko"]<=1e-6:raise RuntimeError("nonpositive concentration boundary")
  return np.array([c["dV"],c["dT"],c["dS"],c["d4"]])
 with warnings.catch_warnings():
  warnings.simplefilter("ignore")
  sol=solve_ivp(bounded_rhs,(0,float(duration_ms)),initial(p,q_v0),method=method,t_eval=t,rtol=1e-6,atol=1e-8,max_step=max(5.,min(50.,5*dt_ms)))
 if not sol.success or sol.y.shape[1]!=len(t):raise RuntimeError(f"safe integrator failed: {sol.message}")
 y=sol.y.T
 keys=list(components(y[0],t[0],p));d={k:np.empty(len(t)) for k in keys}
 for i in range(len(t)):
  c=components(y[i],float(t[i]),p)
  for k in keys:d[k][i]=c[k]
 d["t_ms"]=t;d["t_s"]=t/1000
 return {"state":y,"details":d,"params":p,"physical":bool(np.all(d["physical"]>.5)),"nfev":counter["n"]}
