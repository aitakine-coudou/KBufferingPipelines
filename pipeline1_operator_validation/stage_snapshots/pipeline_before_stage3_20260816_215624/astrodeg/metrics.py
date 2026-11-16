from __future__ import annotations
from typing import Mapping,Sequence
import math
import numpy as np,pandas as pd
from scipy.stats import chi2
from .config import FEATURE_NAMES,ROBUST_MECHANISM_NAMES,STATE_SENSITIVE_MECHANISM_NAMES
from .features import extract_features
EPS=1e-12
def integral(t,y):return float(np.trapezoid(y,t)) if len(t)>=2 else np.nan
def first_time(t,y,m,f=.1):
 if m.sum()<2:return np.nan
 z=np.abs(y);p=np.nanmax(z[m]);ids=np.where(m&(z>=f*p))[0] if np.isfinite(p) and p>0 else []
 return float(t[ids[0]]) if len(ids) else np.nan
def trajectory_metrics(sim,experiment,current):
 d=sim["details"];t=d["t_s"];kb=d["Kbath"];chg=np.where(np.abs(np.diff(kb))>1e-10)[0]
 if len(chg)>=2:on=float(t[chg[0]+1]);off=float(t[chg[1]+1])
 elif len(chg)==1:on=float(t[chg[0]+1]);off=float(t[-1])
 else:on=.25*float(t[-1]);off=min(float(t[-1]),on+20)
 f=extract_features(t,d["V"],on,off);out={f"V_{k}":float(v) for k,v in f.items()};kf=extract_features(t,d["Ko"],on,off);out.update({f"Ko_pred_{k}":float(v) for k,v in kf.items()})
 windows={"baseline":t<on,"stim":((t>=on)&(t<=off)),"recovery":t>=off,"total":np.ones(len(t),bool)}
 for name,m in windows.items():
  if m.sum()<2:continue
  tw=t[m];qkir=integral(tw,np.abs(d["IKir"][m]));qgap=integral(tw,np.abs(d["Igap"][m]));qleak=integral(tw,np.abs(d["Ileak"][m]));qk=integral(tw,np.abs(d["IK"][m]));lu=integral(tw,np.maximum(d["Jt"][m],0));lr=integral(tw,np.maximum(-d["Jt"][m],0));se=integral(tw,np.maximum(d["Js"][m],0));si=integral(tw,np.maximum(-d["Js"][m],0));src=integral(tw,np.maximum(d["source"][m],0));sink=integral(tw,np.maximum(-d["source"][m],0));den=qkir+qgap+qleak+qk+EPS;openf=d["loading"][m]*d["Igap"][m];actual=d["R"][m]*d["Igap"][m];act=integral(tw,np.abs(actual))/(integral(tw,np.abs(openf))+EPS);tg=first_time(t,d["Igap"],m);ts=first_time(t,d["Js"],m);p=f"{name}_"
  out.update({p+"Q_Kir":qkir,p+"Q_gap_electrical":qgap,p+"Q_leak":qleak,p+"log10_Q_Kir":math.log10(qkir+EPS),p+"log10_Q_gap_electrical":math.log10(qgap+EPS),p+"current_log10_kir_over_gap":math.log10((qkir+EPS)/(qgap+EPS)),p+"local_uptake_amount":lu,p+"local_release_amount":lr,p+"spatial_export_amount":se,p+"spatial_import_amount":si,p+"source_in_amount":src,p+"source_out_amount":sink,p+"log10_local_uptake_over_spatial_export":math.log10((lu+EPS)/(se+EPS)),p+"dKs_activation_score":act,p+"gate_mean":float(np.nanmean(d["gate"][m])),p+"gate_end":float(d["gate"][np.where(m)[0][-1]]),p+"voltage_coupling_fraction":qgap/den,p+"kir_current_fraction":qkir/den,p+"mean_Va_minus_EK":float(np.nanmean(d["V"][m]-d["EK"][m])),p+"lag_dKs_vs_Igap_s":ts-tg if np.isfinite(ts) and np.isfinite(tg) else np.nan,p+"fraction_X_negative":float(np.mean(d["X"][m]<0))})
 out.update({"physical_sanity_pass":bool(sim["physical"]),"min_Ko_mM":float(np.nanmin(d["Ko"])),"max_Ko_mM":float(np.nanmax(d["Ko"])),"min_Ka_mM":float(np.nanmin(d["Ka"])),"max_Ka_mM":float(np.nanmax(d["Ka"])),"min_Va_mV":float(np.nanmin(d["V"])),"max_Va_mV":float(np.nanmax(d["V"])),"max_abs_current":float(np.nanmax(np.abs(np.vstack([d["IKir"],d["IK"],d["Igap"],d["Ileak"]])))),"onset_s":on,"offset_s":off})
 return out
def stationarity(sim,sample="end"):
 d=sim["details"];i=len(d["t_s"])-1
 if sample=="pump_end":
  c=np.where(np.abs(np.diff(d["Kbath"]))>1e-10)[0];i=int(c[1]) if len(c)>1 else i
 raw={"abs_dV":abs(float(d["dV"][i])),"abs_dX":abs(float(d["dX"][i])),"abs_dKo":abs(float(d["dKo"][i])),"abs_dT":abs(float(d["dT"][i])),"abs_dS":abs(float(d["dS"][i])),"abs_dY":abs(float(d["dY"][i])),"abs_dgate":abs(float(d["dgate"][i])),"throughput_abs":abs(float(d["Jt"][i])),"flux_X_residual":abs(float(d["Jt"][i]-d["Js"][i])),"flux_Y_residual":abs(float(d["source"][i]-d["beta"][i]*d["Js"][i])),"flux_Ko_residual":abs(float(d["source"][i]-d["beta"][i]*d["Jt"][i]))}
 rp=math.sqrt((1000*raw["abs_dV"]/10)**2+(1000*raw["abs_dX"])**2+(1000*raw["abs_dKo"])**2);rg=1000*raw["abs_dgate"];sc=max(raw["throughput_abs"],abs(float(d["Js"][i])),abs(float(d["source"][i]/max(d["beta"][i],EPS))),1e-10);rf=(raw["flux_X_residual"]+raw["flux_Y_residual"]/max(abs(float(d["beta"][i])),EPS))/sc;full=math.sqrt(sum((1000*raw[k])**2 for k in ("abs_dV","abs_dT","abs_dS","abs_dY")))
 if not sim["physical"]:lab="invalid_physical_domain"
 elif rp<1e-3 and rf<1e-2 and rg<1e-4:lab=("full_stationary_state_nonzero_flux" if full<1e-3 and raw["throughput_abs"]>1e-8 else ("full_zero_throughput_equilibrium" if full<1e-3 else "projected_asymptotic_NESS"))
 elif rp<1e-2:lab="projected_quasi_stationary"
 else:lab="transient"
 return {**raw,"r_phys":rp,"r_gate":rg,"r_flux":rf,"full_state_residual":full,"candidate_class":lab}
def mahal(x,t,cov):
 x=np.asarray(x,float);t=np.asarray(t,float);cov=np.asarray(cov,float);m=np.isfinite(x)&np.isfinite(t)&np.isfinite(np.diag(cov));k=int(m.sum())
 if not k:return np.nan,0
 d=x[m]-t[m];inv=np.linalg.pinv(cov[np.ix_(m,m)],rcond=1e-10);return float(np.sqrt(max(0,d@inv@d))),k
def acceptance_threshold(u,alpha=.95):
 vals=[]
 for b in np.asarray(u["bootstrap"]):
  d,k=mahal(b,u["target"],u["cov"])
  if np.isfinite(d):vals.append(d)
 return float(np.quantile(vals,alpha)) if len(vals)>=20 else float(np.sqrt(chi2.ppf(alpha,max(1,np.isfinite(u["target"]).sum()))))
def pair_threshold(u,alpha=.95,seed=0):
 b=np.asarray(u["bootstrap"]);rng=np.random.default_rng(seed);vals=[]
 for _ in range(min(20000,max(500,len(b)*30))):
  i,j=rng.integers(0,len(b),2)
  if i==j:continue
  d,k=mahal(b[i],b[j],u["cov"])
  if np.isfinite(d):vals.append(d)
 return float(np.quantile(vals,alpha)) if len(vals)>=20 else acceptance_threshold(u,alpha)*math.sqrt(2)
def robust_standardize(X):
 X=np.asarray(X,float);keep=np.isfinite(X).any(axis=0);X=X[:,keep]
 if X.shape[1]==0:return np.empty((len(X),0)),keep
 cen=np.nanmedian(X,axis=0);q1=np.nanquantile(X,.25,axis=0);q3=np.nanquantile(X,.75,axis=0);sc=q3-q1;sd=np.nanstd(X,axis=0);sc=np.where(np.isfinite(sc)&(sc>1e-12),sc,np.where(np.isfinite(sd)&(sd>1e-12),sd,1));return np.nan_to_num((X-cen)/sc),keep
def mechanism_vectors(r,window="stim"):
 return np.array([r.get(f"{window}_{k}",np.nan) for k in ROBUST_MECHANISM_NAMES],float),np.array([r.get(f"{window}_{k}",np.nan) for k in STATE_SENSITIVE_MECHANISM_NAMES],float)
def pairwise_table(g,u):
 if len(g)<2:return pd.DataFrame()
 F=np.array([[r.get(f"V_{k}",np.nan) for k in FEATURE_NAMES] for _,r in g.iterrows()]);R=[];S=[]
 for _,r in g.iterrows():a,b=mechanism_vectors(r);R.append(a);S.append(b)
 Rz,_=robust_standardize(R);Sz,_=robust_standardize(S);H=np.array([[r.get("Ko_pred_peak_depolarization_mV",np.nan),r.get("Ko_pred_decay_tau_s",np.nan),r.get("Ko_pred_undershoot_magnitude_mV",np.nan),r.get("Ko_pred_final_mV",np.nan)] for _,r in g.iterrows()]);Hz,_=robust_standardize(H);thr=float(u["pairwise_threshold"]);idx=list(g.index);rows=[]
 for a in range(len(g)):
  for b in range(a+1,len(g)):
   dF,k=mahal(F[a],F[b],u["cov"]);dR=float(np.linalg.norm(Rz[a]-Rz[b])) if Rz.shape[1] else 0.;dS=float(np.linalg.norm(Sz[a]-Sz[b])) if Sz.shape[1] else 0.;dH=float(np.linalg.norm(Hz[a]-Hz[b])) if Hz.shape[1] else np.nan;same=np.isfinite(dF) and dF<=thr
   if not same:cat="different_observable_function"
   elif np.isfinite(dH) and dH>2:cat="observational_equivalence_hidden_Ko_prediction_divergence"
   elif dR>=2 or dS>=2:cat="model_internal_functional_degeneracy_candidate_not_cell_level_validated"
   else:cat="parameter_redundancy_or_practical_nonidentifiability"
   rows.append({"index_a":idx[a],"index_b":idx[b],"dF_mahalanobis":dF,"dF_threshold":thr,"n_features":k,"dM_robust":dR,"dM_state_sensitive":dS,"dKo_model_internal":dH,"same_voltage_within_experimental_uncertainty":same,"Ko_model_internal_similar":bool(np.isfinite(dH) and dH<=2),"degeneracy_category":cat})
 return pd.DataFrame(rows)
