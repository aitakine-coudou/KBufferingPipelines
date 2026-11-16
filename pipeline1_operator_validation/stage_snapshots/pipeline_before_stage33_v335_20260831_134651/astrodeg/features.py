from __future__ import annotations
from typing import Mapping
import numpy as np
from scipy.signal import savgol_filter
FEATURE_NAMES=("peak_depolarization_mV","stim_end_depolarization_mV","rise_slope_mV_per_s","rise_tau_s","plateau_slope_mV_per_s","decay_slope_mV_per_s","decay_tau_s","undershoot_magnitude_mV","return_slope_mV_per_s")
def _odd(n):n=max(3,int(n));return n if n%2 else n+1
def smooth(y,dt,width=.025):
 y=np.asarray(y,float);n=_odd(round(width/max(dt,1e-12)))
 if n>=len(y):n=_odd(max(3,len(y)//5))
 return y.copy() if n>=len(y) else savgol_filter(y,n,2,mode="interp")
def med(x):
 x=np.asarray(x,float);x=x[np.isfinite(x)];return float(np.median(x)) if len(x) else np.nan
def slope(t,y):
 m=np.isfinite(t)&np.isfinite(y);return float(np.polyfit(t[m],y[m],1)[0]) if m.sum()>=3 else np.nan
def crossing(t,y,level,start,end,direction):
 start=max(0,int(start));end=min(len(y)-1,int(end));yy=y[start:end+1];tt=t[start:end+1]
 if end<=start:return np.nan
 ids=np.where(yy>=level)[0] if direction=="up" else np.where(yy<=level)[0]
 if not len(ids):return np.nan
 k=int(ids[0])
 if k==0 or not np.isfinite(yy[k-1:k+1]).all() or yy[k]==yy[k-1]:return float(tt[k])
 f=(level-yy[k-1])/(yy[k]-yy[k-1]);return float(tt[k-1]+np.clip(f,0,1)*(tt[k]-tt[k-1]))
def extract_features(t_s,y_raw,onset_s,offset_s,artifact_mask=None):
 t=np.asarray(t_s,float);yr=np.asarray(y_raw,float)
 if len(t)!=len(yr) or len(t)<20:raise ValueError("invalid trace")
 dt=float(np.median(np.diff(t)));y=smooth(yr,dt);bad=np.zeros(len(t),bool) if artifact_mask is None else np.asarray(artifact_mask,bool);valid=np.isfinite(t)&np.isfinite(yr)&~bad
 bm=valid&(t>=max(t[0],onset_s-5))&(t<onset_s-1);base=med(yr[bm]);stim=valid&(t>=onset_s)&(t<=offset_s);post=valid&(t>=offset_s)
 if stim.sum()<10 or post.sum()<10 or not np.isfinite(base):raise ValueError("insufficient samples")
 si=np.where(stim)[0];pi=int(si[np.nanargmax(y[stim])]);peak=float(y[pi]);dep=peak-base
 em=valid&(t>=offset_s-min(1,max(.2,.1*(offset_s-onset_s))))&(t<=offset_s);send=med(yr[em]);senddep=send-base
 oi=int(np.searchsorted(t,onset_s));fi=int(np.searchsorted(t,offset_s));t20=t63=t80=np.nan
 if dep>0:
  t20=crossing(t,y,base+.2*dep,oi,pi,"up");t63=crossing(t,y,base+.632*dep,oi,pi,"up");t80=crossing(t,y,base+.8*dep,oi,pi,"up")
 rise=(.6*dep/(t80-t20)) if np.isfinite(t20) and np.isfinite(t80) and t80>t20 else np.nan;rt=t63-onset_s if np.isfinite(t63) else np.nan
 pm=valid&(t>=onset_s+.2*(offset_s-onset_s))&(t<=offset_s-1);ps=slope(t[pm],y[pm])
 pidx=np.where(post)[0];mi=int(pidx[np.nanargmin(y[post])]);mt=float(t[mi]);my=float(y[mi]);under=max(0.,base-my);drop=send-my;td80=td63=td20=np.nan
 if drop>0 and mi>fi:
  td80=crossing(t,y,send-.2*drop,fi,mi,"down");td63=crossing(t,y,send-.632*drop,fi,mi,"down");td20=crossing(t,y,send-.8*drop,fi,mi,"down")
 ds=(.6*drop/(td20-td80)) if np.isfinite(td20) and np.isfinite(td80) and td20>td80 else np.nan;dtau=td63-offset_s if np.isfinite(td63) else np.nan
 fm=valid&(t>=t[-1]-min(.5,.05*(t[-1]-t[0])));fy=med(yr[fm]);ft=float(np.median(t[fm]));rs=(fy-my)/(ft-mt) if np.isfinite(fy) and ft>mt else np.nan
 return {"baseline_mV":base,"peak_t_s":float(t[pi]),"peak_depolarization_mV":dep,"stim_end_depolarization_mV":senddep,"rise_slope_mV_per_s":rise,"rise_tau_s":rt,"plateau_slope_mV_per_s":ps,"decay_slope_mV_per_s":ds,"decay_tau_s":dtau,"undershoot_magnitude_mV":under,"return_slope_mV_per_s":rs,"post_min_time_s":mt,"post_min_mV":my,"final_mV":fy}
def feature_vector(f:Mapping,names=FEATURE_NAMES):return np.array([float(f.get(k,np.nan)) for k in names],float)
