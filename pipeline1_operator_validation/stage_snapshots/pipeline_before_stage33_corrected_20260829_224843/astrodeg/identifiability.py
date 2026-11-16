from __future__ import annotations
import math
import numpy as np,pandas as pd
from .config import FEATURE_NAMES
from .model import ModelOptions,simulate
from .metrics import trajectory_metrics
def setp(r,n,v):
 q=dict(r)
 if n=="Pkgap":q["pk"]=v/max(float(q.get("d",1)),1e-15)
 else:q[n]=v
 return q
def local_sensitivity(row,params,step,dt):
 b=dict(row);m0=trajectory_metrics(simulate(b,ModelOptions(),dt_ms=dt),b["experiment"],int(b["current_na"]));rows=[];cols=[]
 for p in params:
  v=float(b.get(p,b.get("Pkgap",np.nan)))
  if not np.isfinite(v) or v==0:continue
  try:
   lo=v*math.exp(-step);hi=v*math.exp(step);ml=trajectory_metrics(simulate(setp(b,p,lo),ModelOptions(),dt_ms=dt),b["experiment"],int(b["current_na"]));mh=trajectory_metrics(simulate(setp(b,p,hi),ModelOptions(),dt_ms=dt),b["experiment"],int(b["current_na"]));s=(np.array([mh.get(f"V_{k}",np.nan) for k in FEATURE_NAMES])-np.array([ml.get(f"V_{k}",np.nan) for k in FEATURE_NAMES]))/(2*step)
   for f,x in zip(FEATURE_NAMES,s):rows.append({"parameter":p,"feature":f,"dfeature_dlogparam":x,"base_value":v})
   cols.append((p,s))
  except Exception as e:rows.append({"parameter":p,"feature":"__ERROR__","error":str(e)})
 return pd.DataFrame(rows),pd.DataFrame(np.column_stack([s for _,s in cols]) if cols else np.empty((len(FEATURE_NAMES),0)),index=FEATURE_NAMES,columns=[p for p,_ in cols])
def fim(S,cov):
 if S.empty:return pd.DataFrame(),pd.DataFrame()
 A=S.to_numpy(float);m=np.isfinite(A).all(axis=1)&np.isfinite(np.diag(cov));A=A[m];C=cov[np.ix_(m,m)];M=A.T@np.linalg.pinv(C,rcond=1e-10)@A;v,Q=np.linalg.eigh((M+M.T)/2);o=np.argsort(v)[::-1];v=v[o];Q=Q[:,o];e=pd.DataFrame({"mode":range(1,len(v)+1),"eigenvalue":v,"log10_eigenvalue":np.log10(np.maximum(v,1e-300))});l=[]
 for j in range(len(v)):
  for i,p in enumerate(S.columns):l.append({"mode":j+1,"parameter":p,"loading":Q[i,j]})
 return e,pd.DataFrame(l)
def db_profile(d,param,score,bins):
 x=d[[param,score]].replace([np.inf,-np.inf],np.nan).dropna()
 if len(x)<5 or x[param].nunique()<3:return pd.DataFrame()
 x["bin"]=pd.qcut(x[param],q=min(bins,x[param].nunique()),duplicates="drop");o=x.groupby("bin",observed=True).agg(param_center=(param,"median"),profile_min=(score,"min"),profile_q10=(score,lambda z:np.quantile(z,.1)),n=(score,"size")).reset_index(drop=True);o["parameter"]=param;o["delta_profile"]=o.profile_min-o.profile_min.min();return o
def prediction_profile(d,param,preds,bins):
 cols=[param]+[x for x in preds if x in d];x=d[cols].replace([np.inf,-np.inf],np.nan).dropna(subset=[param])
 if len(x)<5:return pd.DataFrame()
 x["bin"]=pd.qcut(x[param],q=min(bins,x[param].nunique()),duplicates="drop");rows=[]
 for _,g in x.groupby("bin",observed=True):
  for p in preds:
   if p in g and len(g[p].dropna()):z=g[p].dropna();rows.append({"parameter":param,"param_center":float(g[param].median()),"prediction":p,"median":float(z.median()),"q05":float(z.quantile(.05)),"q95":float(z.quantile(.95)),"n":len(z)})
 return pd.DataFrame(rows)
