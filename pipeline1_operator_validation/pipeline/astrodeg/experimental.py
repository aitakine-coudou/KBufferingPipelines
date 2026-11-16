from __future__ import annotations
from collections import defaultdict
from pathlib import Path
import csv,re
import numpy as np,pandas as pd
from sklearn.covariance import LedoitWolf
from .config import CURRENTS_NA,FEATURE_NAMES,PROTOCOL_MS
from .features import extract_features,smooth

def unique(names):
 c={};o=[]
 for x in names:n=c.get(x,0);o.append(x if n==0 else f"{x}__{n}");c[x]=n+1
 return o
def parse_atf(path):
 path=Path(path)
 with path.open("r",errors="replace",newline="") as f:
  ver=f.readline().strip();nh,nc=map(int,f.readline().strip().split("\t"));hdr=[f.readline().rstrip() for _ in range(nh)];cols=unique(next(csv.reader([f.readline().rstrip()],delimiter="\t",quotechar='"')));data=pd.read_csv(f,sep="\t",header=None,names=cols)
 meta={}
 for line in hdr:
  r=next(csv.reader([line],delimiter="\t",quotechar='"'))
  if len(r)==1 and "=" in r[0]:k,v=r[0].split("=",1);meta[k]=v
  elif len(r)>1:meta[r[0].rstrip("=")]=r[1:]
 return {"path":path,"version":ver,"meta":meta,"columns":cols,"data":data}
def sweep_map(p):
 sig=p["meta"].get("Signals",[]);sig=[x for x in sig.split(",") if x] if isinstance(sig,str) else sig;cols=[c for c in p["columns"] if c!="Time (s)"];o=defaultdict(dict)
 if len(sig)==len(cols):
  for c,s in zip(cols,sig):m=re.search(r"Trace #(\d+)",c);o[int(m.group(1)) if m else len(o)+1][str(s)]=c
 else:
  for i,c in enumerate(cols,1):m=re.search(r"Trace #(\d+)",c);o[int(m.group(1)) if m else i]["signal"]=c
 return dict(sorted(o.items()))
def infer_cell_round(path):
 path=Path(path);s=str(path).replace("\\","/");name=path.stem
 if "Control_All Dorsal" in s:m=re.search(r"Cell_(\d+)",s);return f"DH_Cell_{m.group(1) if m else name}","DH",name
 if "Control_All Ventral" in s:m=re.match(r"(\d+)_VH_(\d+)",name);return (f"VH_Cell_{m.group(1)}","VH",f"round_{m.group(2)}") if m else (f"VH_{name}","VH",name)
 return name,"unknown",name
def detect_edges(t,x):
 dt=float(np.median(np.diff(t)));xs=smooth(np.asarray(x,float),dt,.05);dx=np.diff(xs);dur=float(t[-1]-t[0]);vi=np.where((t[1:]>=t[0]+.05*dur)&(t[1:]<=t[0]+.6*dur))[0];on=int(vi[np.argmax(dx[vi])]) if len(vi) else int(np.argmax(dx));vf=np.where((t[1:]>=t[on+1]+5)&(t[1:]<=t[-1]-2))[0];off=int(vf[np.argmin(dx[vf])]) if len(vf) else int(np.argmin(dx[on+1:])+on+1);return float(t[on+1]),float(t[off+1])
def artifact_mask(y):
 y=np.asarray(y,float);e=np.zeros_like(y);e[1:-1]=y[1:-1]-.5*(y[:-2]+y[2:]);mad=1.4826*np.median(np.abs(e[1:-1]-np.median(e[1:-1])));return np.abs(e)>max(2.,12*mad)
def process_control_atfs(root):
 fr=[];tr=[]
 for path in sorted(Path(root).rglob("*.atf")):
  p=parse_atf(path);sm=sweep_map(p);d=p["data"];t=d["Time (s)"].to_numpy(float);cell,region,rnd=infer_cell_round(path);src=None
  for s in ("IP_curr","IP_volt","Ipatch_R"):
   cs=[m[s] for m in sm.values() if s in m]
   if cs:src=d[cs].mean(axis=1).to_numpy(float);break
  if src is None:continue
  on,off=detect_edges(t,src)
  for sw,cs in sm.items():
   if sw>6:continue
   col=cs.get("Ipatch_R",next(iter(cs.values())));v=d[col].to_numpy(float);mask=artifact_mask(v);f=extract_features(t,v,on,off,mask)
   fr.append({"condition":"CONTROL","file":path.name,"cell_id":cell,"region":region,"round_id":rnd,"sweep":sw,"current_na":CURRENTS_NA[sw-1],"onset_s":on,"offset_s":off,"artifact_fraction":float(mask.mean()),**f})
   stride=max(1,int(round(.01/np.median(np.diff(t)))))
   for ti,vi in zip(t[::stride],v[::stride]):tr.append({"cell_id":cell,"round_id":rnd,"sweep":sw,"t_s":ti,"Vm":vi})
 return pd.DataFrame(fr),pd.DataFrame(tr)
def load_target_csvs(data_dir):
 rows=[];traces={}
 for cond in ("CONTROL","MFA","BARIUM"):
  path=Path(data_dir)/f"{cond}_TRACES.csv";arr=np.loadtxt(path,delimiter=",");t=arr[:,0]/1000.;_,on,off,_=PROTOCOL_MS[cond];on/=1000;off/=1000
  for i,c in enumerate(CURRENTS_NA,1):y=arr[:,i];rows.append({"condition":cond,"sweep":i,"current_na":c,"source":"legacy_single_cell_target",**extract_features(t,y,on,off)});traces[(cond,c)]=(t,y)
 return pd.DataFrame(rows),traces
def aggregate_cells(df):return df.groupby(["condition","cell_id","region","sweep","current_na"],as_index=False)[list(FEATURE_NAMES)].median()
def block_boot(t,y,on,off,reps,seed):
 rng=np.random.default_rng(seed);rawdt=float(np.median(np.diff(t)));st=max(1,int(round(.005/max(rawdt,1e-12))));t=np.asarray(t)[::st];y=np.asarray(y)[::st];dt=float(np.median(np.diff(t)));sm=smooth(y,dt,.05);res=y-sm;block=max(5,int(round(.25/dt)));n=len(y);out=[]
 for _ in range(reps):
  parts=[]
  while sum(map(len,parts))<n:
   a=int(rng.integers(0,max(1,n-block)));parts.append(res[a:a+block])
  try:f=extract_features(t,sm+np.concatenate(parts)[:n],on,off);out.append([f[k] for k in FEATURE_NAMES])
  except Exception:pass
 return np.asarray(out,float)
def build_uncertainty(cells,targets,traces,reps,seed):
 out={};rng=np.random.default_rng(seed)
 for cond in ("CONTROL","MFA","BARIUM"):
  for cur in CURRENTS_NA:
   r=targets[(targets.condition==cond)&(targets.current_na==cur)].iloc[0];target=np.array([r[k] for k in FEATURE_NAMES],float)
   if cond=="CONTROL":
    X=cells[cells.current_na==cur][list(FEATURE_NAMES)].to_numpy(float);med=np.nanmedian(X,axis=0);Xi=np.where(np.isfinite(X),X,med);cov=LedoitWolf().fit(Xi).covariance_;boot=Xi[rng.integers(0,len(Xi),size=max(reps,len(Xi)))];center=np.mean(Xi,axis=0);source="six_independent_CONTROL_cells_repeated_rounds_aggregated"
   else:
    t,y=traces[(cond,cur)];_,on,off,_=PROTOCOL_MS[cond];boot=block_boot(t,y,on/1000,off/1000,max(100,reps//4),seed+cur+(1000 if cond=="MFA" else 2000));med=np.nanmedian(boot,axis=0);B=np.where(np.isfinite(boot),boot,med);cov=LedoitWolf().fit(B).covariance_;center=np.nanmedian(B,axis=0);source="single_cell_target_moving_block_bootstrap_technical_only"
   out[(cond,cur)]={"target":target,"center":center,"cov":cov,"bootstrap":boot,"source":source,"feature_names":FEATURE_NAMES}
 return out
