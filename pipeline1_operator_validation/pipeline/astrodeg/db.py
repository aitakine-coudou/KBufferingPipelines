from __future__ import annotations
from pathlib import Path
from typing import Any
import json,re,sqlite3
import numpy as np,pandas as pd

PARAM_KEYS=("eps","eps_middle","gki","pk","gs","gt","ca","d","w_a","wo","wo_middle","K_bath_value_middle","gl_a","Va_s","Va_l","switching_function","zth","zs","hill_coefficient","K_d")

def normalize_params(params:dict[str,Any])->dict[str,Any]:
 p=dict(params); aliases={"Zth":"zth","Zs":"zs","Z_th":"zth","Z_s":"zs","w_o_middle":"wo_middle"}
 for a,b in aliases.items():
  if a in p and b not in p:p[b]=p[a]
 p.setdefault("eps_middle",1.);p.setdefault("wo_middle",1.);p.setdefault("w_a",2000.);p.setdefault("switching_function","sigmoid")
 return p

def infer_metadata(study_name:str,fallback:str=""):
 s=study_name or fallback;m=re.search(r"(CONTROL|MFA|BARIUM)[_-](\d+)nA",s,re.I)
 if not m:raise ValueError(f"Cannot infer study metadata from {s}")
 exp=m.group(1).upper();cur=int(m.group(2));mode="centered_scaled" if "centered_scaled" in s else ("centered" if "centered" in s else "default")
 obj="L2"
 for q in ("COMBINED","HUBER","LOG_COSH","L1","L2"):
  if re.search(rf"(^|_){q}(_|$)",s,re.I):obj=q;break
 return exp,cur,mode,obj

def decode_param_value(v:float,dist_json:str)->Any:
 try:d=json.loads(dist_json)
 except Exception:return v
 name=str(d.get("name",""));attrs=d.get("attributes",{})
 if name=="CategoricalDistribution":
  choices=attrs.get("choices",[]);i=int(round(float(v)))
  if not 0<=i<len(choices):raise ValueError(f"category {i} outside {choices}")
  return choices[i]
 if name=="IntDistribution":return int(round(float(v)))
 return float(v)

def read_fixed_params(path:Path)->dict[str,Any]:
 with sqlite3.connect(path) as con:
  d=pd.read_sql_query("SELECT value_json FROM trial_system_attributes WHERE key='fixed_params' ORDER BY trial_id LIMIT 1",con)
 return normalize_params(json.loads(d.iloc[0,0])) if not d.empty else {}

def read_trials(path:str|Path,top_n:int|None=None,trial_numbers:set[int]|None=None,penalty:float=1e7)->pd.DataFrame:
 path=Path(path)
 with sqlite3.connect(path) as con:
  sn=pd.read_sql_query("SELECT study_name FROM studies ORDER BY study_id LIMIT 1",con)
  args=[]
  if trial_numbers:
   ph=",".join("?" for _ in trial_numbers)
   where=f"WHERE t.number IN ({ph}) AND t.state='COMPLETE' AND v.value < ?"
   args=list(map(int,trial_numbers))+[float(penalty)]
   order_limit="ORDER BY v.value ASC, t.number ASC"
  else:
   where="WHERE t.state='COMPLETE' AND v.value < ?"
   args=[float(penalty)]
   order_limit="ORDER BY v.value ASC, t.number ASC" + (" LIMIT ?" if top_n else "")
   if top_n: args.append(int(top_n))
  tr=pd.read_sql_query(f"""SELECT t.trial_id,t.number trial_number,t.state,v.value objective FROM trials t JOIN trial_values v ON v.trial_id=t.trial_id AND v.objective=0 {where} {order_limit}""",con,params=args)
  if tr.empty:return pd.DataFrame()
  ids=tr.trial_id.astype(int).tolist();ph=",".join("?" for _ in ids)
  pars=pd.read_sql_query(f"SELECT trial_id,param_name,param_value,distribution_json FROM trial_params WHERE trial_id IN ({ph})",con,params=ids)
 study=str(sn.iloc[0,0]) if not sn.empty else path.stem;exp,cur,mode,obj=infer_metadata(study,path.stem);fixed=read_fixed_params(path)
 tr=tr[(tr.state.astype(str).str.upper()=="COMPLETE") & pd.to_numeric(tr.objective,errors="coerce").notna() & (pd.to_numeric(tr.objective,errors="coerce")<penalty)]
 pmap={}
 for r in pars.itertuples(index=False):pmap.setdefault(int(r.trial_id),{})[str(r.param_name)]=decode_param_value(r.param_value,r.distribution_json)
 rows=[]
 for r in tr.itertuples(index=False):
  p=normalize_params({**fixed,**pmap.get(int(r.trial_id),{})})
  x={"db_file":path.name,"db_path":str(path),"study_name":study,"experiment":exp,"current_na":cur,"target_mean_mode":mode,"objective_type":obj,"trial_id":int(r.trial_id),"trial_number":int(r.trial_number),"objective":float(r.objective)}
  for k in PARAM_KEYS:x[k]=p.get(k,np.nan)
  x["Pkgap"]=float(p.get("pk",np.nan))*float(p.get("d",np.nan));x["alpha_t"]=float(p.get("gt",np.nan))*1600/(float(p.get("w_a",2000))*96485);x["alpha_s"]=float(p.get("gs",np.nan))*1600/(float(p.get("w_a",2000))*96485)
  rows.append(x)
 out=pd.DataFrame(rows).sort_values(["objective","trial_number"]).reset_index(drop=True)
 return out.head(top_n).copy() if top_n else out

def read_all(data_dir:str|Path,top_n:int|None)->pd.DataFrame:
 fs=[]
 for p in sorted(Path(data_dir).glob("*.db")):
  q=read_trials(p,top_n=top_n)
  if not q.empty:fs.append(q)
 if not fs:raise FileNotFoundError(f"No DBs in {data_dir}")
 return pd.concat(fs,ignore_index=True)

def read_selected(data_dir:str|Path,keys:pd.DataFrame)->pd.DataFrame:
 fs=[]
 for db,g in keys.groupby("db_file"):
  p=Path(data_dir)/str(db)
  if p.exists():
   q=read_trials(p,trial_numbers=set(g.trial_number.astype(int)))
   if not q.empty:fs.append(q)
 return pd.concat(fs,ignore_index=True).drop_duplicates(["db_file","trial_number"]) if fs else pd.DataFrame()

def read_search_spaces(data_dir:str|Path)->pd.DataFrame:
 rows=[]
 for p in sorted(Path(data_dir).glob("*.db")):
  with sqlite3.connect(p) as con:d=pd.read_sql_query("SELECT param_name,distribution_json FROM trial_params GROUP BY param_name,distribution_json",con)
  exp,cur,_,_=infer_metadata(p.stem,p.stem)
  for r in d.itertuples(index=False):
   try:j=json.loads(r.distribution_json);a=j.get("attributes",{})
   except Exception:j={};a={}
   rows.append({"db_file":p.name,"experiment":exp,"current_na":cur,"parameter":r.param_name,"distribution":j.get("name"),"low":a.get("low",np.nan),"high":a.get("high",np.nan),"choices":json.dumps(a.get("choices",[]))})
 return pd.DataFrame(rows)
