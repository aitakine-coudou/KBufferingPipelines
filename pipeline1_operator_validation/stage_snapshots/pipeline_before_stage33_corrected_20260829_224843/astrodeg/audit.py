from __future__ import annotations
from pathlib import Path
import ast,re,subprocess,sys
import pandas as pd

def audit_script(path:str|Path)->list[dict]:
 p=Path(path);text=p.read_text(errors="replace");rows=[]
 try:compile(text,str(p),"exec");rows.append({"file":p.name,"severity":"info","issue":"syntax","detail":"compiles"})
 except SyntaxError as e:rows.append({"file":p.name,"severity":"error","issue":"syntax_error","detail":f"line {e.lineno}: {e.msg}"})
 try:
  tree=ast.parse(text);defs={}
  for n in ast.walk(tree):
   if isinstance(n,(ast.FunctionDef,ast.AsyncFunctionDef)):defs.setdefault(n.name,[]).append(n.lineno)
  for n,ls in defs.items():
   if len(ls)>1:rows.append({"file":p.name,"severity":"warning","issue":"duplicate_definition","detail":f"{n} defined {len(ls)} times at lines {ls}"})
  top_calls=[]
  for n in tree.body:
   if isinstance(n,ast.Expr) and isinstance(n.value,ast.Call):top_calls.append((n.lineno,ast.unparse(n.value.func)))
   elif isinstance(n,ast.Assign) and isinstance(n.value,ast.Call):top_calls.append((n.lineno,ast.unparse(n.value.func)))
  if top_calls:rows.append({"file":p.name,"severity":"warning","issue":"not_import_safe","detail":f"{len(top_calls)} top-level calls; examples {top_calls[:8]}"})
 except Exception:pass
 checks={"hardcoded_colab_paths":r"/content/|google\.colab","automatic_dependency_install":r"pip.*install|check_call\(.*pip","absolute_Ko_sqrt":r"sqrt\(np\.abs\(K_o\)|sqrt\(abs\(Ko\)","ratio_clipping":r"K_ratio.*1e-8|clip.*K_ratio","denominator_clamp":r"denominator.*1e-8|denom.*1e-12","objective_fallback_acceptance":r"fallback.*accepted|objective_fallback","all_conditions_pooled_default":r"DEFAULT_THRESHOLD_CSV_SOURCE_CONDITION\s*=\s*[\"']all_conditions","file_as_independent_unit":r"independent experimental unit\s*=\s*`file`|groups=d\[\"file_id\"\]"}
 for issue,pat in checks.items():
  n=len(re.findall(pat,text,re.I|re.S))
  if n:rows.append({"file":p.name,"severity":"warning","issue":issue,"detail":f"pattern found {n} time(s)"})
 return rows

def audit_all(paths:list[str])->pd.DataFrame:
 rows=[]
 for p in paths:rows.extend(audit_script(p))
 rows.extend([
 {"file":"filtered_basline_sweep.py / unified classifier","severity":"critical","issue":"categorical_optuna_decode","detail":"Direct SQLite param_value stores categorical indices; switching_function must be decoded from distribution_json."},
 {"file":"astro_kpump_atf_analysis.py","severity":"critical","issue":"experimental_unit","detail":"Repeated ATF files/rounds from the same biological cell must not be treated as independent cells."},
 {"file":"filtered_basline_sweep.py","severity":"critical","issue":"feature_definition_mismatch","detail":"Experimental and post-optimization feature extractors use different windows/crossing rules; threshold comparisons are not the same statistic."},
 {"file":"unified classifier","severity":"warning","issue":"quantile_phenotype_instability","detail":"33/67% bins are sample-dependent. Continuous mechanism scores should be primary and labels must pass structural robustness."},
 {"file":"legacy candidate table","severity":"critical","issue":"provisional_not_accepted","detail":"The supplied old characterization rows use acceptance_source=top_objective_no_threshold_csv; they are provisional top-objective candidates, not experimentally threshold-accepted configurations."},
 ])
 return pd.DataFrame(rows)
