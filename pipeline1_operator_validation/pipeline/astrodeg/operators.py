from __future__ import annotations
from dataclasses import dataclass, asdict
from itertools import product
from typing import Mapping, Iterable
import math, signal, contextlib
import numpy as np
import pandas as pd
from .config import CURRENTS_NA, NOMINAL_KBATH, PROTOCOL_MS
from .model import ModelOptions, simulate, simulate_safe
from .experimental_complete import extract_features_from_arrays, score_feature_vector


@contextlib.contextmanager
def simulation_timeout(seconds:float=3.0):
    if seconds is None or seconds<=0 or not hasattr(signal,"setitimer"):
        yield; return
    def handler(signum,frame): raise TimeoutError(f"simulation exceeded {seconds} s")
    old=signal.signal(signal.SIGALRM,handler);signal.setitimer(signal.ITIMER_REAL,float(seconds))
    try: yield
    finally:
        signal.setitimer(signal.ITIMER_REAL,0);signal.signal(signal.SIGALRM,old)

@dataclass(frozen=True)
class OperatorGridConfig:
    gs_factors: tuple[float,...]=(0.30,0.50,0.70,0.85,1.00)
    gs_over_gt_factors: tuple[float,...]=(0.30,0.50,0.70,0.85,1.00)
    pkgap_factors: tuple[float,...]=(0.10,0.30,0.50,0.70,0.85,1.00)
    gkir_factors: tuple[float,...]=(0.00,0.10,0.25,0.50,0.75,1.00)
    mfa_anchor_gs: float=0.30
    mfa_anchor_pkgap: float=0.30
    barium_anchor_gkir: float=0.10
    ratio_preserve_geometric_mean: bool=True


def operator_grid_rows(cfg:OperatorGridConfig, target_condition:str):
    target=target_condition.upper()
    rows=[]
    if target=="MFA":
        for g,p in product(cfg.gs_factors,cfg.pkgap_factors):
            rows.append({"operator_family":"gs_x_Pkgap","gs_factor":g,"gs_over_gt_factor":1.0,"Pkgap_factor":p,"gkir_factor":1.0})
        for r,p in product(cfg.gs_over_gt_factors,cfg.pkgap_factors):
            rows.append({"operator_family":"gsOverGt_x_Pkgap","gs_factor":1.0,"gs_over_gt_factor":r,"Pkgap_factor":p,"gkir_factor":1.0})
    elif target=="BARIUM":
        for g,p,k in product(cfg.gs_factors,cfg.pkgap_factors,cfg.gkir_factors):
            rows.append({"operator_family":"gs_x_Pkgap_x_gkir","gs_factor":g,"gs_over_gt_factor":1.0,"Pkgap_factor":p,"gkir_factor":k})
        for r,p,k in product(cfg.gs_over_gt_factors,cfg.pkgap_factors,cfg.gkir_factors):
            rows.append({"operator_family":"gsOverGt_x_Pkgap_x_gkir","gs_factor":1.0,"gs_over_gt_factor":r,"Pkgap_factor":p,"gkir_factor":k})
    else:
        raise ValueError(target_condition)
    return pd.DataFrame(rows)


def options_from_operator(row:Mapping, cfg:OperatorGridConfig, target_condition:str, lambda_s_per_s:float=0.0):
    rf=float(row.get("gs_over_gt_factor",1.0))
    if str(row.get("operator_family","")).startswith("gsOverGt"):
        if cfg.ratio_preserve_geometric_mean:
            gs_mult=math.sqrt(max(rf,0.0));gt_mult=1.0/max(gs_mult,1e-12)
        else:
            gs_mult=rf;gt_mult=1.0
    else:
        gs_mult=float(row.get("gs_factor",1.0));gt_mult=1.0
    return ModelOptions(
        coordinates="G",lambda_s_per_s=float(lambda_s_per_s),
        pkgap_multiplier=float(row.get("Pkgap_factor",1.0)),
        kir_multiplier=float(row.get("gkir_factor",1.0)),
        gs_multiplier=gs_mult,gt_multiplier=gt_mult,
    )


def trace_features(sim,experiment):
    _,on,off,_=PROTOCOL_MS[str(experiment).upper()]
    return extract_features_from_arrays(sim["details"]["t_s"],sim["details"]["V"],on/1000.0,off/1000.0)


def score_regions(features:Mapping, registry, condition:str, current_na:int):
    out={}
    scopes=("pooled",) if condition.upper()=="CONTROL" else ("DH","VH")
    for scope in scopes:
        model=registry.get((condition.upper(),int(current_na),scope))
        if model is None: continue
        s=score_feature_vector(features,model)
        for k,v in s.items():out[f"{scope}_{k}"]=v
    if condition.upper()!="CONTROL":
        a=bool(out.get("DH_accepted",False));b=bool(out.get("VH_accepted",False))
        out["regional_acceptance_class"]="both" if a and b else ("DH_only" if a else ("VH_only" if b else "neither"))
    else:out["regional_acceptance_class"]="pooled_control" if out.get("pooled_accepted",False) else "neither"
    return out


def run_operator_scan(base_rows:pd.DataFrame,registry,target_condition:str,cfg:OperatorGridConfig,dt_ms:float=20.0,lambda_s_per_s:float=0.0,timeout_s:float=3.0,safe_integrator:bool=False,max_nfev:int=60000,grid_override:pd.DataFrame|None=None):
    grid=operator_grid_rows(cfg,target_condition) if grid_override is None else grid_override.copy();records=[]
    target=target_condition.upper()
    for _,base in base_rows.iterrows():
        b=base.to_dict();cur=int(base.current_na)
        base_pkgap=float(base.get("Pkgap",float(base.get("d",1))*float(base.get("pk",np.nan))))
        for _,op in grid.iterrows():
            rec={"configuration_id":base.get("configuration_id",f"{base.get('db_file')}_trial{int(base.get('trial_number',-1))}"),"db_file":base.get("db_file",""),"source_current_na":cur,"target_current_na":cur,"target_condition":target,"base_objective":base.get("objective",np.nan),"base_gs":base.get("gs",np.nan),"base_gt":base.get("gt",np.nan),"base_gki":base.get("gki",np.nan),"base_Pkgap":base_pkgap,**op.to_dict()}
            try:
                opts=options_from_operator(op,cfg,target,lambda_s_per_s)
                if safe_integrator:
                    sim=simulate_safe(b,opts,current_na=cur,experiment=target,dt_ms=dt_ms,max_nfev=max_nfev)
                else:
                    with simulation_timeout(timeout_s):
                        sim=simulate(b,opts,current_na=cur,experiment=target,dt_ms=dt_ms)
                feat=trace_features(sim,target);rec.update({f"feature__{k}":v for k,v in feat.items()});rec.update(score_regions(feat,registry,target,cur));rec["simulation_ok"]=bool(sim["physical"]);rec["min_Ko_mM"]=float(np.nanmin(sim["details"]["Ko"]));rec["max_Ko_mM"]=float(np.nanmax(sim["details"]["Ko"]));rec["result_gs"]=float(sim["params"]["gs"]);rec["result_gt"]=float(sim["params"]["gt"]);rec["result_Pkgap"]=float(sim["params"]["Pkgap"]);rec["result_gkir"]=float(sim["params"]["gkir"])
            except Exception as exc:
                rec.update({"simulation_ok":False,"error":str(exc),"regional_acceptance_class":"simulation_failed"})
            records.append(rec)
    return pd.DataFrame(records)


def derive_effective_epsilon_grids(candidate_rows:pd.DataFrame,n_values:int=5,qlo:float=0.10,qhi:float=0.90):
    rows=[];grids={}
    df=candidate_rows.copy();df["epsilon_effective_stim"]=pd.to_numeric(df["eps"],errors="coerce")*pd.to_numeric(df.get("eps_middle",1.0),errors="coerce")
    for (exp,cur),g in df.groupby(["experiment","current_na"]):
        x=pd.to_numeric(g["epsilon_effective_stim"],errors="coerce").replace([np.inf,-np.inf],np.nan).dropna();x=x[x>0]
        if len(x):
            lo=float(x.quantile(qlo));hi=float(x.quantile(qhi));med=float(x.median())
        else:lo,hi,med=1e-4,1e-2,1e-3
        if not np.isfinite(lo) or lo<=0:lo=max(1e-8,med/10)
        if not np.isfinite(hi) or hi<=lo:hi=max(lo*1.01,med*10)
        vals=np.geomspace(lo,hi,int(n_values));vals=np.unique(np.r_[vals,med])
        grids[(str(exp).upper(),int(cur))]=vals
        for v in vals:rows.append({"condition":str(exp).upper(),"current_na":int(cur),"epsilon_effective_stim":float(v),"q10":lo,"median":med,"q90":hi})
    return grids,pd.DataFrame(rows)


def kbath_grid(current_na:int,half_width_mM:float=1.0,n_values:int=5):
    c=float(NOMINAL_KBATH[int(current_na)]);return np.linspace(max(4.8,c-half_width_mM),c+half_width_mM,int(n_values))


def run_stimulation_scan(base_rows:pd.DataFrame,registry,epsilon_grids,dt_ms:float=20.0,kbath_half_width_mM:float=1.0,kbath_n:int=5,lambda_s_per_s:float=0.0,timeout_s:float=3.0,safe_integrator:bool=False,max_nfev:int=60000):
    records=[]
    for _,base in base_rows.iterrows():
        b=base.to_dict();exp=str(base.experiment).upper();src=int(base.current_na);cid=base.get("configuration_id",f"{base.get('db_file')}_trial{int(base.get('trial_number',-1))}")
        for target_cur in CURRENTS_NA:
            eps_vals=epsilon_grids.get((exp,int(target_cur)))
            if eps_vals is None:continue
            for kb,eps_eff in product(kbath_grid(target_cur,kbath_half_width_mM,kbath_n),eps_vals):
                rec={"configuration_id":cid,"db_file":base.get("db_file",""),"condition":exp,"source_current_na":src,"target_current_na":int(target_cur),"Kbath_middle_mM":float(kb),"epsilon_effective_stim":float(eps_eff),"base_objective":base.get("objective",np.nan)}
                try:
                    opts=ModelOptions(coordinates="G",lambda_s_per_s=lambda_s_per_s,kbath_middle_override=float(kb),epsilon_stim_override=float(eps_eff))
                    if safe_integrator:
                        sim=simulate_safe(b,opts,current_na=int(target_cur),experiment=exp,dt_ms=dt_ms,max_nfev=max_nfev)
                    else:
                        with simulation_timeout(timeout_s):
                            sim=simulate(b,opts,current_na=int(target_cur),experiment=exp,dt_ms=dt_ms)
                    feat=trace_features(sim,exp);rec.update({f"feature__{k}":v for k,v in feat.items()});rec.update(score_regions(feat,registry,exp,int(target_cur)));rec["simulation_ok"]=bool(sim["physical"]);rec["min_Ko_mM"]=float(np.nanmin(sim["details"]["Ko"]));rec["max_Ko_mM"]=float(np.nanmax(sim["details"]["Ko"]))
                except Exception as exc:rec.update({"simulation_ok":False,"error":str(exc),"regional_acceptance_class":"simulation_failed"})
                records.append(rec)
    return pd.DataFrame(records)


def summarize_operator_scan(df:pd.DataFrame):
    if df.empty:return pd.DataFrame(),pd.DataFrame()
    d=df.copy();regions=[r for r in ("DH","VH") if f"{r}_normalized_distance" in d]
    rows=[]
    for keys,g in d.groupby(["target_condition","target_current_na","operator_family","gs_factor","gs_over_gt_factor","Pkgap_factor","gkir_factor"],dropna=False):
        rec=dict(zip(["target_condition","target_current_na","operator_family","gs_factor","gs_over_gt_factor","Pkgap_factor","gkir_factor"],keys));rec["n_configurations"]=g.configuration_id.nunique();rec["simulation_success_fraction"]=g.simulation_ok.mean()
        for r in regions:
            rec[f"{r}_pass_fraction"]=g[f"{r}_accepted"].fillna(False).mean();rec[f"{r}_median_normalized_distance"]=g[f"{r}_normalized_distance"].median()
        rows.append(rec)
    summary=pd.DataFrame(rows)
    best=[]
    for (cid,target,fam),g in d.groupby(["configuration_id","target_condition","operator_family"]):
        for r in regions:
            q=g[np.isfinite(g[f"{r}_normalized_distance"])].sort_values(f"{r}_normalized_distance")
            if q.empty:continue
            x=q.iloc[0];best.append({"configuration_id":cid,"target_condition":target,"operator_family":fam,"region":r,"best_normalized_distance":x[f"{r}_normalized_distance"],"accepted":bool(x[f"{r}_accepted"]),"gs_factor":x.gs_factor,"gs_over_gt_factor":x.gs_over_gt_factor,"Pkgap_factor":x.Pkgap_factor,"gkir_factor":x.gkir_factor,"n_accepted_grid_points":int(g[f"{r}_accepted"].fillna(False).sum()),"n_grid_points":int(len(g))})
    return summary,pd.DataFrame(best)


def summarize_stimulation_scan(df:pd.DataFrame):
    if df.empty:return pd.DataFrame(),pd.DataFrame()
    d=df.copy();regions=("pooled",) if set(d.condition)=={"CONTROL"} else ("pooled","DH","VH")
    best=[]
    for (cid,cond,target),g in d.groupby(["configuration_id","condition","target_current_na"]):
        scopes=("pooled",) if cond=="CONTROL" else ("DH","VH")
        for r in scopes:
            col=f"{r}_normalized_distance";acc=f"{r}_accepted"
            if col not in g:continue
            q=g[np.isfinite(g[col])].sort_values(col)
            if q.empty:continue
            x=q.iloc[0];best.append({"configuration_id":cid,"condition":cond,"source_current_na":int(x.source_current_na),"target_current_na":int(target),"region":r,"best_normalized_distance":x[col],"accepted":bool(x[acc]),"best_Kbath_middle_mM":x.Kbath_middle_mM,"best_epsilon_effective_stim":x.epsilon_effective_stim,"n_accepted_grid_points":int(g[acc].fillna(False).sum()),"n_grid_points":int(len(g))})
    best=pd.DataFrame(best)
    cov=[]
    if not best.empty:
        for (cid,cond,r),g in best.groupby(["configuration_id","condition","region"]):cov.append({"configuration_id":cid,"condition":cond,"region":r,"n_target_currents_accepted":int(g.accepted.sum()),"fraction_currents_accepted":float(g.accepted.mean()),"all_six_currents_accepted":bool(g.accepted.all()),"median_best_normalized_distance":float(g.best_normalized_distance.median())})
    return best,pd.DataFrame(cov)

def stimulation_task_grid(condition:str,epsilon_grids,kbath_half_width_mM:float=1.0,kbath_n:int=5):
    rows=[];cond=str(condition).upper()
    for target_cur in CURRENTS_NA:
        vals=epsilon_grids.get((cond,int(target_cur)))
        if vals is None:continue
        for kb,eps_eff in product(kbath_grid(target_cur,kbath_half_width_mM,kbath_n),vals):
            rows.append({"target_current_na":int(target_cur),"Kbath_middle_mM":float(kb),"epsilon_effective_stim":float(eps_eff)})
    return pd.DataFrame(rows)


def run_stimulation_task_table(base_record:Mapping,registry,tasks:pd.DataFrame,dt_ms:float=20.0,lambda_s_per_s:float=0.0):
    records=[];b=dict(base_record);exp=str(b.get("experiment","CONTROL")).upper();src=int(b.get("current_na",-1));cid=b.get("configuration_id",f"{b.get('db_file','')}_trial{int(b.get('trial_number',-1))}")
    for _,task in tasks.iterrows():
        target_cur=int(task.target_current_na);kb=float(task.Kbath_middle_mM);eps_eff=float(task.epsilon_effective_stim)
        rec={"configuration_id":cid,"db_file":b.get("db_file",""),"condition":exp,"source_current_na":src,"target_current_na":target_cur,"Kbath_middle_mM":kb,"epsilon_effective_stim":eps_eff,"base_objective":b.get("objective",np.nan)}
        try:
            opts=ModelOptions(coordinates="G",lambda_s_per_s=lambda_s_per_s,kbath_middle_override=kb,epsilon_stim_override=eps_eff)
            sim=simulate(b,opts,current_na=target_cur,experiment=exp,dt_ms=dt_ms)
            feat=trace_features(sim,exp);rec.update({f"feature__{k}":v for k,v in feat.items()});rec.update(score_regions(feat,registry,exp,target_cur));rec["simulation_ok"]=bool(sim["physical"]);rec["min_Ko_mM"]=float(np.nanmin(sim["details"]["Ko"]));rec["max_Ko_mM"]=float(np.nanmax(sim["details"]["Ko"]))
        except Exception as exc:rec.update({"simulation_ok":False,"error":str(exc),"regional_acceptance_class":"simulation_failed"})
        records.append(rec)
    return pd.DataFrame(records)
