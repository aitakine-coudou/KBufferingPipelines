from __future__ import annotations
import hashlib, json, os, sys, importlib.metadata as metadata
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import qmc

from stage337.common import (CURRENTS, FEATURES, PARAMS, DEFAULTS, ContractError,
                            require, sha, atomic_json, csv, read as legacy_read, feature, bools)
from stage337.inputs import source_panel, baseline, registry, normalize_predictions
from stage337.scoring import acceptance
from . import VERSION


def read(path, **kwargs):
    # Preserve stored operator doubles so exact job fingerprints survive a restart.
    kwargs.setdefault("float_precision", "round_trip")
    return legacy_read(path, **kwargs)

PEAK = "peak_depolarization_mV"
FAMILIES = {
 "alphaS_x_Pkgap": ["Pkgap_factor","alpha_s_factor"],
 "rhoAlpha_x_Pkgap": ["Pkgap_factor","rho_alpha_factor"],
 "alphaS_x_Pkgap_x_T50": ["Pkgap_factor","alpha_s_factor","gate_midpoint_shift_mM"],
 "alphaS_x_Pkgap_x_kappa": ["Pkgap_factor","alpha_s_factor","gate_slope_factor"],
 "rhoAlpha_x_Pkgap_x_T50": ["Pkgap_factor","rho_alpha_factor","gate_midpoint_shift_mM"],
 "rhoAlpha_x_Pkgap_x_kappa": ["Pkgap_factor","rho_alpha_factor","gate_slope_factor"],
}
BOUNDS = {"Pkgap_factor":[.1,1.],"alpha_s_factor":[.3,1.],"rho_alpha_factor":[.3,1.],
          "gate_midpoint_shift_mM":[0.,50.],"gate_slope_factor":[.25,1.],"gki_factor":[.001,1.]}

def digest(x):
    return hashlib.sha256(json.dumps(x,sort_keys=True,allow_nan=False).encode()).hexdigest()

def tree(root):
    return {str(p.relative_to(root)):sha(p) for p in sorted(Path(root).rglob("*.py"))
            if "__pycache__" not in p.parts}

def env():
    libs=["numpy","scipy","pandas","scikit-learn","statsmodels","patsy","matplotlib"]
    return {"python":sys.version,"packages":{k:metadata.version(k) for k in libs}}

def load(path):
    path=Path(path).expanduser().resolve(strict=True)
    c=json.loads(path.read_text());require(c["version"]==VERSION,"Wrong Stage338 config")
    require(c["bounds"]==BOUNDS,"Bounds changed; create a reviewed new design, not an in-place edit")
    require(c["lanes"]==["strict","predictive"],"Both lanes required")
    return c,path,Path(c["output_dir"])

def configure(profile_config, output_config, run_name="stage338_final_search"):
    pc=Path(profile_config).expanduser().resolve(strict=True)
    old=json.loads(pc.read_text()); out=Path(old["input_results"]).resolve()/run_name
    require(out.parent==Path(old["input_results"]).resolve() and out!=Path(old["output_dir"]).resolve(),
            "Output must be a new sibling of the completed Stage337 directory")
    c={"version":VERSION,"profile_config":str(pc),"previous_results":str(Path(old["output_dir"]).resolve()),
       "output_dir":str(out),"pipeline_root":str(Path(old["pipeline_root"]).resolve()),
       "bounds":BOUNDS,"lanes":["strict","predictive"],"seed":338,"scrambles":4,
       "points_per_dimension":{"2":256,"3":512},
       "ray_directions_per_family":2,"ray_steps":21,"local_points_per_direction":64,
       "basin_points":64,"basin_radius":.04,"basin_max_coverage_loss":.10,
       "pair_pool_size":64,"shortlist_per_hypothesis":3,
       "dt_ms":old["dt_ms"],"solver_timeout_s":120,
       "peak_target_policy":"reuse_sealed_original_targets",
       "age_policy":"optional_confirmed_metadata_sensitivity_only",
       "success_policy":"all_sources_6of6_and_all_three_cohort_peak_contrasts",
       "classifier_in_ranking":False,"secondary_signatures_in_ranking":False,
       "prior_used_for_global_screen":False,
       "inference_status":"adaptive_model_validation_not_independent_biological_confirmation"}
    op=Path(output_config).resolve();require(not op.exists(),"Refusing to overwrite config")
    require(not out.exists(),"Use a new run name; output already exists")
    atomic_json(c,op);return c

def protected(c):
    old=json.loads(Path(c["profile_config"]).read_text())
    paths=[Path(c["profile_config"]),Path(old["base_config"]),Path(old["source_manifest"]),
           Path(old["baseline_profiles"]),Path(old["uncertainty_registry"]),Path(old["experimental_features"])]
    prior=Path(c["previous_results"])
    paths += [prior/"experimental_signature_targets.csv",prior/"experiment_output_integrity.json"]
    for name in ["experimental_cells.csv.gz","convergence_point_regions.csv.gz","pilot_point_regions.csv.gz",
                 "mfa_ray_point_regions.csv.gz","old_mfa_point_regions.csv.gz"]:
        if (prior/name).exists():paths.append(prior/name)
    for name in ["stage337","stage33","astrodeg","stage3","stage31","stage32","stage338"]:
        p=Path(c["pipeline_root"])/name
        require(p.is_dir(),f"Missing installed dependency {p}")
        paths += [f for f in p.rglob("*.py") if "__pycache__" not in f.parts]
    paths += list(Path(c["pipeline_root"]).glob("*stage338*.py"))
    return sorted(set(p.resolve(strict=True) for p in paths))

def preflight(c,cp,out):
    old=json.loads(Path(c["profile_config"]).read_text())
    src=source_panel(Path(old["source_manifest"])); b=baseline(Path(old["baseline_profiles"]),src)
    reg=registry(Path(old["uncertainty_registry"]))
    require(src.r.value_counts().to_dict()=={"DH":12,"VH":8},
            "Expected currently approved 12-DH/8-VH panel; review any difference")
    prior=Path(c["previous_results"])
    # Verify the experimental primary targets against their prior sealed artifact.
    seal=json.loads((prior/"experiment_output_integrity.json").read_text())
    item=next((x for x in seal["outputs"] if x["path"]=="experimental_signature_targets.csv"),None)
    require(item is not None and sha(prior/item["path"])==item["sha256"],"Experimental targets changed")
    t=read(prior/"experimental_signature_targets.csv"); t=t.loc[t.feature.eq(PEAK)].copy()
    require(len(t)==9 and t.status.eq("AVAILABLE").all(),"Need 9 finite primary peak contrast targets")
    for col in ["estimate","bootstrap_ci_low","bootstrap_ci_high","bootstrap_sd"]:
        require(np.isfinite(t[col]).all(),f"Nonfinite targets: {col}")
    require((t.bootstrap_ci_low<=t.bootstrap_ci_high).all() and t.bootstrap_sd.gt(0).all(),"Invalid target bounds")
    expected={"config_sha256":sha(cp),"files":{str(p):sha(p) for p in protected(c)},
              "environment":env(),"source_count":len(src),"version":VERSION}
    out.mkdir(parents=True,exist_ok=True);p=out/"contract.json"
    if p.exists():require(json.loads(p.read_text())==expected,"Existing contract differs; new run required")
    else:atomic_json(expected,p)
    csv(src,out/"sources.csv");csv(b,out/"baseline.csv.gz");csv(t,out/"peak_targets.csv")
    # This is only an inventory, not a claim that a completed replay passed.
    rp=[]
    for f in sorted((prior/"trace_overlay_v3372").glob("*/trace_qc_summary.json")):
        s=json.loads(f.read_text());s["path"]=str(f);rp.append(s)
    atomic_json(rp,out/"previous_replay_inventory.json")
    return {"status":"PASS","sources":src.r.value_counts().to_dict(),"baseline_rows":len(b),
            "old_code_modified":False,"secondary_signature_fitting":False,"prior_trace_reports":len(rp)}

def verify(c,cp,out):
    p=out/"contract.json";require(p.exists(),"Run preflight first")
    x=json.loads(p.read_text());require(x["config_sha256"]==sha(cp),"Config changed")
    require(x["environment"]==env(),"Environment changed after freeze; review/new run")
    for path,h in x["files"].items():
        require(Path(path).is_file() and sha(Path(path))==h,f"Frozen input/code changed: {path}")
    return digest(x)



def operator_control_baseline(out, sources):
    """Canonical CONTROL features for operator-effect scoring.

    These are fresh CONTROL replays evaluated with the same runtime, CONTROL
    protocol, simulation_dt_ms, and feature extractor used for perturbation
    operator simulations.  The upstream frozen source-current table remains the
    source-qualification/stimulation-coordinate record and is not overwritten.
    """
    p=Path(out)/"operator_resolution_CONTROL_baseline.csv.gz"
    require(p.exists(),"Run probe before scoring; canonical operator-resolution CONTROL baseline is missing")
    d=read(p)
    require({"sid","r","current",*FEATURES}.issubset(d.columns),"Canonical CONTROL baseline schema incomplete")
    require(set(d.sid.astype(str))==set(sources.sid.astype(str)),"Canonical CONTROL baseline source set changed")
    require(not d.duplicated(["sid","current"]).any(),"Duplicate canonical CONTROL source/current rows")
    require(d.groupby("sid").current.nunique().eq(6).all(),"Canonical CONTROL baseline missing currents")
    require(np.isfinite(pd.to_numeric(d[PEAK],errors="coerce")).all(),"Canonical CONTROL peak values must be finite")
    return d

def from_unit(family,u):
    op=dict(DEFAULTS)
    for k,v in zip(FAMILIES[family],u):
        lo,hi=BOUNDS[k]
        op[k]=float(lo+(hi-lo)*v if k=="gate_midpoint_shift_mM" else np.exp(np.log(lo)+v*np.log(hi/lo)))
    return op

def to_unit(family,op):
    vals=[]
    for k in FAMILIES[family]:
        lo,hi=BOUNDS[k];v=float(op[k])
        vals.append((v-lo)/(hi-lo) if k=="gate_midpoint_shift_mM" else np.log(v/lo)/np.log(hi/lo))
    return np.asarray(vals)

def ray(op,lam):
    require(0<=lam<=1,"Ray lambda outside [0,1]")
    return {k:float(op[k]*lam if k=="gate_midpoint_shift_mM" else np.exp(lam*np.log(op[k])))
            for k in PARAMS}

def point(family,op,stage,**tags):
    x={"family":family,"condition":"MFA","stage":stage,**op,**tags}
    x["point_id"]="P"+digest(x)[:22];return x

def design(c):
    points=[]
    for fi,fam in enumerate(FAMILIES):
        n=int(c["points_per_dimension"][str(len(FAMILIES[fam]))])
        require(n&(n-1)==0 and n>0,"Sobol budget must be a positive power of 2")
        for scramble in range(c["scrambles"]):
            eng=qmc.Sobol(len(FAMILIES[fam]),scramble=True,seed=c["seed"]+fi*1009+scramble*100003)
            us=eng.random_base2(int(np.log2(n)))
            for i,u in enumerate(us):
                points.append(point(fam,from_unit(fam,u),"screen",scramble=scramble,index=i))
        points.append(point(fam,DEFAULTS,"reference",reference="identity"))
    return pd.DataFrame(points)

def select_screen(points,budget):
    d=points.loc[points.stage.eq("screen")].copy()
    if str(budget)!="full":
        n=int(budget);require(n>0 and n&(n-1)==0,"Budget must be power of two")
        d=d.loc[d["index"]<n]
    return pd.concat([d,points.loc[points.stage.eq("reference")]],ignore_index=True)

def score_raw(raw,src,b,reg):
    d=acceptance(normalize_predictions(raw,src,"stage338"),reg)
    # One region-level numerical operator, constant across its sources and currents.
    for k in PARAMS:
        require(d.groupby(["point","r"])[k].nunique(dropna=False).le(1).all(),f"Variable {k} within phenotype")
    require(not d.duplicated(["point","sid","current"]).any(),"Duplicate endpoint")
    for pid,g in d.groupby("point"):
        require(set(g.sid)==set(src.sid),"Changing source denominator")
        require(g.groupby("sid").current.nunique().eq(6).all(),"Missing currents, including failed rows")
    z=d.merge(b[["sid","current",PEAK]],on=["sid","current"],suffixes=("","__control"),validate="many_to_one")
    x=z.current.map(dict(zip(CURRENTS,np.arange(6)-2.5))).to_numpy()
    valid=z.simulation_ok & z.physical & np.isfinite(z[PEAK]) & np.isfinite(z[PEAK+"__control"])
    z["_weighted_delta"]=((z[PEAK]-z[PEAK+"__control"])*x).where(valid)
    z["_valid_delta"]=valid.astype(int)
    agg={"r":"first","q":"first","family":"first","_weighted_delta":"sum","_valid_delta":"sum",
         "simulation_ok":"sum","physical":"sum","expected_nfeatures":"min",
         "expected_strict":"sum","expected_predictive":"sum",
         "overlap_strict":"sum","overlap_predictive":"sum"}
    p=z.groupby(["point","sid"]).agg(agg).reset_index()
    p["delta_peak"]=(p["_weighted_delta"]/17.5).where(p["_valid_delta"].eq(6))
    for lane in ["strict","predictive"]:p[lane+"_n"]=p["expected_"+lane].astype(int)
    p["all_seven_features"]=p.expected_nfeatures.eq(7)
    return p,d

def region_scores(profiles,points):
    rows=[]
    for (pid,r),g in profiles.groupby(["point","r"]):
        row={"point_id":pid,"r":r,"n_sources":g.sid.nunique(),"delta_peak":g.delta_peak.mean()
             if np.isfinite(g.delta_peak).all() else np.nan,
             "all_seven_features":bool(g.all_seven_features.all()),
             "n_errors":int((g.simulation_ok<6).sum()),"min_physical_count":int(g.physical.min())}
        for lane in ["strict","predictive"]:
            ns=g[lane+"_n"].to_numpy()
            for n in [6,5,4]:row[f"{lane}_ge{n}"]=float(np.mean(ns>=n))
            row[lane+"_mean_n"]=float(np.mean(ns))
            row[lane+"_q25_n"]=float(np.quantile(ns,.25))
        rows.append(row)
    return pd.DataFrame(rows).merge(points,on="point_id",validate="many_to_one")

def target_dict(t,condition="MFA"):
    g=t.loc[(t.feature==PEAK)&(t.contrast=="CONTROL_to_"+condition)]
    require(len(g)==3,"Missing three primary target components")
    return g.set_index("component").to_dict("index")

def signature(dh,vh,td):
    dh=np.asarray(dh,float);vh=np.asarray(vh,float)
    ok=np.isfinite(dh)&np.isfinite(vh);mis=np.zeros(dh.shape)
    for comp,v in [("delta_DH",dh),("delta_VH",vh),("delta_DH_minus_VH",dh-vh)]:
        t=td[comp];ok &= (v>=t["bootstrap_ci_low"])&(v<=t["bootstrap_ci_high"])
        if t["supported_sign"]:ok &= v*t["supported_sign"]>0
        mis=np.maximum(mis,np.abs(v-t["estimate"])/max(t["bootstrap_sd"],1e-12))
    return ok,np.where(np.isfinite(mis),mis,np.inf)

def pair(a,b,td,lane):
    # a and b already contain one row per phenotype point; vectorized Cartesian product.
    d=a.add_prefix("DH_").merge(b.add_prefix("VH_"),how="cross")
    if d.empty:return d
    for n in [6,5,4]:d[f"balanced_ge{n}"]=np.minimum(d[f"DH_{lane}_ge{n}"],d[f"VH_{lane}_ge{n}"])
    d["balanced_mean_n"]=np.minimum(d[f"DH_{lane}_mean_n"],d[f"VH_{lane}_mean_n"])
    ok,mis=signature(d.DH_delta_peak,d.VH_delta_peak,td)
    d["peak_compatible"]=ok;d["peak_mismatch"]=mis
    d["all_sources_joint"]=ok&d.balanced_ge6.eq(1)
    # Three explicit levels; no claim that 4/6 or any 6/6 subset validates all sources.
    d["feasibility_level"]=np.select([d.all_sources_joint,ok&d.balanced_ge6.gt(0),ok],[3,2,1],default=0)
    d["lane"]=lane
    d["all_seven_features"]=d.DH_all_seven_features & d.VH_all_seven_features
    return d

def rank(d):
    if d.empty:return d
    return d.sort_values(["feasibility_level","balanced_ge6","balanced_ge5","balanced_ge4",
                          "balanced_mean_n","peak_mismatch"],
                         ascending=[False,False,False,False,False,True],kind="stable")

def pool(d,lane,target,n):
    # Cover both fit quality AND regional peak change. No acceptance-only prescreen.
    base=[f"{lane}_ge6",f"{lane}_ge5",f"{lane}_mean_n"]
    a=d.sort_values(base,ascending=False,kind="stable").head(n//2)
    z=d.assign(_res=np.abs(d.delta_peak-target["estimate"])/max(target["bootstrap_sd"],1e-12))
    z["_regional_ok"]=z.delta_peak.between(target["bootstrap_ci_low"],target["bootstrap_ci_high"])
    z=z.sort_values(["_regional_ok","_res"]+base,ascending=[False,True,False,False,False])
    idx=list(dict.fromkeys(list(a.index)+list(z.index)))[:n]
    return d.loc[idx]

def candidate_search(rs,targets,c):
    records=[]
    def keep(d,label):
        if d.empty:return
        d=rank(d).copy();d["hypothesis"]=label
        selected=pd.concat([d.head(c["shortlist_per_hypothesis"]),
                            d.loc[d.peak_compatible].head(c["shortlist_per_hypothesis"])])
        records.append(selected.drop_duplicates(["DH_point_id","VH_point_id"]))
    td=target_dict(targets)
    for lane in c["lanes"]:
        allA=[];allB=[]
        for fam,g in rs.groupby("family"):
            a=g.loc[g.r.eq("DH")];b=g.loc[g.r.eq("VH")]
            common=sorted(set(a.point_id)&set(b.point_id))
            # Shared points are one-to-one, not an n^2 join.
            for chunk in np.array_split(common,max(1,len(common)//64+1)):
                aa=a.loc[a.point_id.isin(chunk)];bb=b.loc[b.point_id.isin(chunk)]
                pp=pair(aa,bb,td,lane);pp=pp.loc[pp.DH_point_id.eq(pp.VH_point_id)]
                keep(pp,"H0")
            ap=pool(a,lane,td["delta_DH"],c["pair_pool_size"])
            bp=pool(b,lane,td["delta_VH"],c["pair_pool_size"])
            keep(pair(ap,bp,td,lane),"H2")
            allA.append(ap);allB.append(bp)
            if "ray_id" in g:
                for rayid,rr in g.dropna(subset=["ray_id"]).groupby("ray_id"):
                    pp=pair(rr.loc[rr.r.eq("DH")],rr.loc[rr.r.eq("VH")],td,lane)
                    keep(pp,"H1_EXACT_RAY")
                    keep(pp.loc[pp.VH_lam<=pp.DH_lam+1e-12],"H1_ORDERED_EXACT_RAY")
        ap=pool(pd.concat(allA),lane,td["delta_DH"],c["pair_pool_size"])
        bp=pool(pd.concat(allB),lane,td["delta_VH"],c["pair_pool_size"])
        h3=pair(ap,bp,td,lane)
        # Ensure greater flexibility contains the same-family retained alternatives.
        h2=[r for r in records if r.hypothesis.iloc[0]=="H2" and r.lane.iloc[0]==lane]
        if h2:h3=pd.concat([h3]+h2,ignore_index=True)
        keep(h3,"H3_EXPLORATORY")
    out=pd.concat(records,ignore_index=True)
    out=out.drop_duplicates(["lane","hypothesis","DH_point_id","VH_point_id"])
    out["candidate_id"]=[digest([r.lane,r.hypothesis,r.DH_point_id,r.VH_point_id])[:24]
                         for r in out.itertuples()]
    return rank(out)

def candidate_maps(row):
    return {r:{k:float(row[r+"_"+k]) for k in PARAMS} for r in ["DH","VH"]}
