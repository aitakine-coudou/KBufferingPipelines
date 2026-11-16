"""Freeze every imported MFA mapping and its *pre-Barium* membership strata."""
from __future__ import annotations
from pathlib import Path
import json
import numpy as np
import pandas as pd
from .common import *
from stage337.inputs import source_panel, registry, normalize_predictions
from stage337.scoring import acceptance


def previous(c):
    from stage338.core import load as load338, verify as verify338
    h,hp,ho=load338(c["stage338_config"]);verify338(h,hp,ho)
    require(readj(ho/"smoke.json").get("status")=="PASS","Passed v3382 smoke is required")
    require(readj(ho/"smoke.json").get("condition_checked")=="CONTROL","Wrong historical smoke protocol")
    require(readj(ho/"probe.json").get("status")=="PASS","Passed v3382 probe is required")
    return h,hp,ho,readj(h["profile_config"])


def input_files(c):
    h,hp,ho,pc=previous(c)
    paths={hp,ho/"contract.json",ho/"smoke.json",ho/"probe.json",ho/"sources.csv",
           ho/"baseline.csv.gz",ho/"operator_resolution_CONTROL_baseline.csv.gz",ho/"peak_targets.csv",
           Path(h["profile_config"]),Path(pc["source_manifest"]),Path(pc["baseline_profiles"]),
           Path(pc["uncertainty_registry"]),Path(pc["base_config"])}
    paths.update(Path(p) for p in readj(ho/"contract.json")["files"])
    design=read(ho/"reachability_design.csv")
    paths.add(ho/"reachability_design.csv")
    for pid in design.point_id:
        p=ho/"checkpoints"/"reachability"/(str(pid)+".csv.gz")
        rec=p.with_name(str(pid)+".receipt.json")
        require(p.exists() and rec.exists(),f"Missing completed reachability job: {p}")
        r=readj(rec);require(r.get("sha256")==sha(p) and r.get("n_errors")==0,f"Reachability job changed/failed: {p}")
        paths.update([p,rec])
    if c["include_saved_stage337_finalists"]:
        paths.add(Path(h["previous_results"])/"finalist_current_rows.csv.gz")
    pipe=Path(c["pipeline_root"])
    paths.update(pipe.glob("*stage339*.py"))
    paths.update((pipe/"stage339").glob("*.py"))
    for p in paths:require(p.is_file(),f"Required input missing: {p}")
    return sorted({p.resolve() for p in paths})


def preflight(c,cp,out):
    h,hp,ho,pc=previous(c)
    src=source_panel(Path(pc["source_manifest"]))
    from stage338.core import operator_control_baseline
    control=operator_control_baseline(ho,src)
    require(src.r.value_counts().to_dict()=={"DH":12,"VH":8},"Expected the approved 12-DH/8-VH source panel")
    require(float(c["dt_ms"])==float(h["dt_ms"])==float(pc["dt_ms"]),"Different operator time grids")
    require(np.isfinite(control[list(FEATURES)].to_numpy(float)).all(),"CONTROL reference lacks finite seven-feature values")
    reg=registry(Path(pc["uncertainty_registry"]))
    files=input_files(c)
    record={"version":VERSION,"config_sha256":sha(cp),"environment":environment(),
            "files":{str(p):sha(p) for p in files},"sources":src.r.value_counts().to_dict(),
            "parent_run":str(ho),"dt_ms":c["dt_ms"],
            "MFA_second_layer_NOT_required":True}
    out.mkdir(parents=True,exist_ok=True)
    if (out/"contract.json").exists():require(readj(out/"contract.json")==record,"Contract differs; use a new run")
    else:atomic_json(record,out/"contract.json")
    csv(src,out/"sources.csv")
    csv(read(ho/"baseline.csv.gz"),out/"stimulation_profiles.csv.gz")
    csv(control,out/"operator_CONTROL_reference.csv.gz")
    csv(read(ho/"peak_targets.csv"),out/"peak_targets_reference_only.csv")
    seal(out,"preflight",[out/"sources.csv",out/"stimulation_profiles.csv.gz",out/"operator_CONTROL_reference.csv.gz",out/"peak_targets_reference_only.csv"])
    return {"status":"PASS","sources":record["sources"],"dt_ms":c["dt_ms"],
            "prior_reachability_STOP_is_not_an_error_for_this_branch":True,
            "primary_success":"MFA endpoint compatibility; peak signature kept separate", "protected_files":len(files)}


def normalized_rows(raw,src,dataset):
    """Explicit adapter for saved stage337 canonical rows or raw runtime rows."""
    if {"sid","q","current","physical","point","family"}.issubset(raw):
        r=raw.rename(columns={"sid":"source_configuration_id","q":"target_condition",
             "current":"target_current_na","physical":"physical_sanity_pass",
             "point":"operator_point_id","family":"operator_family","r":"expected_phenotype"}).copy()
        r=r[[k for k in r if k in set(FEATURES)|set(PARAMS)|{
            "source_configuration_id","target_condition","target_current_na","physical_sanity_pass",
            "operator_point_id","operator_family","expected_phenotype","simulation_ok"}]]
    else:r=raw.copy()
    d=normalize_predictions(r,src,dataset)
    require(set(d.q)=={"MFA"},"Only MFA endpoints may define frozen starting states")
    require(not d.duplicated(["sid","current"]).any(),"Duplicate source/current within MFA scenario")
    require(d.groupby("sid").current.nunique().eq(6).all(),"Incomplete six-current MFA source")
    require(set(d.r)=={"DH","VH"},"Imported scenario must retain both original regions; its accepted subset need not")
    for region,g in d.groupby("r"):
        for p in PARAMS:require(g[p].nunique(dropna=False)==1,f"MFA retuned by source/current: {region}/{p}")
        normalized_operator(g.iloc[0].to_dict())
    return d


def profile_counts(d):
    rows=[]
    for sid,g in d.groupby("sid"):
        require(set(g.current)==set(CURRENTS) and len(g)==6,"Missing/duplicate current rows")
        r={"sid":sid,"r":g.r.iloc[0],"simulation_ok_n":int(g.simulation_ok.sum()),
           "physical_n":int(g.physical.sum()),"all_seven_features":bool(g.expected_nfeatures.eq(7).all())}
        for lane in LANES:
            r[lane+"_n"]=int(g["expected_"+lane].sum())
            r[lane+"_overlap_n"]=int(g["overlap_"+lane].sum())
        rows.append(r)
    return pd.DataFrame(rows)


def build_catalogue(items,src,reg):
    """Pure builder, independently testable; deduplicates numerical work, not provenance."""
    scenarios={};scenario_rows=[];aliases=[];members=[];refs={};operator_rows={};consistency=[]
    for alias,raw in items:
        d=acceptance(normalized_rows(raw,src,alias["alias_id"]),reg)
        maps={r:normalized_operator(g.iloc[0].to_dict()) for r,g in d.groupby("r")}
        sids=sorted(d.sid.astype(str).unique()); scenario=pack_scenario(maps,sids)
        a={**alias,"scenario_id":scenario,"source_count":len(sids)};aliases.append(a)
        for r,op in maps.items():
            oid=op_id(op);operator_rows[oid]={"operator_id":oid,**op,"identity":is_identity(op)}
        # Identical raw endpoints may appear under several numerical-family aliases.
        # Compare all seven metrics and both acceptance flags rather than averaging them.
        for _,row in d.iterrows():
            oid=op_id(maps[row.r]);key=(oid,str(row.sid),int(row.current))
            v={"operator_id":oid,"sid":str(row.sid),"r":row.r,"current":int(row.current),
               "q":"MFA","simulation_ok":bool(row.simulation_ok),"physical":bool(row.physical),
               **{f:float(row[f]) for f in FEATURES},**maps[row.r],
               **{f"expected_{l}":bool(row[f"expected_{l}"]) for l in LANES},
               **{f"overlap_{l}":bool(row[f"overlap_{l}"]) for l in LANES},
               "expected_nfeatures":int(row.expected_nfeatures)}
            if key in refs:
                old=refs[key]
                vals1=np.asarray([old[f] for f in FEATURES],float);vals2=np.asarray([v[f] for f in FEATURES],float)
                same=np.isclose(vals1,vals2,rtol=1e-5,atol=1e-6,equal_nan=True).all()
                same_flags=all(old[k]==v[k] for k in ["simulation_ok","physical","expected_strict","expected_predictive"])
                require(same and same_flags,f"Conflicting saved MFA provenance for {key}; do not average or hide it")
                dif=np.abs(vals1-vals2);dif=dif[np.isfinite(dif)]
                consistency.append({"operator_id":oid,"sid":row.sid,"current":row.current,"alias_id":alias["alias_id"],
                                    "max_abs_difference":float(dif.max()) if len(dif) else np.nan})
            else:refs[key]=v
        if scenario in scenarios:continue
        scenarios[scenario]=maps
        scenario_rows.append({"scenario_id":scenario,"DH_operator_id":op_id(maps["DH"]),
             "VH_operator_id":op_id(maps["VH"]),"same_MFA_numerical_operator":maps["DH"]==maps["VH"],
             "DH_identity_reference":is_identity(maps["DH"]),"VH_identity_reference":is_identity(maps["VH"]),
             "original_DH_n":int(d.loc[d.r=="DH","sid"].nunique()),"original_VH_n":int(d.loc[d.r=="VH","sid"].nunique()),
             "MFA_signature_used_for_entry":False})
        for row in profile_counts(d).to_dict("records"):
            row.update(scenario_id=scenario,operator_id=op_id(maps[row["r"]]))
            for lane in LANES:
                for k in COVERAGES:row[f"eligible_{lane}_{k}"]=bool(row[lane+"_n"]>=k)
            row["admitted_to_barium"]=any(row[l+"_n"]>=min(COVERAGES) for l in LANES)
            row["first_layer_label"]=("STRICT_6_OF_6" if row["strict_n"]==6 else
                "PREDICTIVE_6_OF_6" if row["predictive_n"]==6 else
                "PARTIAL_PROFILE_ONLY" if row["admitted_to_barium"] else "NOT_MFA_ACCEPTED_AT_DECLARED_COVERAGES")
            members.append(row)
    require(scenario_rows,"No MFA scenarios found")
    return {"scenarios":pd.DataFrame(scenario_rows),"aliases":pd.DataFrame(aliases),
        "membership":pd.DataFrame(members),"operators":pd.DataFrame(operator_rows.values()),
        "mfa_reference":pd.DataFrame(refs.values()),
        "duplicate_reference_audit":pd.DataFrame(consistency,columns=["operator_id","sid","current","alias_id","max_abs_difference"])}


def imported_items(c):
    h,hp,ho,pc=previous(c); items=[]
    des=read(ho/"reachability_design.csv")
    for row in des.itertuples():
        raw=read(ho/"checkpoints"/"reachability"/(row.point_id+".csv.gz"))
        for k in PARAMS:require(np.isclose(raw[k].to_numpy(float),getattr(row,k),rtol=0,atol=1e-14).all(),"Reachability design/raw parameter mismatch")
        items.append(({"alias_id":"reachability:"+row.point_id,"dataset":"reachability_all20",
                       "original_candidate_id":row.point_id,"hypothesis":"SAME_POINT","original_family":row.family},raw))
    if c["include_saved_stage337_finalists"]:
        d=read(Path(h["previous_results"])/"finalist_current_rows.csv.gz")
        require({"candidate_id","q","dataset","sid"}.issubset(d),"Stage337 finalist schema differs")
        d=d.loc[d.q.eq("MFA")]
        for cid,g in d.groupby("candidate_id",sort=True):
            items.append(({"alias_id":"stage337:"+str(cid),"dataset":str(g.dataset.iloc[0]),
                "original_candidate_id":str(cid),"hypothesis":str(g.hypothesis.iloc[0]) if "hypothesis" in g else "IMPORTED",
                "original_family":";".join(sorted(g.family.unique()))},g.copy()))
    return items


def freeze(c,cp,out):
    verify(c,cp,out);check_seal(out,"preflight")
    if (out/"receipts/freeze.json").exists():check_seal(out,"freeze");return readj(out/"freeze_summary.json")
    h,hp,ho,pc=previous(c);src=read(out/"sources.csv");reg=registry(Path(pc["uncertainty_registry"]))
    tables=build_catalogue(imported_items(c),src,reg)
    m=tables["membership"]
    paths=[]
    for k,df in tables.items():
        p=out/("frozen_"+k+(".csv.gz" if k=="mfa_reference" else ".csv"));csv(df,p);paths.append(p)
    tasks=m.loc[m.admitted_to_barium,["operator_id","sid","r"]].drop_duplicates().sort_values(["operator_id","sid"])
    require(len(tasks)>0,"No MFA-admitted sources at any declared coverage")
    csv(tasks,out/"simulation_sources.csv");paths.append(out/"simulation_sources.csv")
    coverage=[]
    for (scenario,r),g in m.groupby(["scenario_id","r"]):
        for lane in LANES:
            for n in COVERAGES:
                accepted=int(g[f"eligible_{lane}_{n}"].sum())
                coverage.append({"scenario_id":scenario,"r":r,"lane":lane,"minimum_coverage":n,
                    "original_n":len(g),"frozen_MFA_accepted_n":accepted,"fraction_of_original":accepted/len(g),
                    "full_profile":n==6})
    csv(pd.DataFrame(coverage),out/"frozen_MFA_coverage.csv");paths.append(out/"frozen_MFA_coverage.csv")
    # Record the failed/passed second layer separately on the full original scenario
    # cohort. It never changes a membership flag or the simulation schedule.
    ref=tables["mfa_reference"];ctrl=read(out/"operator_CONTROL_reference.csv.gz")
    from .results import source_peak_contrasts, component_targets
    sig=[];target=read(out/"peak_targets_reference_only.csv")
    for scenario,g in m.groupby("scenario_id"):
        rr=ref.merge(g[["sid","operator_id"]],on=["sid","operator_id"],how="inner",validate="many_to_one")
        ds=source_peak_contrasts(rr,ctrl)
        dh=ds.loc[ds.r.eq("DH"),"delta_peak"].mean();vh=ds.loc[ds.r.eq("VH"),"delta_peak"].mean()
        sig.extend(component_targets(scenario,None,"MFA_FULL_ORIGINAL_COHORT",dh,vh,target,"CONTROL_to_MFA"))
    csv(pd.DataFrame(sig),out/"frozen_MFA_peak_second_layer.csv");paths.append(out/"frozen_MFA_peak_second_layer.csv")
    summary={"status":"MFA_FIRST_LAYER_FROZEN","version":VERSION,
        "imported_aliases":len(tables["aliases"]),"unique_scenarios":len(tables["scenarios"]),
        "unique_numerical_MFA_operators":len(tables["operators"]),
        "unique_admitted_operator_source_pairs":len(tasks),"gamma_values":c["gamma_values"],
        "MFA_replay_calls":len(tasks)*6,"CONTROL_replay_calls":len(src)*6,
        "BARIUM_calls":len(tasks)*6*len(c["gamma_values"]),
        "peak_signature_used_for_admission":False,"classifier_used_for_admission":False,
        "secondary_features_used_for_admission":False,
        "coverage_6_is_primary_5_and_4_are_partial_sensitivity":True,
        "catalogue_scope":"all 40 reachability aliases plus saved Stage337 MFA finalists" if c["include_saved_stage337_finalists"] else "all 40 reachability aliases only",
        "not_all_historical_Sobol_points":True}
    atomic_json(summary,out/"freeze_summary.json");paths.append(out/"freeze_summary.json")
    seal(out,"freeze",paths);verify(c,cp,out);return summary
