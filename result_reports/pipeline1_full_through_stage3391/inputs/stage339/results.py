"""Conditional endpoint scores. Profile signatures are separate, non-gating outputs."""
from __future__ import annotations
import numpy as np
import pandas as pd
from .common import *
from stage337.inputs import registry
from stage337.scoring import acceptance


def accepted_rows(c,out,raw):
    h=readj(c["stage338_config"]);pc=readj(h["profile_config"])
    reg=registry(Path(pc["uncertainty_registry"]))
    src=read(out/"sources.csv").set_index("sid")
    d=raw.copy();require(set(d.sid).issubset(src.index),"New source outside frozen primary panel")
    require(d.r.eq(d.sid.map(src.r)).all(),"Endpoint phenotype mismatch")
    require(d.q.isin(["MFA","BARIUM"]).all(),"Wrong endpoint protocol")
    require(d.current.isin(CURRENTS).all(),"Wrong endpoint current")
    d["simulation_ok"]=bools(d.simulation_ok);d["physical"]=bools(d.physical)&d.simulation_ok
    for f in FEATURES:require(f in d,f"Missing feature {f}")
    return acceptance(d,reg)


def source_peak_contrasts(rows,control):
    keys=["sid","current"]
    require(not control.duplicated(keys).any(),"Duplicate CONTROL baseline")
    d=rows.merge(control[keys+[PEAK]],on=keys,how="left",suffixes=("","__C"),validate="many_to_one")
    x=d.current.map(dict(zip(CURRENTS,np.arange(6)-2.5))).to_numpy(float)
    valid=bools(d.simulation_ok)&bools(d.physical)&np.isfinite(d[PEAK])&np.isfinite(d[PEAK+"__C"])
    d["_valid"]=valid.astype(int);d["_weighted"]=((d[PEAK]-d[PEAK+"__C"])*x).where(valid)
    groups=["operator_id","sid","r"]
    if "gamma" in d and d.gamma.notna().any():groups.append("gamma")
    require(not d.duplicated(groups+["current"]).any(),"Duplicate peak source/current")
    result=d.groupby(groups).agg(valid_n=("_valid","sum"),weighted=("_weighted","sum"),n=("current","nunique")).reset_index()
    require(result.n.eq(6).all(),"Missing current in peak calculation")
    result["delta_peak"]=(result.weighted/17.5).where(result.valid_n.eq(6))
    return result.drop(columns=["weighted","n"])


def component_targets(scenario,gamma,scope,dh,vh,targets,contrast):
    rows=[];t=targets.loc[(targets.feature==PEAK)&(targets.contrast==contrast)]
    for component,value in [("delta_DH",dh),("delta_VH",vh),("delta_DH_minus_VH",dh-vh)]:
        g=t.loc[t.component==component]
        if len(g)==1 and np.isfinite(value):
            r=g.iloc[0];lo=float(r.bootstrap_ci_low);hi=float(r.bootstrap_ci_high)
            ok=bool(lo<=value<=hi)
            if "supported_sign" in r and np.isfinite(r.supported_sign) and r.supported_sign!=0:ok &= bool(value*r.supported_sign>0)
            status="COMPATIBLE" if ok else "NOT_COMPATIBLE"
            center=float(r.estimate)
        else:lo=hi=center=np.nan;ok=False;status="NOT_EVALUABLE"
        rows.append({"scenario_id":scenario,"gamma":gamma,"scope":scope,"contrast":contrast,
          "component":component,"model_estimate":value,"experimental_estimate":center,
          "experimental_low":lo,"experimental_high":hi,"second_layer_status":status,
          "second_layer_compatible":ok,"used_for_first_layer_acceptance":False})
    return rows


def summarize_source_rows(ba,mfa,control):
    keys=["operator_id","sid","current"]
    require(not mfa.duplicated(keys).any(),"Duplicate MFA reference")
    z=ba.merge(mfa[keys+list(FEATURES)+["expected_strict","expected_predictive"]],
               on=keys,suffixes=("","__M"),validate="many_to_one",how="left")
    require(z.expected_strict__M.notna().all() and z.expected_predictive__M.notna().all(),"Missing frozen MFA membership row")
    for lane in LANES:z["_joint_"+lane]=bools(z["expected_"+lane])&bools(z["expected_"+lane+"__M"])
    groups=["operator_id","sid","r","gamma"]
    require(not z.duplicated(groups+["current"]).any(),"Duplicate Barium endpoint")
    output=[]
    for key,g in z.groupby(groups):
        require(len(g)==6 and set(g.current)==set(CURRENTS),"Incomplete Barium current group")
        record=dict(zip(groups,key));record["all_seven_features"]=bool(g.expected_nfeatures.eq(7).all())
        record["physical_n"]=int(g.physical.sum());record["simulation_ok_n"]=int(g.simulation_ok.sum())
        for lane in LANES:
            record["MFA_"+lane+"_n"]=int(bools(g["expected_"+lane+"__M"]).sum())
            record["BARIUM_"+lane+"_n"]=int(bools(g["expected_"+lane]).sum())
            record["joint_"+lane+"_n"]=int(g["_joint_"+lane].sum())
            record["BARIUM_"+lane+"_overlap_n"]=int(bools(g["overlap_"+lane]).sum())
        output.append(record)
    p=pd.DataFrame(output)
    bp=source_peak_contrasts(ba,control).rename(columns={"delta_peak":"CONTROL_to_BARIUM_peak_slope_change"})
    mp=source_peak_contrasts(mfa,control).rename(columns={"delta_peak":"CONTROL_to_MFA_peak_slope_change"})
    p=p.merge(bp[groups+["CONTROL_to_BARIUM_peak_slope_change"]],on=groups,validate="one_to_one")
    p=p.merge(mp[["operator_id","sid","CONTROL_to_MFA_peak_slope_change"]],on=["operator_id","sid"],validate="many_to_one")
    # Compute incremental contrast directly, not by subtracting the two saved contrasts.
    x=z.current.map(dict(zip(CURRENTS,np.arange(6)-2.5)))
    z["_inc"]=((z[PEAK]-z[PEAK+"__M"])*x).where(np.isfinite(z[PEAK])&np.isfinite(z[PEAK+"__M"])&z.physical&z.simulation_ok)
    inc=z.groupby(groups)._inc.agg(["sum","count"]).reset_index()
    inc["MFA_to_BARIUM_peak_slope_change"]=(inc["sum"]/17.5).where(inc["count"].eq(6))
    p=p.merge(inc[groups+["MFA_to_BARIUM_peak_slope_change"]],on=groups,validate="one_to_one")
    gamma1=p.loc[p.gamma.eq(1),["operator_id","sid","CONTROL_to_BARIUM_peak_slope_change"]].rename(columns={"CONTROL_to_BARIUM_peak_slope_change":"gamma1_CONTROL_to_BARIUM_peak_slope_change"})
    # Smoke may score only a subset; the full run requires all gamma=1 references.
    if len(gamma1):
        p=p.merge(gamma1,on=["operator_id","sid"],how="left",validate="many_to_one")
        p["Kir_specific_peak_change_vs_BARIUM_gamma1"]=p.CONTROL_to_BARIUM_peak_slope_change-p.gamma1_CONTROL_to_BARIUM_peak_slope_change
    p["contrast_identity_error"]=(p.CONTROL_to_BARIUM_peak_slope_change-p.CONTROL_to_MFA_peak_slope_change-p.MFA_to_BARIUM_peak_slope_change).abs()
    finite=p.contrast_identity_error.dropna()
    require(finite.le(1e-8).all(),"CONTROL→BA != CONTROL→MFA + MFA→BA; source/protocol misjoin")
    return p


def scenario_tables(profiles,membership,gammas,targets):
    rows=[];signatures=[];detail=[]
    for scenario,mem in membership.groupby("scenario_id"):
        for gamma in gammas:
            p=profiles.loc[profiles.gamma.eq(gamma)]
            # Match numerics and source, not only family name or cell label.
            merged=mem.merge(p,on=["operator_id","sid","r"],how="left",validate="one_to_one",suffixes=("_MFA_frozen",""))
            merged["all_seven_features"]=merged["all_seven_features"].fillna(False)&merged["all_seven_features_MFA_frozen"].fillna(False)
            for lane in LANES:
                for n in COVERAGES:
                    base={"scenario_id":scenario,"gamma":gamma,"lane":lane,"minimum_coverage":n,
                          "full_profile_analysis":n==6,"same_gamma_for_both_regions":True,
                          "selection_used_peak_signature":False,"selection_used_classifier":False}
                    for region in ["DH","VH"]:
                        original=merged.loc[merged.r.eq(region)]
                        g=original.loc[bools(original[f"eligible_{lane}_{n}"])]
                        total=len(original);den=len(g)
                        require(not den or g["joint_"+lane+"_n"].notna().all(),"Missing result for a frozen eligible MFA source")
                        joint=int(g["joint_"+lane+"_n"].ge(n).sum())
                        ba=int(g["BARIUM_"+lane+"_n"].ge(n).sum())
                        base.update({region+"_original_n":total,region+"_frozen_MFA_accepted_n":den,
                            region+"_joint_success_n":joint,region+"_BARIUM_ge_coverage_n":ba,
                            region+"_conditional_joint_fraction":joint/den if den else np.nan,
                            region+"_joint_fraction_of_original":joint/total if total else np.nan,
                            region+"_all_seven_features":bool(g.all_seven_features.fillna(False).all()) if den else False,
                            region+"_MFA_total_peak_change":g.CONTROL_to_MFA_peak_slope_change.mean() if den and g.CONTROL_to_MFA_peak_slope_change.notna().all() else np.nan,
                            region+"_BARIUM_total_peak_change":g.CONTROL_to_BARIUM_peak_slope_change.mean() if den and g.CONTROL_to_BARIUM_peak_slope_change.notna().all() else np.nan,
                            region+"_BARIUM_incremental_peak_change":g.MFA_to_BARIUM_peak_slope_change.mean() if den and g.MFA_to_BARIUM_peak_slope_change.notna().all() else np.nan})
                        for _,row in g.iterrows():
                            detail.append({"scenario_id":scenario,"sid":row.sid,"r":region,"operator_id":row.operator_id,
                                "gamma":gamma,"lane":lane,"minimum_coverage":n,
                                "frozen_MFA_n":int(row[lane+"_n"]),"BARIUM_n":int(row["BARIUM_"+lane+"_n"]),
                                "joint_n":int(row["joint_"+lane+"_n"]),"first_layer_joint_success":bool(row["joint_"+lane+"_n"]>=n),
                                "all_seven_features":bool(row.all_seven_features),
                                "classifier_status":"NOT_RECOMPUTED_FOR_NEW_BARIUM_POINTS",
                                "primary_signature_gate_applied":False,"independent_biological_validation":False})
                    both=base["DH_frozen_MFA_accepted_n"]>0 and base["VH_frozen_MFA_accepted_n"]>0
                    base["both_regions_have_MFA_entries"]=both
                    base["balanced_conditional_joint_fraction"]=min(base["DH_conditional_joint_fraction"],base["VH_conditional_joint_fraction"]) if both else np.nan
                    base["all_frozen_eligible_sources_joint"]=bool(both and base["DH_conditional_joint_fraction"]==1 and base["VH_conditional_joint_fraction"]==1)
                    base["all_original_sources_joint"]=bool(both and base["DH_joint_fraction_of_original"]==1 and base["VH_joint_fraction_of_original"]==1)
                    base["entry_label"]="BOTH_REGIONS" if both else "ONE_REGION_ONLY" if base["DH_frozen_MFA_accepted_n"]+base["VH_frozen_MFA_accepted_n"]>0 else "NO_MFA_ENTRY"
                    rows.append(base)
                    sig=component_targets(scenario,gamma,f"{lane}_MFA_ge{n}_fixed_subset",base["DH_BARIUM_total_peak_change"],base["VH_BARIUM_total_peak_change"],targets,"CONTROL_to_BARIUM")
                    for v in sig:v.update(lane=lane,minimum_coverage=n)
                    signatures.extend(sig)
                    # Incremental quantities are retained, but no incremental statistical
                    # target is invented if it is absent from the inherited peak registry.
    return pd.DataFrame(rows),pd.DataFrame(signatures),pd.DataFrame(detail)


def endpoint_leaders(summary):
    """Keep ALL tied gamma maxima within each fixed scenario/stratum; no signature tie-break."""
    selected=[]
    for _,g in summary.groupby(["scenario_id","lane","minimum_coverage"]):
        a=g.loc[g.both_regions_have_MFA_entries].copy()
        if a.empty:continue
        score=a.balanced_conditional_joint_fraction.max()
        selected.append(a.loc[a.balanced_conditional_joint_fraction.eq(score)])
    return pd.concat(selected,ignore_index=True) if selected else summary.iloc[:0].copy()


def analyze(c,cp,out):
    verify(c,cp,out);check_seal(out,"run");check_seal(out,"freeze");check_seal(out,"verify-mfa")
    ba=accepted_rows(c,out,read(out/"BARIUM_raw_predictions.csv.gz"))
    mfa=read(out/"MFA_replayed_current_rows.csv.gz")
    keys=["operator_id","sid"]
    require(not mfa.duplicated(["operator_id","sid","current"]).any(),"Duplicate canonical MFA replay row")
    require(set(map(tuple,mfa[keys].drop_duplicates().to_numpy()))==set(map(tuple,read(out/"simulation_sources.csv")[keys].to_numpy())),
        "Canonical MFA replay does not match frozen admitted operator/source pairs")
    profiles=summarize_source_rows(ba,mfa,read(out/"operator_CONTROL_reference.csv.gz"))
    summary,sigs,detail=scenario_tables(profiles,read(out/"frozen_membership.csv"),c["gamma_values"],read(out/"peak_targets_reference_only.csv"))
    controls=summary.loc[summary.gamma.eq(1),["scenario_id","lane","minimum_coverage","balanced_conditional_joint_fraction"]].rename(columns={"balanced_conditional_joint_fraction":"gamma1_balanced_conditional_joint_fraction"})
    protocol_compare=summary.merge(controls,on=["scenario_id","lane","minimum_coverage"],validate="many_to_one")
    protocol_compare["gain_vs_no_extra_Kir_control"]=protocol_compare.balanced_conditional_joint_fraction-protocol_compare.gamma1_balanced_conditional_joint_fraction
    csv(protocol_compare,out/"gamma1_protocol_control_comparison.csv")
    csv(ba,out/"BARIUM_current_acceptance.csv.gz");csv(profiles,out/"BARIUM_source_profiles.csv.gz")
    csv(summary,out/"conditional_BARIUM_summary.csv");csv(sigs,out/"BARIUM_peak_second_layer_only.csv")
    csv(detail,out/"sequence_source_evidence.csv.gz");csv(endpoint_leaders(summary),out/"endpoint_leaders_all_ties.csv")
    csv(profiles[["operator_id","sid","gamma","contrast_identity_error"]],out/"contrast_identity_audit.csv")
    primary=summary.loc[summary.minimum_coverage.eq(6)&summary.lane.eq("predictive")]
    result={"status":"COMPLETE_QUANTIFIED_DIAGNOSTIC","scenarios":summary.scenario_id.nunique(),
        "predictive_primary_scenarios_with_any_joint_source_in_both_regions":int(primary.loc[(primary.DH_joint_success_n>0)&(primary.VH_joint_success_n>0),"scenario_id"].nunique()),
        "predictive_primary_scenarios_passing_all_frozen_MFA_eligible_sources":int(primary.loc[primary.all_frozen_eligible_sources_joint,"scenario_id"].nunique()),
        "predictive_primary_scenarios_passing_all_original_sources":int(primary.loc[primary.all_original_sources_joint,"scenario_id"].nunique()),
        "MFA_failures_remain_outside_conditional_membership_but_in_original_denominator":True,
        "second_layer_does_not_gate_first_layer":True,"new_secondary_features_fitted":False}
    atomic_json(result,out/"analysis_summary.json")
    names=["BARIUM_current_acceptance.csv.gz","BARIUM_source_profiles.csv.gz","conditional_BARIUM_summary.csv",
        "BARIUM_peak_second_layer_only.csv","sequence_source_evidence.csv.gz","endpoint_leaders_all_ties.csv","contrast_identity_audit.csv","analysis_summary.json","gamma1_protocol_control_comparison.csv"]
    seal(out,"analyze",[out/n for n in names]);verify(c,cp,out);return result
