from __future__ import annotations

import numpy as np
import pandas as pd

from .config import Stage33Config
from .io import atomic_to_csv, atomic_write_json, read_csv
from .operators import FAMILIES, load_frozen_sources_and_profiles, simulate_operator_point, score_operator_points
from .confirmation import _control_points, _swap_expected_other, _preferred_points
from .loaders import load_stage2_registry
from .structural import structural_one
from .runtime import set_stimulation
from .realized_core import _merge_qualification, coverage_core_mask, strict_primary_mask


def run_primary_operator_controls(cfg: Stage33Config, profile: str = "full", panel: str | None = None, label_permutation_reps: int = 500) -> dict:
    panel = panel or str(cfg.realized_core_primary_panel)
    paths = cfg.ensure_dirs()
    preferred = _preferred_points(cfg, profile)
    sources, profiles = load_frozen_sources_and_profiles(cfg, panel)
    source_lookup = {str(r.source_configuration_id): r.to_dict() for _, r in sources.iterrows()}
    registry = load_stage2_registry(cfg)
    family_lookup = {f.name: f for f in FAMILIES}
    rows=[]
    for _, selected in preferred.iterrows():
        family=family_lookup[selected.operator_family]
        point=selected.to_dict(); point["confirmation_control"]="frozen_operator"
        variants=[point]
        for control in _control_points(point):
            variants.append({**point, **control, "operator_point_id":f"{selected.operator_point_id}:{control['control_type']}", "confirmation_control":control["control_type"]})
        for sid, sp in profiles.groupby("source_configuration_id"):
            source=source_lookup[sid]
            for variant in variants:
                for _, stim in sp.iterrows():
                    r=simulate_operator_point(cfg,family,variant,source,stim.to_dict(),registry)
                    r["confirmation_control"]=variant["confirmation_control"]
                    rows.append(r)
    detail=pd.DataFrame(rows)
    detail.to_csv(paths["tables"] / "stage33_realized_core_operator_control_predictions.csv.gz",index=False,compression="gzip")
    score_frames=[]
    for control,g in detail.groupby("confirmation_control") if len(detail) else []:
        sc=score_operator_points(g); sc["confirmation_control"]=control; score_frames.append(sc)
    scores=pd.concat(score_frames,ignore_index=True) if score_frames else pd.DataFrame()
    atomic_to_csv(scores,paths["tables"] / "stage33_realized_core_operator_control_scores.csv")

    # Source-label permutation null: source is the primary statistical unit.  This is
    # distinct from the optional parent-lineage permutation sensitivity.
    rng=np.random.default_rng(cfg.random_seed+99091)
    frozen=detail.loc[detail.get("confirmation_control",pd.Series("",index=detail.index)).eq("frozen_operator")].copy() if len(detail) else pd.DataFrame()
    perm_rows=[]
    if len(frozen):
        source_labels=frozen[["source_configuration_id","expected_phenotype"]].drop_duplicates("source_configuration_id")
        ids=source_labels.source_configuration_id.astype(str).to_numpy(); labels=source_labels.expected_phenotype.astype(str).str.upper().to_numpy()
        original=dict(zip(ids,labels))
        for rep in range(int(label_permutation_reps)):
            perm=rng.permutation(labels); mapping=dict(zip(ids,perm))
            g=frozen.copy(); new=g.source_configuration_id.astype(str).map(mapping).fillna(g.expected_phenotype.astype(str)).str.upper(); old=g.expected_phenotype.astype(str).str.upper(); swap=new.ne(old)
            g=_swap_expected_other(g,swap); g["expected_phenotype"]=new
            sc=score_operator_points(g); sc["permutation_rep"]=rep; sc["control"]="source_label_permutation"
            if len(sc): perm_rows.append(sc)
    perm_df=pd.concat(perm_rows,ignore_index=True) if perm_rows else pd.DataFrame()
    atomic_to_csv(perm_df,paths["tables"] / "stage33_realized_core_source_label_permutation_scores.csv")

    summary={"stage":"realized_core_operator_controls","panel":panel,"n_sources":int(sources.source_configuration_id.nunique()),"n_predictions":int(len(detail)),"n_controls":int(detail.confirmation_control.nunique()) if len(detail) else 0,"source_label_permutation_reps":int(label_permutation_reps),"lineage_role":"not_used_as_hard_gate"}
    atomic_write_json(summary,cfg.out / "stage33_realized_core_operator_controls_summary.json")
    return summary


def audit_backup_core_structural(cfg: Stage33Config, profile: str = "full", limit_sources: int | None = None) -> dict:
    """Six-current structural audit of Coverage-Core backups.

    Backups are not promoted to the strict phenotype panel.  This only establishes
    whether they are structurally credible enough for later post-freeze challenge
    testing.
    """
    paths=cfg.ensure_dirs()
    backup=read_csv(paths["tables"] / "stage33_realized_core_backup_manifest.csv")
    if limit_sources: backup=backup.head(limit_sources)
    regularized=read_csv(paths["tables"] / f"stage33_stimulation_regularized_path_{profile}.csv")
    rows=[]
    for _,source in backup.iterrows():
        sid=str(source.source_configuration_id)
        sp=regularized.loc[regularized.source_configuration_id.astype(str).eq(sid)]
        if len(sp)!=6:
            rows.append({"source_configuration_id":sid,"backup_structural_all_six":False,"backup_structural_error_count":1,"backup_structural_status":"MISSING_FROZEN_PROFILE"}); continue
        pass_count=0; errors=[]; eq=[]
        for _,stim in sp.iterrows():
            params=set_stimulation(source,float(stim.Kbath_middle_mM),float(stim.epsilon_effective_stim)); params["configuration_id"]=sid
            r=structural_one(cfg,params,int(stim.target_current_na)); ok=bool(r.get("structural_robust_all_five",False)); pass_count+=int(ok)
            err=str(r.get("structural_analysis_error","") or "").strip();
            if err: errors.append(err)
            if r.get("equilibrium_type") is not None: eq.append(str(r.get("equilibrium_type")))
        rows.append({"source_configuration_id":sid,"backup_structural_pass_count":pass_count,"backup_structural_all_six":bool(pass_count==6 and not errors),"backup_structural_error_count":len(errors),"backup_structural_status":"PASS" if pass_count==6 and not errors else "FAIL","backup_equilibrium_types":",".join(sorted(set(eq)))})
    audit=pd.DataFrame(rows)
    atomic_to_csv(audit,paths["tables"] / "stage33_realized_core_backup_structural_audit.csv")
    merged=backup.merge(audit,on="source_configuration_id",how="left")
    atomic_to_csv(merged,paths["tables"] / "stage33_realized_core_backup_registry_audited.csv")
    summary={"stage":"backup_core_structural_audit","n_backups":int(len(backup)),"n_structural_all_six":int(audit.get("backup_structural_all_six",pd.Series(False,index=audit.index)).fillna(False).sum()) if len(audit) else 0,"n_errors":int(audit.get("backup_structural_error_count",pd.Series(0,index=audit.index)).fillna(0).sum()) if len(audit) else 0,"promotion_policy":"never_automatic_primary_promotion"}
    atomic_write_json(summary,cfg.out / "stage33_realized_core_backup_structural_summary.json")
    return summary


def run_backup_operator_challenge(cfg: Stage33Config, profile: str = "full") -> dict:
    """Apply the already frozen basin-supported operator to audited backups.

    No operator selection or retuning is permitted here.  The challenge therefore
    cannot improve the primary discovery result post hoc.
    """
    paths=cfg.ensure_dirs()
    audit_path=paths["tables"] / "stage33_realized_core_backup_registry_audited.csv"
    if not audit_path.exists():
        raise RuntimeError("Run backup structural audit before the backup operator challenge")
    backup=read_csv(audit_path)
    backup=backup.loc[backup.backup_structural_all_six.fillna(False)].copy()
    regularized=read_csv(paths["tables"] / f"stage33_stimulation_regularized_path_{profile}.csv")
    preferred=_preferred_points(cfg,profile); family_lookup={f.name:f for f in FAMILIES}; registry=load_stage2_registry(cfg)
    rows=[]
    for _,selected in preferred.iterrows():
        fam=family_lookup[selected.operator_family]
        for _,source in backup.iterrows():
            sid=str(source.source_configuration_id); sp=regularized.loc[regularized.source_configuration_id.astype(str).eq(sid)]
            for _,stim in sp.iterrows():
                r=simulate_operator_point(cfg,fam,selected.to_dict(),source.to_dict(),stim.to_dict(),registry); r["backup_exclusion_reason"]=source.get("backup_exclusion_reason",""); rows.append(r)
    detail=pd.DataFrame(rows)
    detail.to_csv(paths["tables"] / "stage33_realized_core_backup_operator_predictions.csv.gz",index=False,compression="gzip")
    scores=score_operator_points(detail) if len(detail) else pd.DataFrame(); atomic_to_csv(scores,paths["tables"] / "stage33_realized_core_backup_operator_scores.csv")
    summary={"stage":"backup_operator_challenge","n_structurally_audited_backups":int(backup.source_configuration_id.nunique()) if len(backup) else 0,"n_predictions":int(len(detail)),"policy":"frozen_operator_only_no_retuning"}
    atomic_write_json(summary,cfg.out / "stage33_realized_core_backup_operator_summary.json")
    return summary

def finalize_pipeline2_handoff(cfg: Stage33Config) -> dict:
    """Create the final Pipeline-2 registry without changing source eligibility."""
    paths=cfg.ensure_dirs()
    source=read_csv(paths["tables"] / "pipeline2_realized_core_source_manifest.csv")
    controls_path=paths["tables"] / "stage33_realized_core_operator_control_predictions.csv.gz"
    registry_path=paths["tables"] / "stage33_confirmatory_operator_registry.csv"
    registry=read_csv(registry_path) if registry_path.exists() else pd.DataFrame()
    control=pd.read_csv(controls_path,low_memory=False) if controls_path.exists() else pd.DataFrame()
    frozen=control.loc[control.get("confirmation_control",pd.Series("",index=control.index)).eq("frozen_operator")].copy() if len(control) else pd.DataFrame()
    agg=[]
    if len(frozen):
        for (sid,target),g in frozen.groupby(["source_configuration_id","target_condition"]):
            agg.append({
                "source_configuration_id":sid,"target_condition":target,
                "operator_expected_pass_count":int(g.expected_region_accepted.fillna(False).sum()),
                "operator_expected_pass_fraction":float(g.expected_region_accepted.fillna(False).mean()),
                "operator_wrong_region_only_fraction":float(g.wrong_region_only.fillna(False).mean()),
                "operator_mean_regional_margin":float(pd.to_numeric(g.regional_closeness_margin,errors='coerce').mean()),
            })
    agg=pd.DataFrame(agg)
    final=source.copy()
    for target in ["MFA","BARIUM"]:
        tg=agg.loc[agg.target_condition.astype(str).str.upper().eq(target)].drop(columns=['target_condition']) if len(agg) else pd.DataFrame()
        if len(tg):
            tg=tg.rename(columns={c:f"{target}_{c}" for c in tg.columns if c!='source_configuration_id'})
            final=final.merge(tg,on='source_configuration_id',how='left')
        eligible=False
        if len(registry):
            r=registry.loc[registry.target_condition.astype(str).str.upper().eq(target)]
            eligible=bool(r.confirmation_eligible.fillna(False).any()) if len(r) else False
        final[f"{target}_basin_supported_operator"] = eligible
    final["operator_status"]="CROSSVALIDATED_AND_BASIN_AUDITED"
    atomic_to_csv(final,paths["tables"] / "pipeline2_stage33_realized_core_source_manifest_final.csv")

    profiles=read_csv(paths["tables"] / "stage33_frozen_source_current_profiles.csv")
    current=profiles.copy()
    if len(frozen):
        cols=[c for c in ["source_configuration_id","target_current_na","target_condition","expected_region_accepted","other_region_accepted","expected_region_normalized_distance","other_region_normalized_distance","regional_closeness_margin","wrong_region_only","simulation_ok"] if c in frozen]
        fr=frozen[cols].copy()
        pieces=[]
        for target,g in fr.groupby('target_condition'):
            rename={c:f"{target}_{c}" for c in g.columns if c not in {'source_configuration_id','target_current_na'}}
            pieces.append(g.rename(columns=rename))
        for g in pieces:
            current=current.merge(g,on=['source_configuration_id','target_current_na'],how='left')
    atomic_to_csv(current,paths["tables"] / "pipeline2_stage33_realized_core_source_current_manifest_final.csv")
    summary={"stage":"pipeline2_realized_core_handoff","n_sources":int(final.source_configuration_id.nunique()),"n_source_current_rows":int(len(current)),"source_eligibility":"strict_multicurrent_core_only","backup_sources_included":False}
    atomic_write_json(summary,cfg.out / "stage33_realized_core_pipeline2_handoff_summary.json")
    return summary
