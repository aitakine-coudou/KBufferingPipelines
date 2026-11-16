from __future__ import annotations

from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from .config import Stage33Config
from .io import atomic_to_csv, atomic_write_json, read_csv


def _save(fig, path: Path):
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.tight_layout(); fig.savefig(path, dpi=180); plt.close(fig)


def plot_realized_core(cfg: Stage33Config) -> dict:
    paths=cfg.ensure_dirs(); out=paths["figures"] / "realized_core_v335"; out.mkdir(parents=True,exist_ok=True)
    manifest=[]
    def add(path,title,source): manifest.append({"figure":str(path.relative_to(paths["figures"])),"title":title,"source":source})

    primary_path=paths["tables"] / "stage33_realized_core_source_manifest.csv"
    if primary_path.exists():
        p=read_csv(primary_path)
        counts=p.expected_phenotype.value_counts().reindex(["DH","VH"]).fillna(0)
        fig,ax=plt.subplots(figsize=(5,4)); counts.plot(kind="bar",ax=ax); ax.set_ylabel("Strict Core sources"); ax.set_title("Realized multi-current Core panel")
        f=out/"01_realized_core_counts.png"; _save(fig,f); add(f,"Realized strict Core source counts",primary_path.name)

    prof_path=paths["tables"] / "stage33_stimulation_regularized_path_full.csv"
    if prof_path.exists() and primary_path.exists():
        p=read_csv(primary_path); prof=read_csv(prof_path); prof=prof.loc[prof.source_configuration_id.isin(set(p.source_configuration_id))].copy()
        if {"D_F","D_I"}.issubset(prof):
            fig,ax=plt.subplots(figsize=(6,5))
            for phenotype,g in prof.groupby("expected_phenotype"): ax.scatter(g.D_F,g.D_I,s=18,alpha=.65,label=phenotype)
            ax.axhline(0,lw=.8); ax.axvline(0,lw=.8); ax.set_xlabel("D_F local/spatial balance"); ax.set_ylabel("D_I Kir/gap balance"); ax.set_title("Primary Core mechanism plane across six currents"); ax.legend()
            f=out/"02_mechanism_plane.png"; _save(fig,f); add(f,"Primary Core multi-current mechanism plane",prof_path.name)
        if {"gate_end","activation","target_current_na"}.issubset(prof):
            fig,ax=plt.subplots(figsize=(7,5))
            agg=prof.groupby(["expected_phenotype","target_current_na"])[["gate_end","activation"]].mean().reset_index()
            for phenotype,g in agg.groupby("expected_phenotype"):
                ax.plot(g.target_current_na,g.gate_end,marker='o',label=f"{phenotype} gate end")
                ax.plot(g.target_current_na,g.activation,marker='x',linestyle='--',label=f"{phenotype} activation")
            ax.set_xlabel("Current (nA)"); ax.set_ylabel("Recruitment metric"); ax.set_title("Recruitment across current"); ax.legend(fontsize=8)
            f=out/"03_gate_profiles.png"; _save(fig,f); add(f,"Primary Core recruitment profiles",prof_path.name)
        if {"normalized_distance","target_current_na"}.issubset(prof):
            pivot=prof.pivot_table(index="source_configuration_id",columns="target_current_na",values="normalized_distance",aggfunc="first")
            fig,ax=plt.subplots(figsize=(8,max(4,.25*len(pivot)))); im=ax.imshow(pivot.to_numpy(),aspect='auto',interpolation='nearest'); fig.colorbar(im,ax=ax,label="CONTROL normalized distance"); ax.set_xticks(range(len(pivot.columns)),pivot.columns.astype(str)); ax.set_yticks(range(len(pivot.index)),pivot.index.astype(str),fontsize=5); ax.set_xlabel("Current (nA)"); ax.set_title("Frozen CONTROL acceptance distances")
            f=out/"04_control_distance_heatmap.png"; _save(fig,f); add(f,"Frozen CONTROL acceptance distances",prof_path.name)

    div_path=paths["tables"] / "stage33_realized_core_within_phenotype_pairwise_diversity.csv"
    if div_path.exists():
        d=read_csv(div_path)
        cols=[c for c in ["effective_parameter_distance","multicurrent_mechanism_distance"] if c in d]
        if cols:
            fig,ax=plt.subplots(figsize=(7,4))
            for c in cols:
                vals=pd.to_numeric(d[c],errors='coerce').dropna(); ax.hist(vals,bins=max(5,min(20,len(vals))),alpha=.5,label=c)
            ax.set_xlabel("Robust-scaled within-phenotype distance"); ax.set_ylabel("Pairs"); ax.set_title("Within-phenotype diversity (descriptive, no hard gate)"); ax.legend(fontsize=8)
            f=out/"05_within_phenotype_diversity.png"; _save(fig,f); add(f,"Within-phenotype diversity",div_path.name)

    traj_path=paths["tables"] / "stage33_realized_core_CONTROL_trajectories.csv.gz"
    if traj_path.exists():
        tr=pd.read_csv(traj_path,low_memory=False)
        for sid,g in tr.groupby("source_configuration_id"):
            fig,ax=plt.subplots(figsize=(8,5))
            for current,cg in g.groupby("target_current_na"): ax.plot(cg.t_s,cg.V_mV,label=f"{int(current)} nA")
            phenotype=str(g.expected_phenotype.iloc[0]); ax.set_xlabel("Time (s)"); ax.set_ylabel("Membrane potential (mV)"); ax.set_title(f"{phenotype} Core source {sid}"); ax.legend(ncol=2,fontsize=7)
            safe=str(sid).replace('/','_')[:80]; f=out/"source_trajectories"/f"{safe}.png"; _save(fig,f); add(f,f"CONTROL six-current trajectories: {sid}",traj_path.name)

    conv_path=paths["tables"] / "stage33_sobol_convergence_summary.csv"
    if conv_path.exists():
        d=read_csv(conv_path)
        agg=d.groupby("budget")["best_current_balanced_mean"].agg(['mean','std']).reset_index()
        fig,ax=plt.subplots(figsize=(6,4)); ax.errorbar(agg.budget,agg['mean'],yerr=agg['std'],marker='o'); ax.set_xscale('log',base=2); ax.set_xlabel("Nested Sobol budget"); ax.set_ylabel("Best current-balanced mean"); ax.set_title("Replicated Sobol convergence")
        f=out/"06_sobol_convergence.png"; _save(fig,f); add(f,"Replicated Sobol convergence",conv_path.name)

    score_path=paths["tables"] / "stage33_operator_scores_full_primary_final.csv"
    if score_path.exists():
        d=read_csv(score_path)
        if "lineage_weighted_balanced_expected_pass_fraction" in d:
            fig,ax=plt.subplots(figsize=(6,5)); ax.scatter(d.balanced_expected_pass_fraction,d.lineage_weighted_balanced_expected_pass_fraction,s=8,alpha=.4); lo=min(ax.get_xlim()[0],ax.get_ylim()[0]); hi=max(ax.get_xlim()[1],ax.get_ylim()[1]); ax.plot([lo,hi],[lo,hi],linestyle='--'); ax.set_xlabel("Source-equal balanced pass (primary)"); ax.set_ylabel("Lineage-weighted balanced pass (sensitivity)"); ax.set_title("Lineage sensitivity without lineage exclusion")
            f=out/"07_source_vs_lineage_weighting.png"; _save(fig,f); add(f,"Source versus lineage weighting",score_path.name)

    cv_path=paths["tables"] / "stage33_crossvalidated_operator_summary.csv"
    if cv_path.exists():
        d=read_csv(cv_path)
        if len(d):
            fig,ax=plt.subplots(figsize=(8,4)); labels=(d.cv_type.astype(str)+"\n"+d.target_condition.astype(str)).tolist(); vals=d.overall_heldout_expected_pass_fraction.to_numpy(); ax.bar(range(len(vals)),vals); ax.set_xticks(range(len(vals)),labels,rotation=25,ha='right'); ax.set_ylabel("Held-out expected pass"); ax.set_title("Cross-validated operator generalization")
            f=out/"08_crossvalidated_generalization.png"; _save(fig,f); add(f,"Cross-validated operator generalization",cv_path.name)

    basin_path=paths["tables"] / "stage33_operator_basin_summary.csv"
    if basin_path.exists():
        d=read_csv(basin_path)
        if len(d):
            best=d.sort_values('basin_robust_fraction',ascending=False).groupby('operator_family',as_index=False).head(1)
            fig,ax=plt.subplots(figsize=(10,4)); ax.bar(best.operator_family,best.basin_robust_fraction); ax.axhline(cfg.operator_basin_min_robust_fraction,linestyle='--'); ax.set_ylim(0,1); ax.set_ylabel("Robust local-basin fraction"); ax.tick_params(axis='x',rotation=70); ax.set_title("Operator basin robustness")
            f=out/"09_operator_basin_robustness.png"; _save(fig,f); add(f,"Operator basin robustness",basin_path.name)

    seq_path=paths["tables"] / "stage33_sequential_MFA_then_BARIUM_summary.csv"
    if seq_path.exists():
        d=read_csv(seq_path)
        if len(d):
            fig,ax=plt.subplots(figsize=(6,4)); x=np.maximum(pd.to_numeric(d.incremental_gki_factor,errors='coerce').to_numpy(),1e-6); ax.plot(x,d.balanced_sequential_success_fraction,marker='o'); ax.set_xscale('log'); ax.set_xlabel("Incremental gKir factor"); ax.set_ylabel("Balanced sequential success"); ax.set_title("Sequential MFA → Barium")
            f=out/"10_sequential_barium.png"; _save(fig,f); add(f,"Sequential MFA then Barium",seq_path.name)

    m=pd.DataFrame(manifest); atomic_to_csv(m,paths["figures"] / "stage33_realized_core_figure_manifest.csv")
    summary={"stage":"realized_core_figures","n_figures":int(len(m)),"root":str(out)}; atomic_write_json(summary,cfg.out / "stage33_realized_core_figure_summary.json"); return summary
