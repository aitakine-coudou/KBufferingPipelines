from __future__ import annotations

from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from .config import Stage33Config
from .io import atomic_to_csv, atomic_write_json, read_csv


def _save(fig, path: Path):
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.tight_layout(); fig.savefig(path, dpi=220, bbox_inches="tight"); plt.close(fig)


def _bar(frame, x, y, title, path, hue=None):
    fig, ax = plt.subplots(figsize=(8, 5))
    if hue and hue in frame:
        pivot = frame.pivot_table(index=x, columns=hue, values=y, aggfunc="sum", fill_value=0)
        pivot.plot(kind="bar", ax=ax)
    else:
        ax.bar(frame[x].astype(str), frame[y])
    ax.set_title(title); ax.set_xlabel(x); ax.set_ylabel(y)
    _save(fig, path)


def plot_all(cfg: Stage33Config) -> dict:
    paths = cfg.ensure_dirs(); out=paths["figures"]; manifest=[]
    def add(path, title, sources): manifest.append({"figure":str(path.relative_to(out)),"title":title,"source_tables":sources})

    # Enrichment and gate challenge.
    for phenotype in ["DH", "VH"]:
        pred_path=paths["tables"]/f"stage33_{phenotype}_enrichment_predictions_full.csv.gz"
        if pred_path.exists():
            d=pd.read_csv(pred_path,low_memory=False)
            fig,ax=plt.subplots(figsize=(8,5));
            ax.scatter(pd.to_numeric(d.get('origin_D_F'),errors='coerce'),pd.to_numeric(d.get('origin_D_I'),errors='coerce'),s=5,alpha=.25)
            ax.axvline(0,ls='--');ax.axhline(0,ls='--');ax.set_xlabel('Origin D_F');ax.set_ylabel('Origin D_I');ax.set_title(f'{phenotype} enrichment mechanism plane')
            p=out/'01_source_completion'/f'{phenotype}_enrichment_mechanism_plane.png';_save(fig,p);add(p,f'{phenotype} enrichment mechanism plane',pred_path.name)
            if 'challenge_gate_score' in d:
                g=d.groupby('synthesis_family',as_index=False).agg(n=('configuration_id','size'),accepted=('origin_current_accepted','sum'),mean_gate_score=('challenge_gate_score','mean'))
                p=out/'01_source_completion'/f'{phenotype}_family_gate_score.png';_bar(g,'synthesis_family','mean_gate_score',f'{phenotype} challenge-gate score by synthesis family',p);add(p,f'{phenotype} gate challenge by family',pred_path.name)
    vh_audit=paths['tables']/"stage33_VH_low_current_gate_audit_by_source.csv"
    if vh_audit.exists():
        d=read_csv(vh_audit); counts=d.vh_low_current_gate_pass_count.value_counts().sort_index().reset_index();counts.columns=['low_current_gate_pass_count','n_sources'];p=out/'01_source_completion'/'VH_low_current_gate_audit.png';_bar(counts,'low_current_gate_pass_count','n_sources','VH low-current gate recruitment audit',p);add(p,'VH low-current gate recruitment audit',vh_audit.name)

    # Stimulation profile qualification.
    qual_path=paths['tables']/"stage33_source_multicurrent_qualification_full.csv"
    if qual_path.exists():
        q=read_csv(qual_path)
        tab=q.groupby(['expected_phenotype','coverage_tier'],as_index=False).size().rename(columns={'size':'n_sources'})
        p=out/'02_multicurrent_profiles'/'coverage_tiers.png';_bar(tab,'coverage_tier','n_sources','Multi-current source coverage tiers',p,'expected_phenotype');add(p,'Multi-current source coverage tiers',qual_path.name)
        fig,ax=plt.subplots(figsize=(8,5));
        for phenotype,g in q.groupby('expected_phenotype'):
            ax.scatter(g.independent_best_n_currents_accepted,g.regularized_path_n_currents_accepted,label=phenotype,alpha=.65)
        ax.plot([0,6],[0,6],ls='--');ax.set_xlabel('Independent-best accepted currents');ax.set_ylabel('Regularized-path accepted currents');ax.legend();ax.set_title('Optimistic versus regularized stimulation coverage')
        p=out/'02_multicurrent_profiles'/'independent_vs_regularized.png';_save(fig,p);add(p,'Independent-best versus regularized stimulation coverage',qual_path.name)
        for field,title in [('dh_high_current_gate_retention_count','DH high-current gate retention'),('vh_low_current_gate_recruitment_count','VH low-current gate recruitment')]:
            if field in q:
                counts=q.groupby(['expected_phenotype',field],as_index=False).size().rename(columns={'size':'n_sources'});p=out/'02_multicurrent_profiles'/f'{field}.png';_bar(counts,field,'n_sources',title,p,'expected_phenotype');add(p,title,qual_path.name)

    freeze=paths['tables']/"stage33_frozen_source_manifest.csv"
    if freeze.exists():
        f=read_csv(freeze)
        for group,title,name in [('expected_phenotype','Frozen sources by phenotype','frozen_sources_phenotype.png'),('source_origin','Frozen sources by origin','frozen_sources_origin.png'),('analysis_panel','Discovery/confirmation split','discovery_confirmation_split.png')]:
            c=f[group].value_counts().reset_index();c.columns=[group,'n_sources'];p=out/'03_frozen_sources'/name;_bar(c,group,'n_sources',title,p);add(p,title,freeze.name)

    # Classifier.
    loo=paths['tables']/"stage33_experimental_classifier_LOO.csv"
    if loo.exists():
        d=read_csv(loo);acc=d.groupby(['condition','current_na','classifier'],as_index=False).correct.mean();p=out/'04_classifier'/'LOO_accuracy.png';_bar(acc,'current_na','correct','Experimental LOO regional-classifier accuracy',p,'classifier');add(p,'Experimental regional classifier LOO accuracy',loo.name)
        fig,ax=plt.subplots(figsize=(8,5));
        for classifier,g in d.groupby('classifier'): ax.hist(g.expected_margin,bins=25,alpha=.45,label=classifier)
        ax.axvline(0,ls='--');ax.set_title('Held-out expected-region likelihood margins');ax.legend();p=out/'04_classifier'/'LOO_margin_distribution.png';_save(fig,p);add(p,'LOO regional likelihood margins',loo.name)

    # Manifold.
    edge=paths['tables']/"stage33_source_manifold_edge_summary.csv"
    if edge.exists():
        d=read_csv(edge);fig,ax=plt.subplots(figsize=(8,5));ax.hist(d.CONTROL_accept_fraction,bins=20);ax.set_xlabel('Edge interpolation CONTROL acceptance fraction');ax.set_title('CONTROL-valid source-manifold corridors');p=out/'05_manifold'/'edge_acceptance.png';_save(fig,p);add(p,'Source-manifold interpolation acceptance',edge.name)
        if 'structural_robust_fraction_among_control_accepted' in d:
            fig,ax=plt.subplots(figsize=(8,5));ax.scatter(d.CONTROL_accept_fraction,d.structural_robust_fraction_among_control_accepted,alpha=.65);ax.set_xlabel('CONTROL acceptance fraction');ax.set_ylabel('Structural robustness among accepted points');ax.set_title('Observable versus structural source-manifold continuity');p=out/'05_manifold'/'edge_structural_robustness.png';_save(fig,p);add(p,'Source-manifold structural robustness',edge.name)

    # Sobol convergence.
    conv=paths['tables']/"stage33_sobol_convergence_summary.csv"
    if conv.exists():
        d=read_csv(conv);fig,ax=plt.subplots(figsize=(9,6));
        for family,g in d.groupby('operator_family'):
            s=g.groupby('budget').best_current_balanced_mean.mean();ax.plot(s.index,s.values,alpha=.5)
        ax.set_xscale('log',base=2);ax.set_xlabel('Sobol budget');ax.set_ylabel('Mean best current-balanced score');ax.set_title('Sobol convergence across operator families');p=out/'06_operator_discovery'/'sobol_convergence.png';_save(fig,p);add(p,'Sobol convergence across families and scrambles',conv.name)

    scores=paths['tables']/"stage33_operator_scores_full_discovery_final.csv"
    if scores.exists():
        d=read_csv(scores);best=d.sort_values(['current_balanced_mean','balanced_expected_pass_fraction'],ascending=False).groupby('operator_family',as_index=False).head(1)
        p=out/'06_operator_discovery'/'best_family_current_balanced.png';_bar(best,'operator_family','current_balanced_mean','Best current-balanced operator by family',p);add(p,'Best current-balanced operator by family',scores.name)
        fig,ax=plt.subplots(figsize=(8,5));ax.scatter(d.balanced_expected_pass_fraction,d.wrong_region_only_fraction,s=8,alpha=.25);ax.set_xlabel('Balanced expected pass');ax.set_ylabel('Wrong-region-only fraction');ax.set_title('Operator discrimination trade-off');p=out/'06_operator_discovery'/'operator_tradeoff.png';_save(fig,p);add(p,'Operator discrimination trade-off',scores.name)

    basin=paths['tables']/"stage33_operator_basin_summary.csv"
    if basin.exists():
        d=read_csv(basin);p=out/'07_operator_basins'/'basin_success_fraction.png';_bar(d,'operator_family','basin_success_fraction','Local operator-basin success',p);add(p,'Local operator-basin success',basin.name)
        if 'basin_robust_fraction' in d:
            p=out/'07_operator_basins'/'basin_robust_fraction.png';_bar(d,'operator_family','basin_robust_fraction','Confirmatory operator-basin robustness',p);add(p,'Confirmatory operator-basin robustness',basin.name)

    confirm=paths['tables']/"stage33_locked_confirmation_scores.csv"
    if confirm.exists():
        d=read_csv(confirm);fig,ax=plt.subplots(figsize=(8,5));
        for control,g in d.groupby('confirmation_control'):
            ax.scatter(g.target_condition,g.balanced_expected_pass_fraction,label=control)
        ax.set_ylabel('Balanced confirmation pass fraction');ax.legend(fontsize=7);ax.set_title('Locked confirmation and negative controls');p=out/'08_confirmation'/'confirmation_controls.png';_save(fig,p);add(p,'Locked confirmation versus negative controls',confirm.name)
        parent_perm=paths['tables']/"stage33_parent_lineage_permutation_scores.csv"
        if parent_perm.exists():
            q=read_csv(parent_perm);fig,ax=plt.subplots(figsize=(8,5));
            for target,g in q.groupby('target_condition'): ax.hist(g.balanced_expected_pass_fraction,bins=25,alpha=.45,label=target)
            ax.set_xlabel('Balanced pass under parent-lineage phenotype permutation');ax.set_ylabel('Permutation count');ax.legend();ax.set_title('Parent-lineage permutation null');p=out/'08_confirmation'/'parent_lineage_permutation_null.png';_save(fig,p);add(p,'Parent-lineage permutation null',parent_perm.name)

    seq=paths['tables']/"stage33_sequential_MFA_then_BARIUM_summary.csv"
    if seq.exists():
        d=read_csv(seq);fig,ax=plt.subplots(figsize=(8,5));ax.plot(d.incremental_gki_factor,d.DH_sequential_success_fraction,label='DH');ax.plot(d.incremental_gki_factor,d.VH_sequential_success_fraction,label='VH');ax.plot(d.incremental_gki_factor,d.balanced_sequential_success_fraction,label='balanced');ax.set_xscale('symlog',linthresh=1e-3);ax.set_xlabel('Incremental gKir factor after frozen MFA operator');ax.set_ylabel('Sequential success fraction');ax.legend();ax.set_title('Sequential CONTROL→MFA→MFA+Ba test');p=out/'09_sequential_barium'/'sequential_barium.png';_save(fig,p);add(p,'Sequential MFA then Barium success',seq.name)

    manifest=pd.DataFrame(manifest);atomic_to_csv(manifest,out/'figure_manifest.csv');summary={'n_figures':len(manifest),'categories':manifest.figure.map(lambda x:x.split('/')[0]).value_counts().to_dict() if len(manifest) else {}};atomic_write_json(summary,out/'figure_suite_summary.json');return summary
