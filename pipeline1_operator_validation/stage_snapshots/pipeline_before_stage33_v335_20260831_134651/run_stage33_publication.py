#!/usr/bin/env python3
"""Publication orchestration for Stage 3.3.

The runner executes only Stage-3.3 entry points, validates every material output
boundary, verifies frozen input hashes, and implements two explicit human-review
stops: after replicated Sobol convergence and after operator-basin selection.
"""
from __future__ import annotations

import argparse, hashlib, json, os, shutil, subprocess, sys, time
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd

from stage33.config import Stage33Config
from stage33.operators import FAMILIES, operator_point_distance, operator_point_boundary_distance

STAGES = [
    "prepare",
    "dh-pilot",
    "dh-full",
    "vh-audit",
    "vh-full",
    "structural",
    "origin-seeds",
    "stimulation-scan",
    "stimulation-postprocess",
    "profile-structural",
    "freeze-sources",
    "classifier",
    "manifold",
    "prior",
    "convergence-64",
    "convergence-512",
    "operator-pilot-screen",
    "operator-pilot-postprocess",
    "operator-pilot-refine",
    "operator-pilot-final",
    "operator-full-screen",
    "operator-full-postprocess",
    "operator-full-refine",
    "operator-full-final",
    "basins",
    "confirmation-locked",
    "confirmation-fim-null-pilot",
    "confirmation-fim-null-full",
    "sequential-barium",
    "figures",
]

UPSTREAM_CODE = ("astrodeg", "stage3", "stage31", "stage32")


def sha256(path: Path) -> str:
    h=hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda:f.read(1024*1024),b""): h.update(block)
    return h.hexdigest()


def upstream_hashes(root: Path) -> dict[str,str]:
    out={}
    for name in UPSTREAM_CODE:
        base=root/name
        if not base.is_dir(): raise RuntimeError(f"Missing upstream code directory: {base}")
        for p in sorted(base.rglob("*")):
            if p.is_file(): out[f"{name}/{p.relative_to(base).as_posix()}"]=sha256(p)
    return out


def verify_frozen_input_hashes(cfg: Stage33Config) -> None:
    table=cfg.out/"tables"/"stage33_source_and_implementation_hashes.csv"
    if not table.is_file():
        return
    df=pd.read_csv(table)
    changed=[]
    for _,row in df.iterrows():
        p=Path(str(row["path"]))
        if not p.is_file(): changed.append(f"MISSING {p}"); continue
        actual=sha256(p)
        if actual != str(row["sha256"]): changed.append(f"CHANGED {p}")
    if changed:
        raise RuntimeError("Frozen Stage-3.3 input/implementation hashes changed:\n"+"\n".join(changed[:100]))


def publication_config_contract(cfg: Stage33Config) -> dict:
    problems=[]
    if cfg.final_sources_per_phenotype != 30: problems.append("final_sources_per_phenotype must be 30")
    if cfg.discovery_sources_per_phenotype != 20: problems.append("discovery_sources_per_phenotype must be 20")
    if cfg.confirmation_sources_per_phenotype != 10: problems.append("confirmation_sources_per_phenotype must be 10")
    if cfg.classifier_bootstrap_reps < 1000: problems.append("classifier_bootstrap_reps must be >=1000 for publication")
    if cfg.operator_sobol_scrambles < 4: problems.append("operator_sobol_scrambles must be >=4")
    if 2**cfg.operator_sobol_max_power < 512: problems.append("Sobol convergence max budget must be >=512")
    if "quickcheck" in str(cfg.out).lower(): problems.append("publication output path appears to be a quickcheck path")
    if cfg.stage2.resolve() == cfg.out.resolve() or cfg.stage3.resolve() == cfg.out.resolve() or cfg.stage31_32.resolve() == cfg.out.resolve():
        problems.append("Stage-3.3 output may not equal an upstream results root")
    if problems: raise RuntimeError("Publication config contract failed:\n- " + "\n- ".join(problems))
    return {
        "final_sources": 60,
        "discovery_sources": 40,
        "confirmation_sources": 20,
        "screen_predictions": 40*len(cfg.currents_na)*12*(cfg.operator_full_range_points+cfg.operator_prior_focused_points+cfg.operator_identity_and_anchor_points),
        "refinement_predictions": 40*len(cfg.currents_na)*12*cfg.operator_refinement_points,
    }


def cmd_for(stage: str, config: Path, resume: bool) -> list[str]:
    py=sys.executable
    cmds={
        "prepare":[py,"-u","prepare_stage33.py","--config",str(config)],
        "dh-pilot":[py,"-u","run_stage33_dh_enrichment.py","--config",str(config),"--profile","pilot","--limit-parents","2"],
        "dh-full":[py,"-u","run_stage33_dh_enrichment.py","--config",str(config),"--profile","full"],
        "vh-audit":[py,"-u","run_stage33_vh_low_current_audit.py","--config",str(config)],
        "vh-full":[py,"-u","run_stage33_vh_enrichment.py","--config",str(config),"--profile","full"],
        "structural":[py,"-u","run_stage33_structural.py","--config",str(config),"--profile","full","--phenotype","both"],
        "origin-seeds":[py,"-u","select_stage33_origin_seeds.py","--config",str(config),"--profile","full","--allow-shortage"],
        "stimulation-scan":[py,"-u","run_stage33_stimulation_profiles.py","--config",str(config),"--profile","full","--phase","scan"],
        "stimulation-postprocess":[py,"-u","run_stage33_stimulation_profiles.py","--config",str(config),"--profile","full","--phase","postprocess"],
        "profile-structural":[py,"-u","run_stage33_profile_structural.py","--config",str(config),"--profile","full"],
        "freeze-sources":[py,"-u","freeze_stage33_sources.py","--config",str(config),"--profile","full"],
        "classifier":[py,"-u","calibrate_stage33_classifier.py","--config",str(config)],
        "manifold":[py,"-u","build_stage33_source_manifold.py","--config",str(config)],
        "prior":[py,"-u","build_stage33_prior.py","--config",str(config)],
        "convergence-64":[py,"-u","run_stage33_sobol_convergence.py","--config",str(config),"--max-budget","64"],
        "convergence-512":[py,"-u","run_stage33_sobol_convergence.py","--config",str(config),"--max-budget","512"],
        "operator-pilot-screen":[py,"-u","run_stage33_operators.py","--config",str(config),"--profile","pilot","--phase","screen"],
        "operator-pilot-postprocess":[py,"-u","run_stage33_operators.py","--config",str(config),"--profile","pilot","--phase","screen-postprocess"],
        "operator-pilot-refine":[py,"-u","run_stage33_operators.py","--config",str(config),"--profile","pilot","--phase","refine"],
        "operator-pilot-final":[py,"-u","run_stage33_operators.py","--config",str(config),"--profile","pilot","--phase","final"],
        "operator-full-screen":[py,"-u","run_stage33_operators.py","--config",str(config),"--profile","full","--phase","screen"],
        "operator-full-postprocess":[py,"-u","run_stage33_operators.py","--config",str(config),"--profile","full","--phase","screen-postprocess"],
        "operator-full-refine":[py,"-u","run_stage33_operators.py","--config",str(config),"--profile","full","--phase","refine"],
        "operator-full-final":[py,"-u","run_stage33_operators.py","--config",str(config),"--profile","full","--phase","final"],
        "basins":[py,"-u","run_stage33_operator_basins.py","--config",str(config),"--profile","full"],
        "confirmation-locked":[py,"-u","run_stage33_confirmation.py","--config",str(config),"--phase","locked"],
        "confirmation-fim-null-pilot":[py,"-u","run_stage33_confirmation.py","--config",str(config),"--phase","fim-null","--limit-sources","2"],
        "confirmation-fim-null-full":[py,"-u","run_stage33_confirmation.py","--config",str(config),"--phase","fim-null"],
        "sequential-barium":[py,"-u","run_stage33_sequential_barium.py","--config",str(config),"--panel","confirmation"],
        "figures":[py,"-u","plot_stage33.py","--config",str(config)],
    }
    cmd=list(cmds[stage])
    if resume and stage in {"dh-full","vh-full","stimulation-scan","convergence-512","operator-full-screen","operator-full-refine"}:
        cmd.append("--resume")
    return cmd


def validator_for(stage: str, config: Path) -> list[str] | None:
    py=sys.executable
    mapping={
        "prepare":["prepare","full"],
        "dh-pilot":["enrichment","pilot"],
        "dh-full":["enrichment","full"],
        "vh-audit":["vh-audit","full"],
        "structural":["structural","full"],
        "origin-seeds":["origin-seeds","full"],
        "stimulation-scan":["stimulation","full"],
        "stimulation-postprocess":["profiles","full"],
        "profile-structural":["profile-structural","full"],
        "freeze-sources":["sources","full"],
        "classifier":["classifier","full"],
        "manifold":["manifold","full"],
        "prior":["prior","full"],
        "convergence-64":["convergence","full"],
        "convergence-512":["convergence","full"],
        "operator-pilot-screen":["operators-screen","pilot"],
        "operator-pilot-postprocess":["operators-screen-postprocess","pilot"],
        "operator-pilot-refine":["operators-refine","pilot"],
        "operator-pilot-final":["operators-final","pilot"],
        "operator-full-screen":["operators-screen","full"],
        "operator-full-postprocess":["operators-screen-postprocess","full"],
        "operator-full-refine":["operators-refine","full"],
        "operator-full-final":["operators-final","full"],
        "basins":["basins","full"],
        "confirmation-locked":["confirmation","full"],
        "confirmation-fim-null-pilot":["fim-null","full"],
        "confirmation-fim-null-full":["fim-null","full"],
        "sequential-barium":["sequential","full"],
        "figures":["figures","full"],
    }
    if stage not in mapping: return None
    st,profile=mapping[stage]
    cmd=[py,"validate_stage33.py","--config",str(config),"--stage",st,"--profile",profile]
    if stage == "origin-seeds":
        cmd.append("--allow-shortage")
    return cmd


def run_command(root: Path, cmd: list[str], log: Path) -> dict:
    env=dict(os.environ); env.update({"PYTHONPATH":str(root),"OMP_NUM_THREADS":"1","OPENBLAS_NUM_THREADS":"1","MKL_NUM_THREADS":"1","NUMEXPR_NUM_THREADS":"1"})
    t=time.time()
    with log.open("w") as handle:
        p=subprocess.run(cmd,cwd=root,text=True,stdout=handle,stderr=subprocess.STDOUT,env=env)
    return {"cmd":cmd,"returncode":p.returncode,"seconds":time.time()-t,"log":str(log)}


def origin_seed_feasibility(cfg: Stage33Config) -> dict:
    """Evaluate whether a shortage-tolerant origin-current library can still support
    the final DH Core/held-out source contract.

    Thirty DH seeds per *origin current* is a coverage target for candidate generation,
    not the biological endpoint.  The true publication hard gate is applied later, after
    six-current stimulation and structural qualification, when 30 unique DH Core sources
    must be frozen.  This early check therefore allows stratum shortages but stops if the
    pooled library is mathematically incapable of reaching the final source/split contract.
    """
    t = cfg.out / "tables"
    cov_path = t / "stage33_DH_origin_current_seed_coverage_full.csv"
    seed_path = t / "stage33_DH_origin_current_seed_library_full.csv"
    coverage = pd.read_csv(cov_path)
    seeds = pd.read_csv(seed_path, low_memory=False)
    sid_col = "source_configuration_id" if "source_configuration_id" in seeds else "configuration_id"
    parent_col = "parent_configuration_id" if "parent_configuration_id" in seeds else sid_col
    n_unique = int(seeds[sid_col].astype(str).nunique()) if len(seeds) else 0
    n_parents = int(seeds[parent_col].astype(str).nunique()) if len(seeds) else 0
    cap = max(int(cfg.final_max_children_per_parent), 1)
    min_lineages_discovery = (int(cfg.discovery_sources_per_phenotype) + cap - 1) // cap
    min_lineages_confirmation = (int(cfg.confirmation_sources_per_phenotype) + cap - 1) // cap
    min_lineages_for_split = min_lineages_discovery + min_lineages_confirmation
    total_shortage = int(pd.to_numeric(coverage.get("shortage", 0), errors="coerce").fillna(0).sum())
    n_origin_strata = int((pd.to_numeric(coverage.get("n_selected", 0), errors="coerce").fillna(0) > 0).sum())
    feasible = bool(n_unique >= int(cfg.final_sources_per_phenotype) and n_parents >= min_lineages_for_split)
    status = "PASS" if total_shortage == 0 and feasible else ("PASS_WITH_ORIGIN_STRATUM_SHORTAGE" if feasible else "STOP_SOURCE_FEASIBILITY")
    payload = {
        "stage": "origin_seed_feasibility",
        "status": status,
        "n_unique_DH_seeds": n_unique,
        "n_parent_lineages": n_parents,
        "n_origin_strata_with_selected_seeds": n_origin_strata,
        "total_origin_stratum_shortage": total_shortage,
        "final_DH_Core_target": int(cfg.final_sources_per_phenotype),
        "final_max_children_per_parent": cap,
        "minimum_parent_lineages_needed_for_20_10_split": min_lineages_for_split,
        "feasible_to_attempt_multicurrent_qualification": feasible,
        "coverage_table": str(cov_path),
        "seed_library": str(seed_path),
        "interpretation": (
            "Per-origin-current shortages are retained as provenance/coverage diagnostics. "
            "The hard publication source gate remains 30 unique six-current DH Core sources at freeze-sources."
        ),
    }
    (cfg.out / "stage33_origin_seed_feasibility.json").write_text(json.dumps(payload, indent=2) + "\n")
    return payload


def convergence_review(cfg: Stage33Config) -> dict:
    t=cfg.out/"tables"
    summary=pd.read_csv(t/"stage33_sobol_convergence_summary.csv")
    winners=pd.read_csv(t/"stage33_sobol_convergence_winners.csv")
    budgets=sorted(summary.budget.unique())
    max_budget=max(budgets); previous=max([b for b in budgets if b<max_budget],default=max_budget)
    family_lookup={f.name:f for f in FAMILIES}
    rows=[]
    for family,g in summary.groupby("operator_family"):
        mx=g.loc[g.budget.eq(max_budget)]
        pr=g.loc[g.budget.eq(previous)]
        winner_rows=winners.loc[(winners.operator_family.eq(family)) & (winners.budget.eq(max_budget))]
        dists=[]
        fam=family_lookup[family]
        for i in range(len(winner_rows)):
            for j in range(i+1,len(winner_rows)):
                dists.append(operator_point_distance(cfg,fam,winner_rows.iloc[i],winner_rows.iloc[j]))
        boundary_distances=[operator_point_boundary_distance(cfg,fam,row) for _,row in winner_rows.iterrows()]
        rows.append({
            "operator_family":family,"target_condition":mx.target_condition.iloc[0] if len(mx) else "",
            "max_budget":int(max_budget),"previous_budget":int(previous),
            "mean_best_current_balanced_mean_max":float(mx.best_current_balanced_mean.mean()),
            "sd_best_current_balanced_mean_max":float(mx.best_current_balanced_mean.std(ddof=0)),
            "mean_gain_vs_previous":float(mx.best_current_balanced_mean.mean()-pr.best_current_balanced_mean.mean()) if len(pr) else np.nan,
            "mean_best_q25_max":float(mx.best_current_balanced_q25.mean()),
            "mean_current_coverage_max":float(mx.best_current_coverage_count.mean()),
            "max_pairwise_winner_distance":float(max(dists)) if dists else 0.0,
            "median_pairwise_winner_distance":float(np.median(dists)) if dists else 0.0,
            "fraction_winners_within_0p02_of_global_bound":float(np.mean(np.asarray(boundary_distances)<=0.02)) if boundary_distances else np.nan,
            "median_winner_boundary_distance":float(np.median(boundary_distances)) if boundary_distances else np.nan,
        })
    review=pd.DataFrame(rows); review.to_csv(t/"stage33_sobol_convergence_review.csv",index=False)
    payload={"stage":"sobol_convergence_review","status":"HUMAN_REVIEW_REQUIRED","max_budget":int(max_budget),"previous_budget":int(previous),"n_families":len(review),"review_table":str(t/"stage33_sobol_convergence_review.csv")}
    (cfg.out/"stage33_sobol_convergence_review.json").write_text(json.dumps(payload,indent=2)+"\n")
    return payload


def basin_review(cfg: Stage33Config) -> dict:
    p=cfg.out/"tables"/"stage33_confirmatory_operator_registry.csv"
    df=pd.read_csv(p)
    payload={
        "stage":"basin_review","status":"HUMAN_REVIEW_REQUIRED",
        "n_targets":int(len(df)),"n_confirmation_eligible":int(df.confirmation_eligible.fillna(False).sum()),
        "targets":df[[c for c in ["target_condition","confirmation_eligible","confirmation_status","operator_family","operator_point_id","basin_robust_fraction"] if c in df]].to_dict("records"),
        "registry":str(p),
    }
    (cfg.out/"stage33_basin_review.json").write_text(json.dumps(payload,indent=2,default=str)+"\n")
    return payload


def main()->int:
    ap=argparse.ArgumentParser()
    ap.add_argument('--pipeline-root',type=Path,default=Path('.'))
    ap.add_argument('--config',type=Path,required=True)
    ap.add_argument('--start-at',choices=STAGES,default='prepare')
    ap.add_argument('--through',choices=STAGES,default='figures')
    ap.add_argument('--resume',action='store_true')
    ap.add_argument('--archive-existing-output',action='store_true')
    ap.add_argument('--approve-expensive-search',action='store_true',help='Explicitly approve the full discovery screen after reviewing Sobol convergence and the operator pilot.')
    ap.add_argument('--approve-confirmation',action='store_true',help='Explicitly approve held-out confirmation after reviewing the basin-supported operator registry.')
    ap.add_argument('--dry-run',action='store_true')
    ap.add_argument('--report',type=Path,default=Path('STAGE33_PUBLICATION_ORCHESTRATION_REPORT.json'))
    ap.add_argument('--log-dir',type=Path,default=Path('stage33_publication_logs'))
    a=ap.parse_args()

    root=a.pipeline_root.resolve(); config=a.config.resolve()
    if not config.is_file(): raise SystemExit(f'Config does not exist: {config}')
    cfg=Stage33Config.load(config); contract=publication_config_contract(cfg)
    i0=STAGES.index(a.start_at); i1=STAGES.index(a.through)
    if i0>i1: raise SystemExit('--start-at must not follow --through')

    if a.start_at=='prepare' and cfg.out.exists() and any(cfg.out.iterdir()):
        if a.archive_existing_output:
            stamp=datetime.now().strftime('%Y%m%d_%H%M%S'); dst=cfg.out.with_name(cfg.out.name+f'_before_v333_{stamp}'); shutil.move(str(cfg.out),str(dst)); print(f'Archived existing Stage-3.3 publication output to: {dst}')
        elif not a.resume:
            raise SystemExit(f'Publication output is not empty: {cfg.out}\nArchive it or use --archive-existing-output. Do not mix prior Stage-3.3 results.')

    stages=STAGES[i0:i1+1]
    print(json.dumps({'publication_contract':contract,'stages':stages},indent=2))
    if a.dry_run:
        for stage in stages: print(stage, ' '.join(cmd_for(stage,config,a.resume)))
        return 0

    log_dir=a.log_dir if a.log_dir.is_absolute() else root/a.log_dir; log_dir.mkdir(parents=True,exist_ok=True)
    before=upstream_hashes(root); results=[]
    for stage in stages:
        # Scientific review gates, not software failures.
        if stage=='operator-full-screen' and not a.approve_expensive_search:
            review=convergence_review(cfg)
            report={'version':'3.3.4-publication-seed-feasibility','status':'STOP_REVIEW_REQUIRED','stop_before':stage,'review':review,'results':results,'upstream_unchanged':before==upstream_hashes(root)}
            rp=a.report if a.report.is_absolute() else root/a.report; rp.write_text(json.dumps(report,indent=2,default=str)+'\n')
            print('STOP: review stage33_sobol_convergence_review.csv and the pilot operator results before approving the full screen.')
            print('Re-run with --start-at operator-full-screen --approve-expensive-search when the design is accepted.')
            return 0
        if stage=='confirmation-locked' and not a.approve_confirmation:
            review=basin_review(cfg)
            report={'version':'3.3.4-publication-seed-feasibility','status':'STOP_BASIN_REVIEW_REQUIRED','stop_before':stage,'review':review,'results':results,'upstream_unchanged':before==upstream_hashes(root)}
            rp=a.report if a.report.is_absolute() else root/a.report; rp.write_text(json.dumps(report,indent=2,default=str)+'\n')
            print('STOP: review stage33_confirmatory_operator_registry.csv before exposing the held-out confirmation panel.')
            print('Re-run with --start-at confirmation-locked --approve-confirmation after that review.')
            return 0

        if stage=='vh-full':
            audit=cfg.out/'stage33_VH_low_current_gate_audit_summary.json'
            if audit.is_file() and not json.loads(audit.read_text()).get('enrichment_recommended',False):
                results.append({'stage':stage,'status':'SKIPPED','reason':'VH low-current audit has enough qualified sources'})
                print(f'{stage}: SKIPPED')
                continue

        verify_frozen_input_hashes(cfg)
        cmd=cmd_for(stage,config,a.resume); log=log_dir/f'{stage}.log'
        print(f'\n=== {stage} ===')
        print(' '.join(cmd))
        r=run_command(root,cmd,log); r['stage']=stage; results.append(r)
        if r['returncode']!=0:
            report={'version':'3.3.4-publication-seed-feasibility','status':'FAIL','failed_stage':stage,'results':results,'upstream_unchanged':before==upstream_hashes(root)}
            rp=a.report if a.report.is_absolute() else root/a.report; rp.write_text(json.dumps(report,indent=2,default=str)+'\n')
            print(f'FAILED. See {log}',file=sys.stderr); return r['returncode'] or 1
        validator=validator_for(stage,config)
        if validator:
            vlog=log_dir/f'{stage}_validate.log'; vr=run_command(root,validator,vlog); vr['stage']=stage+'-validate'; results.append(vr)
            if vr['returncode']!=0:
                report={'version':'3.3.4-publication-seed-feasibility','status':'FAIL_VALIDATION','failed_stage':stage,'results':results,'upstream_unchanged':before==upstream_hashes(root)}
                rp=a.report if a.report.is_absolute() else root/a.report; rp.write_text(json.dumps(report,indent=2,default=str)+'\n')
                print(f'VALIDATION FAILED. See {vlog}',file=sys.stderr); return vr['returncode'] or 1

        if stage == 'origin-seeds':
            feasibility = origin_seed_feasibility(cfg)
            results.append({'stage':'origin-seed-feasibility','returncode':0,'result':feasibility})
            print(json.dumps(feasibility, indent=2))
            if not feasibility['feasible_to_attempt_multicurrent_qualification']:
                report={
                    'version':'3.3.4-publication-seed-feasibility',
                    'status':'STOP_SOURCE_FEASIBILITY',
                    'stop_after':stage,
                    'feasibility':feasibility,
                    'results':results,
                    'upstream_unchanged':before==upstream_hashes(root),
                }
                rp=a.report if a.report.is_absolute() else root/a.report; rp.write_text(json.dumps(report,indent=2,default=str)+'\n')
                print('STOP: the pooled DH seed library cannot mathematically support the final 30-source lineage-separated DH contract.')
                print('Inspect stage33_DH_origin_current_seed_coverage_full.csv and stage33_origin_seed_feasibility.json before changing the enrichment design.')
                return 0
        verify_frozen_input_hashes(cfg)
        if stage=='convergence-512': convergence_review(cfg)
        if stage=='basins': basin_review(cfg)
        print(f'{stage}: PASS')

    after=upstream_hashes(root)
    if before!=after: raise RuntimeError('Upstream Stage 2–3.2 code changed during publication orchestration')
    report={'version':'3.3.4-publication-seed-feasibility','status':'PASS','publication_contract':contract,'results':results,'upstream_unchanged':True}
    rp=a.report if a.report.is_absolute() else root/a.report; rp.write_text(json.dumps(report,indent=2,default=str)+'\n')
    print('\nSTAGE 3.3 PUBLICATION ORCHESTRATION: PASS THROUGH REQUESTED ENDPOINT')
    print(rp); return 0

if __name__=='__main__': raise SystemExit(main())
