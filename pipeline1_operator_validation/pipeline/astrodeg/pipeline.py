from __future__ import annotations
from concurrent.futures import ProcessPoolExecutor,as_completed
from pathlib import Path
from typing import Mapping,Any
import json,math,platform,sys,time,traceback,signal
from contextlib import contextmanager
import numpy as np,pandas as pd
from .config import PipelineConfig,CURRENTS_NA,FEATURE_NAMES
from .audit import audit_all
from .db import read_all,read_selected,read_search_spaces
from .experimental import process_control_atfs,aggregate_cells,load_target_csvs,build_uncertainty
from .model import ModelOptions,simulate,find_equilibrium
from .metrics import trajectory_metrics,stationarity,mahal,acceptance_threshold,pair_threshold,pairwise_table
from .identifiability import local_sensitivity,fim,db_profile,prediction_profile
from .external import add_kiani_tags
from . import plots


@contextmanager
def time_limit(seconds: int):
    if seconds <= 0 or not hasattr(signal, "SIGALRM"):
        yield; return
    def handler(signum, frame):
        raise TimeoutError(f"analysis exceeded {seconds} s")
    previous = signal.signal(signal.SIGALRM, handler)
    signal.alarm(int(seconds))
    try:
        yield
    finally:
        signal.alarm(0)
        signal.signal(signal.SIGALRM, previous)

def cid(r):return f"{r['experiment']}_{int(r['current_na'])}nA_{Path(str(r['db_file'])).stem}_trial{int(r['trial_number'])}"
def mode(m,p="stim",margin=1.2):
 th=math.log10(margin);a=float(m.get(f"{p}_log10_local_uptake_over_spatial_export",np.nan));b=float(m.get(f"{p}_current_log10_kir_over_gap",np.nan))
 if not np.isfinite(a) or not np.isfinite(b):return "UNDEFINED"
 if a>th and b>th:return "STRICTLY_LOCAL"
 if a<-th and b<-th:return "STRICTLY_SPATIAL"
 if a>th and b<-th:return "MIXED_LOCAL_FLUX_GAP_ELECTRICAL"
 if a<-th and b>th:return "MIXED_SPATIAL_FLUX_KIR_ELECTRICAL"
 return "BALANCED_OR_WEAK"
def parmap(fun, payloads, n, label):
    """Run jobs in parallel, preserve order, and fail immediately
    when a worker process itself crashes.
    """
    if not payloads:
        return []

    if n <= 1:
        results = []
        start_time = time.time()

        for i, payload in enumerate(payloads, start=1):
            item_start = time.time()

            result = fun(payload)
            results.append(result)

            item_seconds = time.time() - item_start

            if i % 10 == 0 or i == len(payloads):
                elapsed_seconds = time.time() - start_time
                mean_seconds = elapsed_seconds / i
                remaining_items = len(payloads) - i
                eta_seconds = mean_seconds * remaining_items

                print(
                    f"{label}: {i}/{len(payloads)} | "
                    f"last={item_seconds:.2f}s | "
                    f"mean={mean_seconds:.2f}s/item | "
                    f"elapsed={elapsed_seconds / 3600:.2f}h | "
                    f"ETA={eta_seconds / 3600:.2f}h",
                    flush=True,
                )

        return results

    results = [None] * len(payloads)

    with ProcessPoolExecutor(max_workers=n) as ex:
        future_to_index = {
            ex.submit(fun, payload): index
            for index, payload in enumerate(payloads)
        }

        for completed, future in enumerate(
            as_completed(future_to_index),
            1,
        ):
            index = future_to_index[future]

            try:
                results[index] = future.result()
            except Exception as exc:
                for pending in future_to_index:
                    pending.cancel()

                raise RuntimeError(
                    f"{label} worker failed for payload index "
                    f"{index}: {type(exc).__name__}: {exc}"
                ) from exc

            if completed % 50 == 0 or completed == len(future_to_index):
                print(    
                    f"{label}: {completed}/{len(future_to_index)}",
                    flush=True,
                )
    return results                   
def screen_worker(payload):
 r,dt=payload;o={k:r.get(k) for k in r};o["configuration_id"]=cid(r)
 try:
  with time_limit(4):
   s=simulate(r,ModelOptions(),dt_ms=dt);o.update(trajectory_metrics(s,r["experiment"],int(r["current_na"])));o.update({f"pump_end_{k}":v for k,v in stationarity(s,"pump_end").items()});o.update({f"trial_end_{k}":v for k,v in stationarity(s).items()});o["simulation_ok"]=True;o["error"]=""
 except Exception as e:o["simulation_ok"]=False;o["physical_sanity_pass"]=False;o["error"]=f"{type(e).__name__}: {e}"
 return o
def feat_dist(a, b, cov, feature_names=None):
    """Mahalanobis distance using the covariance registry's feature basis.

    The original base pipeline uses FEATURE_NAMES. Complete-data regional
    registries may contain a reduced feature set, recorded in feature_names.
    """
    names = list(
        FEATURE_NAMES
        if feature_names is None
        else feature_names
    )

    metric_keys = [
        str(name)
        if str(name).startswith("V_")
        else f"V_{name}"
        for name in names
    ]

    x = np.asarray(
        [a.get(key, np.nan) for key in metric_keys],
        dtype=float,
    )

    y = np.asarray(
        [b.get(key, np.nan) for key in metric_keys],
        dtype=float,
    )

    covariance = np.asarray(cov, dtype=float)

    expected_shape = (len(metric_keys), len(metric_keys))

    if covariance.shape != expected_shape:
        raise ValueError(
            "Feature/covariance dimension mismatch: "
            f"feature_names={names}, "
            f"vector_length={len(metric_keys)}, "
            f"covariance_shape={covariance.shape}"
        )

    return mahal(x, y, covariance)[0]
def mech_dist(a,b):
 ks=("stim_log10_Q_Kir","stim_log10_Q_gap_electrical","stim_current_log10_kir_over_gap","stim_mean_Va_minus_EK","stim_voltage_coupling_fraction","stim_kir_current_fraction");x=np.array([a.get(k,np.nan) for k in ks]);y=np.array([b.get(k,np.nan) for k in ks]);sc=np.maximum(np.abs(x)+np.abs(y),1);return float(np.linalg.norm(np.nan_to_num((x-y)/sc)))
def _structural_worker_impl(payload):
 r,u,dt,taus,r0s,qs,alts,dur,dt2=payload;z={"configuration_id":cid(r),"db_file":r["db_file"],"experiment":r["experiment"],"current_na":r["current_na"],"trial_number":r["trial_number"]};cov=np.asarray(u["cov"]);thr=float(u["threshold"]);fnames=u.get("feature_names",FEATURE_NAMES)
 try:
  bs=simulate(r,ModelOptions(),dt_ms=dt);bm=trajectory_metrics(bs,r["experiment"],int(r["current_na"]));base_mode=mode(bm);ys=simulate(r,ModelOptions(coordinates="Y"),dt_ms=dt);z["Y_max_abs_V_error_mV"]=float(np.max(np.abs(bs["details"]["V"]-ys["details"]["V"])));z["Y_max_abs_Ko_error_mM"]=float(np.max(np.abs(bs["details"]["Ko"]-ys["details"]["Ko"])));z["Y_max_abs_X_error_mM"]=float(np.max(np.abs(bs["details"]["X"]-ys["details"]["X"])));z["Y_transform_pass"]=max(z["Y_max_abs_V_error_mV"],z["Y_max_abs_Ko_error_mM"],z["Y_max_abs_X_error_mM"])<1e-4
  fd=[];md=[];ml=[]
  for tau in taus:
   mm=trajectory_metrics(simulate(r,ModelOptions(coordinates="Y",lambda_s_per_s=1/tau),dt_ms=dt),r["experiment"],int(r["current_na"]));fd.append(feat_dist(bm,mm,cov,fnames));md.append(mech_dist(bm,mm));ml.append(mode(mm))
  z["lambda_max_feature_distance"]=float(np.nanmax(fd));z["lambda_max_robust_mechanism_distance"]=float(np.nanmax(md));z["lambda_voltage_pass"]=z["lambda_max_feature_distance"]<=thr;z["lambda_mode_stability_fraction"]=float(np.mean([x==base_mode for x in ml]))
  rd=[]
  for r0 in r0s:
   mm=trajectory_metrics(simulate(r,ModelOptions(coordinates="Y",lambda_s_per_s=1/max(taus),residual_r0=r0),dt_ms=dt),r["experiment"],int(r["current_na"]));rd.append(feat_dist(bm,mm,cov,fnames))
  z["r0_max_feature_distance"]=float(np.nanmax(rd))
  qd=[];qm=[];ql=[]
  for q in qs:
   mm=trajectory_metrics(simulate(r,ModelOptions(),dt_ms=dt,q_v0=q),r["experiment"],int(r["current_na"]));qd.append(feat_dist(bm,mm,cov,fnames));qm.append(mech_dist(bm,mm));ql.append(mode(mm))
  z["v0_max_feature_distance"]=float(np.nanmax(qd));z["v0_max_robust_mechanism_distance"]=float(np.nanmax(qm));z["v0_output_stability_pass"]=z["v0_max_feature_distance"]<=thr;z["v0_mode_stability_fraction"]=float(np.mean([x==base_mode for x in ql]))
  ad=[];am=[];al=[]
  for alt in alts:
   mm=trajectory_metrics(simulate(r,ModelOptions(coordinates="Y",lambda_s_per_s=1/max(taus),recruitment_loading=alt),dt_ms=dt),r["experiment"],int(r["current_na"]));ad.append(feat_dist(bm,mm,cov,fnames));am.append(mech_dist(bm,mm));al.append(mode(mm))
  z["alternative_max_feature_distance"]=float(np.nanmax(ad));z["alternative_max_robust_mechanism_distance"]=float(np.nanmax(am));z["alternative_recruitment_pass"]=z["alternative_max_feature_distance"]<=thr;z["alternative_mode_stability_fraction"]=float(np.mean([x==base_mode for x in al]));z["robust_mechanism_pass"]=max(z["lambda_max_robust_mechanism_distance"],z["v0_max_robust_mechanism_distance"],z["alternative_max_robust_mechanism_distance"])<.25;z["base_mode"]=base_mode;z["structural_robust_all_five"]=bool(z["Y_transform_pass"] and z["lambda_voltage_pass"] and z["v0_output_stability_pass"] and z["alternative_recruitment_pass"] and z["robust_mechanism_pass"])
  kb=float(r.get("K_bath_value_middle",9.5));os=simulate(r,ModelOptions(coordinates="Y",constant_bath_mM=kb),dt_ms=dt2,duration_ms=1000*dur);ro=ModelOptions(coordinates="Y",constant_bath_mM=kb,lambda_s_per_s=1/min(taus));rs=simulate(r,ro,dt_ms=dt2,duration_ms=1000*dur);z.update({f"sustained_original_{k}":v for k,v in stationarity(os).items()});z.update({f"sustained_regularized_{k}":v for k,v in stationarity(rs).items()});eq=find_equilibrium(r,ro,rs["state"][-1]);z["equilibrium_root_success"]=eq["success"];z["equilibrium_residual_norm"]=eq["residual_norm"];z["equilibrium_throughput_abs"]=abs(eq["components"]["Jt"]);z["equilibrium_Ko_mM"]=eq["components"]["Ko"];z["equilibrium_Ka_mM"]=eq["components"]["Ka"];z["equilibrium_Va_mV"]=eq["components"]["V"];z["equilibrium_max_real_eigenvalue_native"]=float(np.max(np.real(eq["eigenvalues"])));z["equilibrium_stable"]=bool(eq["success"] and z["equilibrium_max_real_eigenvalue_native"]<0);z["equilibrium_type"]="stable_nonzero_flux_NESS" if z["equilibrium_stable"] and z["equilibrium_throughput_abs"]>1e-8 else ("stable_zero_throughput_equilibrium" if z["equilibrium_stable"] else "unstable_or_unresolved");z["error"]=""
 except Exception as e:z["error"]=f"{type(e).__name__}: {e}";z["traceback"]=traceback.format_exc(limit=2)
 return z
def structural_worker(payload):
 r=payload[0]
 try:
  with time_limit(20):
   return _structural_worker_impl(payload)
 except Exception as e:
  return {"configuration_id":cid(r),"db_file":r.get("db_file"),"experiment":r.get("experiment"),"current_na":r.get("current_na"),"trial_number":r.get("trial_number"),"error":f"{type(e).__name__}: {e}"}

def pharm_worker(payload):
 r,cond,cur,dt,mfa,ba,u=payload;o=ModelOptions(gap_multiplier=mfa,kir_multiplier=(ba if cond=="BARIUM" else 1),use_nominal_kbath=True);z={"configuration_id":cid(r),"evidence_tier":r.get("evidence_tier"),"source_db":r["db_file"],"predicted_condition":cond,"current_na":cur}
 try:
  m=trajectory_metrics(simulate(r,o,experiment=cond,current_na=cur,dt_ms=dt),cond,cur);z.update(m);d,k=mahal(np.array([m.get(f"V_{x}",np.nan) for x in FEATURE_NAMES]),u["target"],u["cov"]);z.update({"mahalanobis_distance":d,"distance_threshold":u["threshold"],"n_features":k,"accepted":bool(np.isfinite(d) and d<=u["threshold"] and m["physical_sanity_pass"]),"error":""})
 except Exception as e:z.update({"accepted":False,"error":str(e)})
 return z
def cross_worker(payload):
 r,cur,dt,u=payload;z={"configuration_id":cid(r),"experiment":r["experiment"],"evidence_tier":r.get("evidence_tier"),"source_current_na":r["current_na"],"target_current_na":cur}
 try:m=trajectory_metrics(simulate(r,ModelOptions(use_nominal_kbath=True),experiment=r["experiment"],current_na=cur,dt_ms=dt),r["experiment"],cur);z.update(m);d,k=mahal(np.array([m.get(f"V_{x}",np.nan) for x in FEATURE_NAMES]),u["target"],u["cov"]);z.update({"mahalanobis_distance":d,"distance_threshold":u["threshold"],"n_features":k,"accepted":bool(np.isfinite(d) and d<=u["threshold"] and m["physical_sanity_pass"]),"error":""})
 except Exception as e:z.update({"accepted":False,"error":str(e)})
 return z
def upayload(u):return {"target":np.asarray(u["target"]),"cov":np.asarray(u["cov"]),"threshold":float(u["threshold"]),"pairwise_threshold":float(u["pairwise_threshold"]),"source":u["source"]}

def run(cfg:PipelineConfig,source_scripts=None):
 t0=time.time();out=Path(cfg.output_dir);T=out/"tables";F=out/"figures";R=out/"report";L=out/"logs"
 for p in (out,T,F,R,L):p.mkdir(parents=True,exist_ok=True)
 cfg.save(out/"resolved_config.json");audit=audit_all(source_scripts or []);audit.to_csv(T/"code_audit.csv",index=False)
 raw,tr=process_control_atfs(cfg.atf_dir);cells=aggregate_cells(raw);targets,target_traces=load_target_csvs(cfg.data_dir);raw.to_csv(T/"experimental_control_features_by_file_round.csv",index=False);cells.to_csv(T/"experimental_control_features_by_cell.csv",index=False);targets.to_csv(T/"legacy_target_trace_features.csv",index=False);plots.experimental(cells,targets,F/"experimental")
 U=build_uncertainty(cells,targets,target_traces,cfg.bootstrap_reps,cfg.random_seed);ur=[]
 for k,u in U.items():u["threshold"]=acceptance_threshold(u,cfg.acceptance_alpha);u["pairwise_threshold"]=pair_threshold(u,cfg.acceptance_alpha,cfg.random_seed+k[1]);ur.append({"condition":k[0],"current_na":k[1],"uncertainty_source":u["source"],"acceptance_threshold":u["threshold"],"pairwise_equivalence_threshold":u["pairwise_threshold"],**{f"target_{n}":u["target"][i] for i,n in enumerate(FEATURE_NAMES)},**{f"variance_{n}":u["cov"][i,i] for i,n in enumerate(FEATURE_NAMES)}})
 pd.DataFrame(ur).to_csv(T/"experimental_uncertainty_registry.csv",index=False)
 trials = read_all(cfg.data_dir, cfg.top_n_per_db)
 trials.to_csv(
  T / "screened_trial_parameters_decoded.csv",
  index=False,
 )
 read_search_spaces(cfg.data_dir).to_csv(
  T / "optuna_search_spaces.csv",
  index=False,
 )

 screen_payloads = [
  (r.to_dict(), cfg.simulation_dt_ms)
  for _, r in trials.iterrows()
 ]

 screen_results = parmap(
  screen_worker,
  screen_payloads,
  cfg.n_workers,
  "screen",
 )

 screen = pd.DataFrame(screen_results)

 # Save the raw worker results before acceptance calculations or plotting.
 screen.to_csv(
  T / "screen_worker_raw_results.csv",
  index=False,
 )

 required_screen_columns = {
  "db_file",
  "trial_number",
  "experiment",
  "current_na",
  "simulation_ok",
 }

 missing_screen_columns = (
  required_screen_columns - set(screen.columns)
 )

 if screen.empty or missing_screen_columns:
  if "worker_error" in screen.columns:
   error_summary = (
    screen["worker_error"]
    .dropna()
    .astype(str)
    .value_counts()
    .head(10)
    .to_string()
   )
  elif "error" in screen.columns:
   error_summary = (
    screen["error"]
    .dropna()
    .astype(str)
    .value_counts()
    .head(10)
    .to_string()
   )
  else:
   error_summary = "No worker error column was returned."

  raise RuntimeError(
   "Screening did not return valid configuration records.\n"
   f"Missing columns: {sorted(missing_screen_columns)}\n"
   f"Returned columns: {screen.columns.tolist()}\n"
   f"Most frequent worker errors:\n{error_summary}"
  )

 n_success = int(
  screen["simulation_ok"].fillna(False).sum()
 )

 if n_success == 0:
  error_summary = (
   screen.loc[
    ~screen["simulation_ok"].fillna(False),
    "error",
   ]
   .dropna()
   .astype(str)
   .value_counts()
   .head(10)
   .to_string()
  )

  raise RuntimeError(
   "All screening simulations failed.\n"
   f"Worker error summary:\n{error_summary}"
  )

 acc=[]
 for _,r in screen.iterrows():
  if not r.get("simulation_ok",False):acc.append((np.nan,np.nan,False,"simulation_failed"));continue
  u=U[(r.experiment,int(r.current_na))];d,k=mahal(np.array([r.get(f"V_{x}",np.nan) for x in FEATURE_NAMES]),u["target"],u["cov"]);safe=bool(r.get("physical_sanity_pass",False) and cfg.ko_bounds_mM[0]<=r.min_Ko_mM<=r.max_Ko_mM<=cfg.ko_bounds_mM[1] and cfg.ka_bounds_mM[0]<=r.min_Ka_mM<=r.max_Ka_mM<=cfg.ka_bounds_mM[1] and cfg.va_bounds_mV[0]<=r.min_Va_mV<=r.max_Va_mV<=cfg.va_bounds_mV[1]);acc.append((d,u["threshold"],bool(np.isfinite(d) and d<=u["threshold"] and (safe or not cfg.require_physical_sanity)),u["source"]))
 screen[["mahalanobis_distance","distance_threshold","accepted","acceptance_uncertainty_source"]]=pd.DataFrame(acc,index=screen.index);screen["mechanistic_mode"]=[mode(r) for _,r in screen.iterrows()];screen.to_csv(T/"all_screened_configurations.csv",index=False);plots.acceptance(screen,F/"acceptance")
 accepted=screen[screen.accepted].sort_values(["experiment","current_na","objective"])
 if cfg.accepted_cap_per_db:accepted=accepted.groupby("db_file",group_keys=False).head(cfg.accepted_cap_per_db)
 accepted["evidence_tier"]="covariance_accepted";accepted.to_csv(T/"accepted_configurations.csv",index=False)
 legacy=pd.read_csv(cfg.legacy_candidate_csv);legacy=legacy[legacy.good_enough.astype(bool)] if "good_enough" in legacy else legacy;keys=legacy[["db_file","trial_number"]].drop_duplicates();lp=read_selected(cfg.data_dir,keys);missing=lp.merge(screen[["db_file","trial_number"]],how="left",indicator=True);mk=missing[missing._merge=="left_only"][["db_file","trial_number"]]
 if len(mk):
  extra=mk.merge(lp,on=["db_file","trial_number"]);es=pd.DataFrame(parmap(screen_worker,[(r.to_dict(),cfg.simulation_dt_ms) for _,r in extra.iterrows()],cfg.n_workers,"legacy candidates"));screen=pd.concat([screen,es],ignore_index=True).drop_duplicates(["db_file","trial_number"]);trials=pd.concat([trials,lp],ignore_index=True).drop_duplicates(["db_file","trial_number"])
 lev=keys.merge(screen,on=["db_file","trial_number"],how="left");lev=lev[lev.simulation_ok.fillna(False)];lev["evidence_tier"]="legacy_provisional_top_objective_reaudit";evaluation=pd.concat([accepted,lev],ignore_index=True).sort_values("evidence_tier").drop_duplicates(["db_file","trial_number"]);evaluation.to_csv(T/"evaluation_ensemble_covariance_and_legacy.csv",index=False);selected=evaluation[["db_file","trial_number","configuration_id","evidence_tier"]].merge(trials,on=["db_file","trial_number"],how="left",suffixes=("_metric",""))
 payload=[(r.to_dict(),upayload(U[(r.experiment,int(r.current_na))]),cfg.simulation_dt_ms,cfg.lambda_s_timescales_s,cfg.residual_r0_values,cfg.v0_q_values_mM,cfg.alternative_recruitment,cfg.sustained_bath_duration_s,cfg.sustained_dt_ms) for _,r in selected.iterrows()];struct=pd.DataFrame(parmap(structural_worker,payload,cfg.n_workers,"structural"));struct.to_csv(T/"structural_robustness_and_NESS_classification.csv",index=False);full=evaluation.merge(struct,on=["configuration_id","db_file","experiment","current_na","trial_number"],how="left");full,kt=add_kiani_tags(full);kt.to_csv(T/"kiani_qualitative_classifier_thresholds.csv",index=False);full.to_csv(T/"evaluation_ensemble_full_evaluation.csv",index=False);plots.structural(struct,F/"structural");plots.mechanisms(full,F/"mechanisms");plots.kiani(full,F/"external_phenotypes")
 cc=full[["experiment","current_na","configuration_id","evidence_tier","sustained_original_candidate_class","sustained_original_r_phys","sustained_original_r_gate","sustained_original_r_flux","equilibrium_root_success","equilibrium_type","equilibrium_stable"]].rename(columns={"sustained_original_candidate_class":"candidate_class"});cc.to_csv(T/"candidate_stationary_state_classification.csv",index=False);plots.candidates(cc,F/"stationarity")
 pfs=[]
 for (exp,cur),g in full.groupby(["experiment","current_na"]):
  if len(g)>cfg.pairwise_max_per_group:g=g.nsmallest(cfg.pairwise_max_per_group,"objective")
  p=pairwise_table(g,U[(exp,int(cur))])
  if p.empty:continue
  p["experiment"]=exp;p["current_na"]=cur;p["configuration_a"]=p.index_a.map(g.configuration_id.to_dict());p["configuration_b"]=p.index_b.map(g.configuration_id.to_dict());p["evidence_tier_a"]=p.index_a.map(g.evidence_tier.to_dict());p["evidence_tier_b"]=p.index_b.map(g.evidence_tier.to_dict());p["pair_evidence_tier"]=np.where((p.evidence_tier_a=="covariance_accepted")&(p.evidence_tier_b=="covariance_accepted"),"both_covariance_accepted","includes_provisional_legacy_reaudit");pfs.append(p)
 pairs=pd.concat(pfs,ignore_index=True) if pfs else pd.DataFrame();pairs.to_csv(T/"pairwise_degeneracy_classification.csv",index=False);plots.pairwise(pairs,F/"pairwise")
 sr=[];er=[];lr=[]
 for _,r in selected.sort_values("objective").groupby("db_file",group_keys=False).head(cfg.identifiability_top_per_db).iterrows():
  try:s,m=local_sensitivity(r.to_dict(),cfg.sensitivity_parameters,cfg.sensitivity_relative_step,max(25,cfg.simulation_dt_ms));s["configuration_id"]=cid(r);s["db_file"]=r.db_file;sr.append(s);e,l=fim(m,U[(r.experiment,int(r.current_na))]["cov"]);e["configuration_id"]=cid(r);e["db_file"]=r.db_file;l["configuration_id"]=cid(r);l["db_file"]=r.db_file;er.append(e);lr.append(l)
  except Exception as e:(L/"identifiability_errors.log").open("a").write(f"{cid(r)} {e}\n")
 sens=pd.concat(sr,ignore_index=True) if sr else pd.DataFrame();eig=pd.concat(er,ignore_index=True) if er else pd.DataFrame();loads=pd.concat(lr,ignore_index=True) if lr else pd.DataFrame();sens.to_csv(T/"local_feature_sensitivities.csv",index=False);eig.to_csv(T/"FIM_eigenspectra.csv",index=False);loads.to_csv(T/"FIM_mode_loadings.csv",index=False);prs=[];pps=[]
 for db,g in screen.groupby("db_file"):
  for par in cfg.sensitivity_parameters:
   if par not in g:continue
   a=db_profile(g,par,"mahalanobis_distance",cfg.profile_bins)
   if not a.empty:a["db_file"]=db;prs.append(a)
   b=prediction_profile(g,par,["Ko_pred_peak_depolarization_mV","Ko_pred_decay_tau_s","stim_current_log10_kir_over_gap","stim_log10_local_uptake_over_spatial_export"],cfg.profile_bins)
   if not b.empty:b["db_file"]=db;pps.append(b)
 profiles=pd.concat(prs,ignore_index=True) if prs else pd.DataFrame();predprof=pd.concat(pps,ignore_index=True) if pps else pd.DataFrame();profiles.to_csv(T/"database_profile_likelihoods.csv",index=False);predprof.to_csv(T/"prediction_profiles.csv",index=False);plots.ident(eig,sens,profiles,F/"identifiability")
 nr=pd.DataFrame()
 if cfg.run_no_refit_pharmacology:
  pay=[]
  for _,r in selected[selected.experiment=="CONTROL"].iterrows():
   for c in ("MFA","BARIUM"):pay.append((r.to_dict(),c,int(r.current_na),cfg.simulation_dt_ms,cfg.mfa_remaining_fraction,cfg.barium_remaining_fraction,upayload(U[(c,int(r.current_na))])))
  nr=pd.DataFrame(parmap(pharm_worker,pay,cfg.n_workers,"no-refit"));nr.to_csv(T/"no_refit_virtual_pharmacology.csv",index=False);plots.no_refit(nr,F/"no_refit")
 cr=pd.DataFrame()
 if cfg.run_cross_current_validation:
  pay=[]
  for _,r in selected.sort_values("objective").groupby("db_file",group_keys=False).head(2).iterrows():
   for c in CURRENTS_NA:pay.append((r.to_dict(),c,cfg.simulation_dt_ms,upayload(U[(r.experiment,c)])))
  cr=pd.DataFrame(parmap(cross_worker,pay,cfg.n_workers,"cross-current"));cr.to_csv(T/"retrospective_cross_current_validation.csv",index=False);plots.cross(cr,F/"cross_current")
 sel=[]
 if not pairs.empty:
  lookup={r.configuration_id:r.to_dict() for _,r in selected.iterrows()}
  for _,r in pairs[pairs.degeneracy_category=="model_internal_functional_degeneracy_candidate_not_cell_level_validated"].sort_values("dM_robust",ascending=False).head(6).iterrows():
   if r.configuration_a in lookup and r.configuration_b in lookup:
    try:a=simulate(lookup[r.configuration_a],ModelOptions(),dt_ms=cfg.simulation_dt_ms);b=simulate(lookup[r.configuration_b],ModelOptions(),dt_ms=cfg.simulation_dt_ms);p=F/"selected_pairs"/f"pair_{len(sel)+1}.png";p.parent.mkdir(exist_ok=True);plots.selected_pair(a,b,r.configuration_a,r.configuration_b,p);sel.append({**r.to_dict(),"figure":str(p.relative_to(out))})
    except Exception:pass
 pd.DataFrame(sel).to_csv(T/"selected_degeneracy_pairs.csv",index=False)
 summary={"pipeline_version":"1.1.0","config_digest":cfg.digest(),"runtime_seconds":time.time()-t0,"n_control_ATF_files":int(raw[["cell_id","round_id"]].drop_duplicates().shape[0]),"n_control_cells":int(cells.cell_id.nunique()),"n_DB_trials_screened":int(len(screen)),"n_covariance_accepted":int(len(accepted)),"n_evaluation_ensemble":int(len(full)),"evaluation_by_tier":full.evidence_tier.value_counts().to_dict(),"n_pairwise_comparisons":int(len(pairs)),"n_no_refit_predictions":int(len(nr)),"n_cross_current_predictions":int(len(cr)),"scientific_constraint":"No cell-level experimental Ko variability/function is available; Ko categories are model-internal predictions. MFA/BARIUM uncertainty is technical single-trace bootstrap only.","python":sys.version,"platform":platform.platform()};(out/"run_summary.json").write_text(json.dumps(summary,indent=2,default=str));write_report(out,summary,audit,screen,full,struct,pairs,nr,cr);return out

def write_report(out,summary,audit,screen,full,struct,pairs,nr,cr):
 x=["# Validation and degeneracy-analysis report","","## Scope","","This pipeline re-audits the supplied experimental, post-optimization, and mechanistic-classification code and re-simulates the old Optuna databases with decoded categorical parameters, a single feature definition, physical-domain safeguards, covariance-calibrated voltage acceptance, five-part structural robustness, identifiability diagnostics, no-refit pharmacology, retrospective cross-current testing, and explicit degeneracy categories.","","Model-predicted extracellular potassium is retained as a latent classifier only because no cell-level experimental K_o variability/function is available.","","## Dataset ledger",f"- CONTROL ATF files: {summary['n_control_ATF_files']}",f"- Independent CONTROL cells after round aggregation: {summary['n_control_cells']}",f"- Safely simulated database configurations: {summary['n_DB_trials_screened']}",f"- Covariance-accepted configurations: {summary['n_covariance_accepted']}",f"- Evaluation ensemble: {summary['n_evaluation_ensemble']}","","## Code audit"]
 for _,r in audit[audit.severity.isin(["critical","error","warning"])].iterrows():x.append(f"- **{r.severity}: {r.issue}** - {r.detail}")
 x += ["","## Five degeneracy categories","","1. Structural state degeneracy.","2. Parameter redundancy or practical non-identifiability.","3. Observational equivalence at voltage level with divergent latent K_o prediction.","4. Model-internal functional-degeneracy candidate: similar voltage and latent K_o, different robust mechanisms; not yet cell-level biological validation.","5. Different observable function or biological/model heterogeneity.","","## Structural robustness"]
 for c in ("Y_transform_pass","lambda_voltage_pass","v0_output_stability_pass","alternative_recruitment_pass","robust_mechanism_pass","structural_robust_all_five"):
  if c in struct:x.append(f"- {c}: {struct[c].mean():.3f}")
 x += ["","## Candidate stationary-state classes"]
 if "sustained_original_candidate_class" in struct:
  for k,v in struct.sustained_original_candidate_class.value_counts(dropna=False).items():x.append(f"- {k}: {v}")
 x += ["","## Pairwise classification"]
 if not pairs.empty:
  for k,v in pairs.degeneracy_category.value_counts().items():x.append(f"- {k}: {v}")
 x += ["","## No-refit pharmacology"]
 if not nr.empty:
  for (c,i),g in nr.groupby(["predicted_condition","current_na"]):x.append(f"- {c}, {i} nA: pass fraction {g.accepted.mean():.3f}")
 x += ["","## Retrospective cross-current validation",f"Overall pass fraction: {cr.accepted.mean():.3f}" if not cr.empty else "Not run.","","## Interpretation boundary","","The Kiani-inspired labels are qualitative population-level phenotype analogues only. The current minimal model lacks an explicit Na/K-ATPase state, and Kiani extracellular-potassium data are population-level rather than matched cell-level targets.","","## Output map","","- tables/: configuration, robustness, identifiability, perturbation, and pairwise results","- figures/: publication-oriented diagnostics","- run_summary.json: provenance and counts"]
 (out/"report"/"PIPELINE_REPORT.md").write_text("\n".join(x))
