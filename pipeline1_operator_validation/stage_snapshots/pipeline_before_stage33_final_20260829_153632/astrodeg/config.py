from __future__ import annotations
from dataclasses import dataclass, asdict
from pathlib import Path
import hashlib, json

CURRENTS_NA=(50,75,100,125,150,175)
CURRENT_TO_SWEEP={v:i+1 for i,v in enumerate(CURRENTS_NA)}
NOMINAL_KBATH={50:6.4,75:7.23,100:8.2,125:9.5,150:10.1,175:10.5}
PROTOCOL_MS={"CONTROL":(0.,11173.,31173.,50030.),"MFA":(0.,21140.,41140.,72994.),"BARIUM":(0.,21140.,41140.,72994.)}
FEATURE_NAMES=(
 "peak_depolarization_mV","stim_end_depolarization_mV","rise_slope_mV_per_s","rise_tau_s",
 "plateau_slope_mV_per_s","decay_slope_mV_per_s","decay_tau_s","undershoot_magnitude_mV","return_slope_mV_per_s")
ROBUST_MECHANISM_NAMES=("log10_Q_Kir","log10_Q_gap_electrical","current_log10_kir_over_gap","mean_Va_minus_EK","voltage_coupling_fraction","kir_current_fraction")
STATE_SENSITIVE_MECHANISM_NAMES=("log10_local_uptake_over_spatial_export","dKs_activation_score","gate_mean","gate_end","spatial_export_amount","lag_dKs_vs_Igap_s")

@dataclass
class PipelineConfig:
 data_dir:str; atf_dir:str; legacy_candidate_csv:str; output_dir:str
 top_n_per_db:int=60; simulation_dt_ms:float=25.; n_workers:int=6; random_seed:int=20260729
 acceptance_alpha:float=.95; bootstrap_reps:int=500; require_physical_sanity:bool=True
 ko_bounds_mM:tuple[float,float]=(.5,30.); ka_bounds_mM:tuple[float,float]=(50.,400.); va_bounds_mV:tuple[float,float]=(-150.,50.)
 accepted_cap_per_db:int|None=12; lambda_s_timescales_s:tuple[float,...]=(300.,1800.,7200.)
 residual_r0_values:tuple[float,...]=(0.,.01,.05); v0_q_values_mM:tuple[float,...]=(-5.,-1.,0.,1.,5.)
 alternative_recruitment:tuple[str,...]=("original_signed","positive_part","saturating_positive")
 mfa_remaining_fraction:float=.286; barium_remaining_fraction:float=.05
 sensitivity_parameters:tuple[str,...]=("gki","Pkgap","gs","gt","eps","K_bath_value_middle","gl_a","Va_s","Va_l","zth","zs")
 sensitivity_relative_step:float=.02; profile_bins:int=12; pairwise_max_per_group:int=80
 sustained_bath_duration_s:float=180.; sustained_dt_ms:float=100.; identifiability_top_per_db:int=1
 run_no_refit_pharmacology:bool=True; run_cross_current_validation:bool=True
 @classmethod
 def load(cls,path:str|Path):
  d=json.loads(Path(path).read_text())
  for k in ("ko_bounds_mM","ka_bounds_mM","va_bounds_mV","lambda_s_timescales_s","residual_r0_values","v0_q_values_mM","alternative_recruitment","sensitivity_parameters"):
   if k in d:d[k]=tuple(d[k])
  return cls(**d)
 def save(self,path:str|Path):Path(path).write_text(json.dumps(asdict(self),indent=2))
 def digest(self):return hashlib.sha256(json.dumps(asdict(self),sort_keys=True,default=str).encode()).hexdigest()
