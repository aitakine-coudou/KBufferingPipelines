from __future__ import annotations
import numpy as np,pandas as pd

def tertile(x):
 x=pd.to_numeric(x,errors="coerce").replace([np.inf,-np.inf],np.nan).dropna();return (float(x.quantile(1/3)),float(x.quantile(2/3))) if len(x)>=3 else (np.nan,np.nan)
def add_kiani_tags(df):
 if df.empty:return df.copy(),pd.DataFrame()
 o=df.copy();o["kiani_phenotype_tag"]="unclassified_intermediate";o["kiani_external_validation_status"]="qualitative_population_level_analogue_only";o["explicit_NKA_state_present"]=False;rows=[]
 for cur,idx in o.groupby("current_na").groups.items():
  g=o.loc[idx];ref=g[g.experiment.astype(str).str.upper()=="CONTROL"]
  if len(ref)<3:ref=g
  qs={}
  for c in ("gki","Pkgap","Ko_pred_peak_depolarization_mV","Ko_pred_rise_slope_mV_per_s"):
   qs[c]=tertile(ref[c]) if c in ref else (np.nan,np.nan);rows.append({"current_na":cur,"measure":c,"q33":qs[c][0],"q67":qs[c][1]})
  for i in idx:
   r=o.loc[i];lowkir=np.isfinite(qs["gki"][0]) and r.gki<=qs["gki"][0];highkir=np.isfinite(qs["gki"][1]) and r.gki>=qs["gki"][1];highgj=np.isfinite(qs["Pkgap"][1]) and r.Pkgap>=qs["Pkgap"][1];lowgj=np.isfinite(qs["Pkgap"][0]) and r.Pkgap<=qs["Pkgap"][0];amp=r.get("Ko_pred_peak_depolarization_mV",np.nan);rise=r.get("Ko_pred_rise_slope_mV_per_s",np.nan);highamp=np.isfinite(qs["Ko_pred_peak_depolarization_mV"][1]) and amp>=qs["Ko_pred_peak_depolarization_mV"][1];lowamp=np.isfinite(qs["Ko_pred_peak_depolarization_mV"][0]) and amp<=qs["Ko_pred_peak_depolarization_mV"][0];highrise=np.isfinite(qs["Ko_pred_rise_slope_mV_per_s"][1]) and rise>=qs["Ko_pred_rise_slope_mV_per_s"][1]
   if lowkir and highgj and highamp and highrise:tag="VH_ZT3_like_lowKir_highCoupling_highKoAccumulation_candidate"
   elif highkir and lowgj and lowamp:tag="DH_like_highKir_lowerCoupling_lowerKoAccumulation_candidate"
   elif lowkir and highgj:tag="lowKir_highCoupling_compensation_candidate_output_not_fully_Kiani_like"
   elif highkir and highgj:tag="highKir_highCoupling_combined_capacity"
   else:tag="unclassified_intermediate"
   o.at[i,"kiani_phenotype_tag"]=tag
 return o,pd.DataFrame(rows)
