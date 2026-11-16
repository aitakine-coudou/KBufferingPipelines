from __future__ import annotations
from pathlib import Path
import numpy as np,pandas as pd
import matplotlib;matplotlib.use("Agg")
import matplotlib.pyplot as plt
def ensure(p):p=Path(p);p.mkdir(parents=True,exist_ok=True);return p
def heat(df,index,columns,values,title,path,fmt=".2f"):
 p=df.pivot_table(index=index,columns=columns,values=values,aggfunc="mean")
 if p.empty:return
 fig,ax=plt.subplots(figsize=(1.1*max(5,len(p.columns)),.75*max(4,len(p.index))));im=ax.imshow(p.to_numpy(float),aspect="auto");ax.set_xticks(range(len(p.columns)));ax.set_xticklabels(p.columns);ax.set_yticks(range(len(p.index)));ax.set_yticklabels(p.index)
 for i in range(p.shape[0]):
  for j in range(p.shape[1]):
   v=p.iloc[i,j]
   if np.isfinite(v):ax.text(j,i,format(v,fmt),ha="center",va="center",fontsize=8)
 ax.set_title(title);plt.colorbar(im,ax=ax);fig.tight_layout();fig.savefig(path,dpi=180);plt.close(fig)
def experimental(cells,targets,out):
 out=ensure(out)
 for f in ("peak_depolarization_mV","rise_tau_s","decay_tau_s","undershoot_magnitude_mV"):
  fig,ax=plt.subplots(figsize=(8,5))
  for cell,g in cells.groupby("cell_id"):ax.plot(g.current_na,g[f],marker="o",alpha=.65,label=cell)
  t=targets[targets.condition=="CONTROL"];ax.plot(t.current_na,t[f],marker="s",lw=2.2,label="legacy single-cell target");ax.set(xlabel="K-pump current (nA)",ylabel=f,title=f"CONTROL cell variability: {f}");ax.legend(fontsize=7,ncol=2);fig.tight_layout();fig.savefig(out/f"experimental_{f}.png",dpi=180);plt.close(fig)
def acceptance(df,out):
 out=ensure(out);g=df.groupby(["experiment","current_na"]).agg(n=("trial_number","size"),accepted=("accepted","sum"),median_distance=("mahalanobis_distance","median")).reset_index();g["accepted_fraction"]=g.accepted/g.n;heat(g,"experiment","current_na","accepted_fraction","Covariance-calibrated acceptance fraction",out/"acceptance_fraction.png");heat(g,"experiment","current_na","median_distance","Median feature Mahalanobis distance",out/"median_distance.png")
def mechanisms(df,out):
 out=ensure(out)
 for exp,g in df.groupby("experiment"):
  fig,ax=plt.subplots(figsize=(7,5.5));sc=ax.scatter(g.stim_log10_local_uptake_over_spatial_export,g.stim_current_log10_kir_over_gap,c=g.current_na,s=22,alpha=.7);ax.axhline(0,ls="--",lw=1);ax.axvline(0,ls="--",lw=1);ax.set(xlabel="log10 local uptake / spatial export",ylabel="log10 |Kir| / |gap electrical current|",title=f"Mechanism plane: {exp}");plt.colorbar(sc,ax=ax,label="current nA");fig.tight_layout();fig.savefig(out/f"mechanism_{exp}.png",dpi=180);plt.close(fig)
def structural(df,out):
 out=ensure(out)
 for c in ("Y_transform_pass","lambda_voltage_pass","v0_output_stability_pass","alternative_recruitment_pass","robust_mechanism_pass","structural_robust_all_five"):
  if c in df:heat(df.groupby(["experiment","current_na"])[c].mean().reset_index(),"experiment","current_na",c,c.replace("_"," "),out/f"{c}.png")
 for c,title in (("v0_max_feature_distance","v0 allocation sensitivity"),("lambda_max_feature_distance","lambda_s finite-protocol sensitivity"),("alternative_max_feature_distance","alternative recruitment sensitivity")):
  if c in df:
   fig,ax=plt.subplots(figsize=(8,5))
   for exp,g in df.groupby("experiment"):ax.hist(g[c].dropna(),bins=25,alpha=.45,label=exp)
   ax.set(xlabel=c,ylabel="configurations",title=title);ax.legend();fig.tight_layout();fig.savefig(out/f"{c}.png",dpi=180);plt.close(fig)
def candidates(df,out):
 out=ensure(out)
 for exp,g in df.groupby("experiment"):
  p=g.groupby(["current_na","candidate_class"]).size().unstack(fill_value=0);fig,ax=plt.subplots(figsize=(9,5));bottom=np.zeros(len(p))
  for c in p.columns:ax.bar(p.index,p[c],bottom=bottom,label=c);bottom+=p[c].values
  ax.set(xlabel="current nA",ylabel="candidates",title=f"Projected state classification: {exp}");ax.legend(fontsize=7);fig.tight_layout();fig.savefig(out/f"candidate_{exp}.png",dpi=180);plt.close(fig)
def pairwise(df,out):
 out=ensure(out)
 if df.empty:return
 fig,ax=plt.subplots(figsize=(8,6))
 for c,g in df.groupby("degeneracy_category"):ax.scatter(g.dF_mahalanobis,g.dM_robust,s=13,alpha=.5,label=c)
 ax.set(xlabel="voltage feature distance",ylabel="robust mechanism distance",title="Pairwise degeneracy decision plane");ax.legend(fontsize=6);fig.tight_layout();fig.savefig(out/"pairwise_plane.png",dpi=180);plt.close(fig)
 c=df.degeneracy_category.value_counts();fig,ax=plt.subplots(figsize=(10,4.5));ax.bar(range(len(c)),c.values);ax.set_xticks(range(len(c)));ax.set_xticklabels(c.index,rotation=25,ha="right");fig.tight_layout();fig.savefig(out/"pairwise_counts.png",dpi=180);plt.close(fig)
def no_refit(df,out):
 out=ensure(out)
 if df.empty:return
 p=df.groupby(["predicted_condition","current_na"]).accepted.mean().reset_index(name="pass_fraction");heat(p,"predicted_condition","current_na","pass_fraction","No-refit virtual pharmacology pass fraction",out/"no_refit.png")
def cross(df,out):
 out=ensure(out)
 if df.empty:return
 p=df.groupby(["source_current_na","target_current_na"]).accepted.mean().reset_index(name="pass_fraction");heat(p,"source_current_na","target_current_na","pass_fraction","Retrospective cross-current pass fraction",out/"cross_current.png")
def ident(eig,sens,profiles,out):
 out=ensure(out)
 if not eig.empty:
  fig,ax=plt.subplots(figsize=(8,5))
  for _,g in eig.groupby("configuration_id"):ax.plot(g["mode"],g.log10_eigenvalue,alpha=.45)
  ax.set(xlabel="FIM mode",ylabel="log10 eigenvalue",title="Local identifiability eigenspectra");fig.tight_layout();fig.savefig(out/"fim.png",dpi=180);plt.close(fig)
 if not sens.empty:
  p=sens.groupby(["parameter","feature"]).dfeature_dlogparam.apply(lambda x:np.nanmedian(np.abs(x))).unstack();fig,ax=plt.subplots(figsize=(12,.55*max(6,len(p))));im=ax.imshow(np.log10(np.maximum(p.values,1e-12)),aspect="auto");ax.set_xticks(range(len(p.columns)));ax.set_xticklabels(p.columns,rotation=55,ha="right");ax.set_yticks(range(len(p.index)));ax.set_yticklabels(p.index);plt.colorbar(im,ax=ax);fig.tight_layout();fig.savefig(out/"sensitivities.png",dpi=180);plt.close(fig)
def selected_pair(a,b,la,lb,path):
 da=a["details"];db=b["details"];fig,ax=plt.subplots(4,1,figsize=(10,10),sharex=True)
 for d,l in ((da,la),(db,lb)):ax[0].plot(d["t_s"],d["V"],label=l);ax[1].plot(d["t_s"],d["Ko"],label=l);ax[2].plot(d["t_s"],d["IKir"],label=l);ax[3].plot(d["t_s"],d["Igap"],label=l)
 for a0,y in zip(ax,("Va mV","Ko mM","IKir","Igap")):a0.set_ylabel(y)
 ax[0].legend(fontsize=7);ax[-1].set_xlabel("time s");fig.tight_layout();fig.savefig(path,dpi=180);plt.close(fig)
def kiani(df,out):
 out=ensure(out)
 if df.empty or "kiani_phenotype_tag" not in df:return
 c=df.groupby(["current_na","kiani_phenotype_tag"]).size().reset_index(name="n");p=c.pivot_table(index="current_na",columns="kiani_phenotype_tag",values="n",fill_value=0);fig,ax=plt.subplots(figsize=(11,5));bottom=np.zeros(len(p))
 for col in p.columns:ax.bar(p.index.astype(str),p[col],bottom=bottom,label=col);bottom+=p[col].values
 ax.set(xlabel="current nA",ylabel="candidates",title="Kiani-inspired qualitative phenotype analogues");ax.legend(fontsize=6,bbox_to_anchor=(1.02,1),loc="upper left");fig.tight_layout();fig.savefig(out/"kiani_tags.png",dpi=180);plt.close(fig)
