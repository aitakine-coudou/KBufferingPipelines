"""Aggregate completed model experiments; freeze metric within each baseline variant."""
from pathlib import Path
import sys,json,itertools,hashlib
import numpy as np,pandas as pd
R=Path(__file__).resolve().parents[1];O=R/'outputs'
sys.path.insert(0,str(R/'gK5/analysis'))
import simulation as sim
from analyse_profiles import transform,fit_ruler,vectors,energy,slope,BLOCKS
import zt_experiment as zt
IDS=sim.COORD.display_id.tolist();REG=sim.REG

def main():
 d=pd.read_csv(O/'ZT_features.csv'); assert len(d)==len(pd.read_csv(O/'ZT_job_manifest.csv'))
 # Actual transformed parameters are explicit per model/ZT/mapping/passive variant.
 pc=d[['mid','sid','region','gk','mapping','ZT','Pgap_factor','alpha_s_factor','Kir_factor','gkir','Pkgap','alpha1_over_alpha2','T50']].drop_duplicates()
 pc.to_csv(O/'ZT_parameter_mapping.csv',index=False)
 main=d[(d.series=='ZT')&d.load.gt(0)].copy()
 fs=['baseline','absolute_peak','amplitude','end','residual','t1e','tau','AUC','rise','decay','EF','phi','gate_mean']
 summary=[];delta=[];ro=[];distance=[];energyrows=[];rulers={}
 for (gk,mapping,form),g in main.groupby(['gk','mapping','formulation']):
  baseline=g[g.ZT.eq(3)].set_index(['mid','load'])
  for (state,region,load),h in g.groupby(['ZT','region','load']):
   for f in fs:
    v=h[f].dropna();summary.append(dict(gk=gk,mapping=mapping,formulation=form,ZT=state,region=region,load=load,feature=f,n_original=len(h),n_valid=len(v),median=v.median(),q25=v.quantile(.25),q75=v.quantile(.75),mean=v.mean(),minimum=v.min(),maximum=v.max()))
  for _,row in g.iterrows():
   b=baseline.loc[(row.mid,row.load)]
   delta.append({k:row[k] for k in ['mid','region','gk','mapping','formulation','ZT','load']}|{f:row[f]-b[f] for f in fs})
  for (state,mid),h in g.groupby(['ZT','mid']):
   b,r2,n=slope(np.log(np.where(h.amplitude>0,h.amplitude,np.nan)),h.phi)
   bi,ri,ni=slope(np.log(.1*(h.load-4.8)),h.phi)
   ro.append(dict(gk=gk,mapping=mapping,formulation=form,ZT=state,mid=mid,region=REG[mid],b_EF_peak=b,abs_b_EF_peak=abs(b),n_EF_peak=n,R2=r2,b_EF_input=bi,abs_b_EF_input=abs(bi)))
  transformed=transform(g)
  for block,cols in BLOCKS.items():
   ruler=fit_ruler(transformed[transformed.ZT.eq(3)],cols,.2);rulers[str((gk,mapping,form,block))]=ruler
   for domain,loads in [('six',sorted(g.load.unique())),('high5',[x for x in sorted(g.load.unique()) if x>=10])]:
    vec={state:vectors(transformed[transformed.ZT.eq(state)],cols,np.array(ruler['white']),loads) for state in [3,8,15]}
    for state in [3,8,15]:
     for mid in IDS:
      complete=mid in vec[state] and mid in vec[3]
      distance.append(dict(gk=gk,mapping=mapping,formulation=form,block=block,domain=domain,ZT=state,mid=mid,region=REG[mid],complete=complete,distance_from_ZT3=float(np.linalg.norm(vec[state][mid]-vec[3][mid])) if complete else np.nan))
     for region in ['DH','VH']:
      selected=[mid for mid in IDS if REG[mid]==region and mid in vec[state] and mid in vec[3]]
      en=energy([vec[3][mid] for mid in selected],[vec[state][mid] for mid in selected])
      energyrows.append(dict(gk=gk,mapping=mapping,formulation=form,block=block,domain=domain,ZT=state,region=region,n_paired=len(selected),energy_from_ZT3=en))
 pd.DataFrame(summary).to_csv(O/'ZT_regional_feature_profiles.csv',index=False)
 pd.DataFrame(delta).to_csv(O/'ZT_paired_feature_changes.csv',index=False)
 pd.DataFrame(ro).to_csv(O/'ZT_EF_robustness.csv',index=False)
 pd.DataFrame(distance).to_csv(O/'ZT_paired_profile_distance.csv',index=False)
 pd.DataFrame(energyrows).to_csv(O/'ZT_distribution_changes.csv',index=False)
 (O/'ZT_distance_rulers.json').write_text(json.dumps(rulers,indent=2))
 # Time courses saved for plotting/reporting without original trajectory archives.
 curves=[];samples=np.arange(-20.,180.0001,.5)
 wave=d[d.formulation.eq('cumulative')&d.gk.eq(5)&d.prep_s.eq(20)&d.load.isin([10.,15.,25.])&d.mapping.isin(['dye_to_Pgap','dye_to_alphaS'])]
 for _,r in wave.iterrows():
  with np.load(R/r.trajectory_file) as z:
   for t,k,v,ga in zip(samples,np.interp(samples,z['t_s'],z['Ko']),np.interp(samples,z['t_s'],z['V']),np.interp(samples,z['t_s'],z['gate'])):
    curves.append({**{k:r[k] for k in ['mid','region','mapping','ZT','load']},'t_s':t,'Ko':k,'V':v,'gate':ga})
 pd.DataFrame(curves).to_csv(O/'ZT_plot_waveforms.csv.gz',index=False,compression='gzip')
 # Pure-gap-only effect compared against exact same-gK CONTROL.
 pure=[]
 for gk in [0.,5.]:
  base=pd.read_csv(R/f'gK{int(gk)}'/ 'outputs/analysis_features.csv')
  base=base[(base.arm=='common')&(base.formulation=='cumulative')&(base.series=='main')&(base.condition=='CONTROL')]
  source=d[(d.gk==gk)&(d.series=='coupling_only')&d.load.gt(0)]
  ruler=fit_ruler(transform(base),BLOCKS['burden'],.2);vbase=vectors(transform(base),BLOCKS['burden'],np.array(ruler['white']),sorted(base.load.unique()));vnew=vectors(transform(source),BLOCKS['burden'],np.array(ruler['white']),sorted(base.load.unique()))
  for mid in IDS:pure.append(dict(gk=gk,mid=mid,region=REG[mid],six_load_burden_distance=float(np.linalg.norm(vnew[mid]-vbase[mid]))))
 pd.DataFrame(pure).to_csv(O/'coupling_only_paired_distance.csv',index=False)
 # Combine the unmodified repeated-analysis tables with an explicit passive-variant column.
 for name in ['Per_Model_Primary_Dashboard.csv','highest_load_regional_summary.csv','regional_paired_displacement_summary.csv','load_robustness_slopes.csv','state_preserving_restoration.csv','regional_feature_profiles.csv','graded_perturbation_profiles.csv','model_reference_vulnerability.csv']:
  frames=[]
  for gk in [0.,5.]:
   p=R/f'gK{int(gk)}'/'outputs'/name
   if p.exists():frames.append(pd.read_csv(p).assign(passive_gK_native=gk))
  if frames:pd.concat(frames,ignore_index=True).to_csv(O/('combined_'+name),index=False)
 # Source identity and actual nonzero-current settings.
 audit=[]
 for gk in [0.,5.]:
  for mid in IDS:
   for q,lam,ga in [('CONTROL',0.,1.),('MFA',1.,1.),('MFA_BA',1.,.1)]:
    p=sim.params(mid,'cumulative',lam,ga);p['gk']=gk
    audit.append(dict(mid=mid,region=REG[mid],passive_gK_native=gk,condition=q,Kir_fraction=ga,gkir=p['gkir'],Pkgap=p['Pkgap'],gs=p['gs'],gt=p['gt'],T50=p['zth']))
 pd.DataFrame(audit).to_csv(O/'intervention_parameter_audit.csv',index=False)
 for name in ['gK0','gK5']:
  f=pd.read_csv(R/name/'outputs/analysis_features.csv');assert f.gamma.min()>0
 p=main[(main.gk==5)&(main.formulation=='cumulative')&(main.mapping=='dye_to_Pgap')&(main.load==25)]
 print('Primary ZT high-load medians:')
 print(p.groupby(['region','ZT'])[['baseline','absolute_peak','end','t1e','EF']].median().to_string())
 print('ZT',len(d),'events',d.event.value_counts().to_dict())
if __name__=='__main__':main()
