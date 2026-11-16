"""Read-only existing-result inventory and deterministic paired-direction checks.
No bootstrap, permutation, recordings or scientific source mutation.
"""
from pathlib import Path
import json, hashlib
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[3]
OUT=Path(__file__).resolve().parent
REL=ROOT/'releases/PIPELINE2_R9_NUMERICAL_RELEASE_20261018'
P=REL/'statistics/protocol'
metrics=['PeakAmplitude','RiseTime_25_75_s','DecayTime_75_25_s','TauDecay_s','EF_AccumulationOverClearance','T1e_Direct_s','TimeToPeakFromStim_s','PositiveExposure','PositiveExposurePerPeak_s','UndershootPerPeak','AccumulationRate_25_75','ClearanceRate_75_25']
paths=[P/'animal_metrics.csv',P/'contrasts.csv',P/'multiplicity_families.csv',REL/'data/per_trial_metric_eligibility.csv',ROOT/'updated_handover/KABEER_RESOLVED_DATA_LEDGER_2026-10-13.csv',ROOT/'pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/config/Cohort_Final.csv',ROOT/'appendix_b_delivery/tables/essential_sustained_results.csv',ROOT/'appendix_b_delivery/tables/paired_regional_results.csv',ROOT/'appendix_b_delivery/figures/figure_b1.pdf',ROOT/'appendix_b_delivery/figure_source/processed_curves.npz']
manifest={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}
(OUT/'preservation_and_input_hashes.json').write_text(json.dumps(manifest,indent=2)+'\n')
c=pd.read_csv(P/'contrasts.csv');c=c[c.Domain.eq('HistoricalAppliedK')&c.ProtocolID.eq('10Hz_30s')&c.Metric.isin(metrics)]
# Preserve untouched existing entries, not recomputed inference.
c[c.ContrastType.isin(['PAIRED_REGION','CONDITION','ZT'])].to_csv(OUT/'existing_requested_contrasts.csv',index=False)
c[c.ContrastType.eq('PAIRED_REGION')].to_csv(OUT/'existing_paired_regions.csv',index=False)
c[c.ContrastType.eq('PAIRED_REGION')&c.Condition.eq('Control')&c.ZT.eq(3)].to_csv(OUT/'existing_ControlZT3_paired.csv',index=False)
a=pd.read_csv(P/'animal_metrics.csv');a=a[a.Domain.eq('HistoricalAppliedK')&a.ProtocolID.eq('10Hz_30s')&a.Metric.isin(metrics)&a.Eligible]
rows=[]
for (metric,condition,zt),g in a.groupby(['Metric','Condition','ZT']):
 w=g.pivot(index='AnimalID',columns='Region',values='Value').dropna(subset=['DH','VH']).sort_index()
 rows.append(dict(Metric=metric,Condition=condition,ZT=int(zt),N=len(w),NVHGreaterDH=int((w.VH>w.DH).sum()),NVHLessDH=int((w.VH<w.DH).sum()),NTies=int((w.VH==w.DH).sum()),Animals=';'.join(w.index),RawMeanDifference=float((w.VH-w.DH).mean()),GeometricAnimalRatio=float(np.exp(np.log(w.VH/w.DH).mean())) if (w[['DH','VH']]>0).all().all() else np.nan,TechnicalAggregation='GEOMETRIC' if metric=='EF_AccumulationOverClearance' else 'ARITHMETIC'))
dirs=pd.DataFrame(rows);dirs.to_csv(OUT/'existing_directional_counts.csv',index=False)
# Fresh common-EF-trial T components: deterministic requested aggregation only.
e=pd.read_csv(REL/'data/per_trial_metric_eligibility.csv');e=e[e.Domain.eq('HistoricalAppliedK')&e.ProtocolID.eq('10Hz_30s')]
keys=['Condition','ZT','DateCode','AnimalID','Region','ProtocolID','Repeat','Domain']
ef=e[e.Metric.eq('EF_AccumulationOverClearance')&e.Eligible][keys+['Value']].rename(columns={'Value':'EF'})
r=e[e.Metric.eq('RiseTime_25_75_s')][keys+['Value','Eligible']].rename(columns={'Value':'Rise','Eligible':'RiseEligible'})
d=e[e.Metric.eq('DecayTime_75_25_s')][keys+['Value','Eligible']].rename(columns={'Value':'Decay','Eligible':'DecayEligible'})
j=ef.merge(r,on=keys,validate='one_to_one').merge(d,on=keys,validate='one_to_one')
assert j.RiseEligible.all() and j.DecayEligible.all()
assert (j[['EF','Rise','Decay']]>0).all().all()
j['IdentityError']=np.log(j.EF)-np.log(j.Decay)+np.log(j.Rise)
agg=[]
for k,g in j.groupby([x for x in keys if x!='Repeat']):
 agg.append(dict(zip([x for x in keys if x!='Repeat'],k))|{m:float(np.exp(np.log(g[m]).mean())) for m in ['EF','Rise','Decay']}|{'Repeats':';'.join(map(str,g.Repeat))})
g=pd.DataFrame(agg);g.to_csv(OUT/'independent_common_EF_trial_components.csv',index=False)
new=[]
for (cond,zt),sub in g.groupby(['Condition','ZT']):
 for m in ['EF','Rise','Decay']:
  w=sub.pivot(index='AnimalID',columns='Region',values=m).dropna(subset=['DH','VH']).sort_index()
  new.append(dict(Metric=m,Condition=cond,ZT=int(zt),N=len(w),NVHGreaterDH=int((w.VH>w.DH).sum()),NVHLessDH=int((w.VH<w.DH).sum()),NTies=int((w.VH==w.DH).sum()),Ratio=float(np.exp(np.log(w.VH/w.DH).mean())),Animals=';'.join(w.index)))
new=pd.DataFrame(new);new.to_csv(OUT/'independent_common_EF_trial_directions.csv',index=False)
ledger=pd.read_csv(paths[4]);cohort=pd.read_csv(paths[5]);inc=ledger[ledger.FinalPrimaryInclude]
assert len(inc)==45 and inc.AnimalID.nunique()==45
assert set(inc.AnimalID)==set(cohort[cohort.Include].AnimalID)
assert 'Control_ZT3_250401' not in set(a.AnimalID) and 'Epileptic_ZT8_240515' not in set(a.AnimalID)
assert 'Epileptic_ZT15_250402' in set(a.AnimalID)
assert a.AnimalID.isin(inc.AnimalID).all()
summary={'CohortN':len(inc),'PairedCandidates':int(inc.RegionCountExpected.eq(2).sum()),'TrialEFIdentityMaxAbsLogError':float(j.IdentityError.abs().max()),'InputPaths':len(paths),'ExistingRequestedContrasts':len(c),'Existing10Hz30PairedRows':int(c.ContrastType.eq('PAIRED_REGION').sum()),'ExistingInferenceScales':c.groupby('Metric').InferenceScale.unique().map(list).to_dict(),'ControlZT3Directions':dirs[dirs.Condition.eq('Control')&dirs.ZT.eq(3)].to_dict('records'),'ControlZT3CommonEFComponents':new[new.Condition.eq('Control')&new.ZT.eq(3)].to_dict('records')}
(OUT/'independent_existing_checks.json').write_text(json.dumps(summary,indent=2)+'\n')
print(json.dumps(summary,indent=2))
