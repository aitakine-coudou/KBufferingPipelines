"""Independent deterministic result validation, no recordings and no old inference rerun."""
from pathlib import Path
import csv, hashlib, itertools, json, math
import numpy as np
import pandas as pd
HERE=Path(__file__).resolve().parents[1]
OUT=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
R=HERE/'results'
read=lambda p:pd.read_csv(p,float_precision='round_trip')
new=read(R/'new_directional_contrasts.csv');a=read(R/'animal_metrics.csv')
old=read(HERE/'data/accepted_contrasts.csv');reuse=read(R/'existing_requested_contrasts_verbatim.csv')
state=read(R/'state_comparisons_with_superiority.csv')
checks={}
# Declared new family is all7descriptors x20plannedcomparisons, without missing-value shrinkage.
assert len(new)==140 and set(new.FamilySizeDeclared)=={140}
assert new.Metric.nunique()==7
assert new.groupby(['Metric','ContrastType']).size().unstack().to_dict('index')=={m:{'CONDITION':6,'PAIRED_REGION':6,'ZT':8} for m in new.Metric.unique()}
p=new.PValue.fillna(1).to_numpy();n=len(p);order=np.argsort(p,kind='stable')
q=np.minimum.accumulate((p[order]*n/np.arange(1,n+1))[::-1])[::-1]
back=np.empty(n);back[order]=np.minimum(q,1)
np.testing.assert_allclose(new.AdjustedP,back,rtol=0,atol=2e-15)
checks['NewDeclaredTests']=140;checks['NewBHFDRIndependentCheck']=True
# Old point estimates, uncertainty and adjusted P are copied, never calculated afresh.
ident=['Metric','ContrastType','Condition','Region','ZT','ZT_A','ZT_B']
fields=['Estimate','CI95Low','CI95High','Ratio','RatioCI95Low','RatioCI95High','PValue','AdjustedP','N_A','N_B','FamilySizeDeclared','FamilySizeEstimable']
merged=reuse.merge(old,on=ident,suffixes=('_export','_accepted'),validate='one_to_one')
assert len(merged)==len(reuse)==240
maxdiff={}
for f in fields:
 x=merged[f+'_export'].to_numpy(float);y=merged[f+'_accepted'].to_numpy(float)
 np.testing.assert_allclose(x,y,rtol=1e-14,atol=1e-14,equal_nan=True)
 delta=np.abs(x-y);maxdiff[f]=float(np.nanmax(delta)) if np.isfinite(delta).any() else 0
checks['ExistingRowsValidated']=len(reuse);checks['OldNumericMaximumAbsoluteExportRoundingDifferences']=maxdiff
# Golden B.1/B.2 numerical CSVs andFigureB1 remain byte-identical.
manifest=json.loads((OUT/'preservation_and_input_hashes.json').read_text())
checks['PreservedGoldenFiles']={}
for rel,sha in manifest.items():
 if rel.startswith('appendix_b_delivery/tables/') or rel.startswith('appendix_b_delivery/figures/') or rel.endswith('processed_curves.npz'):
  actual=hashlib.sha256((ROOT/rel).read_bytes()).hexdigest()
  assert actual==sha,rel
  checks['PreservedGoldenFiles'][rel]=sha
# Independently reconstructed EF-eligible geometric components are samefor all86animalregionaggregates.
baseline=read(OUT/'independent_common_EF_trial_components.csv')
component_names={'Rise':'RiseTime_25_75_s_EFEligibleGeometric','Decay':'DecayTime_75_25_s_EFEligibleGeometric'}
for v,m in component_names.items():
 u=a[a.Metric.eq(m)].merge(baseline,on=['Condition','ZT','AnimalID','Region','ProtocolID'],validate='one_to_one')
 assert len(u)==86
 np.testing.assert_allclose(u.Value,u[v],rtol=0,atol=1e-13)
 assert (u.RepeatIDsUsed==u.Repeats).all()
checks['IndependentCommonEFAnimalRegionComponents']=172
# Every paired new countandtest ischeckedfrom animalarrays, with exactall-sign enumeration.
paired=new[new.ContrastType.eq('PAIRED_REGION')]
ci_maxerr=0.;p_maxerr=0.
for row in paired.itertuples():
 x=np.array(json.loads(row.Values_X_JSON));y=np.array(json.loads(row.Values_Y_JSON))
 ids=json.loads(row.Animals_X_JSON);idsy=json.loads(row.Animals_Y_JSON)
 assert ids==idsy and len(ids)==row.NPairedAnimals==row.N_A==row.N_B
 assert row.N_VH_greater_DH==(x>y).sum() and row.N_VH_equal_DH==(x==y).sum()
 if row.InferenceScale=='LOG_POSITIVE_METRIC':
  assert (x>0).all() and (y>0).all()
  d=np.log(x)-np.log(y)
  np.testing.assert_allclose([row.Ratio,row.RatioCI95Low,row.RatioCI95High],np.exp([row.Estimate,row.CI95Low,row.CI95High]),rtol=2e-15,atol=2e-15)
 else:d=x-y
 assert math.isclose(row.Estimate,float(d.mean()),rel_tol=1e-13,abs_tol=1e-13)
 signs=np.array(list(itertools.product([-1.,1.],repeat=len(d))))
 eps=np.finfo(float).eps
 tolerance=8*(len(d)*eps/(1-len(d)*eps))*max(float(np.max(np.abs(d))),np.finfo(float).tiny)
 pval=float((np.abs((signs*d).mean(axis=1))>=abs(float(d.mean()))-tolerance).mean())
 p_maxerr=max(p_maxerr,abs(pval-row.PValue))
 assert pval==row.PValue
 assert row.PermutationMode=='EXACT_ALL_PAIRED_SIGNFLIPS' and row.PermutationDraws==2**len(d)
 # Independently reproduce only newlyauthorizedintervals from persisted per-row seeds.
 seed=int(row.Seed);rng=np.random.default_rng(seed)
 idx=rng.integers(0,len(d),size=(20000,len(d)))
 ci=np.quantile(d[idx].mean(axis=1),[.025,.975])
 ci_maxerr=max(ci_maxerr,float(np.max(np.abs(ci-[row.CI95Low,row.CI95High]))))
 np.testing.assert_allclose(ci,[row.CI95Low,row.CI95High],rtol=0,atol=1e-13)
checks['NewPairedRowsIndependentlyValidated']=len(paired)
checks['NewExactPairedPMaxError']=p_maxerr;checks['NewPairedBootstrapCIMaxError']=ci_maxerr
# All state directional probabilitiesuse strictgreaterand retain tieprobabilities.
for row in state.itertuples():
 sub=a[a.Metric.eq(row.Metric)&a.Region.eq(row.Region)&a.Eligible]
 if row.ContrastType=='CONDITION':
  x=sub[sub.Condition.eq('Epileptic')&sub.ZT.eq(row.ZT)]
  y=sub[sub.Condition.eq('Control')&sub.ZT.eq(row.ZT)]
 else:
  x=sub[sub.Condition.eq(row.Condition)&sub.ZT.eq(row.ZT_B)]
  y=sub[sub.Condition.eq(row.Condition)&sub.ZT.eq(3)]
 assert not set(x.AnimalID)&set(y.AnimalID)
 assert len(x)==row.N_A and len(y)==row.N_B
 px=float((x.Value.to_numpy()[:,None]>y.Value.to_numpy()[None,:]).mean())
 pt=float((x.Value.to_numpy()[:,None]==y.Value.to_numpy()[None,:]).mean())
 assert abs(px-row.ProbabilitySuperiority)<1e-15 and abs(pt-row.ProbabilityTie)<1e-15
 assert row.POS_Definition=='STRICT_P_X_GREATER_THAN_Y_TIES_EXPORTED_SEPARATELY'
 assert 0<=row.POS_CI95Low<=row.POS_CI95High<=1
checks['StrictSuperiorityAndTiesIndependentChecks']=len(state)
# Biological eligibilityandnmissingness, noallN=45fabrication.
ledger=read(HERE/'data/authoritative_cohort_metadata.csv');included=ledger[ledger.FinalPrimaryInclude]
assert len(included)==45 and a.AnimalID.isin(included.AnimalID).all()
assert not {'Control_ZT3_250401','Epileptic_ZT8_240515'}&set(a.AnimalID)
assert 'Epileptic_ZT15_250402' in set(a.AnimalID)
assert not (a.Eligible & ~np.isfinite(a.Value)).any()
checks['CohortAndMissingnessChecks']=True
# Summaryconcatenationmustretain64-bitintegerseedsexactly, neverfloatrounding.
newlex=list(csv.DictReader((R/'new_directional_contrasts.csv').open()))
summarylex=list(csv.DictReader((R/'control_zt3_summary.csv').open()))
seedchecks=[]
for summaryrow in summarylex:
 if summaryrow['ReusedAcceptedContrast']=='False':
  exact=next(z for z in newlex if z['Metric']==summaryrow['Metric'] and z['ContrastType']=='PAIRED_REGION' and z['Condition']=='Control' and z['ZT']=='3')
  assert summaryrow['Seed']==exact['Seed']
  seedchecks.append(summaryrow['Seed'])
assert '9149521400376033840' in seedchecks
checks['SummaryIntegerSeedsPreservedExactly']=len(seedchecks)
checks['Passed']=True
(OUT/'independent_directional_validation.json').write_text(json.dumps(checks,indent=2)+'\n')
print(json.dumps(checks,indent=2))
