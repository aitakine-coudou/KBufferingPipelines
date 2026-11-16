"""Read-only source extraction/checks; no metric or statistical estimation."""
from pathlib import Path
import csv, hashlib, json
import pandas as pd
import numpy as np
ROOT = Path('/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace')
OUT = ROOT/'appendix_b_delivery/working/final_revision_evidence'
D = ROOT/'appendix_b_delivery'
R9 = ROOT/'releases/PIPELINE2_R9_NUMERICAL_RELEASE_20261018'
R9A = ROOT/'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_protocol_family_r9a_20261018T202122Z'
SOURCES=[]; CHECKS=[]
def read(path):
    SOURCES.append({'Path':str(path.relative_to(ROOT)),'SHA256':hashlib.sha256(path.read_bytes()).hexdigest()})
    return pd.read_csv(path)
def same(a,b,label):
    ok=bool(np.isclose(float(a),float(b),rtol=2e-14,atol=1e-14))
    CHECKS.append({'Check':label,'Pass':ok,'Accepted':float(b),'AppendixCopy':float(a)})
    assert ok,(label,a,b)
c=read(R9/'statistics/protocol/contrasts.csv'); g=read(R9/'statistics/protocol/group_summaries.csv')
H='HistoricalAppliedK'; EF='EF_AccumulationOverClearance'; T='T1e_Direct_s'
s=c[c.Domain.eq(H)&c.ProtocolID.eq('10Hz_30s')&c.ContrastType.eq('PAIRED_REGION')&c.Metric.isin([EF,T])].copy()
assert len(s)==12
s.to_csv(OUT/'paired_regional_10Hz30_exact_source_rows.csv',index=False,float_format='%.17g')
rows=[]
for zt in [3,8,15]:
 for cond,lab in [('Control','Control'),('Epileptic','Pilocarpine')]:
    e=s[s.ZT.eq(zt)&s.Condition.eq(cond)&s.Metric.eq(EF)].iloc[0]
    t=s[s.ZT.eq(zt)&s.Condition.eq(cond)&s.Metric.eq(T)].iloc[0]
    assert int(e.N_A)==int(t.N_A)==int(e.NAnimalsContributing)==int(t.NAnimalsContributing)
    assert e.AnimalsByCell_JSON==t.AnimalsByCell_JSON
    rows.append({'ZT':zt,'Condition':lab,'NPairedAnimals':int(e.N_A),'EF_VH_over_DH':e.Ratio,'EF_RatioCI95Low':e.RatioCI95Low,'EF_RatioCI95High':e.RatioCI95High,'EF_HolmP':e.AdjustedP,'T1e_VH_minus_DH_s':t.Estimate,'T1e_CI95Low':t.CI95Low,'T1e_CI95High':t.CI95High,'T1e_BHP':t.AdjustedP,'EF_FamilySize':e.FamilySizeDeclared,'T1e_FamilySize':t.FamilySizeDeclared,'CIConvention':e.CIConvention,'PMethod':e.PMethod,'EF_AnimalsByCell_JSON':e.AnimalsByCell_JSON,'T1e_AnimalsByCell_JSON':t.AnimalsByCell_JSON})
pd.DataFrame(rows).to_csv(OUT/'paired_regional_10Hz30_compact.csv',index=False,float_format='%.17g')
# Recheck accepted copied table against release source, rather than recalculate.
e=read(D/'tables/essential_sustained_results.csv')
for _,r in e.iterrows():
 z=c[c.Domain.eq(H)&c.ProtocolID.eq('10Hz_30s')&c.ContrastType.eq('CONDITION')&c.Metric.eq(r.SourceMetric)&c.ZT.eq(r.ZT)&c.Region.eq(r.Region)]
 assert len(z)==1; z=z.iloc[0]
 stem=f'{r.ZT} {r.Region} {r.SourceMetric}'
 for a,b in [('N_Control','N_B'),('N_Pilocarpine','N_A'),('RawP','PValue'),('AdjustedP','AdjustedP')]:same(r[a],z[b],stem+' '+a)
 for a,b in [('Effect','Ratio' if r.SourceMetric==EF else 'Estimate'),('CI95Low','RatioCI95Low' if r.SourceMetric==EF else 'CI95Low'),('CI95High','RatioCI95High' if r.SourceMetric==EF else 'CI95High')]:same(r[a],z[b],stem+' '+a)
 for cond,tag in [('Control','Control'),('Epileptic','Pilocarpine')]:
  q=g[g.Domain.eq(H)&g.ProtocolID.eq('10Hz_30s')&g.Metric.eq(r.SourceMetric)&g.ZT.eq(r.ZT)&g.Region.eq(r.Region)&g.Condition.eq(cond)]
  assert len(q)==1;same(r[tag+'Center'],q.iloc[0].Center,stem+' '+tag+' center')
# Selected group rows used for peak and exposure examples (also protects source table full precision).
sc=read(D/'tables/selected_group_claims.csv')
for _,r in sc.iterrows():
 q=g[g.Domain.eq(r.Domain)&g.ProtocolID.eq(r.ProtocolID)&g.Metric.eq(r.Metric)&g.ZT.eq(r.ZT)&g.Region.eq(r.Region)&g.Condition.eq(r.Condition)]
 assert len(q)==1;same(r.Center,q.iloc[0].Center,f'{r.ZT} {r.Region} {r.Condition} {r.Metric} center');same(r.NAnimals,q.iloc[0].NAnimals,f'{r.ZT} {r.Region} {r.Condition} {r.Metric} n')
# Challenge scope means: copied output rows must match original accepted summaries.
cm=read(R9/'statistics/challenge/group_summaries.csv'); ce=read(R9A/'equal100/population_inference/group_summaries.csv'); ex=read(D/'tables/challenge_example.csv')
for _,r in ex.iterrows():
 f=cm if r.Scope=='Mixed' else ce
 q=f[f.Domain.eq(H)&f.ZT.eq(3)&f.Region.eq('VH')&f.Condition.eq(r.Condition)&f.Metric.eq('Robustness_RobustnessAbsSlope')]
 assert len(q)==1;q=q.iloc[0]
 for a,b in [('NAnimals','NAnimals'),('AbsSlopeMean','Center'),('CI95Low','CenterCI95Low'),('CI95High','CenterCI95High')]:same(r[a],q[b],r.Scope+' '+r.Condition+' '+a)
# Vulnerability example is copied directly from accepted reference contrast table.
rc=read(R9A/'reference/protocol_reference_group_contrasts.csv'); re=read(D/'tables/reference_example_condition_contrast.csv'); r=re.iloc[0]
q=rc[rc.Domain.eq(H)&pd.to_numeric(rc.ZT,errors='coerce').eq(3)&rc.Metric.eq('Equal100VulnerabilitySlope')&rc.Contrast.eq('Epileptic-Control_VH')];assert len(q)==1;q=q.iloc[0]
for a in ['Difference','CI95Low','CI95High','ConditionalEmpiricalBootstrapCI95Low','ConditionalEmpiricalBootstrapCI95High','N_Control','N_Epileptic','BootstrapValidDraws','BootstrapRequestedDraws','BootstrapValidFraction']:same(r[a],q[a],'Vulnerability '+a)
rv=read(D/'tables/reference_example.csv').iloc[0]
for a,b in [('PilocarpineMinusControl','Difference'),('ConditionalCI95Low','CI95Low'),('ConditionalCI95High','CI95High'),('N_Control','N_Control'),('N_Pilocarpine','N_Epileptic'),('BootstrapValidDraws','BootstrapValidDraws'),('BootstrapRequestedDraws','BootstrapRequestedDraws'),('BootstrapValidFraction','BootstrapValidFraction')]:same(rv[a],q[b],'Vulnerability display '+a)
# Coverage counts are bookkeeping of accepted output statuses, not re-estimation.
a=read(R9/'reference/matched/reference_actual_sample_sizes.csv');b=read(R9A/'reference/protocol_reference_actual_sample_sizes.csv'); v=read(D/'tables/reference_availability.csv')
same(v.loc[v.Quantity.eq('Protocol recovery residual'),'Eligible'].iloc[0],a.loc[a.Domain.eq(H),'NPrimaryReferenceEligible'].sum(),'Protocol residual eligible coverage');same(v.loc[v.Quantity.eq('Protocol recovery residual'),'PotentialSlots'].iloc[0],a.loc[a.Domain.eq(H),'NAnimalsInDesign'].sum(),'Protocol residual potential coverage')
for metric,lab in [('Equal100VulnerabilitySlope','Equal100 vulnerability'),('TrainExtensionRecoveryResidualDifference','Train-extension recovery residual difference')]:
 q=b[b.Domain.eq(H)&b.Metric.eq(metric)]
 same(v.loc[v.Quantity.eq(lab),'Eligible'].iloc[0],q.NEligible.sum(),lab+' eligible coverage');same(v.loc[v.Quantity.eq(lab),'PotentialSlots'].iloc[0],q.NAnimalsInDesign.sum(),lab+' potential coverage')
# Check existing 31-source map hashes to establish the numerical sources remain unchanged.
manifest=pd.read_csv(D/'working/NUMERICAL_CLAIM_SOURCES.csv'); hashes=[]
for _,r in manifest.iterrows():
 actual=hashlib.sha256((ROOT/r.Source).read_bytes()).hexdigest();ok=actual==r.SHA256
 hashes.append({'Path':r.Source,'Expected':r.SHA256,'Actual':actual,'Pass':ok});assert ok,r.Source
(OUT/'numerical_review.json').write_text(json.dumps({'Status':'PASS','Purpose':'Read-only extraction and transcription checks; no scientific estimation or rerun','PairedRegionalRows':12,'CompactRegionalStrata':6,'FieldChecks':len(CHECKS),'FieldChecksPassed':sum(x['Pass'] for x in CHECKS),'ExistingSourceManifestFiles':len(hashes),'AllOriginalManifestHashesMatch':all(x['Pass'] for x in hashes),'Checks':CHECKS,'Sources':SOURCES},indent=2)+'\n')
pd.DataFrame(hashes).to_csv(OUT/'existing_source_map_hash_check.csv',index=False)
print('PASS',len(CHECKS),'numeric field checks;',len(hashes),'source hashes;12 paired source rows/6 compact strata')
print(pd.DataFrame(rows).to_string(index=False))
