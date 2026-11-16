"""Presentation-only changes between already computed sensitivity effects."""
from pathlib import Path
import hashlib,json
import pandas as pd,numpy as np
r=Path(Path('/tmp/pipeline2_r9_current').read_text().strip())
paths=[r/'06_sensitivities/final/sensitivity_contrasts.csv',
       r/'05_corrected_database/protocol_inference/contrasts.csv',
       r/'05_corrected_database/challenge_inference/contrasts.csv']
s=pd.read_csv(paths[0]);b=pd.concat([pd.read_csv(p) for p in paths[1:]],ignore_index=True)
keys=['Domain','ProtocolID','Metric','Units','ZT','ZT_A','ZT_B','Condition','Region','ContrastType','Contrast']
q=s.merge(b[keys+['Estimate','Ratio']],on=keys,how='left',validate='many_to_one',suffixes=('_Sensitivity','_Main'))
q['EffectChange']=q.Estimate_Sensitivity-q.Estimate_Main
q['RatioRelativeChange']=q.Ratio_Sensitivity/q.Ratio_Main-1
primary=q.ProtocolID.eq('10Hz_30s')&q.Metric.eq('EF_AccumulationOverClearance')&q.ContrastType.isin(['CONDITION','PAIRED_REGION','CONDITION_REGION'])
rows=[]
for name,mask in [('PRIMARY_EF_WITHIN_ZT',primary),('CHALLENGE_GROUP_CONTRASTS',q.ProtocolID.eq('MULTI_PROTOCOL'))]:
 for (domain,case),g in q[mask].groupby(['Domain','Sensitivity']):
  finite=g[np.isfinite(g.EffectChange)]
  m=finite.loc[finite.EffectChange.abs().idxmax()] if len(finite) else None
  rows.append(dict(Domain=domain,Sensitivity=case,Scope=name,NComparableContrasts=len(finite),
   MaxAbsEffectChange=float(finite.EffectChange.abs().max()),
   MaxAbsRatioRelativeChange=float(finite.RatioRelativeChange.abs().max()) if name.startswith('PRIMARY') else np.nan,
   MetricAtMax=m.Metric if m is not None else None,ContrastAtMax=m.Contrast if m is not None else None,
   ZTAtMax=m.ZT if m is not None else None))
out=r/'09_figures/SENSITIVITY_GROUP_EFFECT_DIGEST_v2.csv'
assert not out.exists();pd.DataFrame(rows).to_csv(out,index=False)
archive=r/'provenance/executed_sources/group_effect_digest.py';assert not archive.exists();archive.write_bytes(Path(__file__).read_bytes())
(r/'09_figures/SENSITIVITY_GROUP_EFFECT_DIGEST_PROVENANCE.json').write_text(json.dumps(dict(
 InputsSHA256={str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in paths},
 Producer=str(archive),MergeKeys=keys,Formula='Sensitivity estimate minus main estimate; absolute maximum over comparable declared contrasts; relative ratio=SensitivityRatio/MainRatio-1',
 StatisticalInferenceRecomputed=False, Units='log EF effect for primary; dimensionless slope effect for challenge',
 SupersededPresentationDigest='SENSITIVITY_GROUP_EFFECT_DIGEST.csv'),indent=2))
print(pd.DataFrame(rows).to_string(index=False))
