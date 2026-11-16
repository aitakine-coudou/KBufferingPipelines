from pathlib import Path
import pandas as pd,json
R=Path(__file__).resolve().parents[1]; O=R/'outputs'
d=pd.read_csv(O/'analysis_features.csv'); m=d[d.series.eq('main') & d.arm.eq('common') & d.formulation.eq('cumulative')]
rows=[]
for (q,r),g in m[m.load.eq(25)].groupby(['condition','region']):
 rows.append(dict(condition=q,region=r,n=len(g),**{k+'_median':float(g[k].median()) for k in ['baseline','absolute_peak','amplitude','end','t1e','AUC','phi','EF','residual','recovery_local_fraction']}))
pd.DataFrame(rows).to_csv(O/'highest_load_regional_summary.csv',index=False)
summary={'n_runs':len(d),'events':d.event.value_counts().to_dict(),'positive_Kir_fractions':sorted(d.gamma.unique().tolist()),'design':json.loads((R/'DESIGN.json').read_text())}
(O/'completion_summary.json').write_text(json.dumps(summary,indent=2));print(json.dumps({k:v for k,v in summary.items() if k!='design'},indent=2))
