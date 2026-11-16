from pathlib import Path
import pandas as pd
root=Path.cwd();run=Path(Path('/tmp/pipeline2_r9_current').read_text().strip());db=run/'05_corrected_database'
reportpath=root/'handover/PIPELINE2_FULL_ADVANCED_R9_REPORT.md';text=reportpath.read_text()
def md(d):
 return '| '+' | '.join(d.columns)+' |\n| '+' | '.join(['---']*len(d.columns))+' |\n'+'\n'.join('| '+' | '.join(map(str,r))+' |' for r in d.itertuples(index=False,name=None))
s=pd.read_csv(db/'challenge_inference/group_summaries.csv');s=s[s.Domain.eq('HistoricalAppliedK')].set_index(['ZT','Region','Condition','Metric'])
rows=[]
for zt in [3,8,15]:
 for region in ['DH','VH']:
  values={'ZT':str(zt),'Region':region}
  for label,metric in [('Signed EF slope','Robustness_SignedSlope'),('Absolute EF slope','Robustness_RobustnessAbsSlope'),('Clearance–peak slope','ClearanceAmplitude_SignedSlope'),('t1/e–peak slope','WallraffRecoveryAmplitude_SignedSlope')]:
   c=s.loc[zt,region,'Control',metric];e=s.loc[zt,region,'Epileptic',metric]
   values[label+' C → E']=f'{c.Center:.3f} → {e.Center:.3f}'
   values['n C/E']=f'{int(c.NAnimals)}/{int(e.NAnimals)}'
  rows.append(values)
table=pd.DataFrame(rows);table.to_csv(run/'10_delivery/historical_challenge_group_centers.csv',index=False)
addition='''Historical-domain mean animal slopes show that challenge organization is not captured by peak amplitude or EF at one stimulus. The complete six strata are below; these are descriptive centers, with pointwise uncertainty and corrected tests in the challenge inference tables. They are conditional historical phenotypes, not physical gain-independent certificates. In particular, Control VH signed EF–load slopes are negative at ZT3/8 while Epileptic VH slopes are positive, whereas the absolute sensitivity comparison has a different direction across strata. None of those challenge contrasts passes its stated BH family.\n\n'''+md(table)+'\n\n'
text=text.replace('## Healthy references, resilience, vulnerability and multivariate phenotype',addition+'## Healthy references, resilience, vulnerability and multivariate phenotype')
var=pd.read_csv(db/'protocol_inference/variability_contrasts.csv')
q=var[var.Metric.eq('EF_AccumulationOverClearance')&var.ProtocolID.eq('10Hz_30s')]
rows=[]
for r in q.itertuples():rows.append({'Domain':r.Domain,'ZT':str(r.ZT),'Region':r.Region,'SD(logEF) E/C':f'{r.SDRatio_EpilepticOverControl:.3f}','Conditional bootstrap interval':f'{r.CI95Low:.3f}–{r.CI95High:.3f}'})
vartable=pd.DataFrame(rows);vartable.to_csv(run/'10_delivery/primary_EF_dispersion_digest.csv',index=False)
addition='''The primary EF dispersion ratios illustrate heterogeneity rather than a uniform epilepsy-associated widening. Historical DH at ZT15 has an E/C SD(logEF) ratio of2.434, versus0.641 at ZT8; voltage estimates are1.594 and0.684. These estimates have broad uncertainty and depend on accepted animal sets. The variance-label tests assume full distribution exchangeability, not merely equal variances when group means differ; they are qualified sensitivities. The conditional bootstrap SD-ratio intervals and undefined-draw counts remain in the numerical tables.\n\n'''+md(vartable)+'\n\n'
text=text.replace('The [six sensitivity analyses]',addition+'The [six sensitivity analyses]')
text+='\nFinal figure sets are `09_figures/main/` (12), `09_figures/reference_v2/` (6) and `09_figures/sensitivity_v2/` (2):20 scientific figures, each supplied as PNG and PDF. Earlier figure candidates remain preserved and are not the active delivery.\n'
for first,last in [('All45','All 45'),('all45','all 45'),('All23','All 23'),('all23','all 23'),('all16192','all 16192'),('All327','All 327'),('all16','all 16'),('All16','All 16'),('All48','All 48'),('all six','all six'),('all536','all 536'),('and1,009','and 1,009'),('for23','for 23'),('at least3','at least 3'),('at least4','at least 4'),('at least8','at least 8'),('and20 subtests','and 20 subtests'),('and154 subtests','and 154 subtests'),('three ZTs','three ZTs'),('six strata','six strata')]:text=text.replace(first,last)
reportpath.write_text(text)
print(reportpath);print('FINAL_REPORT_WORDS',len(text.split()))
