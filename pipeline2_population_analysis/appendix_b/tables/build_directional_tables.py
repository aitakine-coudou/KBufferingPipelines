"""Format the executed directional comparisons; never estimate or test values."""
from pathlib import Path
import csv
from decimal import Decimal, ROUND_HALF_UP

HERE=Path(__file__).resolve().parent
RESULTS=HERE.parent/'directional_extension_20261020/results'
METRICS=['PeakAmplitude','RiseTime_25_75_s_EFEligibleGeometric',
         'DecayTime_75_25_s_EFEligibleGeometric','TauDecay_s']
LABELS=[r'Peak $A$',r'$T_{\uparrow}$',r'$T_{\downarrow}$',r'Fitted $\tau$']
fmt=lambda v:f'{float(v):.3f}'
integer=lambda v:str(int(float(v)))
pformat=lambda v:str(Decimal(v).quantize(Decimal('.001'),rounding=ROUND_HALF_UP))

def read(path):
    return list(csv.DictReader(path.open()))

def write_selected(path,rows):
    with path.open('w') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)

regional=[r for r in read(RESULTS/'new_paired_regional_comparisons.csv') if r['Metric'] in METRICS]
assert len(regional)==24
write_selected(HERE/'regional_components.csv',regional)
lines=[r'\begin{table}[tbp]',r'\centering',
 r'\caption[Regional response components]{Paired VH/DH geometric ratios for 10\,Hz, 30\,s. C: Control; P: pilocarpine. Each entry gives ratio, pointwise 95\% animal-bootstrap interval, adjusted $p$ and the count $k/n$ of animals with VH$>$DH. The separate 140-comparison family uses Benjamini--Hochberg adjustment; none passes its correction. Rising and falling intervals use geometric technical means over exactly the EF-eligible repeats. Peak and fitted $\tau$ retain their original technical aggregation. The bounded robust $\tau$ fit normally uses the 90--10\% decline, with the fallbacks and $R^2\geq0.80$ rule in Section~\ref{appB:measurements}.}',
 r'\label{tab:appB-regional-components}',r'\small',
 r'\setlength{\tabcolsep}{2pt}',r'\renewcommand{\arraystretch}{1.10}',
 r'\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}lcccc@{}}',r'\toprule',
 'ZT/group & '+' & '.join(LABELS)+r' \\',r'\midrule']
for zt in (3,8,15):
    for condition in ('Control','Epileptic'):
        cells=[]
        for metric in METRICS:
            q=[r for r in regional if float(r['ZT'])==zt and r['Condition']==condition and r['Metric']==metric]
            assert len(q)==1
            r=q[0]
            cells.append(r'\shortstack{'+f"${fmt(r['Ratio'])}$"+r'\\'
                +f"$[{fmt(r['RatioCI95Low'])}, {fmt(r['RatioCI95High'])}]$"+r'\\'
                +rf"$p={pformat(r['AdjustedP'])};\ {integer(r['N_VH_greater_DH'])}/{integer(r['NPairedAnimals'])}$"+'}')
        lines.append(str(zt)+'/'+('C' if condition=='Control' else 'P')+' & '+' & '.join(cells)+r' \\')
        lines.append(r'\addlinespace[5pt]')
lines += [r'\bottomrule',r'\end{tabular*}',r'\end{table}']
(HERE/'regional_components.tex').write_text('\n'.join(lines)+'\n')

states=[r for r in read(RESULTS/'state_comparisons_with_superiority.csv')
        if r['ContrastType']=='ZT' and r['Condition']=='Control' and float(r['ZT_B'])==15 and r['Metric'] in METRICS]
assert len(states)==8
write_selected(HERE/'state_contrasts.csv',states)
lines=[r'\begin{table}[tbp]',r'\centering',
 r'\caption[Selected independent-cohort state comparisons]{Control ZT15 versus ZT3 under 10\,Hz, 30\,s. Counts are ZT15/ZT3 animals; ratios and superiority probabilities compare ZT15 with ZT3. Brackets are pointwise 95\% stratified animal-bootstrap intervals. $P(X>Y)$ counts strictly greater values; ties are reported separately in the accompanying data. Adjusted $p$ belongs to the same new 140-comparison family as Table~\ref{tab:appB-regional-components}; none passes its correction. Separate regional comparisons do not establish an interaction.}',
 r'\label{tab:appB-state-contrasts}',r'\small',r'\setlength{\tabcolsep}{3pt}',
 r'\renewcommand{\arraystretch}{1.12}',r'\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}llcccr@{}}',
 r'\toprule',r'Region & Descriptor & $n_{15}/n_3$ & ZT15/ZT3 & $P(X>Y)$ & Adj. $p$ \\',r'\midrule']
for region in ('DH','VH'):
    for metric,label in zip(METRICS,LABELS):
        q=[r for r in states if r['Region']==region and r['Metric']==metric];assert len(q)==1
        r=q[0]
        effect=r'\shortstack{'+f"${fmt(r['Ratio'])}$"+r'\\'+f"$[{fmt(r['RatioCI95Low'])}, {fmt(r['RatioCI95High'])}]$"+'}'
        superiority=r'\shortstack{'+f"${fmt(r['ProbabilitySuperiority'])}$"+r'\\'+f"$[{fmt(r['POS_CI95Low'])}, {fmt(r['POS_CI95High'])}]$"+'}'
        lines.append(' & '.join([region,label,integer(r['N_A'])+'/'+integer(r['N_B']),effect,superiority,pformat(r['AdjustedP'])])+r' \\')
        lines.append(r'\addlinespace[3pt]')
lines += [r'\bottomrule',r'\end{tabular*}',r'\end{table}']
(HERE/'state_contrasts.tex').write_text('\n'.join(lines)+'\n')
print('Formatted 24 paired component comparisons and eight selected state comparisons.')
