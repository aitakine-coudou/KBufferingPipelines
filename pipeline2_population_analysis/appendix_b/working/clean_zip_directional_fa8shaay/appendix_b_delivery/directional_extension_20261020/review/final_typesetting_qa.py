"""Read-only scientific/text integration checks; write only review evidence."""
from pathlib import Path
from decimal import Decimal,ROUND_HALF_UP
import csv,difflib,hashlib,json,re
import pandas as pd
HERE=Path(__file__).resolve().parents[1];APP=HERE.parent;OLD=APP/'working/pre_directional_extension_20261020'
R=HERE/'results';read=lambda p:list(csv.DictReader(p.open()))
checks={};sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
for rel in ['tables/essential_sustained_results.csv','tables/paired_regional_results.csv','figures/figure_b1.pdf','figures/figure_b1.png']:
 assert sha(APP/rel)==sha(OLD/rel),rel
checks['PreservedNumericalCSVsAndFigure']=True
extract=lambda p:re.search(r'\\begin\{tabular\*\}.*?\\end\{tabular\*\}',p.read_text(),re.S).group()
for f in ['sustained_results.tex','paired_regional_results.tex']:
 assert extract(APP/'tables'/f)==extract(OLD/'tables'/f),f
checks['B1B2TabularBodiesByteIdentical']=True
metrics=['PeakAmplitude','RiseTime_25_75_s_EFEligibleGeometric','DecayTime_75_25_s_EFEligibleGeometric','TauDecay_s']
reg=read(APP/'tables/regional_components.csv');results=read(R/'new_paired_regional_comparisons.csv')
for r in reg:assert r in results
assert len(reg)==24
tex=(APP/'tables/regional_components.tex').read_text()
pattern=r'\\shortstack\{\$([\d.]+)\$\\\\\$\[([\d.]+), ([\d.]+)\]\$\\\\\$p=([\d.]+);\\ (\d+)/(\d+)\$\}'
expected=[]
fmt=lambda x:f'{float(x):.3f}'
pfmt=lambda x:str(Decimal(x).quantize(Decimal('.001'),rounding=ROUND_HALF_UP))
for zt in [3,8,15]:
 for cond in ['Control','Epileptic']:
  for m in metrics:
   q=next(r for r in reg if int(float(r['ZT']))==zt and r['Condition']==cond and r['Metric']==m)
   expected.append((fmt(q['Ratio']),fmt(q['RatioCI95Low']),fmt(q['RatioCI95High']),pfmt(q['AdjustedP']),str(int(float(q['N_VH_greater_DH']))),str(int(float(q['NPairedAnimals'])))))
actual=re.findall(pattern,tex);assert len(actual)==24 and actual==expected
checks['B3DisplayedNumericFields']=24*6
states=read(APP/'tables/state_contrasts.csv');rs=read(R/'state_comparisons_with_superiority.csv')
assert len(states)==8
for r in states:assert r in rs
tex=(APP/'tables/state_contrasts.tex').read_text();expected=[]
for region in ['DH','VH']:
 for m in metrics:
  r=next(z for z in states if z['Region']==region and z['Metric']==m)
  expected.append((str(int(float(r['N_A']))),str(int(float(r['N_B']))),fmt(r['Ratio']),fmt(r['RatioCI95Low']),fmt(r['RatioCI95High']),fmt(r['ProbabilitySuperiority']),fmt(r['POS_CI95Low']),fmt(r['POS_CI95High']),pfmt(r['AdjustedP'])))
pattern=r' & (\d+)/(\d+) & \\shortstack\{\$([\d.]+)\$\\\\\$\[([\d.]+), ([\d.]+)\]\$\} & \\shortstack\{\$([\d.]+)\$\\\\\$\[([\d.]+), ([\d.]+)\]\$\} & ([\d.]+)'
actual=re.findall(pattern,tex);assert len(actual)==8 and actual==expected
checks['B4DisplayedNumericFields']=8*9
old=(OLD/'appendix_b.tex').read_text();current=(APP/'appendix_b.tex').read_text()
# Newlyaddedreadertextonly; existingwords elsewhere are preserved rather than rewritten.
added=[]
for line in difflib.unified_diff(old.splitlines(),current.splitlines(),n=0):
 if line.startswith('+') and not line.startswith('+++') and not line[1:].lstrip().startswith('%'):added.append(line[1:])
added += [(APP/'tables/regional_components.tex').read_text(),(APP/'tables/state_contrasts.tex').read_text()]
words=['source','endpoint','scenario','operator','ray','lane','frozen','saved','archived','hash','ledger','branch','pipeline','token','ruler']
violations={w:re.findall(r'\b'+w+r'\b','\n'.join(added),re.I) for w in words};violations={k:v for k,v in violations.items() if v}
assert not violations,violations
checks['BannedWordsInNewReaderText']=violations
labels=lambda s:set(re.findall(r'\\label\{([^}]+)\}',s))
assert labels(old)<=labels(current)
# Existing table/figure labels survive in separate inputs.
alltex=current+'\n'+'\n'.join(p.read_text() for p in (APP/'tables').glob('*.tex'))
alllabels=labels(alltex)
assert {'tab:appB-regional-components','tab:appB-state-contrasts','tab:appB-regional','tab:appB-sustained','fig:appB-waveforms'}<=alllabels
assert r'\AppendixBRef{Section~\ref{ch3:tissue} and Table~\ref{tab:ch3-tissue}}{Section~3.4 and Table~3.2 of the thesis}' in current
assert '\\documentclass' not in current and '\\begin{document}' not in current
assert all('\\providecommand{\\'+m+'}' in current for m in ['AppendixBRef','AppendixBPath','AppendixBKunit'])
keys=set()
for x in re.findall(r'\\(?:parencite|textcite|cite)\{([^}]+)\}',current):keys.update(x.split(','))
assert keys<={'abubakar2026thesis','kiani2026','efron1979','ernst2004','holm1979','benjamini1995'}
checks['Citations']=sorted(keys);checks['OldLabelsPreserved']=True;checks['ImportableBodyAndMacros']=True
aux=(APP/'working/latex-build-directional/main.aux').read_text()
for label,value in [('eq:appB-reference','B.5'),('tab:appB-regional-components','B.3'),('tab:appB-state-contrasts','B.4')]:
 assert '\\newlabel{'+label+'}{{'+value+'}' in aux
log=(APP/'working/latex-build-directional/main.log').read_text()
assert not re.search(r'(?:Reference|Citation) .+ undefined|There were undefined references|multiply defined|Overfull \\hbox',log)
checks['InternalCrossReferencesAndCitationsResolved']=True
checks['FloatPagesVisuallyInspected']=[7,8,10]
checks['VisualFindings']='No clipping, overlaps, illegible numbers, broken glyphs or split table rows on inspected pages. Dedicated B.3 float page has generous white space but is readable and intact.'
checks['Passed']=True
(HERE/'review/final_typesetting_qa.json').write_text(json.dumps(checks,indent=2)+'\n')
print(json.dumps(checks,indent=2))
