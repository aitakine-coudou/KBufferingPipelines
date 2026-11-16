"""Typeset copied accepted paired contrasts; no fitting, tests or resampling."""
import csv
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

folder = Path(__file__).resolve().parent
rows = list(csv.DictReader((folder/'paired_regional_results.csv').open()))
assert len(rows) == 6
p_text = lambda x: str(Decimal(x).quantize(Decimal('.001'), rounding=ROUND_HALF_UP))
lines = [
    r'\begin{table}[tbp]', r'\centering',
    r'\caption[Paired regional comparisons]{Paired VH--DH comparisons for 10\,Hz, 30\,s, with biological pair count $n$. C: Control; P: pilocarpine. EF is the geometric VH/DH ratio; direct recovery is the mean VH-minus-DH difference in seconds. Brackets give pointwise 95\% animal-bootstrap intervals. Adjusted $p_{\mathrm H}$ (Holm) and $p_{\mathrm{BH}}$ (Benjamini--Hochberg) use the declared families. None passes its correction. These intervals are not adjusted or exact inversions of the sign-flip tests. Direct $t_{1/e}$ is a crossing time measured without fitting; it is not the monoexponential decay constant $\tau$ reported by Kiani et al.\ (2026). Fitted $\tau$ is reported in Table~\ref{tab:appB-regional-components}.}',
    r'\label{tab:appB-regional}', r'\small',
    r'\setlength{\tabcolsep}{3pt}', r'\renewcommand{\arraystretch}{1.15}',
    r'\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}lccrcr@{}}',
    r'\toprule',
    r'ZT/group & $n$ & EF VH/DH & $p_{\mathrm H}$ & $\Delta t_{1/e}$ (s) & $p_{\mathrm{BH}}$ \\',
    r'\midrule',
]
for row in rows:
    label = row['ZT']+'/'+('C' if row['Condition']=='Control' else 'P')
    hi = float(row['EF_RatioCI95High'])
    hi_text = f'{hi:.4f}' if 0 < hi-1 < .0005 else f'{hi:.3f}'
    ef = (rf"\shortstack{{${float(row['EF_VH_over_DH']):.3f}$\\"
          rf"$[{float(row['EF_RatioCI95Low']):.3f}, {hi_text}]$}}")
    recovery = (rf"\shortstack{{${float(row['T1e_VH_minus_DH_s']):.3f}$\\"
                rf"$[{float(row['T1e_CI95Low']):.3f}, {float(row['T1e_CI95High']):.3f}]$}}")
    lines.append(' & '.join([label, row['NPairedAnimals'], ef,
        p_text(row['EF_HolmP']), recovery,
        p_text(row['T1e_BHP'])])+r' \\')
    lines.append(r'\addlinespace[3pt]')
lines += [r'\bottomrule', r'\end{tabular*}', r'\end{table}']
(folder/'paired_regional_results.tex').write_text('\n'.join(lines)+'\n')
print('Six copied paired strata formatted; no numerical inference recalculated.')
