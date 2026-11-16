"""Typeset accepted values; no scientific analysis or recalculated inference."""
from pathlib import Path
import csv

folder = Path(__file__).resolve().parent
rows = list(csv.DictReader((folder / 'essential_sustained_results.csv').open()))
assert len(rows) == 12
lines = [
    r'\begin{table}[tbp]',
    r'\centering',
    r'\caption[Sustained-response comparisons]{Sustained 10-Hz, 30-s responses. EF effects are pilocarpine/Control ratios of geometric means; direct $t_{1/e}$ effects are pilocarpine-minus-Control arithmetic-mean differences in seconds. Biological $n$ is Control/pilocarpine. Intervals are pointwise 95\% animal-bootstrap intervals. The adjusted $p$ uses the declared Holm family for EF and Benjamini--Hochberg family for direct recovery. No displayed comparison passes its correction.}',
    r'\label{tab:appB-sustained}',
    r'\small',
    r'\setlength{\tabcolsep}{4pt}',
    r'\renewcommand{\arraystretch}{1.12}',
    r'\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}llcrrr@{}}',
    r'\toprule',
    r'ZT/region & Endpoint & $n_{\mathrm C}/n_{\mathrm P}$ & Effect & 95\% interval & Adjusted $p$ \\',
    r'\midrule',
]
for i, row in enumerate(rows):
    assert row['Adjustment'] == ('HOLM' if i % 2 == 0 else 'BH_FDR')
    stratum = row['ZT'] + '/' + row['Region'] if i % 2 == 0 else ''
    metric = 'EF' if row['Endpoint'] == 'EF ratio' else r'$t_{1/e}$'
    effect = f"${float(row['Effect']):.3f}$"
    interval = f"$[{float(row['CI95Low']):.3f}, {float(row['CI95High']):.3f}]$"
    lines.append(' & '.join([stratum, metric, row['N_Control'] + '/' + row['N_Pilocarpine'],
                           effect, interval, f"{float(row['AdjustedP']):.3f}"]) + r' \\')
    if i % 2: lines.append(r'\addlinespace[2pt]')
lines += [r'\bottomrule', r'\end{tabular*}', r'\end{table}']
(folder / 'sustained_results.tex').write_text('\n'.join(lines) + '\n')
print('12 accepted rows formatted without changing numerical inputs.')
