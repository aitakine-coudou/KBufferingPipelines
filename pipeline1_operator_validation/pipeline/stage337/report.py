from __future__ import annotations

import json
from pathlib import Path
import pandas as pd
from .common import *


def texttable(d):
    return '```text\n'+d.to_string(index=False)+'\n```'


def report(cfg,root):
    results=[]
    summary=read(root/'review_summary.csv')
    targets=read(root/'experimental_signature_targets.csv')
    primary=targets.loc[targets.feature.eq(SIGNATURES[0])]
    lines=['# Stage 3.3.7 acceptance-first profile-signature review',
           '', '## Scope and evidence boundary',
           'This is a declared RETROSPECTIVE extension after inspecting earlier results. The same biological data were used upstream. No new independent biological validation is claimed.',
           '', 'Earlier source definitions, seven-feature covariance matrices, primary and predictive radii, and completed simulations were not overwritten.',
           'CONTROL, MFA and MFA+Ba experimental cells are independent groups. Six sweeps belong to one cell. Model sources are paired across simulated conditions, not experimentally paired cells.',
           '', '## Frozen primary target',
           'Peak depolarization is the primary signature. The three quantities are the DH condition change in sweep slope, the VH change, and their difference. All three must be compatible, avoiding cancellation of two incorrect region changes.',
           'Units are mV per sweep index (1–6). Divide by 25 for mV/nA. Bootstrap intervals are for population mean contrasts, not individual-cell prediction intervals.',
           texttable(primary[['contrast','component','estimate','bootstrap_ci_low','bootstrap_ci_high','supported_sign']]),
           '', '## Acceptance-first hypothesis results',
           'Strict and empirical predictive acceptance are parallel lanes. An endpoint accepted by both regions counts as expected-region success. No LDA/QDA margin, posterior, or exclusivity penalty is in the ranking.',
           'Whole-cell means 6/6 accepted currents for that source. 5/6 and 4/6 are explicitly partial profiles, not renamed full matches. Regional fractions are balanced after computing six-current coverage per source; simultaneous DH/VH success at one current is not required.',
           texttable(summary),
           'The signature_compatible_alternatives.csv table separately retains the strongest peak-compatible mapping in each dataset/condition/lane/hypothesis when one was found. A higher-coverage but signature-incompatible winner does not erase that alternative.',
           '', '## Search interpretation',
           'H0 enumerates identical sampled operator points. H1 pairs approximately collinear sampled points at the declared cosine cutoff; it is not an exact newly simulated common ray. H2/H3 use the declared acceptance-only prescreen pools. Failure in a truncated pool is not proof that no solution exists.',
           'No family, operator, or source is selected by an endpoint classifier. Source lineage and within-phenotype distance remain descriptive, not exclusion criteria.',
           '', '## Predictive-only visual review',
           'Feature figures show every current and every source of each shortlisted mapping, including failures. Shaded intervals are coordinate projections of 7-D ellipsoids, not joint acceptance bands. Missing kinetics are explicit. A reviewer must record PASS/REJECT with a reason for predictive-only and incomplete-feature cases; rejected sources remain in denominators. A full trace replay is separate and requires approval for new simulations. After sequential Barium, sequential-review writes the same feature QC and a separate manual-review template under sequential_qc/.',
           '', '## Correlated amplitude sensitivity',
           'Plateau level and stimulation-end depolarization are secondary. Missing plateau values are not filled from peak or other correlated variables. A three-feature bootstrap-shrinkage DD distance is reported as sensitivity. Finalist conditional GEE estimates retain the original feature-wise missing-row treatment; they do not replace the peak primary result.',
           '', '## Classifier layer',
           'Existing synchronized bootstrap classifier outputs are retained and joined by exact source/point/condition identifiers. An unavailable or ambiguous join is NOT_AVAILABLE, not success. LDA support is an additional candidate super-match only after acceptance and cohort signature compatibility; QDA agreement is recorded separately.',
           '', '## Barium reference',
           'The mechanistic mapping is the locked MFA transformation followed by incremental gKir reduction. The primary final-state contrast is CONTROL→MFA+Ba. MFA→MFA+Ba is secondary, including rise tau. A nonsignificant incremental amplitude effect is not proof of equivalence to zero; the observed interval is retained. Parameter composition is not a simulated longitudinal drug-administration trace.',
           '', '## Review gate',
           '**DO NOT automatically launch the old heavy search.** Review coverage, peak contrast compatibility, sensitivity disagreements, and visual QC before fixing the operator architecture and final search budget.', '']
    for filename,title in [('ray_source_LOSO_summary.csv','Fixed-ray source robustness'),
                            ('finalists_multivariate_signature_sensitivity.csv','Finalist multivariate sensitivity'),
                            ('sequential_TOTAL_CONTROL_to_BARIUM.csv','Sequential total-effect result'),
                            ('sequential_INCREMENTAL_MFA_to_BARIUM.csv','Sequential incremental-effect result')]:
        p=root/filename
        if p.exists():
            d=read(p);cols=[c for c in ['hypothesis','phenotype','lane','n_sources','held_6of6_fraction','mean_accepted_current_count',
                  'candidate_id','status','compatible','incremental_gki_factor','peak_delta_DH','peak_delta_VH','peak_delta_DH_minus_VH',
                  'peak_compatible','rise_tau_delta_DH_minus_VH','rise_tau_compatible','balanced_ge6'] if c in d]
            lines+=['## '+title,texttable(d[cols] if cols else d.head(30)), '']
    (root/'REVIEW_REPORT.md').write_text('\n'.join(lines))
    atomic_json({'stage':'report','status':'REVIEW_REQUIRED','primary_scoring':'acceptance_then_peak_signature',
                 'new_heavy_search_approved':False,'path':str(root/'REVIEW_REPORT.md')},root/'review_gate.json')
    return {'stage':'report','status':'REVIEW_REQUIRED','report':str(root/'REVIEW_REPORT.md')}
