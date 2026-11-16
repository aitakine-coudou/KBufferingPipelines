# Complete astrocyte pipeline — archived Results and Methods draft

## Deliverables

- `Full_Pipeline_Results_Methods_Archived_Draft.pdf`: integrated draft through the completed Stage-3.3.9.1 conditional barium branch.
- `Completion_Figure_Supplement.pdf`: 38 new figures, including twenty saved six-current CONTROL Vm/Ko plates.
- `report/main.tex` and `report/sections/`: editable, modular LaTeX manuscript.
- `figures/early/` and `figures/stage33/`: selected figures retained from the earlier reports.
- `figures/new/`: new figures in PDF, PNG and SVG.
- `inputs/`: immutable copies of the archived records actually used.
- `tables/`: original tabular sources plus new, table-derived plotting data.
- `provenance/drive_source_register.csv`: Drive IDs, source URLs, versions/scopes, file sizes and SHA-256 values for 31 retrieved completion files.
- `provenance/numerical_result_register.csv`: major number-to-source map for later result replacement.
- `provenance/new_figure_manifest.csv`: title, caption, source and hash for each new plot.
- `references/`: prior report LaTeX sources used as the drafting basis.

## Scope

This is the requested first complete **archived-results article draft**, not a numerical revalidation report. No ODE calculations are performed, no code defects are repaired, and no corrected rerun is mixed into the original numerical outcomes.

Stage 3.3.8 is reported as the completed forty-point reachability audit and its recorded stopping decision. Planned heavy-screen/basin stages are not presented as executed science. Stage 3.3.9 is the completed *conditional endpoint* experiment: first-layer MFA eligibility is frozen before incremental Kir reduction. It is not represented as passing the stronger prior peak-transformation gate.

The seven original kinetic covariance features are preserved. The discontinued secondary model-signature fitting is not restarted. Descriptive experimental age-subset figures remain non-gating, and the laboratory age-to-file mapping is not asserted as confirmed.

## Rebuild

Work in the extracted report directory. This is **not a pipeline overlay**: do not copy these files over your pipeline package.

Required for plotting: Python, numpy, pandas, matplotlib.
Required for the tests: pytest.
Required for PDFs: XeLaTeX with the packages in `report/preamble.tex` and installed Noto Serif, Lato and DejaVu Sans Mono fonts. Font files are not distributed.

Run:

```bash
python -m pytest -q tests/test_reporting_snapshot.py
python scripts/plot_archived_completion.py
python scripts/build_report.py --skip-figures
```

Alternatively, regenerate both plots and PDFs in one command:

```bash
python scripts/build_report.py
```

The plot script reads the bundled saved tables and trajectories and writes descriptive aggregates. It does not execute the archived analysis code stored in `inputs/stage339/`.

The manuscript sections are authored text. Rebuilding regenerates typesetting and existing data-derived figures; it does not automatically rewrite interpretations for a different dataset.

## Where to start reading

1. Abstract and Chapter 1: complete scientific logic and the difference between measured, inferred and conditional claims.
2. Chapter 2: experimental foundation, structural ensemble, identifiability, source completion and original shared operators.
3. Chapter 3: whole-cell qualification, manifold, proposal prior, endpoint/profile contrast and age-composition nuance.
4. Chapter 4: actual reachability stop and completed conditional MFA-to-barium results.
5. Chapters 5–6: full Methods.
6. Chapter 7: integrated article-level interpretation.
7. Appendices: notation, exact scenario IDs and the replacement map for the later corrected-results draft.

## Corrected-results replacement

Retain this archived edition unchanged. For the next draft, create a new edition with a new input register; replace the relevant figures, tables, numeric statements and dependent conclusions together. Do not reuse the old conclusion as a constraint on new results. Keep conditional and original-panel denominators distinct and preserve first-layer/second-layer distinctions.

All upstream source and result files used in this edition remain byte-identical to the registered copies. Reporting checks do not certify the biological ODE or its numerical integration.
