# Reporting validation — final snapshot

**Scope:** this validates the reporting reconstruction, not a new biological ODE implementation or unprovided workstation results.

## Executed checks

`python -m pytest -q tests/test_reporting_contract.py` — **10 passed**.

The tests verify: 20 unique retained sources and their six-current profile structure; 37 experimental files and 222 cell-current observations; non-nested strict/CV radii; all 1,080 source/candidate coverage counts against the 6,480 underlying rows; all 66 finalist peak-change contrasts against the saved candidate registry; preservation of negative leader and partial-alternative statuses; explicit absence of sequential results; existence, provenance and PNG hashes of all 405 plots in three formats; exposure of derived source-metadata discrepancies; and unconfirmed age labels in the exploratory named-subset analysis.

All five report/plot/collection scripts compile. The main plotter, named-subset reanalysis, atlas build and XeLaTeX report build were executed on the supplied archive. The original 420 QC images are copied without recalculation and checked against the original supplied manifest.

The final report compiled with three XeLaTeX passes. Main report: **49 pages**. Atlas: **252 pages**. The final LaTeX log contains no missing-character or overfull-box warnings. Representative cover, Results, Methods, evidence-register, and atlas pages were rasterized and visually reviewed. PNG/PDF/SVG output labels and legends were inspected.

## Scientific and computational limitations

- No ODE integration was run for this reporting task.
- Source structural qualification is read from the retained source records, not independently rerun.
- No full-cell membrane trace was synthesized from kinetic-feature summaries.
- The experimental time-series illustration uses the clearly identified earlier 35-file snapshot; primary feature analysis uses the supplied 37-file table.
- No locked sequential MFA→MFA+Ba or Stage338 heavy-search output was present; no outcome is assigned to it.
- The secondary model-signature machinery remains retired. All-feature subset heatmaps are explicitly exploratory experimental descriptions, never replacement selection gates.
- The named two-file DH CONTROL subset is not asserted to have laboratory-confirmed ages.
- Optional adapters for unavailable upstream tables require schema review when those tables are supplied; their availability is not claimed as an actual completed figure result.
- The body text is a scientific interpretation of a fixed snapshot. Updating figures from new data does not automatically update conclusions.

Exact library versions are recorded in `report_environment.json`. The numerical inputs and current figure outputs have separate provenance/hash records.
