# Stage 3.3 Results, Methods and complete available-data figure atlas

## Deliverables and scope

This source bundle contains a 49-page Results/Methods report in the format of the supplied prior LaTeX reports, a 252-page standalone atlas, and **405 newly generated plots**, each in PNG, vector PDF and SVG. The editable LaTeX source, plotting code, numerical evidence, machine-readable figure manifest, source/candidate aliases, and missing-input register are included.

The report contains **18 Results sections, 18 Methods sections, and 16 numbered main-text figures**. Each Results section explains its scientific question, source products/calculations, figure interpretation and conclusion. The standalone atlas contains all 405 individual panels, including complete source- and candidate-level details.

**What these are results of:** the supplied `stage337_acceptance_signature.zip`, including retrospectively rescored Stage-3.3.5 convergence and Stage-3.3.6 pilot/old-point/ray predictions. Combined BARIUM rows are **simultaneous MFA+Ba operator predictions**, not a locked sequential experiment.

**What is not available here:** all-candidate enrichment/attrition, raw stimulation grids, manifold/interpolation tables, proposal-prior records, new-Mac full voltage replays, locked sequential MFA→MFA+Ba results, and Stage-3.3.8 final-search results. Their absence is explicitly recorded in `analysis_availability.csv`. Missing analyses are never displayed as zero successes or assumed passes.

The original 420 supplied QC PNG snapshots are preserved in the separate `Stage33_Original_QC_Snapshots.zip`, not counted as newly calculated plots or rerun simulations.

## Start reading

- `Stage33_Results_Methods.pdf`: main scientific report.
- `Stage33_Figure_Atlas.pdf`: complete new atlas, with sources and captions.
- `gallery.html`: local browser index; click any panel for its vector PDF.
- `figure_manifest.csv`: one record for every new panel.
- `tables/source_aliases.csv` and `tables/candidate_aliases.csv`: compact labels mapped to full identifiers.
- `tables/evidence_register.csv`: saved numerical sources and hashes.
- `analysis_availability.csv`: available/missing status by analysis.
- `TEST_REPORT.md`: what the reporting tests do and do not validate.

## Preserved scientific decisions

Expected-region kinetic acceptance remains a pass when the response also lies in the other regional envelope. Strict and empirical-CV criteria are separate: empirical radii are not universally larger. Whole-source 6/6 coverage is distinct from 5/6 or 4/6 partial coverage. Peak-depolarization **loading-slope change**, not temporal rise slope, is the only primary profile signature. DH change, VH change and their difference are reported together. Classifier evidence is descriptive/secondary; it cannot re-rank primary matches. The discarded model secondary-signature machinery is not repaired or reactivated.

Experimental CONTROL/drug files are independent groups; no paired experimental treatment response is invented. A named two-file DH-CONTROL sensitivity is exploratory and age labels remain unconfirmed. Model and experimental sample sizes are not interchangeable. Predictions of extracellular K and latent mechanism quantities are not independently measured cell-level validation.

## Reproduce the archived 405-panel figure set

No installation into the pipeline is required. Run this package from its own directory; do not copy it over `stage33/`, `stage337/` or `stage338/`.

```bash
cd "$HOME/Downloads/stage33_results_methods_source"

python -m pytest -q tests/test_reporting_contract.py

python scripts/plot_stage33_complete.py \
  --stage337 inputs/stage337 \
  --output . \
  --experimental-traces inputs/earlier_experimental_traces_35cells.csv.gz \
  --trace-metadata inputs/earlier_trace_metadata.csv \
  --source-detail

python scripts/plot_age_subset_descriptive.py \
  --experimental inputs/stage337/experimental_cells.csv.gz \
  --output . \
  --dh-control-ids 4_DH_1 4_DH_2

python scripts/build_stage33_report.py

python -m pytest -q tests/test_reporting_contract.py
```

Expected reporting tests: **10 passed**. The main plotter produces 402 panels; the separately labeled experimental subset analysis appends three, giving 405. The age command above deliberately does not assert that the two file IDs have been confirmed against laboratory age records.

The main pipeline/ODE is never imported by the plotters. These commands may overwrite this **report package's own outputs**, but not the archived pipeline inputs. Do not run the plotters and report builder concurrently: a report must use a completed figure manifest.

The previous 35-cell experimental trace snapshot is deliberately separate from the 37-cell feature analysis. Two DH CONTROL traces are absent in that snapshot. Its own original cell labels, baseline and onset metadata are used; later cell labels are not guessed or substituted.

The saved report prose is a fixed scientific interpretation of the archived snapshot. The build script regenerates the document layout and tables, not new scientific conclusions. Do not rebuild this prose against a later, changed result tree without reviewing and updating `report/report_body.tex`.

## Dependencies

The plotters use Python 3, numpy, pandas, matplotlib, scipy, statsmodels and patsy. Report/atlas building also uses reportlab and Pillow; tests use pytest. Do not upgrade a working pipeline environment merely to remove deprecation warnings.

XeLaTeX is required to compile the main report. The source follows the earlier reports and uses Noto Serif, Lato and DejaVu Sans Mono by font name. Font files are not distributed. The compiled PDFs are already included.

To build the atlas and editable LaTeX source without compiling the main PDF:

```bash
python scripts/build_stage33_report.py --no-latex
```

PNG pixels, font rendering and PDF metadata can vary across operating systems and library versions. Numerical source tables and derived measures are the reproducibility target; fresh figure hashes are written into the generated manifest.

## Plot the actual latest workstation results without resimulation

Set the real result location, leaving HOME and your account unchanged:

```bash
STAGE33="/Users/aitakinezzati/Documents/GPT_iNTRO_REVISIONS/1st_article_review/Results_figures/final_pipeline/test_pipline/results/complete_data_top300_stage33_final_gate_aware_confirmation"

REPORT_OUT="$HOME/Downloads/Stage33_Local_Figures"

python scripts/plot_stage33_complete.py \
  --stage337 "$STAGE33/stage337_acceptance_signature" \
  --stage33-root "$STAGE33" \
  --trace-root "$STAGE33/stage337_acceptance_signature/trace_overlay_v3372" \
  --output "$REPORT_OUT" \
  --source-detail
```

Use the exact saved trajectory root if your configuration placed `trace_overlay_v3372` elsewhere. The program only reads saved `model_trajectories.csv.gz` files; it never generates new ODE traces. It writes a manifest and absence audit, so a wrong or missing root cannot silently turn into a successful replay claim.

Optional upstream adapters:

```bash
python scripts/plot_stage33_optional_upstream.py \
  --stage33 "$STAGE33" \
  --output "$REPORT_OUT"
```

These adapters cover known qualification, recruitment, manifold, prior, classifier and robustness table schemas. They were not integration-validated against the absent latest upstream tables. Ambiguous files or unexpected columns require schema review; there is no generic substitute plot. The reporting tests bundled here validate the archived snapshot, not unknown future outputs.

For actual Stage338 results, add `--stage338-root "/exact/path/to/stage338_final_search"` to the main plotting command. Sequential curves are produced only for recognized, supplied result schemas. Simultaneous BARIUM rows are never silently used as sequential evidence.

## Collect the missing evidence for the complete sequential report

This read-only collector includes tables, summaries, provenance, and optionally stored trajectories while skipping heavyweight ODE checkpoints/caches. It writes a new ZIP outside your result and code directories. It does not run analysis or change the pipeline.

```bash
PROJECT="/Users/tng/Documents/GPT_iNTRO_REVISIONS/1st_article_review/Results_figures/final_pipeline/test_pipline/astrocyte_complete_data_operator_validation"

python scripts/collect_stage33_report_inputs.py \
  --stage33 "$STAGE33" \
  --pipeline "$PROJECT/pipeline" \
  --include-trajectories \
  --max-file-mb 128 \
  --output "$HOME/Downloads/stage33_reporting_inputs_latest.zip"
```

Add `--stage338 "/exact/path/to/stage338_final_search"` only when that result directory exists. Review the ZIP's `collection_manifest.json`: every included or size-limited file is recorded. There is no need to upload millions of individual raw screen checkpoints for aggregate figures.

The completed sequential report needs the actual locked MFA mapping, incremental Kir factors, source/current outcomes, replay checks, and any basin/confirmation summaries. A successful software installation or a method definition cannot supply those results.
