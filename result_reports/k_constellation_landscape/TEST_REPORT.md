# Numerical and reporting checks

## Completed computation

The matched design contains 1,360 records: 800 finite inputs, 400 uninterrupted-source conditions and 160 no-load references. The twenty source identities and all their intrinsic primitive parameters are fixed. There are 272 reused records from the preceding four-model study and 1,088 new records for the other sixteen models. No model refit, upstream acceptance, regional tag or pharmacological selection was changed.

All 1,360 records completed the common 180-second observation without a screening-boundary event. Eight additional, tighter Radau replays of D4, D10, V6 and V8 (cumulative and generic versions) agree with the main LSODA calculations to a maximum extracellular-potassium difference of 4.355e-7 mM (rounded upward). The exact comparison is in `outputs/independent_solver_checks.csv`.

The stored extracellular and cellular concentration balances and physical-coordinate reconstruction were checked across every record. The previous model and extractor source files are copied unchanged and checked against `INPUT_MANIFEST.csv`.

## Automated tests

`python -m pytest -q tests` completed with **20 passed**.

Tests cover source hashes, runtime conversion ratios, signed/positive axis conventions, source identities and regional labels, complete input coverage, parameter preservation, missing/censored post-stimulus tau, unchanged raw fit values, separation of direct t1/e from fitted tau, finite-time endpoint definitions, selected historical numeric values, concentration balances, independent numerical replays, clustering scope, figure/source hashes, PDF page counts, offline-browser behaviour and preservation of the latest population handoff.

## Figure and application checks

There are **31 separate figure PDFs and PNGs**, assembled into:
- four-model 3-D atlas: 3 pages;
- twenty-model 3-D atlas: 3 pages;
- ordered load-response atlas: 7 pages;
- supplementary comparisons: 18 pages.

The scientific report is **10 pages**. Its text pages and figure pages were rendered and inspected. The 3-D ribbons use screen-space annotations with leader lines; the model points retain their actual projected coordinates. The figure files have a manifest with SHA-256 values.

The offline interactive viewer embeds both data and Plotly. Controls were exercised for four/twenty models, tau/endpoints, finite/sustained protocols, model version, loading and source selection. No JavaScript errors were recorded. The headless renderer did not provide WebGL, so the fully interactive SVG projection fallback was visually checked instead. The browser record is `BROWSER_CHECKS.json`; this does not assert that every browser or graphics driver was tested.

## Scientific scope

Numerical agreement is not experimental validation. Clusters are descriptive partitions of a selected twenty-model ensemble; no biological p-values, new healthy references, or inferred neuronal input mapping are produced. The new population handoff is an operational contract, not a supplied set of animal-level reference objects.

The previous scalar extractor was reused and its raw tau values retained. Additional reporting fields flag post-stimulus suitability and fit quality. The experimental extractor itself was not supplied, so byte-identical experimental processing is not claimed.
