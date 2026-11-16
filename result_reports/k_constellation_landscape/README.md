# Potassium-feature constellations and load-response atlas

## Read / view first

- `K_Constellation_Landscape_Report.pdf`: methods, main numerical findings and selected figure pages.
- `K_Constellation_Explorer.html`: offline rotatable parameter projection linked to the five-load feature strips and response curves. Open locally in a browser. It embeds its data and plotting library; no internet is needed. Where WebGL is unavailable it supplies a rotatable SVG projection using the azimuth/elevation sliders.
- `Four_Model_3D_Constellations.pdf`: the requested three 3-D maps for D1, D2, D3 and V1.
- `Twenty_Model_3D_Constellations.pdf`: the same three maps for the complete CONTROL-qualified panel.
- `Twenty_Model_Load_Response_Maps.pdf`: the more legible fixed-order comparison recommended for the manuscript.
- `K_Constellation_Supplement.pdf`: response curves, extraction/QC, model-version differences and sustained-source comparisons.

The manuscript and upstream pipeline outputs were not modified.

## What is being compared

The intrinsic parameters stay fixed. The plotted coordinates are signed gate midpoint T50, log10 Kir coefficient and log10(alpha1/alpha2). Both conversion coefficients use the runtime factor SIGMA/(wa*F), so their ratio equals **gt/gs**, not gs/gt. Values are computed from the primitive fields actually read by the supplied runtime rather than old cached effective fields.

T50 can be negative, so its axis is linear. Kir is shown in the supplied native coefficient units. The conversion ratio is a model-normalization ratio, not an independently measured local/spatial flux ratio. Absolute conversion, effective gap permeability, gate slope, geometry, leak and reference voltage also vary across these model cells.

The three-dimensional plots are projections of twenty existing implementations. **There is no interpolated surface and no one-parameter-at-a-time intervention.** Each coloured dot has one fixed position; the five feature-coloured squares are screen annotations linked to it, not displaced parameter points.

D1/D2/D3/V1 retain their identifiers from the preceding analyses. D4-D12 and V2-V8 name the remaining cells deterministically by original source ID. The full crosswalk is `outputs/parameter_coordinates.csv`.

The four selected examples have joint pharmacological support in the preceding work. All twenty are CONTROL-qualified model astrocytes; this atlas does not claim that the other sixteen passed the same combined-drug test.

## Matched-input numerical design

All twenty were evaluated with the preceding unchanged model and protocol wrapper:

- B = 5, 10, 15, 20, 25 mM.
- Finite input: 30 s on, then 150 s after offset, following 20 s of preparation.
- Finite-input exchange epsilon = 0.003, 0.03, 0.1 or 1 per second.
- Separate sustained-input branch: the same B values, epsilon = 0.003 or 1 per second, source on throughout the 180-s observation.
- Cumulative lambda=0 and generic memory=7,200 s.
- A matched no-load reference at each epsilon/version/model.

This gives 1,360 records: 800 finite challenges, 400 sustained challenges and 160 no-load references. The previous four-model archive supplied 272 records unchanged. The other sixteen required 1,088 new matched-input runs. No intrinsic re-fitting or source selection was performed. All records reached the common horizon without a screening event.

Eight separate tighter Radau runs check newly added examples; these are not counted as new independent model implementations.

Default printed comparisons use the finite input, epsilon=0.1/s and cumulative formulation. The five epsilon*B values are then 0.5, 1, 1.5, 2 and 2.5 mM/s. At epsilon=1/s, the same B values instead give 5-25 mM/s. **epsilon*B is the source coefficient; the actual net reservoir term is epsilon*(B-Ko).** The explicitly prescribed excess source relative to the 4.8-mM reference is epsilon*(B-4.8).

A shared initial state plus a 20-s preparation does not produce identical, verified steady baselines in every model. Baselines and matched no-load drift remain in the exports. These are controlled model-input comparisons, not fits to tissue potassium or a recreation of the five heterogeneous experimental protocols in the new handoff.

## Feature definitions and missingness

The three requested quantities are:

1. `Ko_peak_mM`: absolute maximum during the 180-s post-onset observation. `evoked_amplitude_mM` is separately the increment above the mean baseline from -5 to 0 s.
2. `Ko_end_mM`: the value at exactly 180 s after onset. It is not called a restored baseline or an equilibrium. The last-10-s mean, endpoint-minus-baseline and endpoint-minus-no-load are also exported.
3. `Tau_decay_s`: the previous explicitly declared **log-linear fit of excess K over the 75-25% decay interval**, provided that the full interval is observed after stimulus offset. The unchanged raw estimate is `fit_tau_raw_s` / `tau_logfit_75_25_s`.

`tau_fit_R2` is retained. A dagger/slash marks R2<0.90 as an added reporting warning; it does not remove that numerical estimate or change model acceptance. A missing post-stimulus interval, a descent during input or an uninterrupted source is shown as grey/crossed, not zero. This leaves 82 usable post-stimulus tau descriptors in the 100 primary model/load records; five are flagged for log-fit R2<0.90.

The direct `t1e_s` is separately measured from peak to the crossing at baseline+A/e. It is available in 87 primary records. Tau and t1/e can rank the same cells differently, which is one reason the supplied population handoff treats tau as secondary. `Clearance90_10_mM_per_s`, EF and log EF are also preserved where their events exist.

No healthy reference was retrained on model data. Resilience/vulnerability and the exact empirical EF-versus-relative-peak robustness statistic are **not** inferred here: the required reference model, animal-level outputs and 2.5-Hz reference protocol mapping are not supplied.

## Clustering: an illustration, not phenotype discovery

One parameter-based row order is fixed for all primary feature heatmaps. It is obtained by Ward clustering of standardized [T50, log10(gKir), log10(gt/gs)]. Among k=2..5 with no singleton group, the maximum silhouette occurs at k=2. A median/IQR scaling sensitivity is provided. Regional labels and K features were not used to create this order, but the source-construction procedure already selected regional mechanisms; this is not independent regional validation.

A separate response-order comparison uses peak, endpoint and direct t1/e at B=10,15,20,25: twelve complete coordinates, standardized by column. No missing tau is imputed. Its exploratory best cut is at the upper tested k=5 boundary; do not call this an established count of biological classes. Parameter and response groupings are not one-to-one. All cut scores, memberships and pair distances are provided.

## Reproduce the plots without numerical integration

From the extracted directory:

```bash
python -m pip install -r requirements.txt
python analysis/plot_landscape.py
python analysis/build_interactive.py
python analysis/build_report.py
python -m pytest -q tests
```

These reporting commands consume included tables and figures only. The lightweight bundle omits the large trace cache; the full trajectory ZIP is separate. `analyse_landscape.py` needs those traces; it is not required to redraw the figures.

## Optional numerical reconstruction

`analysis/run_landscape.py` uses the archived model and prior wrapper under `inputs/K_dynamics_protocol_comparison/`, with the twenty-source registry. Running it explicitly integrates missing records; it reuses existing matching cached files when available:

```bash
python analysis/run_landscape.py --workers 4
python analysis/analyse_landscape.py
python analysis/validate_numerics.py
```

Keep the provided archived tables or use a separate copy when reproducing a run. With the separate trajectory ZIP, extract its contents into the same parent directory to restore the recorded `cache/` and `outputs/new_trajectories/` paths. No workstation-specific path, Google Drive access or manuscript installation is required.

## Main source documents

`inputs/pipline2_handoff_for_pipline1.md` is a byte-preserved copy of the new operational contract. The raw file uses literal escaped newlines. The handoff now names the five experimental protocols explicitly; this supersedes the earlier statement that their duration catalogue was unavailable. These protocols change duration and sometimes total nominal pulse count, so five bath levels are not assigned one-to-one to them.

The unchanged previous runtime, model registry, protocol wrapper and extractor are included with SHA-256 hashes in `INPUT_MANIFEST.csv`. Historical derived fields are preserved in source tables; the new coordinate export identifies the primitive-runtime quantities used for plotting.
