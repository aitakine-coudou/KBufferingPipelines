# Figure B.1 export and checks

New thesis figure only; no raw data, accepted output, filtering, feature definition or statistical analysis was changed. The export uses the accepted processed display arrays rather than cache-only traces or source-state illustrations.

- Vector asset: `figures/figure_b1.pdf`; preview: `figures/figure_b1.png`.
- Native size: 5.65 × 4.8 inches (143.51 × 121.92 mm). Tick/legend text is 7 pt; axis labels 8 pt. No PDF raster image XObjects; all 98 plotted curves are vector paths. PDF rendered with Poppler and individually inspected: no cropped titles, labels, legends or traces.
- All 86 accepted animal-region curves are preserved, with 1,601 time points each. All 12 accepted group means are copied, not recomputed for plotting. Exact independent comparisons cover 137,686 animal-response coordinates, their time coordinates, and 19,212 mean-response coordinates. All copies and panel animal IDs/counts match. Independent arithmetic consistency of the accepted means has maximum absolute error 0.
- Three used original files match their accepted `DELIVERY_SHA256.json` hashes: `WAVEFORM_ANIMAL_CURVES.npz`, `WAVEFORM_GROUP_CENTERS.csv`, `WAVEFORM_PANEL_ACTUAL_N.csv`. Only their HistoricalAppliedK subset is bundled. Original group-table numeric strings are retained in `group_centers.csv`; NPZ values are exact copies.
- Control DH/VH n: ZT3 7/7; ZT8 8/8; ZT15 5/5. Pilocarpine DH/VH n: ZT3 5/6; ZT8 8/7; ZT15 10/10. These are animal-region waveform counts, not a universal n for every scalar metric.
- The 0–30 s train is shaded. All points in the accepted −10 to150 s display window are plotted without an additional filter or resampling. All panels use common vertical limits of −3 to 9 u_K. The actual minimum and maximum across all animal and accepted mean responses are −1.9431491099117975 and 8.189969885445791, strictly inside those limits. Negative responses remain visible; neither clipping nor response normalization is applied.
- Control ZT15 contains six included animals. The five-animal count in each displayed historical regional response arises because 240325 has no admitted historical 10Hz30 waveform: both repeats in each region have an unresolved recorded processing state. Its supported voltage measurements and cohort membership remain intact. Accepted release evidence identifies an unresolved runtime-dependent Smooth60 kernel; no new reconstruction was attempted.
- Thin lines are accepted animal technical means; thick lines are accepted equal-animal arithmetic means. No CI bands are introduced. Units are relabelled u_K = hKU with exactly unchanged numerical values, without physical-mM admission. Metrics are not estimated from the displayed group means.

## Reproduce/check

From any working directory with NumPy/Matplotlib installed:

```
python figure_source/plot_figure_b1.py
python figure_source/validate_figure_b1.py
```

The plotting script resolves all inputs relative to its own location and writes only the new local figures and coordinate-check JSON. For an independent comparison against the original accepted source files, also pass `--accepted-run PATH` to the validator. `FIGURE_B1_NUMERICAL_VALIDATION.json` records that source comparison as executed. A caption candidate is in `figure_b1_caption.txt`; final thesis body/source-map integration is owned separately.
