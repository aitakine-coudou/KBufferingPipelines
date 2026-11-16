# Figure B.1: bounded display revision, 20 October 2026

The figure now uses common vertical limits of **−3 to 9 u_K** across all six panels. The accepted response extrema are **−1.9431491099117975** and **8.189969885445791**, so every point lies strictly inside the displayed range, including negative excursions. The operation changes display limits only; it does not normalize, clip, smooth, extract features or recompute statistical results.

The previously delivered PDF and PNG remain preserved in `working/pre_final_revision_20261020/figures/`. A side-by-side preview is `figure_b1_old_vs_common_scale.png` in this directory. The current vector PDF was rendered with Poppler and visually inspected. All panel labels, legends, ticks and trajectories remain visible; the PDF contains no raster image XObjects.

## Exact data-preservation checks

All three packaged input files are byte-identical to their copies in the previous delivered ZIP. All 137,686 animal-response values and corresponding time coordinates match the accepted original NPZ exactly. All 19,212 accepted mean-response values and their time coordinates are byte/array-identical to the previous delivered bundle. All 98 plotted-curve records (86 animal curves, 12 group means), animal IDs and biological counts are unchanged. Input hashes in `processed_inputs_manifest.json` remain unchanged; only its display-scale metadata was revised. Full machine-readable evidence and old/new figure hashes are in `FIGURE_B1_FINAL_REVISION_CHECKS.json`.

## Why Control ZT15 shows five animals per regional curve

The authoritative cohort includes **six Control ZT15 animals**. The missing historical-domain contributor is **Control_ZT15_240325**, for both DH and VH. The accepted `WAVEFORM_TRIAL_LEDGER.csv` contains its four 10Hz30 rows (two repeats per region), each with `MeasurementEligible=False`, `Plotted=False`, `SOURCE_STATE_UNRESOLVED` and `MISMATCH_RECORDED_STATE`. The accepted panel counts list the other five animal identities.

The accepted release report (`handover/PIPELINE2_R9_SCIENTIFIC_ACCEPTANCE_RELEASE.md`, line 128) explains that the source identities and voltage waveforms are supported, while the saved historical potassium waveforms could not be reproduced within the unchanged tolerance because the runtime-dependent Smooth60 default kernel is unspecified. All 16 historical outputs remain ineligible. This does **not** remove the animal from the cohort or discard its supported voltage measurements. No raw recording was opened and no reconstruction was restarted for this revision.

## Changed files

- `figure_source/plot_figure_b1.py`: one padded, rounded global range using all animal and group response coordinates; explicit no-clipping assertions; common range recorded in display checks.
- `figure_source/PLOTTED_COORDINATE_CHECKS.json`: display metadata and unchanged exact-coordinate records.
- `figure_source/processed_inputs_manifest.json`: common-scale metadata only; source/data hashes unchanged.
- `figure_source/figure_b1_caption.txt`: shared-scale and Control ZT15 explanation.
- `figure_source/FIGURE_B1_EXPORT_REPORT.md`: current shared-scale documentation and missingness explanation.
- `figures/figure_b1.pdf` and `figures/figure_b1.png`: new display exports.

The final numerical-validation JSON, appendix prose, build log and ZIP are owned by the parent task and were not modified by this figure subtask.
