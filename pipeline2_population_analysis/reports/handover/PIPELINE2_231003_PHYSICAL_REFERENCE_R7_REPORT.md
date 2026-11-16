# Pipeline 2 — 231003 physical-reference investigation, R7

Date: **2026-10-16 (Europe/Paris)**. Run `pipeline2_historical_zt3_r7_20261015T225308Z`. The accepted R6 polynomial and historical replay were retained; no new concentration equation was fitted and no physical measurement was admitted.

**The numerical version discrepancy is largely resolved.** The RLT means correspond to two processing states. The chemical solution labels and transfer of the calibration reference to independently zeroed experimental Kext remain unresolved.

## What the files establish

The original `23o03000.abf` is 200 Hz. Forward means of nonoverlapping **100-sample blocks**, assigned to the beginning of each block, reproduce the 2-Hz reduced file's Kext and K_ref. Their full-record maximum discrepancies are 0.000244 and 0.000313 mV, respectively, consistent with stored numerical precision. The rule was checked on these channels independently of K_raw or concentration labels. At an inclusive reduced-window endpoint, the last 2-Hz datum includes the following 0.495 s of acquisition samples. Directly averaging the original only through the nominal window endpoint therefore uses a different sample set; this explains part of R5's apparent window discrepancy.

Let `R(t)` be that forward-block-averaged original K_raw, in mV, with time in seconds. The recorded versions satisfy:

```
backup K_raw  ≈ R(t) +  4.730316 + 0.054061*t
reduced K_raw ≈ R(t) + 37.746774 - 0.057476*t
```

The mappings were fitted using samples outside every RLT statistics window, with those windows held out. Held-out-window RMSE is approximately **0.000004 mV** for backup and **0.000006 mV** for reduced. Full-record maximum residuals are 0.000478 and 0.000804 mV, concentrated at large values where stored floating precision matters. Backup and reduced Kext and K_ref are **identical at every sample**; their difference is confined to a linear K_raw drift edit. This establishes numerical relationships, not the chronology or scientific intent of the edits.

RLT Statistics rows **1, 3, 4, 5, 6, 7 and 8** match `R(t)` window means: maximum discrepancy **0.0000131 mV**. Rows **2 and 9** match the backup's drift-edited state, with discrepancies below 0.0000001 mV. Row 9 is an overlapping reference-window check, not a ninth independent standard in the eight-point fit. For example, row 2 at 359–366 s is −16.96594 mV in the forward-block-averaged original but +7.361484 mV in both the RLT and backup. The difference is the recovered +24.3274-mV drift/offset operation. Thus “the backup matches the RLT” is true for the last reference windows, not all calibration points. The evidence is consistent with statistics copied or retained across processing states; the file does not contain a readable event journal proving the editing sequence.

The calibration's recorded channels are K_raw ADC5, K_ref ADC6 and Kext ADC1, in mV. Across seven stable recorded windows, Kext is approximately `K_raw - K_ref + c`, with fixed gains +1 and −1 and an offset estimated on four windows. Three held-out windows have **0.305 mV RMSE**. This supports Kext's differential role; it is not an exact circuit calibration or proof of the physical reference convention. Using a fitted differential description does not authorize replacing the accepted historical polynomial.

For the experimental files `23o03001.abf` (VH) and `23o03002.abf` (DH), Kext ADC1 is mV; the matching DAT channel is ADC3, V. A fixed **0.001 mV-to-V unit conversion**, one voltage-derivative clock anchor per region and recorded DAT elapsed-time differences were used to check all 16 primary protocols/repeats. Fourteen trials were held out of clock anchoring. Full voltage correlations are **0.99878–0.99992**; raw RMSE is **0.00167–0.00845 V**. No per-trial gain, clock adjustment, K peak or Excel target was fitted. These measurements support correspondence of the recorded voltage signals, while retaining residual acquisition/filter/artifact differences. The experimental files do not record the simultaneous K_raw and K_ref channels needed to recover their individual contributions.

## What remains unresolved

The eight RLT labels are 3.5, 3.65, 3.8, 4.1, 4.75, 6, 8.5 and 13.5, while the original ABF tags name 10, 2.5, 1.25, 0.6 and 0.3 mM, then regular aCSF. Their units and timing do not independently establish total-versus-added K or a unique plateau assignment. In particular, 300.5–307.5 s is labelled 3.5 in the RLT, and 359–366 s is labelled 3.65 despite a regular-aCSF tag at 360 s. The numerical preprocessing has been recovered without resolving that chemical contradiction.

The polynomial's reference is a calibration K_raw coordinate, whereas the experiment contains Kext and independently subtracted trial backgrounds. With a nonlinear polynomial, an arbitrary voltage-zero change alters the inferred excursion. A saved baseline near 3.5 therefore cannot establish tissue resting K, and the numerical reconstruction alone does not certify physical delta-K.

Only these acquisition questions remain for Kabeer:

1. **Which solution and common preprocessing/reference state were intended for each of the eight K1 fit rows?** Please confirm total versus added K, the tag-before/after convention, and specifically the 300.5–307.5-s and 359–366-s assignments. Should all rows use the original block-averaged K_raw or a single specified drift-corrected state? A final eight-row XY table with these assignments and its common reference is sufficient; no universal RLT export is required.
2. **What recorded electrical/reference rule transfers calibration K_raw to experimental Kext after each trial's background subtraction?** Please confirm the K_raw/K_ref/Kext wiring or subtraction, and what physical solution/reference defines experimental V=0. Was a baseline concentration imposed by convention, or independently measured? No per-trial gain adjustment is requested.

No physical mM certificate, absolute resting K estimate or new calibration equation is issued.

Evidence: [independent reduction checks](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_historical_zt3_r7_20261015T225308Z/14_physical_reference/independent_reduction_channel_checks.csv); [drift mappings with held-out windows](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_historical_zt3_r7_20261015T225308Z/14_physical_reference/Kraw_version_drift_mappings.csv); [RLT rows and neighbouring tags](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_historical_zt3_r7_20261015T225308Z/14_physical_reference/RLT_processing_states_and_solution_labels.csv); [differential channel checks](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_historical_zt3_r7_20261015T225308Z/14_physical_reference/differential_channel_role_holdout.csv); [experimental held-out voltage checks](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_historical_zt3_r7_20261015T225308Z/14_physical_reference/experimental_ABF_DAT_held_out_voltage_checks.csv); [reference-state figure](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_historical_zt3_r7_20261015T225308Z/23_figures_final/231003_reference_processing_states.png).
