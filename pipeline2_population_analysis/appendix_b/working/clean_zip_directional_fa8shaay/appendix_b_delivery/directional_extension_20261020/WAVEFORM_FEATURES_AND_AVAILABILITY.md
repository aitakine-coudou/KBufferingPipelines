# Directional extension: additional waveform measurements and availability

This bounded addition reads existing accepted measurements and the already exported full-rate processed responses for the 10-Hz, 30-s train. It does not rerun the feature producer, read full raw recordings, filter signals, reconstruct transformations or recalibrate measurements. The response values retain the historical numerical scale (`hKU`, displayed as `u_K` in the appendix).

## Measurements

The trial identity is `Condition, ZT, DateCode, AnimalID, Region, ProtocolID, Repeat, Domain`. A strict one-to-one join relates the 176 observed trial records to their accepted metric eligibility records and processed-array manifest. The two excluded animals never enter. Only identified animal-region trials can subsequently be paired; technical trials are not independent animals.

| Exported measurement | Definition | Admission | Eligible trials / observed slots |
|---|---|---|---:|
| `TimeOfPeakFromOnset_s` | Exact existing `TimeToPeakFromStim_s`, verified equal to `PeakTime_s − StimOnset_s` | Existing peak eligibility | 170 / 176 |
| `PeakBeforeOffset` | 1 when the accepted peak time is strictly less than train offset, otherwise 0 | Existing peak eligibility | 170 / 176 |
| `FractionPeakRemainingAtOffset` | The unchanged processed response linearly interpolated at offset, divided by the accepted 0.30-s local-median peak | Existing peak eligibility, recording coverage of offset, and peak strictly during the train | 164 / 176 |
| `Terminal10sMedianResponse` | Exact existing `AUC_EndMedian_hKU`: median from offset+110 through offset+120 s | Existing positive-exposure eligibility, including complete-window, baseline/drift and unresolved-negative-end checks | 133 / 176 |

An animal's mean `PeakBeforeOffset` is the proportion of its eligible technical trials whose peak precedes offset. It is not a binary classification of a newly averaged response. Fraction measurements are not clipped to zero or one: their denominator is the accepted local-median peak, not the single largest sample. Trials whose peak occurs at or after offset retain a missing fraction, not a manufactured zero. Diagnostic values may be retained on ineligible rows, but only `Eligible=True` rows can enter aggregation.

Positive exposure, exposure divided by peak, and normalised undershoot are already defined and admitted by the accepted feature tables; they are not recalculated by this script. Time of peak is also already present in the accepted scalar comparisons. The new alias is supplied only for an exact equality check and must not create another multiplicity family member.

All 170 accepted processed-array files match their existing whole-file checksums and response-array checksums. Their stored peak indices reproduce the accepted peak times. The terminal median is independently checked against the existing processed array for all 133 admitted trials. The pure-helper refactoring needed for synthetic tests leaves the exported 704-row measurement CSV byte-identical.

## LFP: recordings exist; the requested neuronal covariate is not yet admitted

LFP data are present and must not be described as absent. For the 176 accepted tissue trial identities, an earlier DAT table contains 170 matching trial records in 170 existing DAT paths. It contains 168 finite `LFPTrainAbsoluteIntegral_Vs` measurements: 155 pass its RMS-based stimulus sanity check and 13 do not. Six trial identities have no corresponding earlier DAT row and two matched rows lack a numerical LFP measurement. Detailed identities and original header information are exported in `data/lfp_trial_availability.csv` and `data/lfp_recorded_channel_headers.csv`.

The existing implementation, `local_trace.detect_stimulus_from_lfp`, explicitly labels this calculation as stimulus sanity verification. It integrates `abs(raw LFP − baseline median)` throughout the expected train and does not blank stimulation artifacts. Its RMS check establishes that a train is detectable, not that the integral measures only neuronal recruitment. That numerical check must not silently become the requested neuronal-drive covariate.

The prior ZT3 PXP inventory independently documents 179 LFP-related 10-Hz/30-s waves across all 13 included ZT3 animals: 61 waveform candidates and 118 integral candidates. The latter include both `PSP integral` and full `integral` arrays; candidates include alternative names, copies or measurements and are not 179 independent trials. The corresponding history contains 62 `PopSpike` calls for 10-Hz/30-s recordings. For example, Control 231003 contains `PopSpike("VH_10Hz30_1_lfp",300025,300,450,10,1)`. Arguments vary across trials.

All 13 preserved PXP procedure texts were checked. None defines `PopSpike`, and no additional `.ipf` file was located outside the experimental-output/environment folders. Thus the historical PSP/full-integral choice, integration limits, stimulation-artifact handling and parameter meanings cannot be established merely from the integral wave names or the argument values. No matched accepted five-second-bin table or cleaned LFP export was located.

The exact remaining information required is: **the `PopSpike` procedure/version or a numerical-method description specifying stimulation-artifact blanking, baseline handling, per-pulse integration bounds and whether PSP or full integrals should be summed for the train and five-second bins**. Until that is established, neither unblanked stimulus-check integrals nor unexplained historical integrals are promoted to paired neuronal-drive inference. No replacement covariate is substituted.

## Whole-cell model trajectories

No numerical trajectories for the twenty Chapter 2 whole-cell models were located in this repository. A bounded walk outside raw experimental data, experimental runs, releases, environments and this delivery found no `.npz`, `.npy`, `.mat`, `.h5`, `.hdf5` or `.m` candidate. The experimental run files bearing “model” in their names are tissue regression/model-comparison tables and reference-bootstrap arrays, not the twenty simulation trajectories. The provided thesis ZIP contains four introductory-figure Python scripts and no numerical simulation trajectory files. Therefore optional Part D is not calculated and no simulation is rerun. The requested conductance distinction remains a documentary fact of the thesis, not an inferred property of unavailable trajectories.

## Reproduction and checks

Run with the existing scientific Python environment:

```text
extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/.venv-r2/bin/python appendix_b_delivery/directional_extension_20261020/scripts/extract_directional_features.py
extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/.venv-r2/bin/python appendix_b_delivery/directional_extension_20261020/scripts/inventory_lfp_and_model_availability.py
extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/.venv-r2/bin/python appendix_b_delivery/directional_extension_20261020/scripts/test_directional_feature_contracts.py
```

All 13 tests pass. The synthetic contracts test before/after/exactly-at-offset selection, interpolation, absence of extrapolation, no clipping, no array mutation, invalid coordinate rejection, terminal reliability-gate preservation and strict unknown-Boolean rejection. Accepted-data checks verify original input integrity, the unchanged measurement CSV after helper extraction, finite admitted values, duplicate/exclusion rejection and exact missingness/counts. The log is `data/directional_feature_contract_tests.log`; machine-readable integrity and availability records accompany the CSV files.
