# PS, PSP and LFP-integral reconstruction from Excel and Igor records

2026-10-20. This is a separate, bounded evidence investigation. Original workbooks, recordings, scientific producers and the delivered Appendix B remain unchanged. It introduces no population statistics or potassium recalibration.

## What the Excel evidence resolves

The original analysis measurements are available. The most informative file is `Kabeer_data/Control Experiment/ZT3/231002/Pop_Spike Analysis 2.xlsx`; despite its containing folder, its tables explicitly cover several animal dates. Its `PSP & PS` sheet provides single-pulse amplitudes, while `Integral` provides separately labeled train-integral totals. The sheets must not be conflated.

Across all data folders there are 11 workbook paths but only seven byte-distinct workbooks. The four extra paths are identical Control workbook copies, not additional observations. The audit inspected 118 sheets, 35,541 nonempty cells and 3,782 formulas. There are no hidden sheets, rows or columns in these seven files. The workbook formulas normalize or compare existing measurements; no `PopSpike` implementation, integration formula or custom-function signature was embedded. Existing cached formula errors were preserved, not recalculated or repaired.

### PS and PSP amplitudes: the actual cursor ranges are recorded

For Control 231002 and 231003, all **16 PS/PSP Excel amplitudes** reproduce the recorded Igor `WaveStats` minima/maxima and the extrema of the stored single-pulse waves within the final recorded decimal place. No gain, smoothing or new window was fitted. The largest absolute difference from a rounded Excel number is 2.999743223e-9 in the nominal PXP voltage coordinate.

These are **single pulses before/after 100-Hz conditioning**, not the 10-Hz/30-s train measurements. The PS entries are signed minima; the PSP entries are signed maxima in the recorded cursor interval. The reconstruction does not convert them into a new amplitude or integral definition.

For example, 231003 VH before conditioning used recorded indices 123–598 inclusive, or 12.3–59.8ms on the stored axis. It gives PS=-0.000340984 and PSP=0.00038922, exactly as printed in history and recorded in `PSP & PS!B8:C8` after rounding. A later recorded interval, 122–504, gives the same extrema. Every one of the 16 amplitudes has such a second recorded window. The independent reviewer applied both sets of bounds to the **same identified stored array**, obtaining exactly the same extremum for all16; this result does not assume later wave names contain identical versions. Thus Excel amplitudes alone do **not** uniquely determine cursor boundaries. Here the history supplies the windows directly.

The 231002 VH-after wave was renamed `VH_single` later in history; its recorded rename is explicitly traced. It was not substituted by amplitude similarity.

Evidence: `single_pulse_audit/single_ps_psp_reproduction.csv`, `recorded_single_pulse_cursor_events.csv`, `same_amplitude_different_recorded_windows.csv`, the reproducible validator and `single_pulse_validation.json`. Every entry retains workbook/sheet/cell, wave identity/hash, history event, cursor indices, axis coordinates, extremum index and rounding allowance.

### Train totals: full combined integrals, not PSP-only integrals

For the two animals, all **32 detailed Excel totals** agree with the float64 sums of the original stored full-response integral arrays at Excel's recorded decimal precision. None of the corresponding 32 PSP-only sums agrees. The comparison performs a sum of already integrated per-pulse values; it does not integrate that series a second time, estimate an integration window, or fit a gain.

Of these, **24 have consistent protocol labels** (10Hz10, 10Hz30 and 5Hz20). Eight additional numerical agreements retain a duration conflict: Excel says `2.5Hz20`, whereas the established acquisition/PXP protocol is `2.5Hz40`. Those eight are qualified numerical correspondences, not silently admitted exact protocol matches.

The four standard 231003 10Hz30 examples are:

| Region/repeat | Original `Integral` cell | Excel total | Sum of original full-integral values |
|---|---|---:|---:|
| VH1 | B16 | 0.0012677 | 0.0012676761142529358 |
| DH1 | E16 | 0.0017337 | 0.001733657865315763 |
| VH2 | B17 | 0.0013709 | 0.0013709430591006821 |
| DH2 | E17 | 0.0016809 | 0.0016808627601676562 |

Each array contains 300 entries. These are recorded numerical coordinates, not an independently checked amplifier-gain certification. PXP response intermediates carry volts and a seconds axis, supporting nominal V·s for their integrals; the final integral-array unit fields and this detailed Excel table do not explicitly declare units. No factor of 1,000 was fitted or silently applied.

Evidence: `workbook_audit/excel_pxp_integral_sum_comparison.csv/.json` and independently extracted original-XML comparisons in `independent_review/independent_32_integral_checks.csv/.json`. The CSV retains every exact cell, value type, decimal half-step, source array, float64 sum, error, protocol-label qualification and use restriction. Rounded numerical agreement is not a claim of instrument accuracy.

## Conflicts that must remain visible

1. The cohort workbook `ZT3_Experiment.xlsx`, `10Hz30s!D13`, contains 0.00093466 for the sequential 231003 DH repeat2 row. In the detailed workbook this is the explicitly labeled **DH10Hz10 repeat2** value (`Integral!E15`). The detailed **DH10Hz30 repeat2** value is 0.0016809 (`Integral!E17`), which agrees with its named PXP array.
2. The detailed workbook's dose-summary sheet also swaps the standard repeat2 and 100-µA values under conflicting labels. `Sheet1!H2:I2` labels repeat2 but contains 0.0011857, matching the separately labeled 100-µA value in `Integral!E22`; the following dose-summary row contains the standard repeat2 total. Dose variants remain separate recordings.
3. The eight `2.5Hz20` versus `2.5Hz40` duration-label conflicts are retained explicitly. Broader repeated-date blocks create further ambiguous candidate representations; they are not additional animals or automatically corrected measurements.

These findings affect prospective LFP data selection. They do not change accepted Appendix B potassium results, which did not use these summary cells as a neuronal-activity adjustment.

## What can and cannot be inferred

The thesis establishes the intended combined PSP/population-spike integral. The Excel/PXP agreement independently identifies the full-integral outputs actually used for the checked totals. The preserved pulse-processing state provides additional evidence about implementation; `pxp_audit/PXP_NUMERICAL_AND_PARAMETER_REPORT.md` and `popspike_parameter_evidence.csv` give its exact scope. Historical numerical reproduction, exact trial identity, processing-rule identification, nominal units and suitability as a neuronal covariate are separate properties.

For the checked calls `PopSpike(wave,300015/300025,100/300,450,10,1)`, the evidence supports:

| Recorded numeric argument | Supported interpretation | Evidence limit |
|---|---|---|
| 300015 or300025 | Initial sample-index cut into the input recording | The remaining `testfile` length is original length minus this index; the surviving final-dose input matches the cut input plus a constant. At0.1ms/sample and zero origin these positions are30.0015s/30.0025s. This is not a universal artifact-blanking rule. |
| 100 or300 | Number of per-pulse outputs | Matches original integral-array lengths and recorded protocol pulse counts. |
| 450 | Response-segment point count | Surviving working arrays have450 points at0.1ms spacing (44.9ms between their endpoint coordinates). This does not prove every point was admitted before component handling. |
| 10 | Consistent with ten binomial smoothing passes in the surviving working state | Both checked calls use10, so a corresponding effect of changing this argument is not identified. It cannot be called stimulation frequency: the same value also occurs in2.5-Hz and5-Hz calls. |
| 1 | Unresolved | No meaning is assigned from its numerical value alone. |

### Surviving processing state: useful reconstruction with preserved precision failures

The retained working waves belong to the **last dose-variant calls**, `VH_10Hz30_60A_lfp` for231002 and `DH_10Hz30_320A_lfp` for231003. They do not belong to the standard repeats used for the eight 10Hz30 Excel checks. The generic retained integral wave matches the last dose-specific output, and the surviving input copy aligns with its final pulse at cut+299×1000 samples, plus a constant. This constrains input identity and100-ms pulse spacing in these two records.

A shared conditional reconstruction uses ten binomial smoothing passes, linear bridges across stored PS intervals, reflection about those bridges and absolute values. This is more specific than the thesis's brief onset-inversion description. It is **not a recovered general spike detector**: the active boundary counts (12 and14) are inferred from the retained PSP output; the20-entry boundary arrays also contain stale trailing entries. Reusing all20 entries would therefore misdescribe the surviving state.

The reconstructed450-point full responses have maximum absolute errors of2.3114774917e-9V and1.3333015166e-8V. Both **fail exact float32 equality and the recorded strict numerical criterion**. The largest discrepancies lie around the first bridge. These failures are retained; no tolerance was weakened and no gain was fitted. Agreement over most of a trace is not reported as complete waveform reconstruction.

Separately, trapezoidal areas of the **stored** full and PSP intermediates agree with their stored last per-pulse integral values to at most1.7827233e-13 and2.5931967e-14 nominalV·s, respectively. That validates the relation between these retained arrays and their numerical integrals without claiming that the incomplete conditional replay independently generated them exactly.

Evidence: `pxp_audit/preserved_working_state_replay_checks.csv/.json`, the450-point comparison CSVs, active-boundary table, input/call alignment and `replay_preserved_working_states.py`. Exact boundary detection, the zeroing-constant selection rule, the fifth argument and the first-bridge precision difference remain unresolved. No inference is extended automatically to other calls or all45 animals.

The supplied PS/PSP amplitudes do not uniquely identify the integration bounds or spike-handling algorithm. Four deterministic counterexamples in `independent_review/test_identifiability_contracts.py` demonstrate this mathematical limitation, and the real recorded alternative cursor ranges above show it experimentally. No underdetermined parameter was selected merely to obtain an Excel match.

## Consequence for the LFP work

The missing custom procedure is no longer a sufficient reason to call all historical LFP measurements unrecoverable. The checked amplitudes and train totals have a direct numerical/provenance chain. Extending this to the current cohort requires the same identity and processing checks for the other included animals, separation of standard versus conditioning/dose trials, resolution of genuine label conflicts, and verification of per-pulse ordering before five-second summaries are formed. Numerical agreement here does not establish matched neuronal potassium release or causal astrocytic attribution.

No original value, cohort decision, calibration, threshold, accepted inference, figure, PDF or source ZIP was changed. All scripts, extracted evidence and comparisons are confined to this new investigation directory; nothing is staged or committed.

## Verification and reproducibility

The numerical checks were repeated independently from original worksheet XML and the copied original Igor arrays. They confirm all16 amplitudes, all32 numerical totals with the24/8 identity qualification, the0/32 PSP-only negative controls, the two stored-area/working-state relations, and the two retained strict waveform failures. Four synthetic identifiability/dimensional contracts pass. These are arithmetic and software checks, not hypothesis tests of group biology.

Only the two original PXP files were read for the targeted source-state reconstruction; no DAT/ABF extraction, full-dataset processing or population inference was run. The PXP checksums still match R6. All11 original workbook paths and130 previous delivery files retain their hashes. The pre-existing tracked Git diff is byte-identical, `git diff --check` is clean, and the branch/HEAD are unchanged. `INVESTIGATION_VALIDATION.json` and `INVESTIGATION_FILE_SHA256.json` record these checks and the complete new-file inventory.

`verify_investigation.py` repeats the preservation and evidence checks without re-extracting recordings or rerunning scientific inference. The workbook, pulse-amplitude, stored-integral, conditional-replay and independent-review scripts are retained beside their outputs. The investigator-facing CSVs preserve exact labels, including conflicts; they are not a new primary-analysis input interface.
