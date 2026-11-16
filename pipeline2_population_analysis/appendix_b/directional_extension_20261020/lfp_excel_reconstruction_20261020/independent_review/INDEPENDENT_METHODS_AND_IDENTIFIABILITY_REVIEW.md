# Independent LFP workbook and identifiability review

2026-10-20. This review reads existing documents, the original sample workbook's OOXML, archive filenames and small exported historical integral arrays. It does not process raw signals, rerun feature extraction or population statistics, edit originals, fit gains, or change the appendix.

## Supported historical measurement

The experimental thesis describes a per-pulse LFP measurement: isolate each evoked response, zero its baseline, identify PSP and PS portions, invert the negative PS about its onset value, integrate the resulting response and sum per-pulse integrals over the train. The cited primary method excludes the stimulation artifact and antidromic response. Neither a raw absolute-voltage train integral nor a PSP amplitude is the same measurement.

The exact `PopSpike` boundary/parameter conventions are not supplied by that description. A missing procedure file does not prevent validation of already calculated numerical arrays if their identity, meaning, units and pulse order can be independently established. Conversely, matching an exported number does not automatically recover every internal parameter.

The R8 Excel audit is relevant evidence about workbook behavior, not an LFP processing validation. It extracted all populated original cells while interpreting potassium metrics. It documented copied values, inconsistent labels/time origins and distinct historical processing states. Those problems require cell-specific matching here rather than assuming that any selected summary sheet is authoritative for a trial.

## Original sample workbook

`Kabeer_data/Control Experiment/ZT3/231002/Pop_Spike Analysis 2.xlsx` was read directly as an OOXML package. SHA-256: `2f1543dc10930a4213d4f7ecdbf5da238fb75c5d9f6d2b548c34a3a89f0abbef`. Its directory is dated231002, but its contents explicitly include231003 and other sessions.

The package has four worksheets and 40 formula cells, including shared-formula followers. There are no defined names, VBA/macro parts, embedded objects, custom XML, external links, comments or drawing objects, and no `PopSpike`, Igor procedure, `.ipf` or function signature in its text parts. The formulas normalize manually populated scalars or calculate percentage differences; they do not extract PSP/PS from waveforms or implement component inversion. This particular workbook cannot supply the missing `PopSpike` algorithm.

The neighboring `231003.zip` was inspected by member list only. It contains the experiment PXP, acquisition/calibration files and notebook, with no standalone IPF/procedure/macro candidate. The existing R6 exported231003 procedure text contains only `#pragma` and the Wave Arithmetic Panel/Waves Average includes, with no `PopSpike` definition. This scoped absence is not a claim that the procedure never existed in an external Igor user-procedure installation.

### PS/PSP amplitudes are a distinct conditioning measurement

`PSP & PS!A7` explicitly introduces231003. The following values are stored as numeric-looking text, some with leading spaces; the table has no unit header.

| Cell pair PS/PSP | Identified response | PS | PSP |
|---|---|---:|---:|
| B8/C8 | VH single pulse before100Hz | −0.000340984 | 0.00038922 |
| B9/C9 | VH single pulse after100Hz | −0.00143032 | 0.000497486 |
| B10/C10 | DH single pulse before100Hz | −0.000386847 | 0.000374967 |
| B11/C11 | DH single pulse after100Hz | −0.000841641 | 0.000544679 |

These signed PS and positive PSP amplitudes can constrain a matched single-pulse interpretation. They are not300-pulse train integrals, do not by themselves identify PS onset/end or artifact windows, and cannot be substituted for the requested10Hz30 activity measure. Their sign and numerical scale do not independently establish gain or physical voltage units.

### A preserved summary conflict

`Sheet1!H2` says `DH_10Hz30_2`, but `I2=0.0011857` matches `Integral!E22`, explicitly labelled `DH_10Hz30_100µA`. The actual standard repeat2 entry is `Integral!D17/E17`, value0.0016809. The next summary row has label100µA and value0.0016809. No label or original value was repaired here. The conflict prevents treating the dose-summary row ordinal as definitive identity.

## Independent numerical validation of existing full-integral arrays

Eight explicitly labelled standard10Hz30 trials were checked: DH/VH repeats1/2 in231002 and231003. The original sample-workbook `Integral` cells are `B4/E4/B5/E5` and `B16/E16/B17/E17`, respectively. For every trial:

1. The existing full `lfp integral` wave has300 finite ordered values.
2. Its direct sum, using float64 accumulation, reproduces the recorded workbook total within half the final recorded decimal place.
3. The small-array identity and sum exactly match the PXP agent's exported numerical summaries.
4. The corresponding PSP-only integral sum does **not** match that full total.

All8/8 full-integral comparisons pass this recorded-precision check; PSP-only comparisons pass0/8. Maximum absolute discrepancy is4.88525177880228×10^-8 in the native historical numerical scale. No fitted multiplier, offset, trial reassignment, filtering or new integration was used. These eight particular cells contain short direct decimals without long binary-serialization tails; the half-step is a transparent export-rounding check, not an invented instrumental/QC tolerance.

The300 values must be summed, not integrated again over pulse index or time. They are already integral measurements. Multiplying their sum by an inferred pulse spacing would change the quantity and dimensions. Before interpreting a time course, pulse ordering still requires acquisition/history evidence; array length alone is not proof that the index is chronological. Matching full totals strongly identifies the historical combined-integral array among the full/PSP alternatives, but does not alone establish the exact waveform algorithm or physical units.

The per-pulse arrays have blank stored unit metadata. Their units can be established by a demonstrated calculation from the identified LFP voltage coordinate and its time axis, together with the actual integration operation. Agreement with an unlabelled Excel number alone does not establish volts, mV, seconds, milliseconds or acquisition gain. A supported fixed conversion is permissible once its unit chain is read or numerically demonstrated; a multiplier fitted solely to improve agreement is not.

### Expanded32-comparison check and protocol-label qualification

A second independent check reads the original XML labels/cells directly and sums the exported arrays for all four nominal protocols in both regions/repeats of231002/231003. All32 full-integral numerical totals fall within the recorded decimal half-step; PSP-only totals match0/32. The64 individual array identities, float64 sums, tolerance values and scope flags agree with the separate workbook audit.

This is **24 exact protocol-label comparisons plus eight qualified numerical comparisons**. The latter eight workbook labels say2.5Hz20, whereas the corresponding PXP wave names say2_5Hz40. Their numerical agreement does not authorize silently changing the Excel duration, reassigning the PXP protocol, or claiming32 fully established trial identities. All eight remain explicitly marked as duration-label conflicts. See `independent_32_integral_checks.csv/.json` and `validate_32_existing_integrals.py`.

### Sixteen single-pulse amplitude checks

The root investigator located the actual recorded cursor ranges and printed WaveStats results for the eight identified before/after100Hz conditioning waves (two dates, two regions and two phases). An independent check reads the original workbook XML and exported1000-point arrays: all16 PS/PSP values reproduce within their written decimal precision, and all16 equal the printed historical minima/maxima. The recorded231002 VH-after rename is retained rather than inferred from a similar label.

The later alternative cursor events use names such as `DH_Single_B4`, so assuming those names alone identify identical waveform versions would be insufficient. The independent check therefore applies the alternative recorded bounds to the **same initially identified stored array**. For all16 quantities, two different boundary choices still give exactly the same extremum. The actual dataset thus demonstrates amplitude-window non-identifiability, separately from the synthetic examples. These amplitudes reproduce historical conditioning measurements; they do not establish the train's PS boundary detector or300-pulse integral by themselves. See `validate_single_pulse_checks.py` and `independent_single_pulse_checks.json`.

### Two preserved450-point dose-variant working states

The PXP investigator conditionally reconstructed the final working states for231002 `VH_10Hz30_60A_lfp` and231003 `DH_10Hz30_320A_lfp`. These are **dose variants**, not the standard repeated biological trials. The generic300-element integral wave equals the corresponding final dose array exactly.

An independent calculation uses ten successive three-point binomial passes with reflected edges, rather than the investigator's direct21-tap kernel. It gives the same candidate smoothed values. Replacing identified PS portions by linear bridges gives the candidate PSP waveform; reflecting the signal about those bridges and using the reflected signal's sign gives the candidate full/PSP transformed values. The independent candidate arrays agree with the other implementation within2×10^-18V.

This observed candidate operation is more specific than a simple reflection about one fixed onset value: its pivot follows a bridge between the selected boundary values. The thesis's conceptual wording therefore cannot be substituted for the actual numerical operation without checking it.

The strict historical full-wave replay **fails in both cases**, and those failures remain failures. Maximum differences are2.31148×10^-9V and1.33330×10^-8V, concentrated near the first bridge. No tolerance was lowered and no first-bridge samples were omitted to obtain success. Twelve/fourteen active intervals were inferred from the preserved PSP changes; the remaining allocated boundary slots cannot automatically be treated as active. A general PS detector has not been recovered, and this is not a held-out prediction from the raw input.

The preserved working voltage waves explicitly have unitsV and a time axis in seconds with Δt=0.0001s. Their directly checked trapezoid areas therefore have **recorded-coordinate unitsV·s**. The stored full/PSP areas agree with each final dose's last per-pulse integral to roughly10^-13V·s or better. This locally supports the integration operation and its dimensional interpretation, without fitting a scale. It does not independently certify acquisition gain or establish that every other historical integral used the same unmodified processing. Numerical agreement with unlabelled Excel totals alone was not used to assign units.

See `validate_conditional_working_replay.py` and `independent_conditional_working_replay_checks.json`. This evidence resolves the retained-state area calculation and narrows the transformation, while leaving strict first-bridge precision, active-bound detection and transfer to standard-trial pulses unresolved.

## Limits on recovering unknown parameters

Parameter meanings should be derived from acquisition/history and array relationships before numerical agreement is used to check them. The PXP agent reports exact array-length constraints on the first, second and third numeric arguments; these constrain an index cut and output lengths. The value10 also occurs in2.5Hz and5Hz calls, so it cannot simply be named the stimulation frequency. Distinct final working arrays may belong to the final dose-variant call, not the standard trial under discussion.

Even exact agreement can leave different parameter choices feasible. Four synthetic contracts passed:

- Two signals can have identical maximum and minimum amplitudes but different integrals.
- Four distinct spike onset/end boundary pairs on a constructed pulse produce the **entire identical** reflected waveform, identical extrema and identical area when the extra boundary samples lie on the reflection pivot. Thus even a complete transformed pulse need not identify a unique boundary convention without an operational tie rule.
- Summing per-pulse integrals differs from integrating them again over pulse index or time.
- Inversion about a nonzero PS-onset value differs from taking the absolute value of the waveform.

These examples do not prove that the present dataset has four feasible boundaries. They prove that a uniqueness claim needs an explicit identifiability check. A finite parameter grid should retain every solution consistent with the evidence/recorded precision, report ties and parameter-resolution limits, and test additional pulses or calls held out from rule selection. A unique best member of an incomplete grid is not a proof of a uniquely identified historical algorithm. Parameter exploration must not absorb a gain, free clock shift or an arbitrary amplitude scale chosen to match Excel.

## Evidence states and next verification

- **Read:** thesis conceptual recipe, workbook labels/cells/formulas, package/archive metadata, original full/PSP integral-array values, and the existing exported procedure text.
- **Independently reproduced:**24 exact-label plus eight qualified train-total comparisons;16 original conditioning amplitudes and their actual same-array window ambiguity; two conditional working-state calculations/areas; and four synthetic methodological contracts. Strict full-wave replay failures remain explicit.
- **Inferred within this scope:** the full integral arrays, rather than the PSP-only arrays, numerically correspond to the explicitly labelled workbook train totals. This does not select a new potassium calibration or alter any prior result.
- **Not established here:** every `PopSpike` argument, automatic boundary/tie rules, exact artifact/antidromic limits, acquisition-to-PXP gain, chronological correspondence for every standard pulse and a uniquely recovered general algorithm. Recorded-coordinateV·s is locally supported by the two preserved working states; the separate numerical workbook match alone does not provide that evidence.

If existing working waves establish the operation and units without the procedure file, the already calculated measurements can be validated within that scope. Only residual ambiguities should be referred to Kabeer: the exact procedure/version or parameter meaning; an identified pulse's boundary/pivot convention; or the voltage/time export convention. The conceptual method, already documented, does not need to be asked again.

## Reproducible evidence

`embedded_evidence_inventory.json`, `sample_workbook_cells.csv` and `sample_workbook_formulas.csv` preserve the original package check. `validate_historical_integral_sums.py` and `independent_10Hz30_excel_sum_checks.csv/.json` reproduce the eight numerical comparisons. `test_identifiability_contracts.py` and `identifiability_contracts.json` record the four passing synthetic contracts. All files are new and confined to this independent-review directory; original inputs remain unchanged.
