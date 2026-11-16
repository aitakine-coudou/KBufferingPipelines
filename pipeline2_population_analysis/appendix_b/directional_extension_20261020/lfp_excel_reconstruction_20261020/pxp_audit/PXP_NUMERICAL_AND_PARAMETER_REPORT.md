# Two-experiment PXP LFP audit and conditional working-state replay

## Outcome and scope

Original PXP files for Control 231002 and 231003 were read without edits. Their checksums still match the earlier R6 inventory. Standard 10-Hz/30-s DH/VH repeats 1/2 remain separate from alternative stimulation strengths. The task did not process DAT/ABF recordings, run population statistics, recalibrate potassium or change the appendix delivery.

The existing full combined pulse-integral arrays, rather than PSP-only arrays, reproduce the detailed original Excel measurements. **Eight of eight standard 10-Hz/30-s sums agree within their recorded decimal precision; PSP-only sums agree in zero of eight.** The independent workbook audit extends this numerical check to 32/32 standard measurements across the two dates and four protocols, while retaining eight explicit `2.5Hz20` versus `2.5Hz40` label disagreements. This proves numerical correspondence to the recorded historical measurements; it does not independently validate all per-pulse preprocessing.

Three numerical argument roles are supported: input sample cut, number of output pulses and per-pulse working-segment length. The roles of the final two constant arguments are not uniquely identifiable. Two preserved final working states permit a detailed conditional replay, but **both strict waveform checks fail**, with localized first-bridge differences. Those failures remain visible and are not treated as successful general function reconstruction.

## Standard output identities and numerical comparison

The two dates have separate `PSP integral` and full `integral` arrays for each standard recording. The 10-Hz/30-s arrays contain 300 values. Other standard primary-protocol arrays contain 100 values. Their x axis is pulse index (`start=0`, `delta=1`), not an elapsed-time coordinate; therefore their totals are the **sum** of the per-pulse areas, not a second numerical integration over the index.

`standard_integral_array_summaries.csv` supplies full-precision float64 accumulation of the unchanged float32 arrays. The original-dtype accumulation is also retained distinctly; no precision field is silently relabelled. `231002_small_original_waves.npz` and `231003_small_original_waves.npz` contain the exact small output arrays, with original dtype and byte checksums in the corresponding metadata tables.

The workbook team's `../workbook_audit/excel_pxp_integral_sum_comparison.csv` relates exact workbook cells, labels, precision and numerical differences to these arrays. Its detailed `Integral` sheet gives a different 231003 DH repeat-2 train value from the cohort summary: the latter contains the number labelled 10-Hz/10-s repeat 2 in the detailed workbook. Neither repeated appearance nor closeness to an expected result overrules the explicit protocol identity. Single-pulse PS and PSP amplitudes are a separate comparison and are not substituted for 300-pulse integral totals.

## What the remaining working arrays establish

The preserved generic working arrays belong to the **last historical dose-variant call**, not the standard 10-Hz/30-s repeats:

| Experiment | Final working call | Recorded cut | Tail length | Last-pulse start |
|---|---|---:|---:|---:|
| 231002 | `VH_10Hz30_60A_lfp` | 300015 | 2699985 | 599015 |
| 231003 | `DH_10Hz30_320A_lfp` | 300025 | 2699975 | 599025 |

The original waves have 3,000,000 samples. `testfile` matches the corresponding raw tail plus a DC constant, with maximum residuals of approximately (1.02\times10^{-10}) and (1.44\times10^{-10}) V. `copy` matches the final 450-point pulse window plus a DC constant, with residuals approximately (1.12\times10^{-10}) and (2.21\times10^{-11}) V. These DC comparisons identify an existing processing state; their offsets are not new calibration coefficients, and the rule that originally selected the offset is not established.

The `copy`, `intermidiate`, `PSPwave` and derivative arrays all contain 450 samples with axis increment 0.0001 s. Thus the third numeric argument is supported as a 450-sample working length: 44.9 ms between first and last sample coordinates, or 45 ms of samples. The cut indices correspond to 30.0015 and 30.0025 s on these stored axes. This does not justify assuming a universal 1.5-ms or 2.5-ms artifact-blanking rule for other recordings.

The generic 300-element `integral wave` is byte-for-byte identical to the final dose variant's full-integral array. Trapezoidal integration of the preserved `intermidiate` reproduces that array's last scalar to (1.79\times10^{-13}) and (1.22\times10^{-13}) V·s; integration of the preserved `PSPwave` reproduces its PSP-only final scalar to (2.60\times10^{-14}) and (7.97\times10^{-15}) V·s.

The small integral arrays themselves have blank unit fields. Their **nominal stored-coordinate unit** is nevertheless supported as V·s by the V-valued working waves and their measured seconds axis, as well as the historical thesis table. This does not certify an amplifier-gain correction or a new physical recording calibration. No factor of 1,000 was fitted.

## Conditional waveform replay and its explicit failures

`replay_preserved_working_states.py` uses the unchanged 450-point `copy` as input. A binomial-10 candidate with reflected boundaries is applied; preserved PS start/end entries are used to form linear bridges, with the same overlap rule for both experiments. Reflection around each bridge and sign rectification produce candidate combined and PSP waveforms. This linear-bridge operation is more specific than the thesis's brief description of inversion about PS onset and is documented without altering either original.

The 20-entry boundary arrays contain trailing values that do not all describe active bridges. Active counts of 12 and 14 were inferred from the preserved PSP bridge segments. Therefore these counts and component boundaries are **conditioned on existing intermediate outputs**; this is not a held-out prediction of PS detection or a recovered complete implementation of `PopSpike`.

| Conditional final-state replay | 231002 | 231003 |
|---|---:|---:|
| Full-wave maximum error, V | (2.31148\times10^{-9}) | (1.33330\times10^{-8}) |
| Full-wave RMSE, V | (3.55047\times10^{-10}) | (1.52058\times10^{-9}) |
| PSP-wave maximum error, V | (1.15469\times10^{-9}) | (6.66757\times10^{-9}) |
| Full-wave maximum error after first bridge, V | (1.05708\times10^{-10}) | (3.06072\times10^{-11}) |
| Exact float32-rounded equality | FAIL | FAIL |
| Strict full-array check (`rtol=1e-10`, `atol=1e-12`) | **FAIL** | **FAIL** |

The dominant mismatch is localized to the first bridge. The first preserved start entry is fractional (`0.0031` or `0.0018`) while subsequent entries are point-like integers; its precise numerical convention and the stopping/detection procedure remain unresolved. No fractional-bound adjustment, optimized gain or arbitrary window search was used to remove the mismatch. The complete error at every sample is exported in the two `450point_replay.csv` files.

## Parameter adjudication and next bounded step

`popspike_parameter_evidence.csv` records the distinction between observed values, supported meanings and non-identifiable roles. In brief:

- The named input, first sample cut, output count and 450-point working length have direct identity/dimension/numerical support.
- The constant `10` is compatible with the binomial-10 smoothing candidate but cannot uniquely be assigned that role; it is also present in calls for 2.5- and 5-Hz protocols, so it must not be called stimulation frequency.
- The final `1` has no uniquely established polarity, mode or gain meaning.
- The PS detection, active-count stopping rule, first fractional-start convention and baseline-offset selection are not recovered by matching output totals.

The immediate supported result is historical correspondence of the already stored full combined integrals, with the identified workbook/protocol conflicts retained. Before using standard per-pulse arrays for adaptation, their pulse ordering, nominal units and any trial-specific integral reliability still need an explicit review. A fresh raw-wave replay requires the remaining detection and first-boundary conventions or additional preserved intermediate responses. The absent custom function is not an absolute prerequisite if these specific conventions can be established elsewhere. No population LFP inference was performed in this task.
