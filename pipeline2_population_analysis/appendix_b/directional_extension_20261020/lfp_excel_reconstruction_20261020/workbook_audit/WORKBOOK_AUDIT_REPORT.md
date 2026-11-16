# Original LFP workbooks: read-only reconstruction evidence

Date: 2026-10-20. This audit reads seven distinct original XLSX files: the six
condition/ZT cohort workbooks and `Control Experiment/ZT3/231002/Pop_Spike
Analysis 2.xlsx`. It does not save workbooks, recalculate their formulas, read
recordings, fit gains/windows, run statistical tests or change previous outputs.
The parent investigation separately identifies byte-identical convenience
copies; they are not independent experiments or additional workbooks here.

## What the workbooks establish

The detailed `Pop_Spike Analysis 2.xlsx` contains five dated Control ZT3 blocks,
despite being stored in the 231002 directory: 231002, 231003, 230925, 230926 and
231010. Its `Integral` sheet explicitly labels region, protocol and repeat.
The numbers are already-calculated entries, not formulas that integrate a
voltage series. No unit header is present in this table. The separate
`PSP & PS` sheet contains explicitly dated **single-pulse** values labelled
before/after 100 Hz; those values must not be substituted for train integrals.

The most direct 10-Hz/30-s candidate cells are:

| Date | Region/repeat | Detailed Integral label cell | Value cell | Recorded value |
|---|---|---|---|---:|
| 231002 | DH/1 | A4 | B4 | 0.0054489 |
| 231002 | DH/2 | A5 | B5 | 0.004713 |
| 231002 | VH/1 | D4 | E4 | 0.0050058 |
| 231002 | VH/2 | D5 | E5 | 0.0050138 |
| 231003 | DH/1 | D16 | E16 | 0.0017337 |
| 231003 | DH/2 | D17 | E17 | 0.0016809 |
| 231003 | VH/1 | A16 | B16 | 0.0012677 |
| 231003 | VH/2 | A17 | B17 | 0.0013709 |

The date cells are `Integral!A1=231002` and `Integral!A13=231003`.
`priority_231002_231003_10Hz30_candidates.csv` retains all 24 detailed/cohort
representations for these eight candidate identities, including disagreements.
An explicit date plus region/protocol/repeat label is stronger than a directory
date or row ordinal; it still requires acquisition/history verification before
current neuronal-covariate admission.

## Full-integral numerical agreement and held-out protocols

`scripts/compare_excel_integrals_to_pxp_summaries.py` compares all **32** standard
detailed-workbook entries for 231002/231003 with the original PXP integral-array
summaries supplied by the parallel PXP audit. The comparison uses each exact
animal, region, repeat and candidate protocol identity. It evaluates the stored
full integral and, separately, the stored PSP-only integral. It reads numerical
summary CSVs, not recordings or new waveform measurements.

All **32/32 full-integral sums** reproduce the written Excel value within half
its last recorded decimal place. **0/32 PSP-only sums** do. Each of the four
protocol groups has eight full-integral matches. Thus the 24 non-10-Hz/30-s
comparisons provide a held-out protocol/repeat check rather than a fitted
factor chosen from the primary examples.

There is an explicit label qualification: 24 comparisons have matching protocol
names (10 Hz/10 s, 10 Hz/30 s and 5 Hz/20 s). The other eight Excel labels say
`2,5Hz20`, whereas the corresponding PXP integral waves say `2_5Hz40`. Their
numerical match is recorded as a **disputed-duration candidate**; the audit
does not silently change 20 to 40 s or admit that protocol identity.

`excel_pxp_integral_sum_comparison.csv` records the exact Excel cell/text,
original PXP wave, entry count, float64 sum, array identity, signed/absolute/
relative discrepancy, decimal quantum and tolerance for all 64 comparisons.
The JSON companion records input/script identities and 32/0 match totals. For
example, the detailed value `0.0054489` has decimal quantum 1e-7 and diagnostic
tolerance 5e-8; the 231002 DH/1 full sum is
0.005448948852517788. This tolerance describes the precision written in Excel,
not instrument accuracy, physical units or independent method validation.
The less precise written `0.004713` appropriately has a different decimal
quantum; no hidden equal-precision assumption is imposed.

The agreement identifies which **existing numerical integral output** was
entered in this workbook. It does not by itself identify stimulation-artifact
blanking, integration bounds, baseline convention, the meaning of all PopSpike
arguments, acquisition gain, physical voltage-time units, or the biological
specificity of the combined integral. No per-trial scale factor is fitted.

## Formula evidence: what was done after measurement

The special workbook has 40 formulas, all ordinary percent differences or
divisions by recorded reference values. Examples:

| Exact cell | Formula | Cached value | What it establishes |
|---|---|---:|---|
| `Sheet2!F4` | `=(E4-B4)/E4*100` | 26.675076415506293 | Regional percent difference using the VH denominator; it does not integrate voltage. |
| `Sheet1!C3` | `=B3/0.00082002` | 1.6717884929635862 | Normalisation to a written integral reference. |
| `Sheet1!F3` | `=E3/0.196941` | 2.6120208590390015 | Normalisation of the separate column later labelled K; not a PS/PSP extraction equation. |
| `Sheet1!J3` | `=I3/0.001186` | 1.4172849915682968 | Normalisation using a rounded DH reference. |

The cohort workbooks also contain PS/PSP amplitude conversion and after/before
normalisation. For example, in Control `ZT3_Experiment.xlsx`:

- `All Raw PSP and PS Data!H6 = G6/1000`, with `G6=613.12` and cached
  `H6=0.61312`; the converted column is labelled mV.
- `All Raw PSP and PS Data!J7 = I7/1000`, with recorded text `I7=-365.69` and
  cached `J7=-0.36569`.
- `PSP and PS Analysis!K6 = I6/F6`, cached 1.0963596033402923, and
  `L6 = J6/G6`, cached 0.9832842248413419, are after/before ratios.
- `PSP and PS Analysis!M6 = J6*-1`, cached 1.7353, changes the sign of a
  population-spike amplitude. It is not evidence for taking the absolute value
  of an entire train or for a particular integration window.

These cohort PS/PSP tables often use opaque `M1_DH` etc. labels. They are not
automatically assigned to animal dates by their ordinal order. Control ZT3
includes eight such mouse labels although its approved current cohort has
seven animals; a direct M-label/date mapping is needed before admission.
Unit conversions in a summary amplitude table do not establish the units/gain
of a separately stored waveform or integral array.

The explicitly dated single-pulse examples in the detailed workbook are:

| Date/region/phase | PS cell and value | PSP cell and value |
|---|---|---|
| 231002 DH before100Hz | B2: −0.00162346 | C2: 0.000919354 |
| 231002 DH after100Hz | B3: −0.00512426 | C3: 0.00184707 |
| 231002 VH before100Hz | B4: −0.00182382 | C4: 0.00100523 |
| 231002 VH after100Hz | B5: −0.00418983 | C5: 0.00161876 |
| 231003 VH before100Hz | B8: −0.000340984 | C8: 0.00038922 |
| 231003 VH after100Hz | B9: −0.00143032 | C9: 0.000497486 |
| 231003 DH before100Hz | B10: −0.000386847 | C10: 0.000374967 |
| 231003 DH after100Hz | B11: −0.000841641 | C11: 0.000544679 |

These cells are on `PSP & PS`; date headers are A1 and A7. The values are text
strings, with some leading spaces retained in the cell export. Their units are
not stated on this sheet. `single_ps_psp_candidates.csv` preserves all 16
measurement cells and their exact labels, rather than assigning them the units
or protocol of another table.

## Conflicts requiring preservation rather than silent correction

1. **231003 DH 10-Hz/30-s repeat2.** Detailed `Integral!D17/E17` and cohort
   `Total Integral!D17/E17` explicitly give 0.0016809. The cohort protocol sheet
   `10Hz30s!A13=231003`, `D13=0.00093466` instead contains the value explicitly
   labelled DH10Hz10 repeat2 in both detailed `Integral!D15/E15` and cohort
   `Total Integral!D15/E15`. This is a concrete cross-protocol representation
   conflict; the cohort summary is not an independent validation of its entry.
2. **Dose-summary labels.** Detailed `Sheet1!H2` says `DH_10Hz30_2`, but its
   adjacent `I2=0.0011857` agrees with explicitly labelled DH100µA in
   `Integral!D22/E22`. `Sheet1!H3` says DH100µA while `I3=0.0016809` agrees
   with standard repeat2. These dose-summary labels must not select trials.
3. **Repeated date-block labels elsewhere.** The Control ZT15 LFP sheet repeats
   a240326 header for a block whose numerical entries agree with the cohort
   protocol's240411 rows; the pilocarpine ZT15 LFP sheet repeats250121 for the
   next block whose entries agree with protocol-table250122. These are candidate
   date-label conflicts, not authorized corrections. Exact representations are
   retained in `duplicate_representation_comparison.csv`.
4. **Additional disagreement.** Pilocarpine ZT3 VH24041810Hz30 repeat2 has
   competing recorded values0.0015602 and0.0033538. Acquisition/history identity
   is needed; neither is selected because of its preferred biological effect.
5. **2.5-Hz labels.** The repeated `2,5Hz20` label remains distinct from the
   defined primary2.5Hz40s protocol, including the eight numerical matches above.

The 28 conflicting candidate-key groups in the automated export include such
label disagreements; they are not28 independent failed animals. Parallel
date blocks (for example A/B and I/J in one LFP sheet) are resolved by the
nearest preceding date header to the left, not by propagating columnA's date
across the entire row. Every representation remains a candidate with
`IndependentTrialIdentityEstablished=False`.

## Complete audit coverage and safeguards

The seven distinct workbooks contain118 visible worksheets,35,541 nonempty
cells and3,782 formulas. No hidden rows, columns or sheets were present. Five
defined names in the ControlZT3 workbook point to a tau chart; no worksheet-local
defined names or explanatory integration definition was found. All formulas
have cached values;37 cached cells contain `#DIV/0!`, retained without repair.
There is no method-keyword cell containing a PopSpike definition, artifact-
blanking description, sampling definition or integration-window explanation.
This is a statement about inspected workbook content, not proof that no external
Igor procedure ever existed.

The main exports are:

- `all_nonempty_cells.csv`: every populated cell, original/cached type and value,
  formula, raw OOXML value/formula text, number format, hidden flags, notes and
  hyperlink. Raw XML is retained so a binary floating serialization artifact is
  not mistaken for recorded17-digit measurement precision.
- `formula_and_cached_cells.csv`, `psp_ps_sheet_cells.csv` and
  `sheet_inventory.csv`: formulas, PS/PSP sheet context and all sheet metadata.
- `lfp_integral_candidates.csv`:1,756 table representations, not independent
  trials;394 refer to the10-Hz/30-s protocol. It retains missing values, original
  labels, explicit-versus-ordinal repeat evidence and cohort lookup status.
- `duplicate_representation_comparison.csv`:398 repeated candidate-key groups,
  with28 conflicting numerical sets and exact cell lists.
- `workbook_structure.json` and `workbook_audit_manifest.json`: all seven input
  identities and before/after checksum agreement, scripts and operation counts.

The authoritative excluded EpilepticZT8 animal240515 remains explicitly marked
`EXCLUDED` in any candidate lookup and is never admitted. ControlZT3 animal250401
does not appear among the exact dated integral candidates. Opaque mouse labels
are not silently mapped to either exclusion. The included EpilepticZT15 animal
250402 remains a distinct identity; no substring/date-prefix exclusion is used.
`CohortStatus` is a lookup of the literal workbook date, not an endorsement of a
possibly mislabeled block or proof of matching acquisition identity.

The original seven workbook checksums are unchanged after inspection. Previous
AppendixB numerical tables, figure, PDF, ZIP, statistical results and scientific
code are not edited by this workbook audit.
