# Kabeer database — resolved and trusted provenance ledger
**Snapshot: 2026-10-13** · Based on reviewed Clarified V2 cohort ledger plus final decisions made later in this thread.

**Scope:** The trustworthy deliverable is a resolved *animal/source/protocol decision ledger*, NOT a final table of validated K⁺ concentrations or kinetics. Codex has direct access to all raw data and must establish trace-level trust independently. The original V2 snapshot bundled here still includes 240515; this export overlays the later final user exclusion. The 45-animal heavy run has not been demonstrated to reach `GO`.

## Current definitive counts

| Condition | ZT3 | ZT8 | ZT15 | Included animals |
|---|---:|---:|---:|---:|
| Control | 7 | 8 | 6 | 21 |
| Epileptic | 6 | 8 | 10 | 24 |
| **Total** | **13** | **16** | **16** | **45** |

- Candidate folders: **47**; final exclusions: Control ZT3 `250401` and Epileptic ZT8 `240515`.
- **88 expected animal-region datasets**: 43 paired DH/VH animals plus 2 one-region animals; **352 potential animal-region-protocol slots** with 4 primary protocols. These are design maxima, not verified observations.
- Animal/date folder is the independent biological unit; at least one usable technical repeat suffices. Do not count repeats as independent animals.

## Full experiment-by-experiment decision ledger

**Status legend:** `Standard` = included, provenance resolved, trace QC still pending; `Special` = included, named exception or sensitivity audit; `Blocked` = included but an identified calibration or coverage issue requires repair; `Exclude` = excluded from final primary analysis.

| Condition | ZT | Animal date | Regions | Decision | PXP workspace | Specific exception or pending task |
|---|---:|---|---|---|---|---|
| Control | 3 | `230925` | DH;VH | **Blocked** | `230925_Exp_bis.pxp` | PRIMARY_10HZ30_GAP_VH;OSCILLATION_SENSITIVITY |
| Control | 3 | `230926` | DH;VH | **Standard** | `230926Experiment.pxp` | Standard final waveform + calibration QC |
| Control | 3 | `231002` | DH;VH | **Standard** | `231002_Experiment.pxp` | Standard final waveform + calibration QC |
| Control | 3 | `231003` | DH;VH | **Standard** | `231003_Experiment.pxp` | Standard final waveform + calibration QC |
| Control | 3 | `231010` | DH;VH | **Standard** | `231010_Experiment.pxp` | Standard final waveform + calibration QC |
| Control | 3 | `240430` | DH;VH | **Special** | `240430_Sham_Experiment.pxp` | PRE_BARIUM_ONLY |
| Control | 3 | `240502` | DH;VH | **Special** | `240502_Sham_Experiment.pxp` | PRE_BARIUM_ONLY |
| Control | 3 | `250401` | DH;VH | **Exclude** | `250401_ZT3_Experiment.pxp` | HISTORICAL_LEDGER_EXCLUSION |
| Control | 8 | `240205` | DH;VH | **Standard** | `240205_Experiment.pxp` | Standard final waveform + calibration QC |
| Control | 8 | `240206` | DH;VH | **Standard** | `240206_Experiment.pxp` | Standard final waveform + calibration QC |
| Control | 8 | `240213` | DH;VH | **Special** | `Redo_Experiment_13.pxp` | PXP_OVERRIDE_RESOLVED |
| Control | 8 | `240214` | DH;VH | **Special** | `Redo_Experiment_14.pxp` | PXP_OVERRIDE_RESOLVED |
| Control | 8 | `240220` | DH;VH | **Standard** | `240220_Experiment.pxp` | Standard final waveform + calibration QC |
| Control | 8 | `240228` | DH;VH | **Standard** | `240228_Experiment.pxp` | Standard final waveform + calibration QC |
| Control | 8 | `240312` | DH;VH | **Standard** | `240312_Experiment.pxp` | Standard final waveform + calibration QC |
| Control | 8 | `250204` | DH;VH | **Standard** | `250204_Experiment.pxp` | Standard final waveform + calibration QC |
| Control | 15 | `240222` | DH;VH | **Standard** | `240222_Experiment.pxp` | Standard final waveform + calibration QC |
| Control | 15 | `240226` | DH;VH | **Standard** | `240226_Experiment.pxp` | Standard final waveform + calibration QC |
| Control | 15 | `240227` | DH;VH | **Standard** | `240227_Experiment.pxp` | Standard final waveform + calibration QC |
| Control | 15 | `240325` | DH;VH | **Standard** | `240325_Experiment.pxp` | Standard final waveform + calibration QC |
| Control | 15 | `240326` | DH;VH | **Standard** | `240326_Experiment.pxp` | Standard final waveform + calibration QC |
| Control | 15 | `240411` | DH;VH | **Special** | `240411_Experiment.pxp` | EXCEL_DATE_CORRECTION |
| Epileptic | 3 | `240319` | DH;VH | **Standard** | `240319_Pilo_Experiment.pxp` | Standard final waveform + calibration QC |
| Epileptic | 3 | `240321` | DH;VH | **Standard** | `240321_Pilo_Experiment.pxp` | Standard final waveform + calibration QC |
| Epileptic | 3 | `240403` | DH;VH | **Standard** | `240403_Pilo_Experiment.pxp` | Standard final waveform + calibration QC |
| Epileptic | 3 | `240418` | DH;VH | **Standard** | `240418_Pilo_Experiment.pxp` | Standard final waveform + calibration QC |
| Epileptic | 3 | `240516` | VH | **Special** | `240516_Pilo_Experiment.pxp` | VH_ONLY |
| Epileptic | 3 | `250127` | DH;VH | **Standard** | `250127_Experiment.pxp` | Standard final waveform + calibration QC |
| Epileptic | 8 | `240404` | DH;VH | **Standard** | `240404_Pilo_Experiment.pxp` | Standard final waveform + calibration QC |
| Epileptic | 8 | `240514` | DH;VH | **Standard** | `240514_Pilo_Experiment.pxp` | Standard final waveform + calibration QC |
| Epileptic | 8 | `240515` | DH;VH | **Exclude** | `240515_Pilo_Experiment.pxp` | USER_FINAL_QC_EXCLUSION |
| Epileptic | 8 | `250128` | DH | **Special** | `250128_Experiment.pxp` | DH_ONLY |
| Epileptic | 8 | `250219` | DH;VH | **Standard** | `250219_Experiment.pxp` | Standard final waveform + calibration QC |
| Epileptic | 8 | `250327` | DH;VH | **Standard** | `250327_Pilo_ZT8_Experiment.pxp` | Standard final waveform + calibration QC |
| Epileptic | 8 | `250415` | DH;VH | **Special** | `250415_ZT8_Pilo_Experiment.pxp` | NO_NOTEBOOK_LOAO;PXP_OVERRIDE_RESOLVED |
| Epileptic | 8 | `250505` | DH;VH | **Special** | `250505_ZT8_Pilo_Experiment.pxp` | OSCILLATION_SENSITIVITY |
| Epileptic | 8 | `250506` | DH;VH | **Special** | `250506_ZT8_Pilo_Experiment.pxp` | OSCILLATION_SENSITIVITY;VH_STRATUM_ORIENS |
| Epileptic | 15 | `250121` | DH;VH | **Standard** | `250121_Experiment.pxp` | Standard final waveform + calibration QC |
| Epileptic | 15 | `250122` | DH;VH | **Special** | `250122_Experiment.pxp` | EXCEL_DATE_CORRECTION |
| Epileptic | 15 | `250211` | DH;VH | **Standard** | `250211_Experiment.pxp` | Standard final waveform + calibration QC |
| Epileptic | 15 | `250226` | DH;VH | **Standard** | `250226_Experiment.pxp` | Standard final waveform + calibration QC |
| Epileptic | 15 | `250402` | DH;VH | **Special** | `250401_ZT15_Pilo_Experiment.pxp` | PXP_FILENAME_DATE_ALIAS |
| Epileptic | 15 | `250403` | DH;VH | **Standard** | `250403_ZT15_Pilo_Experiment.pxp` | Standard final waveform + calibration QC |
| Epileptic | 15 | `250422` | DH;VH | **Standard** | `250422_ZT15_Pilo_Experiment.pxp` | Standard final waveform + calibration QC |
| Epileptic | 15 | `250424` | DH;VH | **Blocked** | `250424_ZT15_Pilo_Experiment.pxp` | VH_CALIBRATION_MISMATCH;LOW_FREQUENCY_K_MISSING |
| Epileptic | 15 | `250429` | DH;VH | **Standard** | `250429_ZT15_Pilo_Experiment.pxp` | Standard final waveform + calibration QC |
| Epileptic | 15 | `250430` | DH;VH | **Standard** | `250430_ZT15_Pilo_Experiment.pxp` | Standard final waveform + calibration QC |

## What is trusted right now

1. **Trusted for cohort and provenance:** all 47 decisions and the 45-animal final primary cohort; reviewed PXP workspace overrides, canonical date corrections, special recording-layer and missing-region metadata, technical-repeat policy, and primary protocol definitions.
2. **Historical calibration references, not automatic physical validation:** the date-specific PXP equations in the separate calibration-reference CSV, and four `250424 VH` Excel K⁺ peak increments. The latter are comparison benchmarks, not validated DAT outputs.
3. **Not yet certified:** the full trace-by-trace K⁺ calibrated amplitudes, kinetic EF, robustness slopes, animal-level statistical contrasts, and 45-animal final analysis. The last reported clarified full preflight returned `NO_GO`; the subsequently patched scientific rules passed six tests but were not shown to complete a fresh full preflight.

## Critical exceptions Codex must resolve / preserve

| Date | Resolved scientific policy | Remaining computational work |
|---|---|---|
| Control ZT3 `230925` | Retain noisy historically included VH recordings; use confirmed 230926 calibration provenance; no automatic noise exclusion. | Restore/verify VH `10Hz_30s` waveform and exact trace QC. This was absent in the earlier reconciled domains. |
| Epileptic ZT8 `240515` | **Exclude entire animal** by final user decision, notwithstanding earlier K4/K1 reconstruction plan and historical Excel inclusion. | Ensure no cohort builder overwrites `Include=False`; remove obsolete required K1 rescue gates. |
| Epileptic ZT15 `250424` | Keep animal. VH uses new K2 sensor, preferred calibration ABF `25424003.abf` per notebook; historical PXP equation exists. | DAT-calibrated 10Hz10/10Hz30 values differed from Excel by **84.59%** and **93.70%** in two matched comparisons. Do not use invalid DAT K values. Validate raw PXP + same-sensor equation, reconstruct 5Hz if usable; do not force 2.5Hz; >=3 protocols are sufficient. |
| Epileptic ZT8 `250505`, `250506` | Oscillation/no-50-Hz-filter comments indicate noise, not automatic biological trace exclusion. | Compare Igor binomial-100 with primary processing; audit quantitatively without globally excluding animals. |
| Epileptic ZT8 `250506 VH` | Ventral electrode in stratum oriens near CA2, rather than normal CA1 stratum radiatum. | Perform recording-layer exclusion sensitivity. |
| Epileptic ZT8 `250415` | Include Excel-listed experiment; use full selected PXP; no notebook. | Leave-one-animal-out sensitivity. |
| Epileptic ZT3 `240516`; Epileptic ZT8 `250128` | VH-only and DH-only, respectively. | Include in marginal regional statistics, not DH–VH animal-paired tests. |

## Historical 250424 VH amplitude checks

| Protocol | Trial | Kabeer Excel ΔK peak (mM) |
|---|---:|---:|
| 10Hz_10s | 1 | 0.38194 |
| 10Hz_10s | 2 | 0.16053 |
| 10Hz_30s | 1 | 0.31254 |
| 10Hz_30s | 2 | 0.23189 |

Historical VH PXP equation: `K(V)=32.1071*exp(V/0.937823)-28.6695`. Do not assume PXP-zeroed V and DAT raw V share units or gain. K2 sensor identifier is distinct from recorded acquisition sampling rate (10 kHz).

## Codex contract: build the genuinely trusted numerical ledger

From direct access to all recordings, emit a long-form **animal × region × protocol × trial** file containing:

`Condition, ZT, AnimalID, DateCode, Region, RecordingLayer, ProtocolID, Repeat, SourceFile, RawSignalSource, Channel, StimulusWindow, RawUnits, CalibrationSourceFile, CalibrationExpression, CalibrationUnits, CalibrationValidationError, PreStimBaseline, DriftCorrection, SmoothingMethod, EventAlignmentQC, TraceUsable, TraceQCReason, PeakDeltaK_mM (when validated), RiseTime_25_75_s, DecayTime_75_25_s, EF_AC, LogEF_AC, TechnicalRepeatCount, SourceSelectionReason, HistoricalExcelAgreement, SensitivityFlags`.

- Then aggregate trial measurements to animal–region–protocol and subsequently animal-level contrasts. Preserve source-level raw flags and do not double count technical trials.
- Primary protocols: `2.5Hz_40s`, `5Hz_20s`, `10Hz_10s`, `10Hz_30s`; 100Hz is LFP/conditioning only. Robustness needs >=3 distinct valid primary protocol points.
- Use **EF_AC = R/C = decay_time(75-25)/rise_time(25-75)**, log-transform for inference; explicitly preserve any reciprocal legacy EF name.
- If a trace lacks validated calibration, retain raw voltage timing/QC information but do not label amplitude as mM or rate as mM/s.
- No automatic success on `250424 VH` or `230925 VH 10Hz30`; require waveform-matched, calibrated/processed reproducible evidence.

## Essential files for Codex

1. **Current patched local** `K_BUFFERING_FULL_DATASET_CLARIFIED_V2/` with runner/tests; original uploaded V2 package is older and still contains a 46-animal cohort.
2. `K_BUFFERING_FULL_DATASET_PIPELINE/` engine invoked by V2.
3. This CSV resolved-decision ledger, `Cohort_Final.csv`, and source-calibration / protocol-rule ledgers.
4. Existing `full_dataset_clarified_v2_fixed_20260903_114642` run: preflight status/checks/failures, calibration-equation/zeroing audit, raw PXP/DAT features, reconciliation source-candidate tables and smoothing audit.
5. Direct `Kabeer_data/` filesystem, particularly `250424` DAT/PXP/ABF/notebook and `230925`/`230926` source/calibration files; historical Excel workbooks for inclusion and amplitude cross-checks.

**Provenance caveat:** The detailed rows were derived from the earlier clarified V2 cohort scan and overlaid with conversation-final decisions. File counts are from the earlier scan, not fresh Codex inspection. The output is a current trusted **decision/metadata ledger**, not a fresh verification that every original source file remains accessible or that every extracted kinetic value passes QC.
