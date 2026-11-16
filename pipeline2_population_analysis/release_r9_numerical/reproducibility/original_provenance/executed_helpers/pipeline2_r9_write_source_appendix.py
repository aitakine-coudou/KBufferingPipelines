from pathlib import Path
r=Path(Path('/tmp/pipeline2_r9_current').read_text().strip()).resolve()
def link(label,rel):return f'[{label}]({r/rel})'
text=f'''# R9 source decisions — supporting appendix

This appendix supports the advanced population database and report. It does not replace their metric-specific sample sizes or statistical results. All source files, R4–R8 results, original PXP operations and earlier R9 output versions remain unchanged. No staging, commit, merge or push was performed.

## Frozen primary dataflow

1. **01_population_extraction:** fresh extraction of the 32 included ZT8/ZT15 animals, with the 200 accepted R7 ZT3 rows per domain reused rather than recalculated. The initial executed source is preserved.
2. **02_population_adjudicated:** unique recorded folder relocations, exact recorded import tuples, same-session fixed-export checks and final-read source identity were adjudicated. All 200 R7 scientific numeric values per domain and their 5,600 metric-eligibility records agree exactly with their original R7 CSV values. The pre-existing R7 `230925` repairs and conservative `250127` per-metric rules are retained.
3. **03_supported_extension is the frozen primary input:** six voltage rows and one historical row replace the corresponding 02 rows using additional acquisition evidence. No other primary feature values were changed. The primary interfaces are {link('voltage trial features','03_supported_extension/voltage_trial_features.csv')}, {link('historical trial features','03_supported_extension/historical_trial_features.csv')}, {link('per-metric eligibility','03_supported_extension/per_trial_metric_eligibility.csv')} and {link('current source ledger','03_supported_extension/source_decision_ledger.csv')}. The {link('extension lineage','03_supported_extension/SOURCE_EXTENSION_LINEAGE.json')} identifies the precise parents.

There are **45 animals, 88 animal-regions, 704 voltage trial identities and 700 stored historical trial identities**. The design contains 352 potential animal-region-protocol slots per domain. These are source/design counts, not usable biological sample sizes. Missing or rejected measurements retain explicit reasons; one valid technical trial can support an animal-protocol estimate. Control ZT3 `250401` and Epileptic ZT8 `240515` are absent. Epileptic ZT15 `250402`, whose approved PXP filename contains `250401`, remains included.

The copied `03/per_wave_reconstruction.csv` is the **original PXP-only replay audit from 02**. Current admission decisions use the 03 source ledger plus the explicit extension lineage, which records the later DAT restoration; it is not appropriate to read the copied audit as an unqualified current source-admission table.

## Source decisions and retained exceptions

| Case | Evidence and current disposition |
|---|---|
| Control `240213`, VH `10Hz_30s`, repeat 2 | Raw arrays are identical to repeat 1. Repeat 2 is rejected in both domains and cannot supply an independent technical repeat. Repeat 1 and the animal remain. |
| Control `240228`, VH `10Hz_10s`, stored K repeat 1 | The recorded sensor assignment uses repeat-2 voltage. Its numerical historical replay succeeds, but source identity fails. The erroneous historical repeat 1 is rejected; the valid voltage repeat 1 and historical repeat 2 remain. |
| Control `240205` and `240312` | Stored K outputs were moved into `Old K+ Waves`/`RawData`. A unique complete-wave-name/history-symbol crosswalk recovers the recorded lineage; no coefficient or waveform is altered. |
| Control `240220` | Twelve pre-smoothing historical inputs were absent from the final voltage snapshot. Exact recorded DAT import tuples and the fixed R6 G9 export method, followed by recorded operations, reproduce all 20 voltage and all 20 K comparison waves at the existing tolerance. This restores the missing historical input states. |
| Epileptic `240404`, VH `10Hz_30s`, repeats 1/2 | Missing PXP import history is resolved by DAT group 1, series 8/14, sweep 1, trace 2/ADC3, acquisition labels and notebook entries. Fixed same-session export checks match the saved voltage waves; no gain or tissue target is fitted. |
| Control `240312` and `240325`, DH `5Hz_20s`, repeats 1/2 | Four metadata-only replacements. Imported filenames say `5Hz40`; the exact DAT series 16/20 labels and notebooks say **5Hz20sec**. The recorded tuples establish the protocol crosswalk. Scientific feature values remain unchanged. |
| Epileptic `250415`, DH `10Hz_30s`, PXP repeat 2 | The approved PXP explicitly renames the **third acquisition**, group 1 series 19, to selected repeat label 2. DAT identifies a distinct `train10Hz30sec` recording. Both acquisition repeat 3 and selected analysis label 2 are documented; no extra biological or technical count is invented. Missing-notebook sensitivity remains applicable. |
| Epileptic `250211`, VH `10Hz_10s`, repeat 1 | The final PXP voltage had been overwritten by repeat-2 input after the original K assignment. Exact DAT identity, fixed G9 export and the recorded divide by ten reproduce all 20 comparison voltage waves (maximum error 2.27e-7 V) and all 20 K outputs (maximum error 1.67e-6 hKU). The genuine prior voltage state supplies a versioned replacement; the unchanged original K repeat 1 is now reproduced and admitted subject to metric QC. |

For the recovered `250211` voltage, current `SourceFile` is `slice1_VHC.dat`, SHA256 `0c47824d24f73a792dd9fec1aabeef405c91a0cd439df114277219c9118d9f30`, and units are **V**. The historical output remains `root:K_VH_10Hz10s_1` in the original PXP, with **hKU** units. Both ledger rows have physical admission false. The retained `PXPFile`, `OriginalObservedPXPWave` and legacy `FinalReadImports`/`FinalReadIdentityVerified` describe the **original final PXP snapshot**, including its wrong repeat-2 state. Current DAT truth is recorded by `SourceFile`/`SourceSHA256`, the versioned waveform identity, `SourceVerified` and `SourceVerificationScope`.

The {link('current exception ledger','provenance/CURRENT_SOURCE_EXCEPTION_LEDGER.csv')} contains exactly **22 historical source failures and one voltage source failure**. Of the historical failures, two are the duplicate/wrong-repeat cases above. The other **20 strict replay/input failures** are:

- Control `240222`: VH `2.5Hz_40s`, both repeats, finite stored-versus-replay mismatches.
- Control `240325`: all 16 primary historical waves, with unresolved recorded `Smooth 60` runtime behavior.
- Epileptic `250402`: DH `2.5Hz_40s`, repeat 1, required historical input state unavailable.
- Epileptic `250429`: DH `10Hz_30s`, repeat 2, required historical input state unavailable.

All remain out of primary historical analysis. The {link('precision endpoint table','strict_replay_endpoint_impact/strict_replay_endpoint_impact.csv')} preserves 294 metric comparisons for the original 21 failures: 18 finite mismatches and three absent inputs. Subsequent `250211` recovery resolves one absent input; {link('current replay status','provenance/REPLAY_FAILURE_CURRENT_STATUS.csv')} makes this version distinction explicit. The 18 finite comparisons change **zero metric-QC decisions**, but their waveform assertions remain failed. Maximum discrepancies include EF 0.020556, decay time 0.311761 s, tau 0.101151 s and peak 0.005340 hKU. No tolerance or threshold was weakened.

## 250424 and physical calibration

The existing `250424` VH 10-Hz historical outputs reproduce their recorded K2 expression. This is historical evidence, not physical certification. Both VH 5-Hz and both VH 2.5-Hz historical primary rows remain absent in 03.

A separately evaluated **qualified 5-Hz candidate** applies the same-session expression to the current PXP voltage, with no original 5-Hz assignment or established historical input zero. ADC3, V units, 10-kHz sampling and gain/scaler metadata are recorded, but the native DAT-to-PXP filter transfer remains unresolved. The public {link('candidate features','qualified_250424_shape_candidate/candidate_trial_features.csv')} and {link('conditional QC/invariance table','qualified_250424_shape_candidate/candidate_metric_qc_and_invariance.csv')} use `QualifiedHistoricalCandidate`, outside normal primary ingress. **Every candidate row has primary admission false and every metric has `Eligible=False`.** `ConditionalShapeMetricEligible` reports only the separate numerical QC/invariance diagnostic.

The fixed +0.01-V diagnostic uses the unchanged R7 tolerance (rtol 1e-5, atol 1e-7). Conditional passes are repeat 1 rise/decay time, EF, t1e and tau; repeat 2 rise/decay time, EF, log EF and t1e. Repeat-1 log EF and repeat-2 tau fail the strict numerical invariance test. No amplitude, absolute rate, absolute exposure or undershoot-magnitude admission is granted. No 2.5-Hz historical recovery was forced. Candidate array hashes and source scope are recorded in {link('candidate lineage','qualified_250424_shape_candidate/LINEAGE.json')}.

**No R9 historical result is certified physical mM, physical ΔK or independently measured resting K.** Historical reproduction, source identity, per-metric usability and physical calibration are separate states throughout.

## Parse warnings, verification and provenance

All **59 PXP parse warnings in 29 newly read files** were inspected at their original byte offsets. They are 384-byte header-only, zero-point, zero-dimension numeric waves named `Average`, `PS1 start` or `PS1 end`, entirely in LFP folders. No recognized primary K/voltage wave name is affected. The existing reader requests one numeric sample because `np.prod(())` is one for an empty dimension tuple. The reader was not changed. Full per-file errors and the {link('binary-header classification','provenance/PXP_PARSE_ERROR_CLASSIFICATION.csv')} remain available.

Owned source changes comprise three new scripts, one new regression-test file, and explicit `allowed_zts` parameters in two existing metric-admission helpers; their ZT3 defaults and all metric equations/thresholds are unchanged. The final owned regression run passes **44 tests and eight subtests**. {link('Changed-file inventory','provenance/EXTRACTION_CHANGED_SOURCE_INVENTORY.csv')}, {link('executed-helper hashes','provenance/executed_helpers/HELPER_SHA256.json')}, exact commands/logs and executed source snapshots preserve reproducibility. One failed native-export probe's original helper is explicitly labeled reconstructed from its recorded guard edit; the successful retry source is directly preserved.

Both the {link('02 frozen CSV manifest','provenance/EXTRACTION_TABLES_FROZEN_SHA256.json')} and {link('03 frozen CSV manifest','provenance/SUPPORTED03_TABLES_FROZEN_SHA256.json')} were rechecked after packaging. A direct 03 ledger check confirmed the recovered `250211` animal/region/protocol/repeat, V versus hKU units, exact DAT parent hash and false physical-admission flags. No primary tables were changed after freezing.
'''
(r/'SOURCE_DECISIONS.md').write_text(text)
print(str(r/'SOURCE_DECISIONS.md'))
