# Pipeline 2 scientific and provenance audit

Audit date: 2026-10-09. This document records source inspection and read-only checks of existing artifacts. It does not certify a finalized analysis. No scientific code, raw recordings, calibrations, result tables, statistics or plots were changed or regenerated.

## Evidence notation and conclusion

Root is `/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace`. Exact path aliases:

- **B** = `/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE`
- **C** = `/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2`
- **R0** = `B/runs/full_dataset_20260822_172504`
- **R1** = `B/runs/full_dataset_clarified_v2_20260902_221905`
- **R2** = `B/runs/full_dataset_clarified_v2_fixed_20260903_114642`
- **P** = `B/src/kbuffer_full/pipeline.py`; **S** = `B/src/kbuffer_full/statistics.py`; **G** = `B/src/kbuffer_full/plotting.py`
- **E** = `C/engine/k_buffering_local_pipeline.py` (byte-identical to `B/src/kbuffer_full/local_trace.py`)
- **D** = `C/scripts/extract_dat_primary_protocols.py`; **R** = `C/scripts/reconcile_sources.py`

`DESCRIBED` is a specification; `IMPLEMENTED` is source/config evidence; `EXECUTED` requires matching existing stage records and outputs; `VALIDATED` requires tests and independent checks for the stated scope. `PENDING`, `FAILED` and `[TO VERIFY]` are not success states. The narrow arithmetic checks below do not make whole analysis families scientifically VALIDATED.

The August run has recorded completed two-domain statistics. Both September candidates have preprocessing artifacts, but R2 is explicitly `NO_GO` and neither has final statistics. The live 45-ID cohort/gate policy differs from the 46-ID September snapshots and is internally inconsistent with the ledger application script. The principal blockers are authority/identity, historical calibration fidelity, unresolved source/QC gates, the reconciliation-to-statistics interface, missing scaling estimators, and an incomplete downstream phenotype contract.

## Experimental hierarchy and identity

Intended hierarchy: `Condition → ZT → Animal → DH/VH → protocol → technical trial`. Tables encode the Pilocarpine cohort as `Epileptic`; retain that value with an explicit terminology crosswalk.

P:143–167 constructs `AnimalID=Condition_ZT_DateCode` from six-digit recording folders. All 47 live ledger dates and IDs are distinct. These are **recording/date proxy IDs**. A unique date, or an ID that embeds ZT, does not independently prove a biological animal or prove that ZT is between animals. An animal identity crosswalk, within-animal DH/VH acquisition confirmation, and any repeated animal across dates/ZT remain `[TO VERIFY]`. No animal n was inferred from waveform/file/trial counts. Control and Pilocarpine are modeled as independent cohorts in code; physical identity confirmation must precede final inference.

| Condition | ZT | Live C ledger included IDs | September run included IDs |
|---|---:|---:|---:|
| Control | 3 | 7 | 7 |
| Control | 8 | 8 | 8 |
| Control | 15 | 6 | 6 |
| Epileptic | 3 | 6 | 6 |
| Epileptic | 8 | 8 | 9 |
| Epileptic | 15 | 10 | 10 |
| Total | | **45** | **46** |

C `config/Cohort_Final.csv` excludes Control ZT3 `250401` and Epileptic ZT8 `240515`. The latter has `EXCLUDE_FINAL_QC` / `MID_EXPERIMENT_SENSOR_CHANGE_INTERRUPTION_AND_CALIBRATION_DISCONTINUITY`. Both September `00_preflight/cohort_manifest.csv` snapshots include 240515. C `config/LEDGER_SUMMARY.json`, README, XLSX-associated documentation, `LAST_AMBIGUITY_CHECK.json`, ledger builder, and `apply_clarified_ledger.py:16-23` still describe/expect 46. Live final preflight and its test expect 45. This is a policy divergence, not an author-approved decision established by this audit.

Known acquisition absences: Epileptic ZT3 `240516` is VH-only; Epileptic ZT8 `250128` is DH-only. The live ledger therefore expects 43 paired proxy IDs plus two singletons (88 region cells); the September ledger expects 44 pairs plus two singletons (90 cells).

Actual R2 usable primary `10Hz_30s` availability in `01_extracted_clarified/all_protocol_features.csv`, identical across the two legacy domain labels:

| Condition × ZT | DH observations | VH observations | Shared proxy-ID pairs |
|---|---:|---:|---:|
| Control ZT3 | 7 | 6 | 6 |
| Control ZT8 | 8 | 8 | 8 |
| Control ZT15 | 6 | 6 | 6 |
| Epileptic ZT3 | 5 | 6 | 5 |
| Epileptic ZT8 | 9 | 8 | 8 |
| Epileptic ZT15 | 10 | 10 | 10 |

This is 89 primary region observations from 46 proxy IDs, with 43 complete pairs. Control `230925` VH is the additional primary-QC absence. These counts describe R2, not the unexecuted current 45-ID policy. Missingness varies by metric/domain/protocol, so final n must come from each actual estimand's analysis set.

Four clarified primary protocols are `2.5Hz_40s`, `5Hz_20s`, `10Hz_10s`, `10Hz_30s`. Their drives are 100, 100, 100 and 300 nominal pulses respectively. `100Hz_1s` is retained separately for conditioning/sensitivity. Protocols and usually one or two usable trials repeat within each animal-region. R:72–114 aggregates trials before inference; one usable trial is allowed but does not estimate within-unit repeatability.

Special provenance includes 250506 VH stratum oriens near CA2, 250415 missing notebook, and recorded date aliases (Control 240411 versus duplicate 240326; Epileptic 250122 versus duplicate 250121; folder 250402 with PXP filename 250401). Evidence: C `config/Cohort_Final.csv`, `config/Resolved_Ambiguities.csv`, `scripts/build_clarified_ledger.py:48-50`. These require explicit sensitivity/identity handling, not silent renaming.

## Source map and calibration branches

All 47 live `RelativeFolder/FinalPXP` mappings exist under `/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/Kabeer_data`. Their per-folder PXP/DAT/ABF/RLT/notebook counts match the ledger. The six condition/ZT workbooks exist, including `Kabeer_data/Control Experiment/ZT3/ZT3_Experiment.xlsx` and `Kabeer_data/Epileptic Experiment/ZT8/Pilocarpine ZT8 Experiment.xlsx`; their biological identity content was not independently re-audited. The complete raw extension inventory and historical collections are in the repository map.

P:364–396 uses `VoltagePXP` for original PXP voltage and `ExactHistoricalK` for stored calibrated Igor waves. C changes raw preference to DAT, with PXP fallback. R:164–177 retains the legacy Domain strings while adding `SourceType`, `OriginalDomain`, `ClarifiedDomain` and candidate provenance. Therefore a September `VoltagePXP` row can actually be DAT-derived, and `ExactHistoricalK` mixes historical-equation-applied-to-DAT and stored-PXP-K sources. These remain distinct source branches even though legacy labels coincide. This DAT-first policy differs from the handoff's PXP-primary/DAT-fallback wording and needs author nomination.

| R2 stage | Recorded output / counts |
|---|---|
| PXP extraction | `01_pxp_extracted/EXTRACTION_SUMMARY.json`: 47 manifest rows, 46 successful IDs, 0 failed, 1,782 trace rows, 881 protocol rows |
| DAT extraction | `01_dat_raw/DAT_EXTRACTION_SUMMARY.json` and features: 698 rows; 682 SUCCESS, 15 SERIES_NOT_UNIQUE, 1 MANUAL_EXCLUDE |
| ABF audit | `01_abf_audit/ABF_AUDIT_SUMMARY.json`: 209 files; 103 calibration, 77 continuous experiment, 29 unclassified |
| History extraction | `01_calibration_provenance/CALIBRATION_PROVENANCE_SUMMARY.json`: 908 equations, 466 zero operations, equations for 43/46 IDs |
| DAT calibration | `01_dat_calibrated/CALIBRATION_APPLICATION_SUMMARY.json`: 582 usable inputs, 522 calibrated rows, 60 without calibration |
| Reconciliation | `01_extracted_clarified/EXTRACTION_SUMMARY.json`: 1,431 selected primary trace rows, 709 protocol aggregates |

R2 raw domain: 720 selected rows, 686 usable (582 DAT and 104 PXP fallback), 355 aggregates. Calibrated domain: 711 selected rows, 684 usable (518 historical DAT and 166 stored PXP), 354 aggregates. Each domain has 24 single-trial aggregates. The 1,788-row `source_selection_audit.csv` includes selection before removal of 100Hz and must not be interpreted as the primary trace count.

Control ZT15 240222, 240226 and 240227 report history scan SUCCESS but zero equations. The 60 DAT calibration failures are 12 Control240228 rows and 16 each for Control240222/240226/240227. All 522 calibrated successes use `EXACT_WAVE_EQUATION`; no special-rule fallback succeeded. Relevant files are `01_calibration_provenance/calibration_provenance_status.csv` and `01_dat_calibrated/calibration_application_audit.csv`.

ABF is inventoried; R does not ingest an ABF waveform candidate. RLT files are present, but no operational RLT-recovery stage is called by the active runner. Neither presence proves calibration recovery, nor does ABF header/tag inventory establish experimental event alignment. No format substitutions were made in this audit.

## Calibration discrepancies requiring resolution

The implementation supports `K=C0+C1*x+C2*x²` or `K=A*exp(x/TauV)+C`. Source: C `scripts/extract_calibration_provenance.py:33-50` and `scripts/calibrate_dat_from_history.py:84-90`. The latter applies each equation to newly robust-zeroed/detrended DAT ΔV, then extracts baseline-relative K features. That is not automatically equivalent to the historical Igor processing chain.

1. **Historical reference voltage is not reproduced or checked.** `calibrate_dat_from_history.py:125` reads zero-operation records, but they are unused afterward; lines148–151 calibrate `raw_baseline_corrected`. The nonlinear response depends on voltage origin. Validity requires the actual sensor, expression, input units, zero operations and final stored-wave relationship, not only the formula text. C methods documentation says zeroing will be compared, but this comparison is not operationally enforced.
2. **Conflicting equations resolve to the first row.** `choose_equation:47-49` returns `exact.iloc[0]`. The R2 registry has 813 unique animal-region-protocol-repeat keys; 44 keys across 19 IDs have differing coefficient sets. History order does not establish which expression produced the accepted stored K wave. Control240220 primary DH/VH histories contain both polynomial and exponential equations.
3. **Exponential input scaling can be dropped.** R2 `01_calibration_provenance/calibration_equations.csv:249` begins four Control_ZT8_240220 primary expressions of the form `1.4*exp(1000*wave/142)-1.54`. Parser records TauV=142 without the numerator multiplier; transform uses `exp(x/142)`. None of the 522 applied DAT rows uses these four expressions (earlier polynomial rows were chosen). This is a demonstrated parser incompatibility, **not evidence of a propagated 1000-fold error in those existing outputs**.
4. **Negative total-baseline labels survive QC.** All 522 `BaselineTotalK_mM` values are finite; three are negative: Control_ZT15_240325 DH `10Hz_10s` repeats1/2 = −0.246, and Epileptic_ZT15_250121 DH `10Hz_10s` repeat1 = −3299.5243537. All three remain `USABLE_SELECTED` in reconciled historical-DAT traces. The strongest example is `R2/01_dat_calibrated/calibrated_dat_trace_features.csv:427` and `R2/01_extracted_clarified/HistoricalCalibratedK_Reconciled_trace_features.csv:557`. This invalidates an absolute-total-concentration interpretation at the imposed zero; it does not alone quantify error in baseline-subtracted dynamics.
5. **Sensor-segment table is not enforced as written.** `choose_equation:54-58` reads a `Protocols` field, whereas `Calibration_Segments.csv` has `ProtocolID`, then never uses the selected `segment`. The actual special cases are hard-coded. These include 230925 proxy calibration230926, 240515 K4→K1, and 250424 same-date VH fallback. Exact history matches take precedence before these cases.

The primary historical concentration branch must remain `[TO VERIFY]` for scientific interpretation until these issues are resolved with source-grounded checks. Do not replace missing relationships with a modern plausible calibration. Existing stored PXP K and newly recalibrated DAT must be assessed separately; these defects do not automatically invalidate every stored historical wave or the voltage branch.

## Kinetic definitions and EF sign

Effective per-protocol onset/offset and baseline come from P:287–294, timing overrides, or D's selected series. Typical onset is 30 s; offset is onset plus protocol duration; baseline is onset−20 through onset−1. E defaults are 30/60 s, baseline 10–29 s. E:120–140,1211–1221,1331–1362 specify Hampel 0.21 s/5σ, robust baseline line, detrending when drift exceeds 2×baseline residual noise, median baseline zeroing, 0.11s median prefilter and fourth-order1.5Hz zero-phase low-pass.

| Quantity | Actual operation | Units/interpretation |
|---|---|---|
| `PeakAmplitude` | Filtered maximum between onset and offset+15 s, local 0.30 s median amplitude with point fallback; E:1364–1375 | V or justified mM **excursion above baseline**, not absolute total K |
| Rise25–75 / decay75–25 | Interpolated inverse crossings on isotonic rise/decay envelopes; E:1383–1424 | Seconds; windows differ from full rise/recovery duration |
| Accumulation / clearance | Both positive `0.5*PeakAmplitude/duration` | V/s or justified mM/s; clearance magnitude, not signed dK/dt |
| Canonical EF | `EF_AccumulationOverClearance=RiseRate/ClearanceRate=DecayTime/RiseTime` | Dimensionless balance; high means faster accumulation relative to clearance |
| Legacy inverse | `EF_RiseOverDecay=RiseTime/DecayTime`, generic `LogEF`, `EBE=(rise-decay)/(rise+decay)`; E:331–336 | Inverse/sign-reversed convention coexists with canonical aliases; do not select by an ambiguous short name |
| Direct t1/e | First inverse decay-envelope crossing of peak/e minus peak time; P:273–284, D:190–200 | Seconds; distinct from fitted tau |
| `TauDecay_s` | Bounded `a*exp(-t/tau)+c` fit, usual 90→10% window, short-window fallback, soft_l1 loss, ≥8 samples; E:1277–1319 | Seconds; R²<0.8 is a review flag; no explicit optimizer-success gate |
| `PositiveExposure` | Positive-part trapezoid integral, onset through min(trace end, offset+120 s); E:1472–1487 | V·s or justified mM·s; divided by peak gives seconds |
| Undershoot | Coarse 1.01 s median trajectory, after offset/return; threshold max(3×noise,1%peak), ≥0.5 s; E:1450–1469 | Positive magnitude and negative signed forms; absent significant undershoot yields missing magnitude, not zero |

P:297–323 and D:211–235 correctly build canonical EF from compatible rates. S:47–48 uses only finite positive values for log; invalid/nonpositive values become missing. Protocol EF is a geometric mean of positive trial EFs, while rates and durations are arithmetic means (R:98–105; P:435–442). Therefore the trial identity need not hold between protocol-aggregate columns. Use the documented estimator rather than forcing aggregate equality.

E's inherited `_sensorV`/`_sensorVs` keys remain even on calibrated input. Generic aliases and explicit provenance/Units must govern interpretation. Voltage results cannot be labeled mM by column-name convention. EF is not a simple quality score, and nonlinear recalibration can change its threshold timings; branch agreement must be measured rather than assumed.

Read-only arithmetic/QC checks of R2's 1,431 existing selected trace rows:

| Check, restricted to strict+extension usable rows | VoltagePXP | ExactHistoricalK |
|---|---:|---:|
| Usable rows | 686 | 684 |
| Nonpositive/invalid canonical EF | 0 | 0 |
| EF identity mismatches among finite positive operands, relative tolerance1e−10 | 0 | 0 |
| `TAU_POOR_FIT` still present | 146 | 126 |
| `AUC_UNRESOLVED_NEGATIVE_END` still present | 136 | 131 |
| `NO_SIGNIFICANT_UNDERSHOOT` | 44 | 67 |

This verifies stored arithmetic consistency only. E:1540–1568 makes low raw SNR and primary threshold failure severe exclusions; other flags can remain usable. R aggregates without a separate tau/AUC eligibility rule. A metric-specific QC/missingness contract is necessary before interpreting these as uniformly valid phenotype vectors. Available-case undershoot means must not be presented as unconditional means.

## Load, robustness, resilience and vulnerability

Load is `Peak_RelativeTo2p5Hz = amplitude / same-animal-region-domain 2.5Hz_40s amplitude` (P:447–452; R:109–114). It is observed response amplitude, not nominal pulses/frequency or independently imposed drive. A missing/nonpositive normalizer makes load-dependent estimates missing. Within-animal normalization is a constant log-x shift and preserves that animal's fitted log slope; across animals it changes what “matched burden” means.

Robustness (S:214–226) is the absolute OLS slope of logEF versus log relative peak, with ≥3 points and ≥2 distinct loads; `1/(1+abs(slope))` is a descriptive score. Legacy R0 table06 has 88/86 animal-region rows (voltage/K), mostly five points (78/79 rows), so its slopes include 100 Hz. C's enhanced routine restricts four non-100-Hz protocols, requires ≥3 distinct protocols, adds R² and leave-one-protocol-out ranges when four exist. It lacks an explicit identical-x guard. No executed enhanced clarified output was found. Three-point or narrow-load estimates require instability reporting, not filled values.

S:228–278 implements two healthy-reference recovery models separately per ZT:

- All protocols: `log(T1e) ~ log(relative peak) + Region + ProtocolID`; initial minimum 8 healthy rows, training minimum 6.
- Primary 10Hz30: `log(T1e) ~ log(relative peak) + Region`; initial minimum 6 healthy rows, training minimum 5.

Entire target control animals are left out of their fit. Disease predictions average predictions from leave-one-control-animal-out fits. Resilience = predicted log recovery minus observed log recovery, so positive means faster-than-expected recovery. This avoids direct self-fitting in first-stage resilience. It conditions on relative amplitude, not equivalent absolute mM burden; a common regional slope and row-based training minima need review. Effective biological n, matrix rank, covariate overlap, missing protocol levels and uneven per-animal training weight are not certified by successful fitting.

S:280–287 defines vulnerability as minus the per-animal/region slope of resilience versus log relative peak (≥3 points, ≥2 distinct loads). Positive vulnerability means resilience worsens as this load increases. It inherits reference-fit uncertainty and amplitude-definition limitations; old table08 also mostly uses five protocols.

Bootstrapping the already-computed residuals/slopes does not propagate uncertainty from fitting the healthy reference. Exploratory `HealthyManifoldDistance` (S:289–322) omits the target row from its second-stage reference, but other controls' precomputed resilience residuals can depend on that target. Indirect leakage is a specific `[TO VERIFY]` concern requiring nested cross-fitting if this optional metric is retained.

“Wallraff-type” functionality is relative-amplitude-conditioned recovery; no standalone per-animal recovery-slope export was found. Absolute Buskila-style clearance measures are extracted, but an amplitude–absolute-clearance scaling fit/coefficient/inference was not found in unpacked source. `G:76-90` plots EF versus relative load, not that scaling law. `Clearance=kappa*RiseRate**beta` is DESCRIBED but no operational kappa/beta estimator/export was located. These missing estimators cannot be counted as executed because the handoff names them.

## Statistical units, uncertainty and multiplicity

S:58–67 bootstraps aggregated animal values within comparison strata, keeping independent conditions separate and paired regional differences as whole observations. This is not trial-level pseudoreplication, and is also not a nested trial/animal bootstrap. Paired DH/VH pivots match AnimalID; validity still depends on the underlying identity crosswalk. Primary per-ZT EF comparisons are independent disease effects within region, paired regional effects within condition, and independent-condition differences between paired VH−DH contrasts (S:167–196).

R0 `02_analysis/ANALYSIS_SUMMARY.json` records 20,000 bootstraps/seed20260821; smoke records 500/same seed. S applies deterministic offsets for component calls. S:69–103 enumerates sign flips through 20 pairs and independent labels when combinations≤100,000; otherwise it uses 100,000 Monte Carlo draws with hard-coded seed 20260817, without plus-one correction. Thus an `Exact` column name can describe a fallback approximation. Future records must state the method, stratum, n, seed and draw count actually used.

| Output/method | What is supported and what remains limited |
|---|---|
| Frequentist EF reference, S:111–129 | Animal geometric mean/median percentile-bootstrap CIs; SD(logEF), GSD, raw CV; chi-square log-SD CI; new-animal 80/95% PI=`exp(mean(logEF) ± t*s*sqrt(1+1/n))`. PIs assume normal logEF and differ from SD and mean CI. No IQR field found |
| Bayesian EF reference, S:131–142 | Secondary Jeffreys-prior normal-on-logEF posterior, 50,000 draws; not a hierarchical Bayesian model or full phenotype-vector reference |
| Technical repeatability, S:144–165 | First two clean primary trials; log-difference SD/√2; Bland–Altman limits; one-way ANOVA-style approximate ICC at k=2, pooled across region/ZT within condition. Pooled heterogeneity can inflate between-unit ICC |
| Biological variance, S:373–399 | Descriptive method-of-moments subtraction of pooled technical variance×mean(1/repeat count), truncated at zero; not a fitted variance-component model or interval |
| LOO, S:401–416 | Omits each entire animal for within-ZT EF Condition×Region interaction; does not cover all phenotypes/reference fits |
| Cross-ZT, S:418–458 | Primary paired-DV `Condition*ZT` OLS with HC3; sensitivity marginal `Condition*Region*ZT` OLS clustered by animal. These are asymptotic models, not the handoff's promised cross-ZT small-N permutation/bootstrap inference |

If true animals recur across ZT, the current paired-DV HC3 model would need an appropriate repeated-animal structure. Complete-pair inference and marginal-region inference also target different available populations when regions are missing.

Multiplicity is analysis-specific: primary EF contrasts use Holm across generated primary p-values (when statsmodels multiplicity support imports); reserve disease comparisons use BH within metric; reserve interactions use BH across interaction rows. Table05 `ExactVarianceP`, table14 `P`, and enhanced non100Hz robustness p-values have no adjustment established. Do not describe all nominal p-values as adjusted. The registry identifies exact output fields.

## Recorded source/QC failure and interfaces

R2 `01_final_preflight/FINAL_PREFLIGHT_STATUS.json` records seven failures: `PRIMARY_10HZ30_COVERAGE`, `ROBUSTNESS_MIN_3_PROTOCOLS`, both 240515 late-DH K1 recoveries, both 250424 calibrated VH recoveries, and `SMOOTHING_STABILITY`. Specific gaps: 230925 VH primary absent in both domains; 240515 DH only two primary protocols in both; 250424 VH calibrated only two. The stored smoothing audit has 18 pass/10 fail/68 blank rows across all selected sources; the gate's narrower usable noisy-DAT set has five failing/missing rows.

Current C `scripts/final_preflight.py:8,33-48` expects 45, removes 240515 checks and unconditionally passes smoothing with `NON_BLOCKING_WARNING`. `docs/METHODS_AND_SOURCE_POLICY.md` still says unstable smoothing stops the run. This is not evidence that the numerical failures were resolved. Base `manual_qc.csv` is now empty apart from its header, while its backup excludes 230925 VH primary. Current and run policies must not be mixed.

Even after an approved preflight passes, R:184–189 emits only clarified filenames, while B `cli.py:66-74` and G:104–105 look for legacy domain filenames. R1/R2 contain no such aliases. The runner's analyze call is therefore statically incompatible with the actual output contract. No new execution was used to demonstrate this defect.

R0 cross-domain outputs match by protocol/animal/region and compare EF and robustness; they do not independently validate all calibration values, matched technical-repeat subsets or complete physiological phenotype agreement. Calibration-source differences, cohort changes and protocol changes must be separated in any before/after comparison.

## Downstream and reproducibility gaps

R0 table10 omits absolute peak, accumulation/clearance rates, fitted tau, absolute exposure/undershoot, Domain and Units. Reference tables03/03b describe EF only. These outputs do not yet implement the complete eleven-component handoff with centers, biological SD, CI/PI and animal observations. No formal schema tests were found. Preserve old columns/files and add a versioned contract/crosswalk for any later extension.

Scientific source is untracked in the current Git baseline. Run-bound command logs, complete dependency/source snapshots and raw-byte checksum manifests were not located; both clarified provenance directories are empty. Source cache fingerprints omit code/config contents, and cached trial aggregation can retain excluded IDs (P:327–331,476–480). The copied virtualenv Python links are broken. Details and checksum anchors are in the repository map.

Historical delivery tests cover parsing, scan/discovery, one-trial aggregation and simple protocol/cohort rules. A recorded six-metric, 20-trace regression for 240319 is useful narrow evidence. It does not validate current DAT calibration, all kinetic QC, reference leakage, scaling or schema exports. This audit ran only read-only metadata/CSV/hash checks and AST syntax parsing of 22 Python files; no unit suite or scientific stage was executed.

Tissue K dynamics reflect drive and multiple regulatory processes. Current fitted associations and relative-load measures do not identify an astrocyte-only causal mechanism. Downstream Pipeline 1 may compare mechanisms against explicitly qualified Pipeline 2 references only after the population contract is reviewed.
