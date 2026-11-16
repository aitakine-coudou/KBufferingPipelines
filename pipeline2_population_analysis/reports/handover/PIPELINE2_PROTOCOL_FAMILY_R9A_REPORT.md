# Protocol-family R9a completion

[Scientific PDF report](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_protocol_family_r9a_20261018T202122Z/report/PIPELINE2_SCIENTIFIC_REPORT_R9A.pdf) · [Full addendum package](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_protocol_family_r9a_20261018T202122Z/README.md) · [Protocol audit](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_protocol_family_r9a_20261018T202122Z/independent_review/PROTOCOL_HANDLING_AUDIT.md).

**All51 new deterministic fixtures pass. Frozen R9 and its release are preserved; the original tracked diff is unchanged. No raw acquisition processing, calibration investigation, staging or commit occurred.**

Equal100, sustained10Hz30, paired10Hz extension and original mixed-protocol associations are separate scientific scopes. Two exploratory historical interaction BH flags require unresolved Monte Carlo tail-precision qualification. Healthy-reference intervals remain conditional; physical mM and equal-charge equivalence are uncertified.

Complete numerical and scientific interpretation follows.

# Population extracellular potassium dynamics

Pipeline2 scientific report: accepted R9 plus protocol-family addendum

**Numerical analysis: qualified. Physical concentration certification: not established.**


## Scientific summary


This report integrates the accepted R9 population analysis with a design-motivated exploratory protocol-family addendum declared on 18 October 2026 after the R9 freeze. R9's measurements, cohort, sources, calibration decisions, primary results, P values and multiplicity families are unchanged. The new addendum asks whether temporal pattern at equal pulse count, sustained stimulation and 10-Hz train extension describe different response phenotypes.

The supported database represents 45 animals and 88 animal-regions in two separate numerical domains. Historical outputs are hKU, not independently certified physical mM; voltage is an electrode-response domain. The database has 23 metrics,16192 animal-protocol/domain records,15183 eligible and 1009 explicitly missing. Technical repeats are nested within animals.

The new equal 100 analysis has 938 estimable six-model fits out of 1056. All three equal-pulse protocols are required. The new train-extension database has 3724 eligible observations out of 4048 metric/animal-region/domain opportunities. No equal 100 or matched mixed-minus-equal contrast passes its declared BH family. Two historical train-extension cross-ZT interactions have adjusted P=0.0310 at the finite-resolution boundary of the approximate 20,000-draw bootstrap. These are provisional exploratory flags, not established discoveries, and are not replicated as adjusted voltage findings.

Matched healthy support is limited: equal 100 vulnerability is estimable in 33 historical and 24 voltage animal-regions; paired train-extension recovery residuals in 41 and 33. Healthy-reference uncertainty and target self-exclusion are preserved. Numerous intervals are conditional on a small proportion of successful reference refits. No unsupported measurement or extrapolated reference is filled in.


## 1. External stimulation design


EQUAL100_TEMPORAL_PATTERN consists of 2.5Hz_40 s,5Hz_20 s and 10Hz_10 s, each 100 pulses. Frequency and train duration covary; the protocols are separate experimental conditions, not technical repetitions. SUSTAINED10HZ_300 is10Hz_30 s,300 pulses. TRAIN_EXTENSION_10HZ compares 30 s versus 10 s at fixed 10Hz; duration and pulse count covary.

Available methods describe a DS2A stimulator and per-slice single-pulse LFP adjustment toward 60-70% of maximum. Saved notebook excerpts include variable current settings and supplementary current sweeps. They do not establish equal primary pulse amplitude, width, polarity, charge, neuronal recruitment or K release across all protocols/animals. Consequently only equal pulse count is asserted.

The original slopes are retained as MIXED_PROTOCOL_RESPONSE_AMPLITUDE_ASSOCIATION. They use observed response amplitude or the declared observed accumulation-rate predictor, not external pulse count or frequency. A legacy frequency-slope estimator is not substituted for these response-amplitude models.100Hz remains excluded from primary K analyses.


## 2. Cohort, measurements and independent units


Control counts at ZT3/8/15 are 7/8/6; Epileptic counts are 6/8/10. Control ZT3 250401 and Epileptic ZT8 240515 remain completely excluded; the legitimate Epileptic ZT15 250402 alias is retained. Sham 240430/240502 remain pre-barium Control. There are 43 potential paired-region animals and two single-region animals. A date-folder is the accepted biological identity proxy; independent cross-ZT cohorts remain an acquisition assumption.

Frozen recording-specific baselines, nonlinear calibration order, feature windows, source lineage and metric-specific QC are retained. Historical smoothing is not applied twice. One valid technical trial is admissible. The three equal-pulse protocols supply three protocol points only, irrespective of repeat count. Predictor and response share exactly the same eligible trials within each protocol. Trial 1 in one protocol is not assumed paired with trial 1 in another.

The 23 scalar metrics cover peak, rise/decay timing and rates, EF/logEF, direct t1/e, fitted tau, positive/negative exposure and their ratios, undershoot presence/magnitude/normalization, time-to-peak, direct T50,10-90 scaling rates, peak/tau clearance, EBF and return delay. Full definitions and units accompany the frozen metric dictionary. A threshold crossing is not fitted tau; an animal-mean CI is not a new-animal prediction interval.


## 3. Equal-pulse temporal-pattern sensitivity


Six unchanged centered log-predictor OLS models with fitted intercept are applied only when all three EQUAL100 protocols have jointly eligible positive variables: EF versus peak; clearance 75-25 versus peak; clearance 75-25 versus accumulation 25-75; direct t1/e versus peak; clearance 90-10 versus peak; and clearance 90-10 versus accumulation 10-90. Signed EF slope, absolute EF-load sensitivity and across-protocol SD(logEF) remain separate traits.

These are three-point observed-response associations, with one residual degree of freedom. Their conditional OLS intervals can be wide; exact empirical technical-trial sensitivity does not replace biological uncertainty. Deleting one point gives a two-point diagnostic without residual variance, not a supported three-point regression. A missing equal 100 protocol is never replaced with 10Hz30.

938 fits are estimable and 118 missing. Of the matched mixed/equal fits,931 reproduce the saved all-four-protocol leave-10Hz30-out result and 7 already use the same three equal-pulse protocols. These numerical equivalences validate point estimates; the new group inference is additional. No equal 100 contrast passes BH 0.05 (minimum adjusted P 0.0979). This is not proof of equivalence or absence of a temporal-pattern phenotype.


| Model | Historical n | Voltage n |

| --- | --- | --- |

| AccumulationClearance_10_90 | 71 /88 | 69 /88 |

| BuskilaClearanceAmplitude_90_10 | 73 /88 | 70 /88 |

| ClearanceAmplitude | 80 /88 | 83 /88 |

| ClearanceRise | 80 /88 | 83 /88 |

| Robustness | 80 /88 | 83 /88 |

| WallraffRecoveryAmplitude | 80 /88 | 86 /88 |


## 4. Sustained 10Hz30 phenotype remains unchanged


The accepted primary stimulus remains 10Hz30, with 300 pulses. The six ZT-by-region strata each retain both conditions, giving 12 group cells per domain. EF point estimates in Epileptic animals are lower than Control in all six strata in both domains. No contrast passes the frozen 15-test Holm primary family. The table gives Epileptic/Control EF ratios and actual endpoint-specific animal n(E/C), with pointwise 95% CIs. An unadjusted CI excluding 1 is not a multiplicity-adjusted discovery. EF is accumulation-to-clearance balance; its direction alone does not rank homeostatic quality.


| Domain | ZT | Region | n E/C | EF ratio | Pointwise 95% CI | Holm P |

| --- | --- | --- | --- | --- | --- | --- |

| H | 3 | DH | 5/7 | 0.902 | 0.494 to 1.71 | 1 |

| H | 3 | VH | 6/7 | 0.389 | 0.22 to 0.684 | 0.227 |

| H | 8 | DH | 8/8 | 0.95 | 0.614 to 1.44 | 1 |

| H | 8 | VH | 7/8 | 0.634 | 0.359 to 1.14 | 1 |

| H | 15 | DH | 10/5 | 0.508 | 0.348 to 0.772 | 0.471 |

| H | 15 | VH | 10/5 | 0.578 | 0.277 to 1.07 | 1 |

| V | 3 | DH | 5/7 | 0.859 | 0.543 to 1.45 | 1 |

| V | 3 | VH | 6/7 | 0.423 | 0.221 to 0.784 | 0.514 |

| V | 8 | DH | 8/8 | 0.881 | 0.575 to 1.34 | 1 |

| V | 8 | VH | 7/8 | 0.625 | 0.405 to 0.965 | 0.911 |

| V | 15 | DH | 10/6 | 0.475 | 0.316 to 0.734 | 0.215 |

| V | 15 | VH | 9/6 | 0.529 | 0.28 to 0.928 | 0.911 |


## 5. Paired 10-Hz train-extension response


Each animal-region contributes one contrast between its frozen 30 s and 10 s component measurements. 18 positive metrics use log(long/short), requiring both values positive; no pseudocount is added. Five metrics use differences: logEF, undershoot presence, negative exposure magnitude, negative/positive AUC ratio and bounded EBF. Their exact original values, units, eligibility, source provenance and technical counts are retained alongside the contrast. Technical measurements are not paired across protocols.

3724/4048 train-extension metric observations are eligible. Missingness is metric specific, and all opportunities remain explicit. Extending a train is not assumed to triple the response: no division by3 is performed. Positive AUC uses the unchanged onset-to-offset+120 s window, so30 s and 10 s trains also differ in total integration duration (150 versus 130 s when complete). An AUC difference cannot be interpreted as isolated clearance inefficiency or charge-normalized release.

Across 1242 declared tests per domain (23 metrics x42 population contrasts plus 23 x12 within-cell animal-contrast tests), two historical CONDITION-by-ZT interaction estimates have BH adjusted P 0.0310. The EBF interaction is an additive difference of bounded-balance changes; the undershoot interaction compares log train-extension ratios among observed usable undershoots. The latter includes only two Epileptic ZT8 animals. Neither is an exact permutation result, a physical concentration claim, a prospective confirmatory test or evidence of a unique astrocyte mechanism.


| Historical endpoint | Exploratory contrast | Estimate [pointwise 95% CI] | BH P |

| --- | --- | --- | --- |

| EBF_AccumulationDominance | Condition x ZT15-ZT3 within DH | -0.336 [-0.5, -0.171] | 0.031 |

| UndershootMagnitude | Condition x ZT15-ZT8 within VH | -2.64 [-3.99, -1.28] | 0.031 |


## 6. Precision and inferential scope


Both flagged interaction P values equal 1/20001: zero centered-bootstrap exceedances among 20,000 draws, with the established plus-one correction. They sit at the Monte Carlo tail-resolution boundary. For illustration, zero exceedances permit an approximate 95% binomial tail upper bound around 0.000184; at the observed BH rank the corresponding adjustment can exceed 0.05. Thus the stored numerical flags do not certify a stable threshold crossing. No precision rule, family, subset or estimator was changed to seek significance.

New inference is explicitly post-R9 exploratory. Three BH families are declared separately per numerical domain:336 equal 100 trait contrasts;1242 train-extension tests;432 matched mixed-minus-equal 100 tests. Unavailable hypotheses count as P=1 only in the adjustment denominator and remain NA in the reported results. These correlated domain/families are not presented as one experiment-wide correction.

Population uncertainty reuses 20,000 animal bootstrap draws, seed 20261018 with stable derived seeds; exact independent-animal labels or paired sign flips up to 100,000 allocations, otherwise 100,000 Monte Carlo draws; and the established centered stratified bootstrap for multi-cell interactions. Exchangeability, symmetry, small-n and approximate-interaction limitations remain explicit. Only identified animal regional pairs are paired. Cross-ZT/condition cohorts are independent. LOAO tables show point influence without omission-specific significance selection.


## 7. Original mixed-protocol association as secondary comparison


Original mixed slopes require three or four eligible protocols;1022/1056 frozen fits are estimable. Restricting to all three equal-pulse protocols yields 938. Comparing unmatched group means alone would conflate protocol scope with available animals. The matched comparison therefore joins the same animal-region/model, retains the same common technical-trial aggregates in shared protocols, and exports original/equal slopes, signed changes, absolute magnitudes, protocol identities and availability.

938 model comparisons are jointly estimable;931 include the extra 300-pulse point and 7 already have the same three-point scope. Both subset-specific availability and matched comparisons are retained. The practical effect of 10Hz30 can change slope magnitude or sign in individual animals even though no matched comparison passes its 432-test BH family (minimum adjusted P 0.0839). Signed slope and absolute sensitivity answer different questions; neither can be relabelled equal-input frequency sensitivity. Full same-set effect ranges and leave-one-animal-out influence accompany the tables.

Scope effects can be large: Control ZT8 240214 VH direct-recovery slope changes from mixed 0.398 to equal 100 -5.563 in historical units (difference 5.961); voltage changes from -0.147 to -4.626 (difference 4.479). Three-point predictor range and precision must accompany these values. In matched historical ZT3 VH animals (Control/Epileptic n7/6), signed EF slopes change from -0.335/+0.643 to -0.963/+0.353, while absolute means change from 0.423/0.643 to0.963/0.457. Thus the direction of the absolute condition comparison reverses under the equal-pulse scope. The signed-versus-absolute distinction is scientifically material even without adjusted significance.


## 8. Matched healthy resilience and vulnerability


Frozen Control references remain matched by Domain xZT xRegion xProtocol; no training scope is broadened. Control targets remain excluded from their own recovery training; nested outer omissions remain preserved. Equal 100 vulnerability requires all three equal-pulse protocols inside original healthy load support and is minus the slope of reference recovery residual against log(actual peak). The separately named train-extension recovery-residual contrast is residual 30 minus residual 10, requiring both supported observations.

Equal 100 vulnerability is available for 33 historical and 24 voltage animal-regions; train-extension residual contrasts for 41 and 33. Matched mixed/equal vulnerability comparisons have 33/24 observations. The 20,000 saved jointly refitted recovery draws are combined using matched draw indices and shared healthy-animal weights; independent Epileptic target schedules remain at animal level. This propagates original reference-refitting uncertainty without rerunning unchanged references.

Of162 group/interaction summaries,67 have conditional intervals,31 are low-n point-only and 64 empty. 35 of 67 interval cases use fewer than 80% valid refits; the minimum is2272/20000 (11.36%). They must not be advertised as ordinary unconditional 95% population intervals. All contributing cell counts are exported; n<2 population intervals are withheld. No fixed-residual permutation P values or reference discoveries are claimed. Original mixed-protocol vulnerability remains separately exploratory.


## 9. Source limitations and scientific interpretation


R9 source decisions remain unchanged. All 16 unsupported historical 240325 Smooth 60 outputs and four missing low-frequency 250424 VH historical trial states remain missing. Valid animals and other measurements are retained.230925 source repairs and 250127 metric-specific restrictions remain effective. Stale source-context labels are preserved with their accepted explicit companion crosswalk. Presence-derived helper flags and the unsafe legacy non-nested manifold are not promoted into general scientific certification.

External pulse design, observed K-related response amplitude, recovery/balance and proposed buffering mechanisms are four different levels of inference. The data characterize conditional tissue-response phenotypes, reflecting neuronal drive and multiple regulatory processes. No specific cellular causal mechanism, universal physical mM scale, independently measured resting K or physical mM/s is established.

The source-state waveform tableaux are illustrations from exactly hash-matched saved selected arrays: prestimulus median removed for display only, no drift fit, smoothing or feature re-extraction. They are not replicas of unavailable processed feature traces. Technical traces are averaged within animal before population summaries. Missing waveform caches remain explicit; no raw file is reopened to fill an illustration. The primary scientific measurements and original R9 figures remain unchanged.


## 10. Reproducible handover


The protocol-handling audit, dated declared analysis plan, equal 100 fits, paired components/contrasts, matched-scope comparisons, reference summaries, actual biological/sample counts, complete adjusted-P tables, source/code hashes, deterministic tests and independent arithmetic/interface checks accompany this report. Original R9 CSVs, domain qualifications and primary families are preserved. New outputs reside in a separate addendum directory and use explicit family/metric names rather than silently replacing downstream schemas.

The accepted frozen R9 release remains the authoritative base database. The present report and figure/table package add the design distinction. Reproduction starts from frozen admitted features and saved reference draws; no recording decoding or calibration is required. Source snapshots, exact commands, runtime versions and byte manifests identify the computation. All modifications remain unstaged and uncommitted for author review.


## Appendix. Data and computation index


The primary scalar/database and original adjusted tests are frozen in PIPELINE2_R9_NUMERICAL_RELEASE_20261018. This addendum is additive. The report tables directory contains the frozen metric dictionary, all23-metric sample sizes and six-stratum scalar tables, sustained primary estimates, complete new group summaries/contrasts, multiplicity families and animal-omission influence. All source component columns remain available in train_extension/animal_train_extension.csv.

The dated DECLARED_ANALYSIS_PLAN.json identifies all new comparison families and transformations before added population inference. independent_review/PROTOCOL_HANDLING_AUDIT.md identifies the protocol configuration, notebook excerpts and methods evidence. independent_review/KEY_RESULTS.md supplies matched-scope examples and complete sparse-cell/Monte Carlo qualifications. Reference methods and independent saved-draw checks are in reference/.

Figure data and source hashes are exported with report/figures/FIGURE_MANIFEST.csv; accepted source-state waveform coverage, display offsets and actual animal counts are in figures/waveform_tableau_v3/. Only that tableau version is accepted. Earlier visualization diagnostics remain preserved. The final addendum manifest, exact commands, executed-source snapshots, environment versions and deterministic tests are under provenance/. No original source recording or frozen release was changed.


### Sustained10Hz30 source-state waveforms - VoltagePXP

10Hz30 only. Exact hash-matched saved source arrays; source prestimulus median removed for display only. Animal means after technical averaging. No feature re-extraction; ordinary ZT3 voltage caches unavailable. NONE

[Vector figure](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_protocol_family_r9a_20261018T202122Z/figures/waveform_tableau_v3/10Hz30_six_panel_VoltagePXP.pdf)


### Sustained10Hz30 source-state waveforms - HistoricalAppliedK

10Hz30 only. Exact hash-matched saved source arrays; source prestimulus median removed for display only. Animal means after technical averaging. No feature re-extraction; ordinary ZT3 voltage caches unavailable. NONE

[Vector figure](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_protocol_family_r9a_20261018T202122Z/figures/waveform_tableau_v3/10Hz30_six_panel_HistoricalAppliedK.pdf)


### equal100_temporal_patterns_HistoricalAppliedK

100 pulses each; frequency and duration covary. Thin lines: same animal; diamonds/bars: frozen protocol-specific geometric mean/pointwise 95% animal CI.
Protocols are not technical repeats. Equal pulse count does not establish equal charge, neuronal activation or K release.

[Vector figure](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_protocol_family_r9a_20261018T202122Z/report/figures/equal100_temporal_patterns_HistoricalAppliedK.pdf)


### equal100_challenge_HistoricalAppliedK

Equal100 observed-response challenge fits; Blue: Control; red: Epileptic. Dots: one animal; diamonds/bars: mean/pointwise 95% animal-bootstrap CI. Counts C/E.
Exactly3 distinct100-pulse protocols; observed-response predictor, not frequency or equal-input activation. Signed and absolute slopes differ.

[Vector figure](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_protocol_family_r9a_20261018T202122Z/report/figures/equal100_challenge_HistoricalAppliedK.pdf)


### train_extension_HistoricalAppliedK

Paired 10-Hz train-extension response:30s versus10s; Blue: Control; red: Epileptic. One within-animal protocol contrast; counts C/E. Bars: pointwise95% animal CI.
All panels log(long/short) except EBF difference. Zero=nochange. No division by3 or cross-protocol trial pairing; total AUC windows differ.

[Vector figure](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_protocol_family_r9a_20261018T202122Z/report/figures/train_extension_HistoricalAppliedK.pdf)


### mixed_equal100_difference_HistoricalAppliedK

Matched scope impact: mixed minus equal100; Same animals and unchanged common-trial aggregates in shared protocols. Dots: animal fit differences; mean and pointwise95% CI; counts C/E.
Mixed=MIXED_PROTOCOL_RESPONSE_AMPLITUDE_ASSOCIATION; delta=Mixed minusEqual100. Missing equal100 points are not replaced.

[Vector figure](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_protocol_family_r9a_20261018T202122Z/report/figures/mixed_equal100_difference_HistoricalAppliedK.pdf)


### reference_support_HistoricalAppliedK

Exact Control reference strata and original load support retained. No extrapolation. Coverage is not a physical calibration certificate.

[Vector figure](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_protocol_family_r9a_20261018T202122Z/report/figures/reference_support_HistoricalAppliedK.pdf)


### equal100_temporal_patterns_VoltagePXP

100 pulses each; frequency and duration covary. Thin lines: same animal; diamonds/bars: frozen protocol-specific geometric mean/pointwise 95% animal CI.
Protocols are not technical repeats. Equal pulse count does not establish equal charge, neuronal activation or K release.

[Vector figure](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_protocol_family_r9a_20261018T202122Z/report/figures/equal100_temporal_patterns_VoltagePXP.pdf)


### equal100_challenge_VoltagePXP

Equal100 observed-response challenge fits; Blue: Control; red: Epileptic. Dots: one animal; diamonds/bars: mean/pointwise 95% animal-bootstrap CI. Counts C/E.
Exactly3 distinct100-pulse protocols; observed-response predictor, not frequency or equal-input activation. Signed and absolute slopes differ.

[Vector figure](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_protocol_family_r9a_20261018T202122Z/report/figures/equal100_challenge_VoltagePXP.pdf)


### train_extension_VoltagePXP

Paired 10-Hz train-extension response:30s versus10s; Blue: Control; red: Epileptic. One within-animal protocol contrast; counts C/E. Bars: pointwise95% animal CI.
All panels log(long/short) except EBF difference. Zero=nochange. No division by3 or cross-protocol trial pairing; total AUC windows differ.

[Vector figure](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_protocol_family_r9a_20261018T202122Z/report/figures/train_extension_VoltagePXP.pdf)


### mixed_equal100_difference_VoltagePXP

Matched scope impact: mixed minus equal100; Same animals and unchanged common-trial aggregates in shared protocols. Dots: animal fit differences; mean and pointwise95% CI; counts C/E.
Mixed=MIXED_PROTOCOL_RESPONSE_AMPLITUDE_ASSOCIATION; delta=Mixed minusEqual100. Missing equal100 points are not replaced.

[Vector figure](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_protocol_family_r9a_20261018T202122Z/report/figures/mixed_equal100_difference_VoltagePXP.pdf)


### reference_support_VoltagePXP

Exact Control reference strata and original load support retained. No extrapolation. Coverage is not a physical calibration certificate.

[Vector figure](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_protocol_family_r9a_20261018T202122Z/report/figures/reference_support_VoltagePXP.pdf)

## New source and test paths

- [extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/equal_pulse_r9a.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/equal_pulse_r9a.py)
- [extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/protocol_family_r9a.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/protocol_family_r9a.py)
- [extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/protocol_reference_r9a.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/protocol_reference_r9a.py)
- [pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/analyze_equal_pulse_r9a.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/analyze_equal_pulse_r9a.py)
- [pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/analyze_protocol_family_r9a.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/analyze_protocol_family_r9a.py)
- [pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/analyze_protocol_reference_r9a.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/analyze_protocol_reference_r9a.py)
- [pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/audit_protocol_family_r9a.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/audit_protocol_family_r9a.py)
- [pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/plot_frozen_waveform_tableau_r9a.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/plot_frozen_waveform_tableau_r9a.py)
- [pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/report_protocol_family_r9a.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/report_protocol_family_r9a.py)
- [pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/validate_protocol_family_release_r9a.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/validate_protocol_family_release_r9a.py)
- [pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/validate_protocol_reference_r9a.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/validate_protocol_reference_r9a.py)
- [pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_equal_pulse_r9a.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_equal_pulse_r9a.py)
- [pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_frozen_waveform_tableau_r9a.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_frozen_waveform_tableau_r9a.py)
- [pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_protocol_family_independent_audit_r9a.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_protocol_family_independent_audit_r9a.py)
- [pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_protocol_family_r9a.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_protocol_family_r9a.py)
- [pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_protocol_family_release_validation_r9a.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_protocol_family_release_validation_r9a.py)
- [pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_protocol_reference_r9a.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_protocol_reference_r9a.py)

Full source diff: [TASK_NEW_FILES.patch](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_protocol_family_r9a_20261018T202122Z/provenance/TASK_NEW_FILES.patch). Prior source files are byte unchanged from task start.
