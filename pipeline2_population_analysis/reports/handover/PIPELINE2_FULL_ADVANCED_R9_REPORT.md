# Pipeline 2 — full advanced population analysis, R9

**2026-10-17. Run `pipeline2_full_advanced_r9_20261017T183242Z`.** Author review is pending. All 45 included animals are represented in the database. The supported numerical analysis has been executed in separate voltage and historical-transformation domains. This is **not physical mM certification or a final45-animal GO**.

## Principal deliverables and execution state

The principal result is the [animal–region–protocol metric database](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_full_advanced_r9_20261017T183242Z/05_corrected_database/animal_protocol_metrics.csv), containing **16,192 records for 23 scalar metrics ×352 potential protocol slots ×2 domains**. There are **15,183 estimable records and 1,009 explicit non-estimable records**. These are metric/slot counts, not biological n. The [complete phenotype vectors with healthy references](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_full_advanced_r9_20261017T183242Z/10_delivery/animal_region_phenotype_vectors_with_references.csv) contain176 rows:88 animal-regions in each domain. The [trial source/QC database](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_full_advanced_r9_20261017T183242Z/10_delivery/trial_source_qc_database.csv) contains704 voltage and700 historical trial records, and the [metric dictionary](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_full_advanced_r9_20261017T183242Z/10_delivery/metric_dictionary.csv) defines all 23 endpoints and their units.

The final analysis input is `03_supported_extension/`; scalar/challenge inference is in `05_corrected_database/`; healthy references are in `07_matched_reference/final/`; nested distances are in `07_matched_reference/nested_manifold_final/`. The earlier `04_advanced_database/` and `07_matched_reference/main/` are retained initial diagnostic versions and must not be substituted for these final outputs. A floating-point exact-test defect and resolved source crosswalks required the final version. No earlier scientific run was overwritten.

| Component | State and scope |
| --- | --- |
| Cohort/source decisions | EXECUTED; exactly45 included animals,88 regions, four primary protocols; exclusions enforced |
| Trial kinetics and metric-specific QC | EXECUTED and independently checked in V/hKU; original ZT3 numeric measurements and5,600 core eligibility entries preserved |
| Animal scalar database and six challenge fits | EXECUTED; one valid technical trial sufficient;1022/1056 challenge fits estimable |
| Group/interaction inference and variability | EXECUTED; animal unit, paired regions, separate ZT cohorts, declared multiplicity families |
| Matched healthy resilience/vulnerability | EXECUTED WITH QUALIFICATIONS; load support and sparse-reference uncertainty restrict admission |
| Nested multivariate healthy distance | EXECUTED, EXPLORATORY;32/176 distances estimable, no group significance certificate |
| Physical ΔK, absolute resting K, physical clearance in mM/s | NOT CERTIFIED; not exported under physical concentration labels |

## Cohort, source identity and scientific provenance

The design is Control ZT3/8/15 **7/8/6** animals and Epileptic ZT3/8/15 **6/8/10**. Control ZT3 `250401` and Epileptic ZT8 `240515` remain completely excluded. Epileptic ZT15 `250402` is retained despite its filename containing250401. Sham240430/240502 are Control, pre-barium only. There are43 potential DH/VH pairs and two single-region animals:240516 VH only and250128 DH only. A date-folder identity remains the biological-unit proxy; cross-ZT reuse is not assumed without independent animal evidence.

Source reconstruction is subordinate to the advanced analysis, not its endpoint. The [source appendix](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_full_advanced_r9_20261017T183242Z/SOURCE_DECISIONS.md) gives exact lineage and evidence. Important current decisions are:

- The accepted R6/R7 transformations,230925 genuine-repeat recovery and corrected mixed-input derived waveform are retained. Preserved copies, superseded outputs and duplicate acquisitions do not count independently. The250127 prefactor/double-division restrictions remain metric-specific and conservative.
- Control240213 VH10Hz30 repeat2 duplicates repeat1 and is rejected in both domains. Control240228 historical VH10Hz10 repeat1 uses repeat2 input and is rejected, while its voltage repeat1 and historical repeat2 remain.
- Folder relocations for240205/240312, exact DAT-backed prior states for240220,240404 source identity, four misnamed DH5Hz20 imports, and250415's explicit selected-label2/acquisition3 crosswalk were resolved without fitting gains to tissue peaks or Excel.
- For250211, DAT plus the fixed established export and recorded divide-by-ten reproduce20 voltage and20 historical comparison waves. The genuine prior VH10Hz10 repeat1 voltage replaces the subsequently overwritten final PXP state; the unchanged original K output is restored subject to metric QC. Original PXP operations and wrong final state remain in the audit.
- **One voltage and22 historical source states remain rejected.** The latter include the duplicate/wrong-repeat cases and20 strict replay/input failures. All 16 historical240325 waves remain excluded because the recorded Smooth60 behavior is unresolved. This leaves that animal's historical metrics missing while its supported voltage measurements remain available. Historical analyses have44 animals with at least one usable metric; the full45 remain represented.
- All59 PXP parser warnings were classified as zero-point, header-only Average/PS1 waves in LFP folders. They do not affect recognized primary K/voltage waves. The reader and warnings are preserved.

For250424 VH,10-Hz stored outputs reproduce the recorded K2 transformation. Primary historical5-Hz and2.5-Hz slots remain missing. A separately versioned [conditional5-Hz candidate](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_full_advanced_r9_20261017T183242Z/qualified_250424_shape_candidate/candidate_metric_qc_and_invariance.csv) reports strict shape diagnostics, with **all primary Eligible fields false**. The historical input zero/filter state is not established. Five conditional metrics pass per repeat; repeat1 logEF and repeat2 tau fail strict numerical invariance. Amplitude, absolute rates and exposure magnitude are not admitted, and no third historical load point is fabricated to obtain robustness.

Historical replay, correct source identity, per-metric usability and physical calibration are separate states. The main source ledger preserves acquisition parents and hashes; each aggregate carries metric-specific selected-trial provenance JSON. Reused R7 source/epoch/expression schemas are explicitly crosswalked, including the genuine DAT parent rather than treating PXP context as its producer.

## Measurements and actual availability

Primary responses use the recording-specific pre-stimulus baseline and established drift correction. The nonlinear historical transformation precedes baseline-relative feature extraction. A fixed subtraction of3.5 is never used as the evoked-response convention, and no historical Smooth operation is applied twice. Native sampling is preserved.

The existing pipeline uses the −20 to−1s baseline relative to onset, robust drift correction, Hampel/median processing and1.5-Hz Butterworth filtering; peak/landmark definitions and QC thresholds are unchanged. Core SNR is at least5. Tau additionally requires convergence, at least 8 fit points and R²≥0.8. Fixed exposure requires the full onset→offset+120s window and end-state/baseline QC. Direct t1/e is not a fitted tau. Nondetected undershoot magnitude remains missing; observed presence is separately estimable. Supplemental metrics expose existing producer features with their source/core/endpoint gates; no new waveform estimator was introduced.

The following counts are animal–region–protocol slots, each with at least one eligible technical trial, out of352 per domain. [Per-stratum animal n, technical counts and animal IDs](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_full_advanced_r9_20261017T183242Z/10_delivery/actual_metric_sample_sizes.csv) are authoritative for individual comparisons.

| Metric | H: estimable /352 | V: estimable /352 |
| --- | --- | --- |
| PeakAmplitude | 340 | 351 |
| RiseTime_25_75_s | 340 | 351 |
| DecayTime_75_25_s | 338 | 346 |
| AccumulationRate_25_75 | 340 | 351 |
| ClearanceRate_75_25 | 337 | 346 |
| EF_AccumulationOverClearance | 338 | 346 |
| LogEF_AccumulationOverClearance | 338 | 346 |
| T1e_Direct_s | 338 | 350 |
| TauDecay_s | 300 | 295 |
| PositiveExposure | 327 | 332 |
| PositiveExposurePerPeak_s | 327 | 333 |
| UndershootPresence | 310 | 317 |
| UndershootMagnitude | 275 | 297 |
| UndershootPerPeak | 276 | 298 |
| TimeToPeakFromStim_s | 340 | 351 |
| T50_Direct_s | 340 | 351 |
| BuskilaAccumulationRate_10_90 | 339 | 351 |
| BuskilaClearanceRate_90_10 | 326 | 327 |
| PeakOverTau_ClearanceRate | 300 | 294 |
| NegativeExposureMagnitude | 327 | 332 |
| AUC_NegativePositive_Ratio_Fixed | 327 | 332 |
| EBF_AccumulationDominance | 337 | 345 |
| ReturnDelayFromPeak_s | 335 | 346 |

Technical trials are aggregated within animal/region/protocol and metric: geometric mean for EF_AC, arithmetic mean for other scalar endpoints. **2,531 estimable metric slots use one valid trial**. They contribute one animal observation and have no invented within-animal technical variance. For model fitting, predictor and response use exactly the same eligible technical trial IDs. Technical SD/SE and log-SD are exported; raw-EF SD is dispersion of raw repeats, not a CI around the geometric EF center.

## EF, kinetics and population inference

EF_AC is accumulation/clearance = decay75–25 time/rise25–75 time when the compatible rate definitions hold. This identity was independently verified in1295 eligible trials. EF is a kinetic balance; a lower EF alone does not demonstrate better homeostatic function. Each group comparison uses logEF, and effects below are geometric-mean ratios. Other metrics use their declared raw scale.

The primary family is five within-ZT contrasts at each of three ZTs: condition within DH/VH, paired VH−DH within each condition, and their condition×region interaction. **All15 per domain undergo Holm adjustment. None passes0.05**; minimum adjusted P is0.2154 in voltage and0.2273 in historical units. These data do not establish equivalence or absence of effects.

| Domain | ZT | Region | n(E/C) | Epileptic/Control EF | Pointwise95%CI | AdjustedP |
| --- | --- | --- | --- | --- | --- | --- |
| HistoricalAppliedK | 3 | DH | 5/7 | 0.902 | 0.494–1.709 | 1 |
| HistoricalAppliedK | 3 | VH | 6/7 | 0.389 | 0.220–0.684 | 0.2273 |
| HistoricalAppliedK | 8 | DH | 8/8 | 0.950 | 0.614–1.444 | 1 |
| HistoricalAppliedK | 8 | VH | 7/8 | 0.634 | 0.359–1.142 | 1 |
| HistoricalAppliedK | 15 | DH | 10/5 | 0.508 | 0.348–0.772 | 0.4709 |
| HistoricalAppliedK | 15 | VH | 10/5 | 0.578 | 0.277–1.068 | 1 |
| VoltagePXP | 3 | DH | 5/7 | 0.859 | 0.543–1.450 | 1 |
| VoltagePXP | 3 | VH | 6/7 | 0.423 | 0.221–0.784 | 0.514 |
| VoltagePXP | 8 | DH | 8/8 | 0.881 | 0.575–1.338 | 1 |
| VoltagePXP | 8 | VH | 7/8 | 0.625 | 0.405–0.965 | 0.9111 |
| VoltagePXP | 15 | DH | 10/6 | 0.475 | 0.316–0.734 | 0.2154 |
| VoltagePXP | 15 | VH | 9/6 | 0.529 | 0.280–0.928 | 0.9111 |

The listed confidence intervals are pointwise animal-bootstrap intervals, not Holm-adjusted simultaneous intervals; an interval excluding1 is not a corrected significance claim. Disease/control EF point ratios are lower in all six strata in both domains, with wide uncertainty. Interpret them alongside rise/decay/absolute-rate components and domain/source sensitivity, not as an automatic healthy-versus-impaired ranking.

All 23 metrics/four protocols yield7728 declared protocol contrasts. They include within-ZT effects and condition×ZT, region×ZT and condition×region×ZT contrasts. Cross-ZT cells are independent; regional terms first use within-animal VH−DH differences. Secondary protocol/metric contrasts share their declared within-domain BH family. No secondary protocol contrast and no challenge contrast passes its stated BH0.05 family in the final analysis. Correlated domains/families are not advertised as one experiment-wide correction.

The [population inference methods](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_full_advanced_r9_20261017T183242Z/provenance/POPULATION_INFERENCE_METHODS.txt) specify20,000 animal bootstrap draws, SHA-derived stable seeds from20261017, exact label/sign enumeration up to100,000 allocations, otherwise100,000 Monte Carlo draws with plus-one correction. Four-cell interaction inference uses a centered stratified animal bootstrap; raw-label exchangeability is not claimed for an interaction null with main effects. Qualified HC3/animal-cluster sensitivities, standardized effects, Cliff's delta, complete-animal influence and secondary50,000-draw logEF posteriors are exported. Model assumptions and sparse cells remain explicit.

## Challenge responses, robustness and scaling

Load means **observed baseline-relative peak**, not stimulation frequency or a mandatory2.5-Hz denominator. Each animal-region model is a centered log–log OLS fit with an intercept, at least 3 distinct valid protocols and nonzero predictor variation. Fits have only3–4 challenge points; their conditional model CI and exact empirical technical-trial bootstrap sensitivity do not substitute for biological replication.

| Model | H: estimable /88 | V: estimable /88 |
| --- | --- | --- |
| AccumulationClearance_10_90 | 82 | 83 |
| BuskilaClearanceAmplitude_90_10 | 82 | 83 |
| ClearanceAmplitude | 85 | 88 |
| ClearanceRise | 85 | 88 |
| Robustness | 85 | 88 |
| WallraffRecoveryAmplitude | 85 | 88 |

The models estimate signed EF–peak slope; its absolute magnitude as EF-load sensitivity; clearance75–25 versus peak; clearance75–25 versus accumulation25–75; direct t1/e versus peak; clearance90–10 versus peak; and clearance90–10 versus accumulation10–90. Across-protocol SD(logEF) is separately reported. Lower absolute EF slope indicates invariance to the observed challenges, not proven global homeostatic quality. Coefficients at reference load depend on the stated unit; log slopes do not remove uncertainty about nonlinear calibration or source versions.

The [challenge fit table](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_full_advanced_r9_20261017T183242Z/05_corrected_database/animal_challenge_fits.csv) retains model status, actual protocols, predictor range, slope/conditional CI, fit R² and leave-one-protocol-out diagnostics. Animal-level challenge inference exports672 declared contrasts. None passes its BH family. The disease-related directions and uncertainty are shown in the figures; fits are associations in tissue dynamics, not causal identification of an astrocyte mechanism.

Historical-domain mean animal slopes show that challenge organization is not captured by peak amplitude or EF at one stimulus. The complete six strata are below; these are descriptive centers, with pointwise uncertainty and corrected tests in the challenge inference tables. They are conditional historical phenotypes, not physical gain-independent certificates. In particular, Control VH signed EF–load slopes are negative at ZT3/8 while Epileptic VH slopes are positive, whereas the absolute sensitivity comparison has a different direction across strata. None of those challenge contrasts passes its stated BH family.

| ZT | Region | Signed EF slope C → E | n C/E | Absolute EF slope C → E | Clearance–peak slope C → E | t1/e–peak slope C → E |
| --- | --- | --- | --- | --- | --- | --- |
| 3 | DH | -0.078 → 0.383 | 7/5 | 0.771 → 0.383 | 1.625 → 1.114 | -1.034 → -0.637 |
| 3 | VH | -0.335 → 0.643 | 7/6 | 0.423 → 0.643 | 1.940 → 0.921 | -0.943 → -0.651 |
| 8 | DH | 0.144 → 0.573 | 8/8 | 0.791 → 0.659 | 1.489 → 0.855 | -0.682 → -0.529 |
| 8 | VH | -0.760 → 0.454 | 8/7 | 1.275 → 0.491 | 2.308 → 1.114 | -0.782 → -0.455 |
| 15 | DH | -0.014 → 0.374 | 5/10 | 1.410 → 0.583 | 1.491 → 1.189 | -1.015 → -1.117 |
| 15 | VH | 0.377 → 0.339 | 5/9 | 0.532 → 0.484 | 1.044 → 1.012 | -0.263 → -0.405 |

## Healthy references, resilience, vulnerability and multivariate phenotype

References are exactly matched to **Domain ×ZT ×Region ×Protocol**. Across healthy animals in each stratum, log(t1/e) is regressed on log(actual peak). Control targets are held out; Epileptic targets use an equal-training-size ensemble of healthy leave-one-out fits. The target must fall within every required original training load range for primary admission. No out-of-support observation is silently extrapolated into a primary phenotype.

Resilience = predicted log(t1/e)−observed log(t1/e): positive values mean faster recovery than the fitted matched response at that load. Vulnerability = the negative slope of resilience against logload, requiring at least 3 supported protocols. Positive vulnerability denotes deterioration of this relative recovery residual with increasing load. No arbitrary composite score is used. Multi-protocol challenge references separately report deviation from Control and empirical percentile at matched ZT/region.

| Domain | Resilience supported /352 | Out of load support | Target missing | Vulnerability /88 | Nested distance /88 |
| --- | --- | --- | --- | --- | --- |
| HistoricalAppliedK | 170 | 167 | 15 | 38 | 19 |
| VoltagePXP | 157 | 193 | 2 | 31 | 13 |

There are1368 estimable conditional matched challenge-reference components out of1408;40 target components are unavailable. Sparse support is a scientific limitation, not a reason to broaden matching strata or admit extrapolation. Extrapolation predictions remain separately labelled diagnostic columns.

Reference uncertainty uses shared Control-animal resampling across regions/protocols, reference refitting and coupled healthy-target/reference weights. Epileptic animals are resampled independently at the same biological level. Final group outputs have23 interval-bearing contrasts,21 single-animal point-only contrasts and16 empty contrasts. Cells with n<2 have no population CI. The [reference interval quality table](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_full_advanced_r9_20261017T183242Z/07_matched_reference/final/reference_interval_quality.csv) gives valid/failed bootstrap refit fractions. Six interval-bearing contrasts have low estimable-refit fractions; some historical ZT15 calculations use only2460/20000 valid draws. These percentile intervals are **conditional on estimable refits**, not guaranteed unconditional95% coverage. No reference P values, multiplicity-adjusted discoveries or significance claims are assigned.

The nested multivariate extension keeps the existing three-feature estimator: logEF, nested recovery residual and log(exposure/peak), robust median/MAD scaling and Ledoit–Wolf distance. The outer omitted animal is excluded from all inner recovery fits and covariance training. Every required fold must be supported, have at least 4 independent complete vectors and full empirical3D rank. Only32 distances are estimable;120 fail nested load support,13 lack target features and11 lack enough complete training vectors. They are exploratory point distances; outer-fold spread is not a biological CI, and no group significance inference is supplied. The legacy non-nested manifold remains unsafe and is not used.

## Variability, uncertainty and sensitivity

Technical repeatability is stratified by domain/condition/ZT/region/protocol/metric. Valid repeat blocks determine within-animal variance, ICC(1,1) with an unbalanced effective repeat count, and Bland–Altman comparisons. Negative ICC values are preserved. Between-animal SD, its animal-bootstrap interval, group-center CI and model-based new-animal prediction interval are distinct outputs. A descriptive method-of-moments biological variance subtracts technical variance/repeat count and exposes any negative raw estimate before display truncation. Normal-model intervals that exceed nonnegative/bounded support are not admitted in the preferred downstream PI columns; no endpoints are clipped to appear plausible.

The primary EF dispersion ratios illustrate heterogeneity rather than a uniform epilepsy-associated widening. Historical DH at ZT15 has an E/C SD(logEF) ratio of2.434, versus0.641 at ZT8; voltage estimates are1.594 and0.684. These estimates have broad uncertainty and depend on accepted animal sets. The variance-label tests assume full distribution exchangeability, not merely equal variances when group means differ; they are qualified sensitivities. The conditional bootstrap SD-ratio intervals and undefined-draw counts remain in the numerical tables.

| Domain | ZT | Region | SD(logEF) E/C | Conditional bootstrap interval |
| --- | --- | --- | --- | --- |
| HistoricalAppliedK | 3 | DH | 0.771 | 0.155–1.459 |
| HistoricalAppliedK | 3 | VH | 0.859 | 0.125–3.754 |
| HistoricalAppliedK | 8 | DH | 0.641 | 0.311–1.364 |
| HistoricalAppliedK | 8 | VH | 0.589 | 0.239–1.153 |
| HistoricalAppliedK | 15 | DH | 2.434 | 1.111–6.637 |
| HistoricalAppliedK | 15 | VH | 0.855 | 0.436–3.705 |
| VoltagePXP | 3 | DH | 1.095 | 0.097–2.069 |
| VoltagePXP | 3 | VH | 0.690 | 0.224–1.502 |
| VoltagePXP | 8 | DH | 0.684 | 0.316–1.586 |
| VoltagePXP | 8 | VH | 0.923 | 0.294–1.777 |
| VoltagePXP | 15 | DH | 1.594 | 0.716–4.098 |
| VoltagePXP | 15 | VH | 0.905 | 0.490–3.502 |

The [six sensitivity analyses](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_full_advanced_r9_20261017T183242Z/06_sensitivities/final/sensitivity_coverage.csv) cover250506 VH layer omission,250415 animal omission,230925 DH2.5 repeat1-only, omission of the recovered230925 DH10 repeat2, metric-specific matched-domain technical trials, and noisy-animal binomial100 voltage processing. The main cohort/outputs are preserved. Their full effects/sample sizes are in [sensitivity contrast changes](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_full_advanced_r9_20261017T183242Z/10_delivery/sensitivity_contrast_changes.csv); [primary EF effect-change digest](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_full_advanced_r9_20261017T183242Z/10_delivery/primary_EF_sensitivity_digest.csv) reports maximum changes on the log-effect scale. The matched-domain comparison separates waveform/recorded-processing differences on common eligible trials from selection and aggregation effects. V and hKU amplitudes are not directly subtracted or presented as calibration errors.

All 48 noisy voltage trials from230925/250505/250506 were reprocessed at native sampling with the existing binomial100 sensitivity. Forty-one had complete stable core comparisons; seven lacked valid core metrics, and none was labelled unstable among complete comparisons. All536 originally eligible core metrics remained eligible; eight alternative-only passes were explicitly not rescued. Maximum eligible changes were9.525% peak,3.635% EF,9.507% rise duration,4.121% decay duration and1.479% tau. This is an executed processing sensitivity, not a claim that historical Smooth or the physical sensor calibration has been revalidated.

Strict historical waveform precision failures remain failures. The21-case original diagnostic has294 metric comparisons;18 finite candidates change zero metric-QC decisions, with maximum ΔEF0.020556, Δdecay0.311761s, Δtau0.101151s and Δpeak0.005340hKU. One previously absent250211 input was subsequently recovered; the20 remaining strict failures remain excluded. No wave assertion was weakened or explained away as a global gain correction.

## Verification, reproducibility and remaining limits

The final selected scientific suite passed **152 tests and 20 subtests**, including existing metric, historical and challenge numerical contracts. Isolated ingress regressions passed **30 tests and 154 subtests**. The known legacy manifold leakage oracle was also run and **still fails unsuppressed**; R9 uses the new nested implementation with independent target-perturbation tests instead. These are selected-suite results, not a claim that every legacy repository test or old runner is green.

The independent [final database validation](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_full_advanced_r9_20261017T183242Z/08_independent_validation/FINAL_VALIDATION_COMPLETE.json) passes cohort/grid checks, all 16192 aggregates, common-trial selection, source lineage, actual inference n/cells, all six NumPy challenge estimators and multiplicity. Maximum aggregate discrepancy is2.84e−14, slope/intercept discrepancy1.76e−12, and multiplicity discrepancy1.04e−13. Separate [reference validation](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_full_advanced_r9_20261017T183242Z/08_independent_validation/FINAL_REFERENCE_VALIDATION.json) reproduces327 supported residuals, actual explicit-clone bootstrap checks and382 nested covariance folds to below4.5e−13. These checks validate the declared numerical interfaces; they do not establish physical calibration or causal biology.

A genuine numerical defect was detected before delivery: one exact permutation test returned an impossible zero because observed raw means and centered subset arithmetic rounded differently. A real-data assertion and translated/scaled fixtures failed first. The correction computes observed and permuted statistics through the same operations and uses operation-scale floating comparison bounds; it does not floor p values. The real test becomes1/1716. Inference was rerun in05; no final finite p is zero. The initial apparent secondary discovery disappears under the corrected declared family. R7 expression/source fields and aggregate provenance shadows were also corrected through explicit metadata crosswalks and independently checked, without altering accepted ZT3 scientific values.

Remaining limits are concrete:

1. Physical solution/plateau definitions and transfer from calibration K_raw/K_ref to zeroed experimental Kext remain unresolved; the two exact acquisition questions in the [preserved231003 physical-reference report](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/handover/PIPELINE2_231003_PHYSICAL_REFERENCE_R7_REPORT.md) remain. Historical numerical reproduction is not physical ΔK or absolute resting K certification.
2. Source failures, missing historical low-frequency250424 outputs, the250127 edits and sparse reference support restrict metric-specific n. No biological animal is silently removed, but a complete45-animal validated physical concentration result is unavailable.
3. Sparse healthy samples yield substantial unsupported loads and nonidentifiable bootstrap refits. Conditional reference intervals, covariance point distances and raw voltage cross-sensor amplitudes require their stated qualifications.
4. Challenge fits have few load levels; measurement error, historical processing, heterogeneous sensors and tissue drive can affect slopes. Animal-level observational associations do not isolate astrocyte mechanisms.
5. Cross-ZT identity is independent by the current folder-based policy; independent proof of reused animals would require a revised dependence model. Legacy cache fingerprint and non-nested reference limitations are not silently certified by the fresh R9 execution.

The [versioned downstream contract](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_full_advanced_r9_20261017T183242Z/10_delivery/DOWNSTREAM_CONTRACT.json) requires explicit domain/unit/eligibility opt-in. No legacy interface, calibration record, raw file, old run or source snapshot was overwritten. Exact commands, input hashes, code/test snapshots, seeds, environment, preservation checks and focused task diffs accompany the delivery. All work remains **unstaged and uncommitted** for author review; no merge or push was performed.

## Figures

[Primary historical EF](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_full_advanced_r9_20261017T183242Z/09_figures/main/primary_EF_HistoricalAppliedK.png); [primary voltage EF](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_full_advanced_r9_20261017T183242Z/09_figures/main/primary_EF_VoltagePXP.png); [historical challenge phenotypes](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_full_advanced_r9_20261017T183242Z/09_figures/main/challenge_phenotypes_HistoricalAppliedK.png); [actual per-metric animal n](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_full_advanced_r9_20261017T183242Z/09_figures/main/animal_n_HistoricalAppliedK.png). Companion PDFs, paired regional plots, variability/repeatability, load-support, reference and sensitivity figures are in `09_figures/`. Points represent animals, with explicit n and uncertainty labels.

Final figure sets are `09_figures/main/` (12), `09_figures/reference_v2/` (6) and `09_figures/sensitivity_v2/` (2):20 scientific figures, each supplied as PNG and PDF. Earlier figure candidates remain preserved and are not the active delivery.

[Exact changed source/test inventory and focused textual diff](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_full_advanced_r9_20261017T183242Z/10_delivery/SOURCE_TEST_REVIEW.md). Branch `codex/pipeline2-finalization-r2`, HEAD `f6cb982c1e89e240dbfece595fd2b0e745a4eb2c`; baseline00e47d1 is an ancestor. Git diff check is clean and the index is empty.
