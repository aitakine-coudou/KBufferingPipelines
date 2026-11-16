# Statistical acceptance of the supported Pipeline 2 numerical release

2026-10-18. **ACCEPTED WITH QUALIFICATIONS for statistical use of the supported measurements. No new blocking statistical defect was found.** This review reads the final R9 `05_corrected_database`, final matched references and final six sensitivity cases. It does not rerun R9 extraction, bootstrap analyses, randomization distributions or learned references. Physical concentration certification remains separate and **not established**.

The release contains exactly 45 animal identities, 88 animal-regions, 23 metrics and 16,192 metric/slot/domain records, including 15,183 eligible records. The six ZT × region strata retain both independent conditions: 12 groups per domain. Biological denominators differ by metric; technical repeats do not supply biological n.

## Independent numerical acceptance evidence

The audit checked all 7,728 scalar and 672 challenge contrasts against saved animal observations: exact cell membership, complete-pair differences, animal counts, point effects, EF ratio/CI transformations, Hedges' approximate-J effects and Cliff's delta. It independently checked all declared Holm/BH families using `statsmodels`, retaining unavailable declared hypotheses as p=1 for adjustment only. Maximum point-effect discrepancy was 7.11e-15; maximum Hedges-g discrepancy was 1.32e-13. All finite exact p-values have valid integer tail counts and include at least one allocation. No exact p-value is zero.

Nine small analytical fixtures passed. Their independent expected values cover six-allocation label tests, four paired sign flips, an exhaustive bootstrap percentile interval, known Holm/BH adjustments with missing hypotheses, EF transformation, standardized effects, balanced one-way ICC and effect-direction sensitivity despite unchanged non-significance. These are tests on scalar metadata; no recordings were read.

Primary EF uses log EF and 15 Holm-adjusted contrasts per domain. The secondary scalar family contains 3,849 tests per domain; the challenge family contains 336. None crosses adjusted p≤0.05. The intervals are pointwise population-effect intervals, not simultaneous multiplicity-adjusted intervals or biological prediction ranges. This absence of adjusted discoveries establishes neither equivalence nor absence of biologically relevant effects.

## Interpretation across the advanced phenotypes

| Component | Accepted interpretation and limit |
| --- | --- |
| EF accumulation/clearance | A balance ratio with compatible rise/decay definitions. Lower disease/control EF point estimates in all six strata are descriptive; EF direction alone does not rank homeostatic quality. |
| Signed EF–load slope | Direction of balance change with measured baseline-relative peak. VH disease-minus-Control slopes are positive at ZT3/8 in both domains, retaining direction under named sensitivities and animal omission. These remain adjusted-nonsignificant trends. |
| Absolute robustness | Magnitude of EF–load sensitivity, not the signed slope. For example, VH historical absolute-slope disease differences are positive at ZT3 but negative at ZT8. The positive signed-slope differences cannot establish uniformly altered absolute robustness. |
| Clearance–amplitude and clearance–rise | Conditional tissue-response scaling associations. VH disease differences at ZT3/8 retain negative direction under named sensitivities and animal omission in both domains; they do not identify a causal clearance mechanism. |
| Exposure, recovery and undershoot | All metric-specific centers, CIs, SDs and denominators are retained. Direct t1/e and fitted tau are different estimators. Undershoot magnitude is conditional on detected usable undershoots; non-detection is not silently replaced by a zero magnitude. Presence has its own denominator. |
| Resilience and vulnerability | Exactly matched healthy references and observed-load support are required. Positive resilience means faster recovery than expected at that load; positive vulnerability means deterioration of that relative residual as load increases. They are not arbitrary composite quality scores. |
| Variability and repeatability | Observed between-animal variation, technical within-animal variation and descriptive MoM correction are separate. ICC is not inflated by pooling different ZTs, conditions, regions or protocols; negative ICC values remain visible. |
| Nested healthy distance | Exploratory multivariate point distances, not calibrated probabilities, biological CIs or mechanistic classification. Small training sets and nested support restrictions limit coverage. |

All interpretations are conditional on the stated source/domain. Historical numerical hKU does not establish physical mM; voltage amplitude across heterogeneous sensors is an electrode-response diagnostic. Neither domain justifies causal claims about a specific astrocyte mechanism.

## Effect stability is not merely unchanged significance

All 15 primary EF directions per domain survive the six prespecified processing/source/trial-selection cases. The largest primary log-effect change is 0.09143 in the historical domain and 0.04487 in voltage. This does **not** make every primary direction robust to animal influence.

Animal omission reverses at least one direction in **5/15 historical and 4/15 voltage primary contrasts**. Historical disease-minus-Control DH effects range from −0.3204 to +0.0458 at ZT3 and −0.1499 to +0.0871 at ZT8. The historical ZT15 condition×region effect ranges from −0.00149 to +0.4182. Its voltage counterpart ranges from −0.1310 to +0.3115, with eight sign-reversing omissions. These effects are directionally sensitive and should not be described as firm circadian/regional reorganization.

The tables provide effect ranges, changes, omitted identities and direction reversals for the contrasts actually evaluated in R9. Animal-omission estimates cover all scalar/challenge contrasts; the six prespecified inferential sensitivity cases cover EF and challenge contrasts. Other scalar metrics have saved animal-protocol source/filter/trial-selection changes in R9 `06_sensitivities/final/metric_sensitivity_comparison.csv`, but no new case-specific group CIs are claimed for them. Challenge source/trial sensitivities can change direction even when all adjusted tests remain non-significant. Stronger descriptive patterns and weak/influential patterns must be distinguished by those ranges, not by selecting unchanged p-values.

## Uncertainty qualifications and deferred claims

- Independent animal label tests assume exchangeability of the compared distributions; paired sign flips assume an appropriate symmetric paired null. Four-cell interaction p-values use an explicitly approximate centered, stratified animal bootstrap, not an invalid raw-label shuffle with nonzero main effects.
- Raw-value variance-label tests assume full distribution exchangeability. They do not isolate equal variances when means differ. SD-ratio bootstrap intervals exclude undefined zero-denominator draws and are explicitly conditional; normal-model F intervals require their normality assumptions.
- Normal/log-normal new-animal prediction intervals are different from center CIs. Use the existing preferred prediction-admission table for downstream use. Unbounded normal approximations for bounded EBF/presence, or negative limits for nonnegative metrics, must not be interpreted as physically admissible ranges or clipped silently.
- Of 60 reference group contrasts, **17 have qualified conditional intervals, six have low-refit conditional intervals, 21 are low-n point-only and 16 are non-estimable**. Some intervals use only 2,460/20,000 refits. They are conditional on estimable joint refits, not guaranteed unconditional 95% population intervals. No reference p-values or corrected discoveries are assigned.
- Unsupported healthy loads, non-identifiable source transformations and unavailable physical calibration are retained limitations. They do not justify discarding valid measurements or inventing missing values. Biological independence across ZT follows the current date-folder policy; proof of reused animals would require a different dependence model.

## Release tables

`PRIMARY_EF_12_GROUPS_PER_DOMAIN.csv` provides all primary group centers and CIs; `PRIMARY_15_CONTRASTS_PER_DOMAIN.csv` provides every primary biological denominator, effect and adjusted p-value. The six-stratum scalar/challenge tables retain both conditions. Full classified scalar/challenge effects and cross-ZT interactions are separate. `SENSITIVITY_STABILITY_ALL_CONTRASTS.csv` and `LEAVE_ONE_ANIMAL_OUT_EFFECT_STABILITY.csv` give effect-based stability. `REFERENCE_CONTRAST_ACCEPTANCE.csv` labels conditional and non-estimable reference conclusions. `STATISTICAL_ACCEPTANCE.json` and `INPUT_SHA256.csv` record exact evidence and inputs.

The supported numerical statistical component can be frozen with these qualifications. This is not physical mM certification, equivalence evidence or an automatic biological/mechanistic GO.
