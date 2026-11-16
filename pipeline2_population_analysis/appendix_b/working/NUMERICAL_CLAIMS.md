# Appendix B numerical claims and statistical-method source map

Author/provenance note, 2026-10-20. This is a bounded selection from the accepted numerical outputs; no recordings, calibration, feature extraction, inference or scientific source code were changed or rerun.

## Authoritative numerical sources and notation

- `releases/PIPELINE2_R9_NUMERICAL_RELEASE_20261018/` is the accepted numerical release used here. Its `statistics/protocol/contrasts.csv` and `group_summaries.csv` supply sustained-response effects and actual endpoint-specific animal counts.
- The protocol-family addendum is `extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_protocol_family_r9a_20261018T202122Z/`. Its executed equal100, train-extension and matched-scope tables are used directly.
- The accepted processed waveform figure is `extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_report_repair_20261018T215959Z/waveform_figures/processed_tableau_HistoricalAppliedK.pdf`. It is distinct from the superseded source-state illustrations.
- The proposed reader-facing unit `u_K` corresponds **exactly, with no numerical rescaling**, to `hKU` in all selected HistoricalAppliedK source tables. `u_K` is a reconstructed potassium-response unit, neither dimensionless nor peak normalized, and is not independently certified mM. `u_K/s` and `u_K s` preserve the corresponding rate/exposure values. Seconds and ratios retain their source units.
- Source condition `Epileptic` is written `Pilocarpine` in the appendix. All contrasts retain the original direction: Pilocarpine minus Control, or Pilocarpine/Control for exponentiated log-EF effects.
- `NUMERICAL_CLAIM_SOURCES.csv` identifies and SHA256-hashes every numerical table, figure and method source read for this selection. Executed source copies inside the release, rather than an assumed current implementation, establish the R9 estimators.

## Design claims

The October-13 policy gives 45 included animals: Control 7/8/6 and Pilocarpine 6/8/10 at ZT3/8/15, respectively. There are 43 potential within-animal DH/VH pairs and two one-region animals. These maxima are not the n for every endpoint. Technical repeats estimate the same animal-region-protocol response; they are not independent animals. Sham animals are included in Control using pre-barium measurements. Conditions and ZTs contain independent animal cohorts; no cross-ZT animal pairing is assumed. The source/date identity checks and source-specific exclusions are already embodied in the accepted numerical release.

The three specific equal-pulse protocols are 2.5 Hz for 40 s, 5 Hz for 20 s and 10 Hz for 10 s (100 pulses each). The sustained phenotype uses 10 Hz for 30 s (300 pulses). Train extension compares those two 10-Hz protocols within the same animal and region. Technical repeats are not assumed paired across protocols. Equal pulse count does not establish equal charge, neuronal recruitment or K release. Frequency and duration covary in the equal-pulse series. No primary 100-Hz K outcome is included.

## Six-stratum sustained results

`tables/selected_results_compact.csv` is a **six-row, seven-column display candidate**, all from reconstructed K responses at 10 Hz for 30 s. Its C/P counts are endpoint-specific. The peak and exposure entries are descriptive arithmetic group centers, not ratios or independently certified concentrations. Their own counts are printed even when equal to the EF count. The direct-recovery effect is a difference in seconds. Its count is attached in that cell. EF is a ratio of geometric centers, with its Holm-adjusted P.

| Stratum | EF n C/P | EF P/C [95% CI] | Holm P | Direct t1/e P−C, s [95% CI] | t1/e n C/P |
|---|---:|---:|---:|---:|---:|
| ZT3 DH | 7/5 | 0.902 [0.494, 1.709] | 1.000 | −4.58 [−9.22, 0.60] | 7/5 |
| ZT3 VH | 7/6 | 0.389 [0.220, 0.684] | 0.227 | −4.36 [−6.75, −2.31] | 7/6 |
| ZT8 DH | 8/8 | 0.950 [0.614, 1.444] | 1.000 | −4.19 [−11.18, 0.86] | 8/8 |
| ZT8 VH | 8/7 | 0.634 [0.359, 1.142] | 1.000 | −3.44 [−7.85, 1.39] | 8/7 |
| ZT15 DH | 5/10 | 0.508 [0.348, 0.772] | 0.471 | −2.53 [−6.23, 2.24] | 5/10 |
| ZT15 VH | 5/10 | 0.578 [0.277, 1.068] | 1.000 | −5.16 [−8.54, −1.99] | 5/10 |

All intervals in this table are **pointwise 95% percentile animal-bootstrap intervals**, not simultaneous intervals. Thus a pointwise interval excluding the null can coexist with a nonsignificant multiplicity-adjusted P. The six EF condition contrasts are a subset of the full 15-contrast primary family (not a separately adjusted six-test family). None of the 15 primary contrasts passes Holm 0.05. These results do not establish equivalence or improved buffering in Pilocarpine animals.

Direct t1/e comparisons belong to the 3,849-test secondary scalar family; the six BH-adjusted P values, in row order, are 0.5891, 0.2848, 0.6590, 0.6097, 0.6590 and 0.3464. The six effects are descriptively negative; none passes that adjustment. If the compact table omits these secondary P values, state their exploratory status and lack of adjusted evidence in the caption/prose.

Additional reported endpoints are supplied without selective omission:

- `tables/selected_results.csv`: full-precision wide values for the six strata, including EF/direct-recovery/peak/exposure/exposure-per-peak centers, n, effects, CI and P.
- `tables/selected_metric_claims.csv`: 30 original source contrast rows (five endpoints × six strata), preserving exact estimator, P method and family fields.
- `tables/selected_group_claims.csv`: 60 original group rows (five endpoints × 12 groups), preserving group CI, biological SD, technical count and animal identity lists.
- `tables/primary_ef_contrasts.csv`: all 15 primary EF contrasts, including paired regional and condition-by-region terms.
- `tables/essential_sustained_results.csv`: narrow 12-row candidate for a stacked EF/direct-t1/e table (two endpoints for each of the six strata), with explicitly named `N_Control`, `N_Pilocarpine`, effect/CI, raw/adjusted P, family size and effect direction. EF uses the ratio; t1/e uses the difference. This contains the same accepted numerical rows, not newly calculated inference.

For illustration of endpoint-specific n, ZT3 VH exposure uses Control/Pilocarpine n=7/5 whereas its peak, direct t1/e and EF use 7/6; ZT8 DH exposure uses 7/8 whereas its other listed endpoints use 8/8; ZT8 VH exposure uses 8/6 whereas peak, direct t1/e and EF use 8/7.

## Response and aggregation definitions actually executed

The release `data/metric_dictionary.csv` and executed `pipeline.py`, `local_trace.py` and `metric_eligibility.py` define these quantities. Baseline zeroing, a conditional time-dependent drift estimate, noise processing, and historical nonlinear conversion are distinct operations. An original historical smoothing operation is not applied twice. The numerical response is relative to its recording-specific corrected baseline; subtracting a universal 3.5 from every peak is not the accepted operation.

**Peak detail requiring precise wording:** the implementation locates the maximum of the processed response between stimulus onset and offset+15 s, then estimates the amplitude by the median in its 0.30-s neighborhood (falling back to the maximum only if that median is nonpositive). Therefore the user-requested mathematical shorthand `A=max s(t)` must be qualified as a robust peak estimate in practice; it must not falsely imply that the accepted numerical values were remeasured using the single maximum sample. Executed `local_trace.py:1368–1379` establishes this distinction. This is an author wording discrepancy to acknowledge, not a new numerical repair.

At each valid trial, R=0.5A/T_rise(25–75), C=0.5A/T_decay(75–25), EF=R/C=T_decay/T_rise, and B=(R−C)/(R+C). Positive B means net-accumulation rate exceeds disappearance rate. These are net tissue descriptors, not decomposed uptake/release/redistribution fluxes. Direct t1/e is the post-peak time to A/e on the accepted decreasing decay envelope, not a fitted time constant. Tau comes from a separate monoexponential fit with its own convergence, point-count and fit-quality gates. A missing accepted threshold crossing is not the same event as a failed exponential fit.

Positive exposure integrates positive response from stimulus onset through stimulus offset+120 s; exposure/peak divides by the corresponding valid peak. The integration interval therefore spans 150 s for the sustained 30-s train, 130 s for the 10-s train, 140 s for the 20-s train and 160 s for the 40-s train. It is not an identical total-length or pulse-normalized exposure window across all protocols. Absent detected undershoot magnitude is missing, not silently zero; presence is a separate endpoint. The accepted 10–90% rates are supplementary estimators, not evidence of a completed alternative 10–90% EF sensitivity analysis.

`scoped_zt3.py:29–63` verifies available-case aggregation: valid technical EF values are geometrically averaged, other scalar values arithmetically averaged. One valid trial suffices; invalid values and nonpositive EF cannot be substituted. Metric-specific valid-trial sets can differ. Consequently, the trial-level EF identity must **not** be asserted as an identity between a geometric animal/group EF and a ratio of separately arithmetic-aggregated rates. The accepted figure averages technical trajectories within animal, then gives animals equal weight; no EF or tau is inferred from a group-average trajectory.

## Executed inference, uncertainty and declared families

Executed `population_inference_r9.py` implements animal-level inference on the already aggregated per-metric observations:

1. EF comparisons operate on log EF. Other scalar endpoints retain their reported metric scale. Exponentiating the difference of mean animal log EF gives the reported ratio of geometric means. Group EF centers are geometric; other group centers are arithmetic.
2. Within-animal regional contrasts use one VH−DH difference per complete animal (log VH−log DH for EF). Condition-by-region compares these differences between independent conditions. Single-region animals still enter eligible marginal comparisons. Cross-ZT comparisons are independent-cohort comparisons. The three-way term compares condition effects on paired regional differences between independent ZTs.
3. Each ordinary confidence interval uses 20,000 bootstrap draws of animals separately within the contrast's required cells; for regional terms, complete animal differences are resampled. Technical trials are never resampled as independent biological n. R9 base seed is 20261017, with SHA256-derived contrast-specific seeds. The protocol-family addendum uses base seed 20261018. These are percentile **pointwise** CIs.
4. Two-sided independent-animal label permutations assume distributional exchangeability under the null. All assignments are enumerated when there are ≤100,000; otherwise 100,000 Monte Carlo assignments use a plus-one correction. Paired sign flips enumerate ≤100,000 sign patterns, otherwise use the same Monte Carlo convention, and require a paired-difference symmetry null. These assumptions are stated rather than implied by a small P.
5. Cross-ZT condition interactions and three-way terms use a centered stratified animal bootstrap, not arbitrary raw-label shuffling. Their two-sided P values are explicitly approximate, computed from centered bootstrap deviations with a plus-one count. This is not a fitted mixed-effects model.
6. Primary 10-Hz/30-s EF: Holm across 15 contrasts per response domain (two condition effects, two paired region effects and one condition-by-region contrast at each ZT). Other scalar and cross-ZT contrasts: BH across 3,849 declared hypotheses/domain. Original mixed-protocol challenge traits: separate BH336/domain. Unavailable declared hypotheses count as P=1 only in adjustment; their scientific result remains unavailable. These named adjustments do not constitute a single experiment-wide family.
7. Exploratory protocol-family addendum: separate BH336/domain for eight equal100 challenge traits; BH1242/domain for 23 paired train-extension outcomes (966 population contrasts plus 276 within-group animal contrasts); BH432/domain for eight matched mixed-minus-equal100 traits (336 population plus 96 within-group contrasts). These families were declared for a design-motivated addendum after the original analysis; they are not preregistered confirmations.
8. Biological dispersion, uncertainty in the population center and technical repeatability are distinct outputs. Technical repeatability is stratified by domain, condition, ZT, region, protocol and metric, uses valid repeat blocks, and cannot be estimated for a single-repeat animal. ICC(1,1) uses the unbalanced effective repeat count and requires at least three repeated animals; negative ICC is retained. Mean CIs are not biological prediction intervals. The normal/lognormal new-animal prediction intervals carry model/small-n assumptions and are not needed in the compact appendix. A bounded B score must not be assigned an unqualified Gaussian biological-support claim.

The source `POPULATION_INFERENCE_METHODS.txt` contains a generic sentence mentioning a reference BH family. **The actually executed matched-reference outputs and code supersede that generic sentence: they calculate no reference P values.** They report shared target-animal/reference-refit bootstrap intervals, valid-refit fractions and n<2 limitations. These intervals remain conditional on the measured target values and the empirical/linear reference construction; they do not include unknown physical conversion uncertainty or establish physical calibration. Do not combine an ordinary fixed-score P with these refit intervals as though it were one reference inferential result.

## Challenge example, exactly matched animals

`tables/challenge_example.csv` selects saved group summaries; `challenge_example_matched_animals.csv` preserves the exact same seven Control and six Pilocarpine ZT3 VH animals in both scopes. Their common equal100 technical-trial IDs are retained in the source comparison. `challenge_example_contrasts.csv` preserves all three relevant condition comparisons.

| Challenge scope | Control mean | Pilocarpine mean | n C/P |
|---|---:|---:|---:|
| Mixed observed-response challenge | 0.422511 | 0.643388 | 7/6 |
| Three specific equal100 protocols | 0.962644 | 0.457021 | 7/6 |

These are means of |beta| from within-animal centered log(EF) versus log(observed response amplitude) fits. The predictor is observed response amplitude, not frequency, electrical charge or directly measured neuronal release. The mixed fit here contains all four primary protocols; the equal100 fit contains exactly the three named 100-pulse protocols. It is legitimate to describe the different condition orderings; it is not legitimate to label this a reversal of intrinsic buffering capacity.

The mixed-scope condition difference is 0.220878, pointwise CI[−0.175146,0.595742], raw P=0.326923, BH336 P=0.849940. The matched mixed-minus-equal100 condition difference is 0.726501, CI[0.546067,0.927763], exact raw P=0.000582751, BH432 P=0.0839161. No equal100 or matched-scope comparison passes its declared adjustment. Signed beta and |beta| answer different questions; averaging absolute slopes is not taking the absolute value of the mean signed slope. Three-point OLS fits remain sparse and descriptive at the individual-animal level.

Two train-extension interaction flags pass their nominal declared BH family but occur at the finite centered-bootstrap tail boundary (raw P=1/20001≈0.0000499975; adjusted P=0.0310484). `train_extension_provisional_flags.csv` preserves them and all four-cell n fields. They concern DH B condition×ZT15−ZT3 and VH log undershoot-magnitude extension condition×ZT15−ZT8. They are precision-qualified exploratory flags, not established discoveries. The compact main interpretation may omit the individual claims while explicitly acknowledging this different statistical status.

## Matched recovery and vulnerability: sign, support and availability

Executed `population_reference_r9.py` matches Control references by response domain, ZT, region and exact protocol and uses joint valid peak/t1/e technical measurements. A Control target is excluded from its own reference. Pilocarpine prediction averages the corresponding Control animal-out reference fits. The actual original training-load support must contain the target in every required fit; unsupported extrapolation is not admitted to the primary score.

The recovery residual is predicted Control log(t1/e) minus observed log(t1/e). Thus a **positive residual means faster recovery** than that matched Control prediction; a negative residual means slower recovery. Vulnerability is minus the slope of that residual versus log amplitude, so positive vulnerability indicates deterioration of relative recovery as amplitude increases. This is an operational response relationship, not a molecular susceptibility coefficient. This sign is explicitly implemented in `population_reference_r9.py:344–350` and the equal100 extension implementation.

The extracted current thesis source agrees: `working/thesis_source_reference/chapters/ch2_presupervisor/extra_results_full.tex:170–177`, equation label `ch2k:resilience`, defines exactly predicted-minus-observed recovery and minus-slope vulnerability. Model-reference and experimental-Control-reference quantities are explicitly separated in the adjacent text. Its SHA256 is included in the source manifest; the exact final numbering is the typesetting task's responsibility.

`tables/reference_availability.csv` binds the following exact counts:

| Quantity | Supported | Potential opportunities | Count unit |
|---|---:|---:|---|
| Exact-protocol recovery residual | 170 | 352 | animal-region-protocol |
| Mixed challenge vulnerability | 38 | 88 | animal-region |
| Equal100 vulnerability | 33 | 88 | animal-region |
| Paired train-extension recovery-residual difference | 41 | 88 | animal-region |

These are not numbers of independent animals and not all support equally reliable intervals. The 352 protocol-score opportunities include 167 outside healthy amplitude support and 15 missing joint target metrics. The reference group interval outputs retain finite low-n point estimates while withholding population intervals when n<2; low valid-refit fractions are separately disclosed. Same-protocol direct-recovery group comparisons remain available when an individual amplitude-conditioned score does not, since they do not require the fitted healthy amplitude-support condition. Do not fill missing scores, claim independent physical certification from agreement, or treat these sparse reference descriptors as the principal proof of the framework.

### Fixed illustrative ZT3 VH equal100 vulnerability result

This stratum was fixed to match the challenge example, not selected by its effect or interval. Supported equal100 reference-vulnerability slopes are available for only four Control and two Pilocarpine animals. Their arithmetic centers are −0.0155513271887724 and −0.1860512138785773, respectively. The **saved** Pilocarpine−Control effect is −0.1704998866898048, with conditional 95% interval [−0.4885343326963883, 0.089199991377253]. It retained 16,781 of 20,000 requested target/reference bootstrap draws (83.905%). No P value was calculated. The interval conditions on the estimable saved reference refits and measured target features, does not guarantee unconditional 95% coverage, and does not include unestablished physical conversion uncertainty. Sparse supported animals preclude a population-wide vulnerability conclusion. Reporting 4/2 here is essential; the 7/6 slope-example denominator is not transferable to this reference-conditioned endpoint.

`tables/reference_example.csv` contains the compact fixed-stratum values. `reference_example_condition_contrast.csv` is the unchanged saved condition-contrast row. `reference_example_animals.csv` contains the six supported source records; only their arithmetic center was reproduced for the author, following the recorded group estimator. No fit, bootstrap, P value or scientific transformation was recomputed. The contrast equals the difference of these centers within floating-point precision.

## Accepted processed figure and caption evidence

Use the processed K figure, not the voltage companion or prior source-state tableau. `WAVEFORM_PANEL_ACTUAL_N.csv` gives animal-first trajectory means and actual curve n: Control DH/VH=7/7 at ZT3,8/8 at ZT8,5/5 at ZT15; Pilocarpine DH/VH=5/6,8/7,10/10. Its horizontal range is −10 to150 s relative to onset, with the 0–30 s stimulation interval. No confidence ribbons are present. The waveform biological counts derive from valid peak trajectories and need not equal every scalar endpoint's n. Preserve the accepted different panel vertical scales and disclose them. The source PDF's numerical curves must not be rescaled when relabelling hKU as u_K.

## Files produced and bounded check

The extraction helper archived as `working/extract_numerical_claims.py` performed only row selection, identity/count consistency checks, source hashing and display formatting. It asserted the selected30 scalar contrasts,60 group rows,15 primary contrasts, same7/6 challenge identities, reference170/38/33/41 counts and the expected exploratory flag status. The run exited successfully. `NUMERICAL_EXTRACTION_STATUS.json` records scope; no scientific analysis was rerun. Full-precision table values are unchanged; compact display values are explicitly rounded. The 12-row stacked table selects the same EF and direct-t1/e rows and uses named Control/Pilocarpine counts to avoid reversing the source N_A/N_B convention.
