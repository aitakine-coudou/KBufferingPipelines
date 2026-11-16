# Frozen design: Stage 3.3.7 acceptance and regional profile signatures

## 1. What is changed, and what is not

The new package is `stage337`, separate from `stage33`. It does not replace the ODE, seven-feature uncertainty registry, primary radius, empirical LOO-CV radii, baseline source definitions, prior classifier models, source lineage metadata or completed simulations. The analysis is a declared retrospective extension after inspecting earlier outcomes. An originally measured experimental signature does not make all subsequent data-informed selection independent confirmation.

The primary 20-source panel, when that is the verified installed manifest, remains 12 DH-like and 8 VH-like strict complete CONTROL sources. It is read, not rebuilt or capped by parent. Coverage-Core backups are not added. Parent lineage and within-phenotype mechanism distance remain sensitivity/provenance information, not exclusion gates.

## 2. Independent experimental conditions and repeated sweeps

Experimental cells are independently sampled across CONTROL, MFA and MFA+Ba. The six sweeps within a cell are repeated measurements. Model sources are counterfactual paired simulations across conditions, not experimentally paired cells.

For feature f, use the original source-script Gaussian GEE:

`f ~ C(region) * C(condition) * sweep_num_c`, clustered by cell/file.

Use the source script's centered numeric sweep index, six values 1 through 6. Centering is performed before feature-wise missing-row deletion. The working correlation is Exchangeable, with an explicit Independence fallback if necessary. Slopes are per sweep; amplitudes in mV/sweep convert to mV/nA by division by 25.

Let beta[r,q,f] be the group slope. For a condition pair a→b:

`delta_DH = beta[DH,b,f] - beta[DH,a,f]`

`delta_VH = beta[VH,b,f] - beta[VH,a,f]`

`DD = delta_DH - delta_VH`.

Bootstrap cells independently in each region×condition stratum, preserving all six sweeps. Use the same draw schedule across features and contrasts. This also preserves covariance between contrasts sharing CONTROL or MFA. It does not generate artificial cell pairs.

## 3. Primary and secondary signature estimation

Peak depolarization is primary. Peak compatibility requires all three population components—DH change, VH change and DD—to be within their declared experimental bootstrap intervals. A supported directional sign is required only when the experimental interval excludes zero. A correct DD from two incorrect regional changes is not a primary signature match.

These are pointwise population-mean uncertainty intervals, not individual-cell predictive intervals. Requiring all three component intervals is a declared compatibility rule; it is not advertised as a single calibrated 95% simultaneous test. Model-source mean changes are compared to experimental group mean contrasts. One held model source is never required to fall within a population mean confidence interval.

For complete balanced features, the original Gaussian Exchangeable GEE group slope equals the mean of per-cell ordinary linear sweep slopes. The code checks this equality numerically before using the exact shortcut for bootstrap draws. Missing plateau data do not satisfy this shortcut: actual GEE refitting is used for each draw with the original finite-row handling. Missing values are never inferred from correlated peak/stimulation-end variables.

Prespecified univariate sensitivities: plateau_level_mV, stim_end_depolarization_mV. Rise_tau_s is an additional barium-related secondary feature. No model-source significance p-value is treated as experimental evidence. The original BH feature-family correction is not recomputed on the selected small feature list.

The multivariate sensitivity is the three amplitude DD components, not the algebraically redundant [delta_DH,delta_VH,DD] from a single feature. Its bootstrap shrinkage covariance, conditioning and empirical distance cutoff are reported. It cannot override the primary peak-only conclusion. Insufficient valid data/draws yield NOT_EVALUABLE rather than a fabricated sensitivity score.

## 4. Observable acceptance lanes

For each source/current/drug and expected region, use the frozen experimental center and covariance:

`d = sqrt((F-mu)' pinv(Sigma) (F-mu))`.

The implementation reproduces the upstream finite-feature subspace and `pinv(rcond=1e-10)` convention. It does not silently replace missing features by centers. The number of observed coordinates is reported, and missingness triggers QC. With no usable features, or a failed/nonphysical simulation, acceptance fails.

Two independent lanes:

- strict: d <= acceptance_threshold_primary;
- predictive: d <= acceptance_threshold_cv.

The existing values are used. The code does not assume the empirical radius always contains the strict radius.

Expected-region accepted + other-region accepted = SUCCESS WITH OVERLAP. Expected rejected + other accepted = wrong-region-only failure of the expected target. Endpoint region exclusivity, class probabilities and margins cannot veto expected acceptance or improve the primary candidate ranking.

## 5. Whole-source coverage and candidate ranking

All six current rows for a source/point must exist, and the numerical operator may not vary with current or source. Failed simulations count as failures, never as dropped observations.

Report 0–6 current counts, 6/6, ≥5/6 and ≥4/6 fractions separately. Only 6/6 is a full accepted profile. Phenotype-balanced fractions use equal source weights within phenotype and the minimum of DH/VH cohort fractions. They do not require success to occur at identical currents in DH and VH before providing any profile credit.

Candidate ordering is lexicographic: six-current coverage, five-current coverage, four-current coverage, lower-tail/mean accepted-current counts, then conservative peak signature compatibility/mismatch. Classifier and correlated-feature sensitivity are not primary ranking terms.

The strongest peak-compatible alternative is retained separately for every dataset/condition/lane/hypothesis when available. Thus a higher-coverage signature-incompatible mapping cannot conceal the best signature-compatible one.

## 6. Operator hypothesis hierarchy and computational limits

H0: one identical sampled point for both phenotypes.

H1: same-family approximately collinear sampled displacements with distinct regional magnitudes. Identity is accepted as the zero point of any ray; nonzero points must meet the explicit cosine threshold. No negative logs are fabricated for exact-zero gKir: the ray geometry is unavailable there, while H0/H2/H3 remain testable.

Ordered H1: MFA-specific hypothesis of no greater effective displacement in VH than DH. It is not imposed on Barium.

H2: same family, separate regional points.

H3: separate family/point allowed.

All mappings are phenotype-level, fixed across sources and currents. H2/H3/H1 pairing uses a declared acceptance-only prescreen pool to control quadratic cost. The pool size, truncation and number of pairs tested are written. This is not a proof of a global optimum. Full rescored source/point tables remain archived.

Convergence, full-panel MFA ray, historical reference and adaptive pilot remain separate datasets. The original global convergence design is not pooled with adaptively refined points. Fixed-ray leave-one-source-out reselects the mapping inside each training fold and tests held-source acceptance. It is explicitly source robustness, not unseen biological validation. It is not used to claim nested cross-validation of globally adaptive refinement.

## 7. Secondary classifiers

Existing synchronized whole-profile bootstrap LDA/QDA outputs are joined exactly by source, point and condition, using equal-current weighting for the primary classifier overlay. Missing or conflicting classifier records become unavailable, not invented.

Classifier support is a second-layer annotation: expected-region acceptance plus cohort peak compatibility may additionally earn a strong non-abstaining LDA label; QDA agreement adds corroboration. Predictive-only/missing-feature cases also need documented QC for the reviewed super-match label. No posterior is used to change acceptance, intervals, source eligibility or operator selection.

## 8. Predictive-only visual QC

Every shortlisted mapping includes all sources and six currents, including unfavorable and failed rows. Feature figures show expected experimental cell profiles, their center, model features and projected ellipsoid bands. Projections are not simultaneous seven-dimensional acceptance regions. Peak model within-source change is plotted beside independent experimental group contrasts without fictional pairing.

Reviewer decisions are recorded with name/reason and matching figure hashes. PENDING is not PASS. A rejection does not delete that source from the denominator or permit hidden operator retuning.

Optional finalist trace replay uses the installed runtime and frozen source/stimulation coordinates. It compares replayed features with saved values before scientific interpretation, retaining numerical discrepancies as explicit review problems. Actual experimental traces are aligned by recorded onset and baseline when available. No representative example is presented as a complete QC of all predictive-only sources.

## 9. Sequential Barium and reference state

Lock the selected MFA mapping before Barium. On every strict source apply that MFA parameter map, then vary only incremental gKir. No new spatial/gate optimization is permitted in this sequence. Include exact-zero gKir.

The final state's primary target is CONTROL→MFA+Ba. The incremental MFA→MFA+Ba amplitude and rise-time targets are secondary. They retain their actual uncertainty, not a requirement to be zero because a previous p-value was nonsignificant.

Report intermediate MFA acceptance, final Barium acceptance and joint source/current coverage. The sequential-review stage applies the same all-source predictive-only feature QC and manual-decision process to leading combined-condition endpoints, without further simulations. Audit `(B-C) = (M-C) + (B-M)` both for experimental bootstrap contrasts and model changes. This is mechanistic parameter composition with independently simulated conditions, not a longitudinal drug-perfusion protocol.

## 10. Provenance and failure behavior

A new sidecar, output child directory and immutable contract preserve input hashes, implementation hashes and new analysis decisions. Never refresh an old manifest to disguise changed inputs. Resuming only reuses verified checkpoints. Numerical exceptions, missing schemas, unknown labels, duplicate profiles and changed operator coordinates stop with a detailed error receipt.

The final report is a review gate, not permission to launch a heavy search. Baseline source handoff to Pipeline 2 stays separate from perturbation-match labels, and neither is equated with independently established biological molecular identity.
