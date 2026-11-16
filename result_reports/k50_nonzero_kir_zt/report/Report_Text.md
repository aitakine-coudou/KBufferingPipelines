Local–distal potassium buffering under stronger coupling reduction and ZT-associated model states

Twenty retained model astrocytes: 12 DH-like and 8 VH-like

Two requested extensions are complete. First, effective gap permeability is reduced by one half while every Kir coefficient remains positive. The original zero-passive-current branch is compared with a separately declared positive passive potassium conductance. Second, author-deposited dye-coupling observations define three ZT-associated counterfactuals for the same twenty model implementations.

Main finding. The stronger coupling change produces substantial profile displacement in both groups. The positive-passive branch retains active membrane uptake during partial Kir suppression. The ZT counterfactual predicts different regional changes under identical input, but their magnitude depends strongly on how tracer-accessible coupling is translated into an effective model parameter.

Component | Completed scope

Strong-coupling/pharmacology | 2,560 records per passive branch; 5,120 total

ZT, mapping, preparation and pure-gap comparators | 4,160 records

Production total | 9,280 protocol records; repeated controls/mappings are not independent evidence

Plots | 39 independent saved plots plus an offline linked 3-D viewer

Preserved | Original model source, baseline cell identities, prior files and manuscript

Read the strong-coupling comparison first, then the observational source and ZT predictions. Section-specific tables retain all models, incomplete recovery flags and original denominators. This is a standalone model-analysis extension, not a new experimental fit.

# 1. The intervention is now materially different

The new MFA-like condition sets Pgap′ = 0.5 Pgap. It retains the prior spatial-conversion factor and midpoint shift so the requested increase in coupling reduction is isolated from an unrelated redesign. A pure Pgap-only comparator tests the alternative of changing just one parameter.

Quantity | CONTROL | MFA-like | MFA-like + Ba-like

Pgap factor | 1 | 0.5 | 0.5

Spatial conversion factor | 1 | 0.8669547693 | 0.8669547693

Midpoint shift (mM) | 0 | +8.888186122 | +8.888186122

Remaining Kir factor | 1 | 1 | 0.1

Passive gK, native coefficient | 0 or5 | same branch value | same branch value

The nonzero Kir series is 1, 0.6, 0.3, 0.1, 0.03, 0.01. No exact-zero Kir endpoint is included. Ten percent remaining Kir is a declared sensitivity setting, not a molecular estimate of barium efficacy. The same transformation is applied to both regions, with no post-drug model exclusion.

The positive passive current already exists in the supplied model: IK = gK(V−EK). Native gK=5 reuses an earlier model-demonstration choice. It is not measured by Kiani, and these descendants of the CONTROL-qualified models were not refitted or revalidated against voltage. The gK=0 branch provides the direct original-formulation comparator.

The cumulative formulation is primary. Generic7200 uses the same compensated equations with a 7,200-s memory timescale. The existing original six-current calibrated exposures are also repeated as a separate arm. Their response units and reference geometry are not pooled with the new common-input experiment.

# 2. Matched input, measured quantities and comparison scales

The common pulse uses bath levels 5, 10, 12.5, 15, 20 and25mM, ε=0.1s⁻¹, 20s preparation, 30s raised bath and150s after offset. Reservoir baseline is4.8mM. The actual exchange is ε(B−Ko), not εB alone. The same entire input is used in each condition and ZT state.

Integration is in milliseconds; figures report seconds. Baseline is the last5s mean before onset. End-window potassium is evaluated180s after onset. Matched no-input runs and a longer-preparation comparison keep initial relaxation separate from evoked kinetics.

## A fixed baseline ruler

The six-load burden representation contains log absolute peak, asinh positive exposure and signed endpoint residual. The kinetic representation contains log evoked amplitude, log25–75% rise time, log direct t1/e, log exposure and signed residual. A five-level10–25mM kinetic subprofile preserves all twenty models where low-load raw recovery is unavailable.

Within-region/within-load CONTROL residual covariance is pooled with equal region and load weighting, standardized and shrunk20% toward its diagonal. The resulting ruler is fixed across drug conditions. Whole-cell distance is the square root of the mean matched-load squared, feature-normalized Mahalanobis distances. Maximum-load distance and sampled load-path length are also retained. Alternative shrinkage, whole-waveform and no-input-adjusted comparisons remain separate outputs.

## The metrics answer different questions

Resistance: paired displacement of each model from its own CONTROL profile. Load robustness: absolute slope of log EF against log amplitude or prescribed source amplitude, with the signed slope preserved. Conditional recovery: CONTROL-model predicted minus observed log t1/e. Vulnerability analogue: the negative slope of that residual against observed relative peak. The biological healthy-reference functions were not supplied and are not replaced by model fits.

EF=accumulation/clearance=decay75–25/rise25–75. Direct t1/e is not fitted tau. Missing return crossings remain missing; biological confidence intervals and biological acceptance probabilities are not inferred from twenty model configurations.

# 3. The stronger coupling reduction changes both groups

A02_paired_burden. Paired burden displacement. Dots are individual fixed models; horizontal marks are medians. Passive gK=0 and native5 use their own CONTROL rulers, so cross-variant distance magnitudes are not a common physical unit. All six loads included.

![Paired burden displacement](../figures/A02_paired_burden.png)

Contrast | DH median distance | VH median distance

MFA | 0.951 | 1.005

MFA + Ba | 0.956 | 1.375

The positive-passive branch has substantial displacement in both regions. VH has the larger median under the combined condition, but the finite-ensemble resampling interval for the difference includes zero in this six-level comparison. Individual model heterogeneity remains visible; no universal regional resilience ordering is asserted. The no-passive branch produces the same broad pattern.

# 4. Signed potassium changes explain the distances

Region / condition | Peak(mM) | t1/e(s) | Exposure(mM s) | EF

DH CONTROL | 8.625 | 7.229 | 202.0 | 1.039

DH MFA | 11.220 | 9.318 | 256.0 | 0.994

DH MFA+Ba | 11.279 | 9.304 | 257.4 | 0.993

VH CONTROL | 10.887 | 3.208 | 201.6 | 0.728

VH MFA | 14.054 | 4.621 | 269.6 | 0.758

VH MFA+Ba | 15.392 | 4.969 | 310.1 | 0.800

A21_DH_waveforms. DH potassium trajectories. Pointwise model medians, not an individual trajectory or biological confidence interval. Full individual curves and outputs are retained. Passive gK=5, and10% Kir remains under the combined intervention.

![DH potassium trajectories](../figures/A21_DH_waveforms.png)

At the25-mM challenge, halving coupling increases the median peak and exposure in both groups. Additional partial Kir suppression has little incremental median effect in DH and a larger incremental effect in VH. This is an interaction among complete retained implementations, not a single-parameter Kir causality estimate. Individual time courses and load profiles remain in the reporting tables.

# 5. Positive passive current and nonzero Kir retain membrane transport

A22_VH_waveforms. VH potassium trajectories. Pointwise model medians, not an individual trajectory or biological confidence interval. Full individual curves and outputs are retained. Passive gK=5, and10% Kir remains under the combined intervention.

![VH potassium trajectories](../figures/A22_VH_waveforms.png)

A11_flux_fraction. What contributes to the descending phase?. Regional medians across model cells; not animal confidence intervals. Same bath waveform and exchange in all conditions. Missing recovery records remain absent; coverage is exported separately. Passive gK=5. The combined intervention retains10% Kir. Flux fractions are signed, and can be negative or exceed one when pathways oppose one another.

![What contributes to the descending phase?](../figures/A11_flux_fraction.png)

With native gK=5 and10% Kir remaining, VH median local uptake supplies approximately54% of the signed75–25% disappearance at25mM, versus77% in CONTROL. The response is not the exact exchange-only equation that emerged at the old zero-Kir endpoint. DH fractions also change, and opposing fluxes can produce signed fractions outside0–1.

# 6. EF and graded sensitivity remain complementary

A07_EF. Accumulation–clearance balance. Regional medians across model cells; not animal confidence intervals. Same bath waveform and exchange in all conditions. Missing recovery records remain absent; coverage is exported separately. Passive gK=5. The combined intervention retains10% Kir. Flux fractions are signed, and can be negative or exceed one when pathways oppose one another.

![Accumulation–clearance balance](../figures/A07_EF.png)

A13_graded_Kir. Additional Kir reduction: strictly nonzero range. All twenty model cells. The MFA direction also includes the retained spatial factor and midpoint shift; a pure-gap-only comparison is supplied separately. The Kir sweep uses fractions1,.6,.3,.1,.03,.01, never zero.

![Additional Kir reduction: strictly nonzero range](../figures/A13_graded_Kir.png)

The VH median absolute EF–peak slope is approximately0.048 in CONTROL,0.058 under the50% coupling intervention, and0.052 after partial Kir suppression. The earlier approach toward near-flat EF at almost absent local uptake is therefore not repeated as the primary new result. A flatter balance curve would still not, by itself, demonstrate improved regulation.

# 7. Returning after parameter restoration is another test

A14_restoration. Recovery after restoration. CONTROL preparation; intervention during30-s input; CONTROL parameters restored at offset without a state reset. Reference is the matching unperturbed trajectory. Threshold uses5% of that model CONTROL evoked amplitude. At25mM all20 return within the150-s follow-up for each intervention.

![Recovery after restoration](../figures/A14_restoration.png)

A17_pure_gap. Pure-gap comparator. Pure-gap branch changes only Pgap to0.5. Main MFA-like branch additionally retains alpha_s factor0.866955 and midpoint shift8.888186mM. Neither mapping was selected against these K outcomes.

![Pure-gap comparator](../figures/A17_pure_gap.png)

At25mM, all12 DH-like and all8 VH-like models return and remain within5% of their matched CONTROL amplitude during follow-up after restoration. For the combined perturbation, median return times are11.21s(DH) and8.01s(VH). Parameters are restored at offset without resetting state. This is finite-window output recovery, not proof that every internal cumulative coordinate returns to its initial value.

# 8. What Kiani provides for the ZT analysis

The source article reports tracer coupling acrossZT3,ZT8 andZT15, a regional difference in Ba-sensitive current without a detected time effect, and a VH normalized Kir4.1 protein increase atZT15. These are different observations. The primary mapping therefore keeps functional Kir fixed, while using the observed tracer pattern to formulate an effective-coupling hypothesis [1].

Z01_coupling_data. Source observations for the ZT counterfactual. Descriptive geometric means of69 deposited records, not a refit of the paper Bayesian model and not an inferred animal sample size. Each regional mean is divided by its own ZT3 mean to define the mapping.

![Source observations for the ZT counterfactual](../figures/Z01_coupling_data.png)

Region | ZT | Deposited records | Geometric mean count | Ratio to own ZT3

DH | 3 | 11 | 101.46 | 1.000000

DH | 8 | 15 | 111.74 | 1.101253

DH | 15 | 11 | 128.96 | 1.271027

VH | 3 | 12 | 137.56 | 1.000000

VH | 8 | 11 | 120.03 | 0.872583

VH | 15 | 9 | 116.72 | 0.848465

The69 author-deposited records are used descriptively [2]. The ratios are computed from raw geometric means, not posterior medians or credible intervals. The experimental animal identities are not inferred from the CSV M column. The exact source bytes match their Git blob hash.

# 9. The mapping is declared before examining potassium

For region r and state z, define c(r,z)=geometric-mean coupled count at z divided by the corresponding ZT3 mean. The primary counterfactual is Pgapi(z)=Pgapi(ZT3)c(r,z). Intrinsic Kir, gate midpoint/slope, geometry and conversion factors are otherwise fixed.

This gives DH factors1,1.101253,1.271027 and VH factors1,0.872583,0.848465. It does not reinterpret dye-permeable network extent as a direct measurement of electrical permeability. Each group already has its ZT3 model contrast; the cross-region Kir fraction is not applied again.

Mapping | What changes | What it tests

Primary coupling | Pgap × c(r,z) | Electrical-coupling interpretation of tracer extent

Attenuated coupling | Pgap × sqrt(c(r,z)) | Less-than-proportional electrical consequence

Redistribution capacity | alpha_s × c(r,z), Pgap fixed | The same tracer pattern represented as available transfer

Protein sensitivity, ZT15 only | VH Kir ×1.274 plus primary coupling | Hypothetical expression-to-function translation

No quantitative ZT8 protein multiplier is supplied or invented. The paper does not show a detected temporal Ba-sensitive-current effect, so protein-proportional conductance is not the primary interpretation. Resting extracellular K is not imposed separately at the three ZTs.

The three states are simulated independently from the stated initialization. Connecting a model’s points shows the consequences of three parameter hypotheses; it is not a12-hour continuous simulation, an intrinsic oscillator, or a same-cell longitudinal experiment.

# 10. The requested three-dimensional potassium landscape

Z02_3D_kinetics. Three-dimensional potassium-response geometry. One line links the same model implementation at three independently prepared static parameter states. Circle:ZT3; triangle:ZT8; square:ZT15. Input25mM for30s. Lines are guides, not a simulated circadian oscillator. Passive gK=5.

![Three-dimensional potassium-response geometry](../figures/Z02_3D_kinetics.png)

The three axes are local pre-input potassium, peak potassium and log EF. Each connected triplet belongs to the same original model identity. Circle, triangle and square denoteZT3,ZT8 andZT15. This provides the requested joint view of baseline and kinetics without forcing one feature to stand for all three.

The offline viewer exposes exact identifiers, parameter values, all six loads, both passive-current variants and the available mapping/formulation sensitivities. Its companion trace panel follows the selected experiment. A2-D fallback is available for browsers without WebGL.

# 11. The effective-parameter picture

Z03_3D_parameters. Three-dimensional mechanism projection. The primary hypothesis maps dye-count ratios to Pgap only. Kir, conversion ratio and gate remain fixed. Colour is the simulated EF consequence, not a measured molecular property.

![Three-dimensional mechanism projection](../figures/Z03_3D_parameters.png)

Pgap moves along the declared coupling direction while Kir and the local/spatial conversion ratio stay fixed. Marker colour gives the simulated log EF. The three-coordinate projection is not a complete parameterization of the model: geometry, leak, recruitment slope and other fixed properties also differ between model cells.

The K outcome was not used to select a different parameter mapping for a preferred regional pattern. Every tested mapping and incomplete metric is retained in the outputs.

# 12. DH-like potassium trajectories through the three states

Z04_DH_time_ZT. DH K traces across ZT states. Solid lines: pointwise model medians. Dotted lines: model interquartile ranges, not animal uncertainty. The source turns on at0 and off at30s; observation ends180s after onset. Each ZT is a separate20-s preparation with altered Pgap, not a longitudinal data fit.

![DH K traces across ZT states](../figures/Z04_DH_time_ZT.png)

Under the primary coupling hypothesis and identical25-mM input, DH median peak changes from8.625mM atZT3 to8.298mM atZT8 and7.846mM atZT15. Median direct t1/e changes from7.229s to7.061s and6.905s. Median EF changes from1.039 to1.057 and1.071. Changes in EF and absolute burden need not have the same sign or interpretation.

These are predictions of altered coupling at fixed input. They are not a replay of the tissue observations, in which source timing, uptake mechanisms and other state-dependent effects can also differ.

# 13. VH-like potassium trajectories through the three states

Z05_VH_time_ZT. VH K traces across ZT states. Solid lines: pointwise model medians. Dotted lines: model interquartile ranges, not animal uncertainty. The source turns on at0 and off at30s; observation ends180s after onset. Each ZT is a separate20-s preparation with altered Pgap, not a longitudinal data fit.

![VH K traces across ZT states](../figures/Z05_VH_time_ZT.png)

The primary VH coupling factor falls across the states. At25mM, median peak changes from10.887 to11.651 and11.809mM; direct t1/e from3.208 to3.454 and3.501s; and EF from0.728 to0.732 and0.735. The pre-input local concentrations are4.236,4.335 and4.355mM under the20-s preparation.

The source paper reports the largest tissue K accumulation contrast atZT3 and increased DH accumulation later. The fixed-input, coupling-only mapping here does not reproduce that complete pattern. Its role is to quantify the coupling contribution, not silently compensate by fitting source or gate changes to the desired tissue result.

# 14. Baseline, endpoint and peak are separate outputs

Z06_baseline. Pre-input local K (mM) across states. Median and model interquartile range, not an animal confidence interval. These are consequences of the assumed dye-to-Pgap mapping. Nominal reservoir baseline remains4.8mM; pre-input local K reflects the finite model preparation.

![Pre-input local K (mM) across states](../figures/Z06_baseline.png)

Z08_peak. Peak K (mM) across states. Median and model interquartile range, not an animal confidence interval. These are consequences of the assumed dye-to-Pgap mapping. Nominal reservoir baseline remains4.8mM; pre-input local K reflects the finite model preparation.

![Peak K (mM) across states](../figures/Z08_peak.png)

Error bars are model interquartile ranges. They quantify spread among the fixed implementations, not biological confidence. The baseline is the local concentration achieved during preparation, while the nominal external reservoir remains4.8mM in every state. The endpoint plot is supplied separately because recovery to an observed-window value is not synonymous with equilibrium.

# 15. Loading retains information beyond one circadian point

Z09_recovery. Direct post-input t1/e (s) across states. Median and model interquartile range, not an animal confidence interval. These are consequences of the assumed dye-to-Pgap mapping. Nominal reservoir baseline remains4.8mM; pre-input local K reflects the finite model preparation.

![Direct post-input t1/e (s) across states](../figures/Z09_recovery.png)

Z10_EF. EF = accumulation / clearance across states. Median and model interquartile range, not an animal confidence interval. These are consequences of the assumed dye-to-Pgap mapping. Nominal reservoir baseline remains4.8mM; pre-input local K reflects the finite model preparation.

![EF = accumulation / clearance across states](../figures/Z10_EF.png)

All high-load records used here have the required recovery measures. Lower-load missingness is retained in the full atlas. Direct t1/e, fitted tau and EF have distinct definitions and can rank models differently. EF uses the same positive evoked-amplitude crossing windows in rise and decay; it is neither inverse tau nor a measure of a single transporter.

# 16. All twenty EF profiles remain visible

Z11_EF_heatmap. ZT and loading EF atlas. Rows keep the same fixed model order across all states. Masked entries are undefined EF, not zero-valued balance. Source coupling changes are applied before preparation.

![ZT and loading EF atlas](../figures/Z11_EF_heatmap.png)

The fixed row order preserves model identity. The three blocks show the six identical bath levels at each state. Masked cells denote unavailable EF, not zero. This presentation makes weak, nonmonotonic or load-dependent changes visible without a surface interpolated between twenty selected parameter points.

![Effective-parameter mapping sensitivity](../figures/Z12_mapping_sensitivity.png)

The lower panel compares complete-profile displacement fromZT3 toZT15 for alternative parameter mappings. Mapping the ratio into transfer capacity produces much smaller effects here than assigning it to electrical gap permeability.

# 17. Which conclusions depend on the source-to-model translation?

Z12_mapping_sensitivity. Effective-parameter mapping sensitivity. The same raw ratios act on Pgap, on its square-root response, or on spatial conversion alpha_s alone. No direct electrical permeability was measured by the dye assay. These are separately labelled model hypotheses.

![Effective-parameter mapping sensitivity](../figures/Z12_mapping_sensitivity.png)

Z14_protein_proxy. Protein-to-function sensitivity. Only atZT15: the reported27.4% VH normalized protein increase is hypothetically applied to gKir. The primary mapping holds functional Kir fixed because the paper did not detect a temporal current effect. No ZT8 protein factor is invented.

![Protein-to-function sensitivity](../figures/Z14_protein_proxy.png)

The primary coupling interpretation yields the regional changes described above. Under the capacity-only mapping, the DH median25-mM peak is unchanged to the reported precision and VH changes by only about0.0024mM. With the separate ZT15 protein proxy, VH median peak is11.782mM instead of11.809mM. This limited median effect does not identify the contribution of Kir in every individual cell or operating condition.

A tracer count, normalized protein signal and functional current are not interchangeable parameter measurements. The source-informed family of alternatives is therefore more informative than one apparently exact “circadian parameter set.”

# 18. Preparation and formulation sensitivities

Z13_preparation. Baseline preparation sensitivity. 20s and300s are both explicit initialization protocols. Neither is automatically an equilibrium or a measured circadian resting potassium concentration. Nominal reservoir concentration is unchanged.

![Baseline preparation sensitivity](../figures/Z13_preparation.png)

Z17_formulation. Cumulative versus generic sensitivity. Maximum difference over the full saved trace, across models at each load. Generic uses7200s memory. This is protocol-specific and not a global equivalence statement.

![Cumulative versus generic sensitivity](../figures/Z17_formulation.png)

AtZT3 and25mM, extending preparation from20s to300s changes DH median pre-input K from4.100 to4.262mM and peak from8.625 to8.893mM. VH is less affected in these records. Thus the baseline is explicitly protocol dependent. The largest cumulative/generic7200 trajectory difference across all tested primary ZT records is approximately0.000735mM.

# 19. Recovery references and the degeneracy-pair test

A15_reference_support. Conditional-recovery reference support. Counts are model–load records with available recovery. Training is CONTROL-only with the entire tested model held out. These are not predictions from Kabeer healthy-animal reference fits.

![Conditional-recovery reference support](../figures/A15_reference_support.png)

A20_pair_criterion. Baseline-matched pair test. The bottom-quartile K-distance AND upper-half mechanism-distance rule yields no pair here. This is a result for this twenty-model matched-input panel, not a reversal of the earlier larger voltage-based analysis.

![Baseline-matched pair test](../figures/A20_pair_criterion.png)

Only3 of48 available VH combined-condition model–load records lie within the relevant held-out CONTROL amplitude support. A region-level experimental-resilience conclusion would therefore be unjustified. Supported model-reference vulnerability slopes are exported; one remaining VH slope is not a regional sample. The exact healthy-animal reference objects remain [TO VERIFY].

The predeclared strict baseline-near/mechanism-far criterion selects no pair in this twenty-model common-input panel. That outcome is retained. It is different from the established voltage-based degeneracy analysis in the larger original ensemble.

# 20. Numerical checks, source preservation and next use

Check | Outcome

Production records | 9,280 complete; no inherited screening events in these runs

Independent comparison settings | 14

Largest checked extracellular K difference | 1.9e-06mM

CONTROL gK=0 versus previous report | 520 matching records; identical checked feature values and missingness

Stringent check requiring a retry | ZT15/V8: physical-coordinate Radau budget; literal-G Radau succeeded

Report-only tests | See TEST_REPORT.md and test_run.txt for the final executed result

Main runs use LSODA with rtol1e−8, atol1e−10, maximum step250ms and saved sampling100ms. Independent checks use tighter Radau or the literal cumulative coordinates, with their tolerances and retry status recorded. These comparisons validate numerical agreement for the checked settings, not empirical adequacy of the new state mappings.

The original model code and baseline source records are included unchanged. Adding passive gK modifies the model variants explicitly. No data-defined labels, experimental covariance thresholds, or article prose were altered. The reporting ZIP excludes full trajectories; companion archives provide them for numerical auditing. Plotting and report commands use included compact tables only.

## Sources and operational definitions

[1] Kiani N, Abubakar K, Petanjek TL, Esclapez M, Ivanov A, Bernard C. Dorso-Ventral and Night-Day Regulation of Extracellular K+ Dynamics in Mouse Hippocampal Astrocytes. Glia.2026;74:e70201. doi:10.1002/glia.70201. Relevant locations: Figure2/section3.2.1; Figure3G/section3.2.2.3; Figure4D/section3.2.3.

[2] Author repository: Nari-KIANI/Glia_3740732_Data, Coupling.csv. Exact verified blob:0ef7f3bfe8f96d344ee103b59d014e3a939c6386. Raw descriptive mapping and hash record are supplied under evidence/. No primary article graphic is reproduced in this report.

[3] Supplied detailed Pipeline2 handoff: definitions of EF, conditional healthy-reference recovery, robustness and vulnerability. The matched-input model study preserves these signs while explicitly labelling model-reference analogues.

[4] Existing K_Profile_Robustness archive and prior model-demonstration documentation: retained20 implementations, numerical equations, current normalization and previous native passive-gK=5 demonstration. These do not supply a biological estimate of gK.

Use of this extension. The stronger intervention asks how far each retained phenotype moves when coupling is substantially reduced but local current remains active. The ZT analysis asks how recorded changes in accessible network extent could influence the same implementations. Neither experiment selects new sources or asserts that a unique circadian mechanism has been identified.
