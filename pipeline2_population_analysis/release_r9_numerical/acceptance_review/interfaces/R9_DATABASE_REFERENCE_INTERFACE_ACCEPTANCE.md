# Independent R9 database, reference and delivery acceptance

Reviewed 2026-10-18. Authoritative numerical inputs are R9 `03_supported_extension`, `05_corrected_database`, `07_matched_reference/final`, `07_matched_reference/nested_manifold_final`, `10_delivery`, and the 20 active figures listed in `FINAL_FIGURE_INDEX.csv`. This review wrote only to the separate acceptance run. It did not edit R9, re-extract recordings, choose calibration coefficients, rerun population inference, or stage or commit files.

**Disposition: numerical and delivery contracts accepted within the recorded R9 source decisions, with explicit scientific and software qualifications below. No demonstrated numerical correction arose from this review. This is not physical mM certification or an automatic scientific GO.** Bounded source investigations by other reviewers are separate evidence and are not prejudged here.

## Independently repeated checks

The frozen R9 database validator was executed against final05 and source03 into `../R9_REEXECUTED_DATABASE_VALIDATION.json`. New independent scripts and their outputs are in this directory; commands and exit statuses are recorded in the acceptance run's `provenance/commands.jsonl`. Early failed acceptance-script attempts remain in that log; their failures concerned new review-script schema/implementation errors, not failed R9 scientific assertions. The final versions and final checks all passed.

| Contract | Repeated evidence and result |
|---|---|
| Cohort and complete slots | Exactly 45 included animals, 88 animal-regions/domain, 352 animal-region-protocol slots/domain, 23 metrics, 16,192 aggregate records: 15,183 eligible and 1,009 explicit missing. Excluded animal identities absent. 2,531 aggregate slots use one valid technical trial. |
| Independent aggregation and kinetics | NumPy technical aggregation, common-trial matching, animal identities, singleton pairing and challenge slopes reproduced. Maximum errors: aggregate 2.84e-14, common-trial aggregate 3.55e-15, challenge fit 1.76e-12. Trial EF identities checked for 1,295 eligible trials (rate identity maximum 4.49e-12; timing identity 3.55e-15). |
| Actual selected source/QC evidence | 1,373 distinct admitted source trials. 27,835 admitted trial-metric rows checked against source/extraction/manual, SNR, timing, tau, observation-window, baseline and supplemental eligibility gates: zero violations. 7,588 selected joint trial-model instances checked against upstream source evidence: zero violations. Historical replay/source evidence was kept separate from optional channel flags. |
| Exact healthy matching and no self-reference | 2,727 actual target-reference folds, 327 model rows: domain, ZT, region and protocol match exactly. Training identities equal eligible Control identities minus the designated omitted animal; Control targets are absent from their own reference data. Epileptic predictions use the prescribed balanced Control leave-one-animal-out ensemble. Actual training n and amplitude support limits agree with eligibility. |
| Numerical reference reconstruction | All 327 supported residuals and 69 vulnerability point slopes independently rebuilt without importing production reference/manifold functions. Maximum residual error 3.11e-15; vulnerability error 1.78e-15. Twelve explicit-clone animal bootstrap predictions agree within 1.78e-15. |
| Nested covariance leakage and numerics | All 647 outer folds checked for outer-animal omission through recovery training, inner residual training and covariance vectors. Inner healthy recovery uses NControl-2 animals. Complete covariance identities are subsets of allowed healthy identities; at least four complete vectors and full three-dimensional rank are required. All 32 distances require every necessary fold. Independently rebuilt 382 covariance-fold centers/covariances/distances: maximum errors 2.66e-15 / 2.08e-13 / 4.48e-13. |
| Bootstrap interface | Six shared Control count schedules checked: 20,000 draws each, exact animal identity universe and per-draw totals. The same healthy schedule supplies training and target weights. Actual interval-quality rows (2,348) match valid-refit counts/fractions. No reference p-values are supplied; all 21 n<2 group population intervals remain unavailable. |
| Delivery interfaces | 176 complete phenotype vector rows; 27,632 scalar/challenge/reference cells agree with final05/final07 including NA states. 2,208 sample-size rows, 1,009 missingness rows and 1,404 trial rows agree with their sources. |
| Preferred prediction intervals | 2,208 distribution rows reviewed: 786 PreferredPI admitted, 1,422 withheld. Original normal intervals preserved. Negative lower support for positive quantities, bounded measures and missing prediction cases are not silently clipped or promoted. No admitted time-to-peak interval exceeds its operational upper support. |
| Figures and hashes | All 20 active scientific figures (40 PNG/PDF assets), 64 figure/input hash records, 2,208 animal-n figure cells and 133 delivered table-manifest entries match. Sensitivity figure values match their underlying main/sensitivity contrasts. This is data/hash/source-interface review; visual layout review is separate. |

Detailed machine-readable evidence: `R9_INTERFACE_ACCEPTANCE.json`, `R9_QC_AND_SOURCE_PROOF_ACCEPTANCE.json`, `R9_REEXECUTED_REFERENCE_VALIDATION.json`, `R9_REFERENCE_MEMBERSHIP_BASELINE_ACCEPTANCE.json`, and the verification CSVs alongside them.

## Baseline and transformation order: scope of the check

The exact frozen executed versions of `pipeline.py`, `local_trace.py` and `extract_population_r9.py` were inspected and SHA256 recorded in `R9_REFERENCE_MEMBERSHIP_BASELINE_ACCEPTANCE.json`. The feature code uses each trace's onset-specific baseline window (onset minus 20 seconds through onset minus one second, clipped to recording support), applies the documented conditional drift handling, and subtracts its recording baseline before analysis denoising. Historical inputs enter feature extraction after their stored or separately authorized historical transformation. There is no fixed 3.5 baseline subtraction and no second application of historical smoothing in this entry path.

Actual baseline metadata contain 700 finite historical values (697 distinct) and 704 finite voltage values (703 distinct), with 10- and 30-second onset cases. These observations support the producer/interface contract; they are not independent raw-waveform baseline re-extraction. Near-zero or negative detrended baselines are not evidence of negative or independently known resting physical K. Original historical mistakes and accepted source repairs remain explicitly versioned upstream.

## Reference estimability and actual sample sizes

| Domain | Supported protocol residuals | Outside load support | Missing target | Vulnerability estimable | Vulnerability fewer than 3 supported protocols | Nested distance estimable |
|---|---:|---:|---:|---:|---:|---:|
| HistoricalAppliedK | 170 | 167 | 15 | 38 | 50 | 19 |
| VoltagePXP | 157 | 193 | 2 | 31 | 57 | 13 |

Nested historical status counts additionally retain 61 outside-support, five missing-target and three insufficient-covariance cases; voltage retains 59, eight and eight respectively. Every animal-region has a status row. Out-of-support model predictions remain qualified diagnostics and do not fill primary missingness. Vulnerability requires at least three primary supported protocols; technical trials never increase biological n.

Primary resilience animal counts, shown as Control DH/VH and Epileptic DH/VH:

| Domain | ZT3 | ZT8 | ZT15 |
|---|---|---|---|
| HistoricalAppliedK | 5/5; 0/2 | 6/6; 5/2 | 3/3; 3/1 |
| VoltagePXP | 5/5; 1/1 | 6/6; 2/2 | 4/4; 1/1 |

Exact resilience and vulnerability n are also exported in `REFERENCE_PRIMARY_ACTUAL_N.csv` and `VULNERABILITY_ACTUAL_N.csv`. The active reference figure's Control/Epileptic n caption is correct; no caption correction is warranted.

Of 60 reference group contrasts, 23 have reported intervals (14 historical, nine voltage), 21 are n<2 point-only (seven historical, 14 voltage), and 16 are empty (nine historical, seven voltage). Four historical and two voltage interval-bearing cases have fewer than 80% estimable reference bootstrap refits. These are **conditional intervals over estimable refits**, not guaranteed unconditional 95% population intervals. Sparse coverage and selection by reference estimability materially limit interpretation. No significance conclusion follows from these reference intervals. Nested healthy distances remain exploratory, exact-stratum, supported-subset quantities rather than comprehensive validated disease scores.

## Source metadata qualifications and future software risk

`SOURCE_EVIDENCE_CONTEXT_CROSSWALK.csv` is a release companion preserving all original fields:

- Five admitted voltage rows retain stale `SourceDecision=SOURCE_UNRESOLVED`: 250122 VH 10Hz10 repeat 2, and 250226 DH/VH 2.5Hz40 repeats 1 and 2. Current final-PXP import identity, channel, timebase and named rename/import evidence support those rows. Their effective current label is `VERIFIED_FINAL_PXP_IMPORT_IDENTITY`. This is a text/context contradiction; it did not change numerical admission.
- 250211 VH 10Hz10 repeat 1 correctly retains `FinalReadIdentityVerified=False` for the overwritten final PXP state. Its admitted current source is the separately supported genuine prior DAT assignment, group 1/series 6/sweep 1/trace 2/ADC3, fixed G9 and recorded divide by ten, with 20 held-out checks. It is not a failed current-source identity gate.

Actual source gates were crosschecked against recorded named evidence and selected lineage. This did not independently decode or revalidate every full recording or physically certify the sensors. Optional unknown historical channel fields remain unknown and were not counted as affirmative channel proof.

A meaningful synthetic contradictory-input oracle confirms an **unsafe future helper contract**: `joint_model_protocols` can derive `SourceIdentityVerified` and `HistoricalTransformationSupported` from selected-row presence, and an absent channel flag can default affirmative. Selection alone is not provenance proof. This warrants a separately authorized bounded software hardening task. It is **not a demonstrated false admission or numerical defect in current R9**: all actual selected instances passed the independent upstream proof/QC checks. The current output must not be described as proving that arbitrary future inputs are safely gated.

The low-correlation 250424 calibration diagnostic is not a passed waveform-transfer check; neither it nor agreement with Excel confers physical admission. No such candidate was promoted through the primary gates inspected here.

## Acceptance classifications and remaining limits

- **Accepted:** current numerical aggregation, actual QC gates, animal-level pairing, exact matched reference membership, nested no-self membership, point-estimate reconstruction, delivered vectors, sample-size/missingness interfaces, active figure data interfaces and hashes.
- **Accepted with qualifications:** historical units and session-dependent comparability; voltage amplitude comparisons with sensor-response uncertainty; conditional sparse-reference intervals; exploratory nested distances; source-context companion crosswalk; bounded source/metadata rather than full-recording re-extraction validation.
- **Deferred / unsupported:** independent physical mM and absolute resting K certification; unsupported-load primary reference estimates; vulnerability with fewer than three supported protocols; inadequate covariance cases; ordinary unconditional 95% claims for conditional reference intervals; automatic scientific GO.
- **Separate bounded software issue:** presence-derived proof flags at the joint helper input boundary. No current numerical change is supported solely by this risk.

All new review source files, evidence tables and this report remain uncommitted. No R4–R9 files or original recordings were changed by this review.
