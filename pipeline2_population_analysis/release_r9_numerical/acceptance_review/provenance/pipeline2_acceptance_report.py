from pathlib import Path
import csv, json, math, shutil

root=Path.cwd()
review=Path('/tmp/pipeline2_acceptance_current').read_text().strip()
review=Path(review)
summary=review/'statistical_review/final_r9'
r9=root/'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_full_advanced_r9_20261017T183242Z'
interfaces=json.loads((review/'interfaces/R9_INTERFACE_ACCEPTANCE.json').read_text())
assert all(x['Status']=='PASS' for x in interfaces['Checks']) and not interfaces['Findings']
stats=json.loads((summary/'STATISTICAL_ACCEPTANCE.json').read_text())
assert all(x['Pass'] for x in stats['IndependentChecks'])
def rows(name):
    with (summary/name).open(newline='') as f:return list(csv.DictReader(f))
def number(s):
    try:return f'{float(s):.3g}' if math.isfinite(float(s)) else 'NA'
    except (ValueError,TypeError):return 'NA'
groups=rows('PRIMARY_EF_12_GROUPS_PER_DOMAIN.csv')
primary=rows('PRIMARY_15_CONTRASTS_PER_DOMAIN.csv')
group_table='| Domain | ZT | Region | Control n; EF [95% CI] | Epileptic n; EF [95% CI] |\n| --- | --- | --- | --- | --- |\n'
for d in ['HistoricalAppliedK','VoltagePXP']:
    for z in ['3','8','15']:
        for region in ['DH','VH']:
            both=[]
            for c in ['Control','Epileptic']:
                q=next(r for r in groups if r['Domain']==d and r['ZT']==z and r['Region']==region and r['Condition']==c)
                both.append(f"{q['NAnimals']}; {number(q['Center'])} [{number(q['CenterCI95Low'])}, {number(q['CenterCI95High'])}]")
            group_table+=f'| {"H" if d=="HistoricalAppliedK" else "V"} | {z} | {region} | {both[0]} | {both[1]} |\n'
contrast_table='| Domain | ZT | Contrast | Biological n by cell | EF ratio / ratio of ratios [95% CI] | Holm P |\n| --- | --- | --- | --- | --- | --- |\n'
for r in primary:
    celln='; '.join(f'{k}: {v}' for k,v in json.loads(r['CellN_JSON']).items())
    effect=f"{number(r['DisplayEffect'])} [{number(r['DisplayCI95Low'])}, {number(r['DisplayCI95High'])}]"
    contrast_table+=f"| {'H' if r['Domain']=='HistoricalAppliedK' else 'V'} | {int(float(r['ZT']))} | {r['Contrast']} | {celln} | {effect} | {number(r['AdjustedP'])} |\n"

verdict=dict(
    Schema='Pipeline2-R9-ScientificAcceptance-20261018-1',
    NumericalReleaseReady=True,NumericalAnalysisStatus='ACCEPTED_WITH_EXPLICIT_QUALIFICATIONS',
    PhysicalConcentrationCertified=False,AbsoluteRestingPotassiumEstablished=False,
    AnalysisRunID=r9.name,FinalDatabaseDirectory='05_corrected_database',PrimarySourceDirectory='03_supported_extension',
    Animals=45,AnimalRegionsPerDomain=88,ScalarMetrics=23,MetricRecords=16192,
    EligibleMetricRecords=15183,MissingMetricRecords=1009,
    FrozenAnalysisManifestSHA256='4d7d434a8ae4bd7b18b80264fbe1582a14a0d3544dab22b1021974914f73f70f',
    Accepted=['supported animal-level scalar and challenge computations in separate V/hKU domains',
      'actual sample-size, technical-repeat, paired-region and multiplicity contracts',
      'consistent scalar/challenge/reference/phenotype-vector/figure interfaces'],
    AcceptedWithQualifications=['historical hKU comparisons conditional on session transformation; V amplitudes gain dependent',
      'sparse 3–4-point challenge fits and small animal groups',
      'healthy-reference estimates only within matched healthy load support',
      'reference intervals conditional on successful refits; six have low valid-refit fractions',
      '32 nested multivariate distances exploratory only',
      'date-folder biological identities and independent cross-ZT cohort assumption',
      'legacy source/context fields require exact lineage and the release companion crosswalk'],
    DeferredOrNonEstimable=['16 historical 240325 Smooth60 outputs',
      '4 low-frequency 250424 VH historical trial states',
      'all other source/QC failures and unsupported healthy-reference opportunities',
      'independent physical mM, physical delta-K and absolute resting K certification'],
    BlockingNumericalDefectsForThisFrozenDelivery=[],
    UnsafeOutsideAcceptedScope=['legacy non-nested manifold retains a demonstrated leakage failure',
      'presence-derived joint verification fields are not general source-certification gates',
      'old diagnostic versions, unsupported PIs, conditional calibration candidates and source-rejected finite values must not enter primary inference'],
    R10Created=False,ScientificStatisticsRerun=False,RawEdits=False,GitStaged=False,GitCommitted=False,
    RemainingAcquisitionQuestions=[
      '240325: historical Igor version/build and original V_doOrigBinomSmooth setting, plus a same-runtime data-independent Smooth60 impulse export or an explicitly identified pre/post pair.',
      '250424 VH: actual low-frequency input zero/reference and processing state, or preserved calibrated output/XY export establishing it.',
      '231003 K1 physical certification: final eight-row XY/solution assignment with total versus added K, tag convention and common preprocessing/reference state.',
      '231003 physical certification: recorded calibration K_raw to experimental Kext/K_ref electrical/reference transfer and physical meaning of experimental V=0.'])
(review/'SCIENTIFIC_ACCEPTANCE_VERDICT.json').write_text(json.dumps(verdict,indent=2))

report='''# Pipeline 2 — R9 scientific acceptance and frozen numerical release

2026-10-18. **Numerical-analysis verdict: ACCEPTED WITH EXPLICIT QUALIFICATIONS. Physical concentration certification: NOT ESTABLISHED.** Freeze the supported final R9 result; no independently justified measurement correction was found, so no R10 is created. This is scientific acceptance of the qualified numerical delivery, not a physical 45-animal calibration GO or a Git commit.

The final authority is `03_supported_extension/`, `05_corrected_database/`, `07_matched_reference/final/`, `07_matched_reference/nested_manifold_final/` and `10_delivery/` in run `pipeline2_full_advanced_r9_20261017T183242Z`. Earlier `04_advanced_database/`, reference `main/` and other diagnostic versions remain historical evidence. R4–R9 were not overwritten. This review rechecked saved results, ran bounded source checks and deterministic contracts, and created delivery tables. It did not repeat population extraction, bootstrap/permutation inference or thesis statistics.

## Structured decision

| Component | Decision | Meaning |
| --- | --- | --- |
| Supported scalar database, technical aggregation, paired regional and animal-level group contrasts | ACCEPTED | Exact final values, sample sizes, identities and declared adjustments are internally consistent. |
| Historical-domain amplitudes/rates and cross-session load comparisons | ACCEPTED WITH QUALIFICATIONS | Historical hKU coordinate; physical mM, cross-sensor chemical equivalence and resting K are not certified. Voltage amplitudes also depend on acquisition scale. |
| Challenge slopes and absolute EF-load sensitivity | ACCEPTED WITH QUALIFICATIONS | Actual eligible trials and observed peak loads; only 3–4 protocol points, conditional fit uncertainty and animal influence remain material. |
| Matched resilience/vulnerability | ACCEPTED WITH QUALIFICATIONS OR NON-ESTIMABLE PER ROW | Exact matching and healthy support required; intervals conditional on successful refits, sparse cells explicitly withheld. |
| Nested healthy multivariate distance | EXPLORATORY ONLY | 32 estimable distances; no group hypothesis test or biological CI. Legacy non-nested manifold remains unsafe. |
| Unsupported source/metric states, including 240325 historical and 250424 VH low-frequency historical | DEFERRED | Keep the animal and supported measurements; do not fill missing values from candidates or old runs. |
| Physical mM, physical ΔK, mM/s and absolute resting K | NOT CERTIFIED | Historical reproduction and Excel agreement do not establish chemical/reference validity. |

**No blocking numerical defect was found in this frozen delivery.** Five stale `SOURCE_UNRESOLVED` text labels and one original-PXP context flag require the explicit source companion described below. They are not numerical corrections. Outside this frozen input, presence-derived verification flags and the legacy non-nested manifold must not be treated as general scientific certification. No claim that every historical runner/preflight is release safe is made.

## Database, hierarchy and processing checks

The final cohort has **45 included animals and 88 animal-regions per domain**, comprising 43 potential within-animal DH/VH pairs and two single-region animals (240516 VH; 250128 DH). Control ZT3/8/15 n=7/8/6; Epileptic n=6/8/10. The completely excluded animals remain Control ZT3 250401 and Epileptic ZT8 240515; legitimate Epileptic ZT15 250402 is retained. Sham 240430/240502 are Control, pre-barium only. Four primary non-100-Hz protocols are retained.

There are **23 scalar metrics ×352 animal-region-protocol opportunities ×2 domains =16,192 records**: 15,183 eligible and 1,009 explicitly missing. Eligibility is metric specific: HistoricalAppliedK has 7,495 eligible records and VoltagePXP 7,688. Both domains represent all 45 animals; 44 have at least one eligible historical metric, versus all 45 in voltage. There are 704 voltage and 700 historical trial feature rows. The missing four historical source rows are the two low-frequency 250424 VH protocols ×two repeats. Failed source states remain visible in the audit.

The biological unit is AnimalID, never a trial/file. One valid technical trial is sufficient; 2,531 eligible metric opportunities use one trial and do not acquire invented repeat variance. EF uses the geometric technical mean; other scalars use the arithmetic mean. Joint predictor/response quantities share the same eligible trial IDs. DH/VH inference uses only complete identified animal pairs. Date-folder animal identity and independent cross-ZT cohort membership remain explicit acquisition assumptions.

The final feature producers use each recording's baseline, robust drift handling and existing endpoint filters/QC. Nonlinear historical calibration is applied in its recorded input coordinate before baseline-relative feature extraction; fixed subtraction of 3.5 is not substituted for measured response baseline. Stored historical smoothing is not applied twice. No calibration equation, threshold, feature definition or inferential estimator was changed here. The accepted domain `HistoricalAppliedK` is the historical-transformation analysis coordinate, labelled **hKU**; it is not physical mM. V, V/s, hKU, hKU/s and exposure units remain distinct. Direct t1/e and fitted tau remain distinct. EF rate/time identity was independently checked in the preserved R9 evidence for 1,295 eligible trials.

Independent final interface checks compared **27,632 scalar/challenge/reference vector cells**, 2,208 sample-size cells and all 1,009 missing records, with no implicit filling. All 133 delivered-table manifest entries agree; all 20 figure pairs (40 assets) and their input hashes agree. Preferred prediction intervals admit 786/2,208 cells; 1,422 remain withheld. Original unqualified normal-model PI columns are diagnostic. Representative primary, challenge, reference-uncertainty and nested-distance figures were also visually inspected; labels, sample sizes and qualification captions are legible and consistent.

## Scientific findings and interpretation

The main reproducible result is an advanced animal-level phenotype database spanning accumulation/clearance balance, recovery, exposure, challenge scaling and matched healthy-reference traits. Disease/Control **10Hz30 EF point ratios are below one in all six ZT×Region strata in both numerical domains**. No primary contrast passes the declared 15-test Holm family in either domain (minimum adjusted P: historical 0.2273; voltage 0.2154). No secondary scalar or challenge contrast passes its declared BH family. These outcomes do not establish equivalence or absence of biological effects; pointwise CIs and multiplicity-adjusted tests answer different questions.

EF is rise-to-clearance balance, not a health score. A signed EF–observed-load slope is different from its absolute magnitude (EF-load sensitivity). VH signed Epileptic−Control slopes at ZT3/8 remain positive in both domains across the prespecified source/filter/trial sensitivities and leave-one-animal-out point checks. VH clearance–amplitude and clearance–rise contrasts remain negative in those same strata/checks. These are consistent descriptive directions, not corrected discoveries or causal astrocyte mechanisms. Absolute EF-load sensitivity has a different condition direction at ZT3 versus ZT8; signed-slope direction cannot support an altered-absolute-robustness claim.

Peak and exposure describe the actual numerical response coordinate. Rise/decay landmarks describe kinetics; tau additionally depends on a successful exponential fit. Undershoot presence, magnitude and exposure are separate endpoints, with nondetection and window/QC missingness retained. Clearance–amplitude/rise fits and t1/e–amplitude fits are associations across actual within-animal challenges. Load means observed baseline-relative peak, not frequency or an assumed 2.5-Hz denominator. Challenge fits have limited residual degrees of freedom; protocol influence and technical-trial uncertainty do not replace animal replication.

Resilience is matched predicted minus observed log(t1/e) at the actual load; positive means faster-than-reference recovery at that load. Vulnerability is minus the resilience-versus-logload slope, requiring at least three supported protocols. Their reference is Control matched to domain, ZT, region and protocol, or ZT×region for multi-protocol challenge traits. Reference-relative quantities do not identify a unique cellular mechanism.

## Main results — actual biological n and pointwise uncertainty

H = historical hKU domain; V = voltage domain. EF itself is dimensionless. Centers below are geometric animal means for primary 10Hz30; brackets are pointwise 95% animal-bootstrap CIs, not prediction intervals or simultaneous intervals. Six ZT×Region strata each contain both conditions: **12 group cells per domain**, not six Condition×ZT×Region cells.

'''+group_table+'''
The complete 23-metric group distributions and compact paired-condition tables are supplied in `results/SIX_ZT_REGION_STRATA_BOTH_CONDITIONS_ALL_METRICS.csv` and `results/ALL_METRIC_GROUP_DISTRIBUTIONS.csv`. Missingness and n are endpoint specific. The following is the full primary 15-contrast family per domain. Regional ratios use within-animal logEF differences; interactions are ratios of those regional ratios, with their actual paired sets. Cell counts are stated explicitly to avoid treating one condition's pair count as both conditions' n.

'''+contrast_table+'''
`ALL_SCALAR_METRIC_CONTRASTS_CLASSIFIED.csv` and `ALL_CHALLENGE_CONTRASTS_CLASSIFIED.csv` give all estimates, raw/adjusted P, interval conventions, actual animal IDs/n, effect sizes and evidence classifications. Cross-ZT interactions are exported separately; they are secondary independent-cohort comparisons rather than repeated-ZT animal effects.

## Statistical and sensitivity acceptance

The review independently checked all **7,728 scalar and 672 challenge contrasts**, including saved cell values/animal IDs/n, contrasts, Hedges g, Cliff's delta, EF CI exponentiation and statsmodels Holm/BH calculations. Maximum saved-cell discrepancy was 2.84e-14; maximum Hedges-g discrepancy was 1.32e-13. Nine new analytical fixtures check exact-label and paired-sign procedures, declared-family missing-P handling, percentile bootstrap intervals, effect sizes and ICC. These fixtures verify the contract without rerunning population inference.

R9's recorded procedures remain 20,000 animal bootstrap draws, stable SHA-derived seeds from 20261017, exact label/sign enumeration up to 100,000 allocations and otherwise 100,000 Monte Carlo draws with plus-one correction. Label exchangeability, paired-difference symmetry, small-n bootstrap limitations and interaction-bootstrap assumptions remain qualifications. Four-cell interaction P values use the centered stratified animal bootstrap, not an invalid raw-label test under arbitrary main effects. CIs are pointwise; the declared multiplicity families are per domain, not one universal experiment-wide correction. The corrected real-valued exact-test arithmetic is preserved; the earlier diagnostic zero-P result is not used.

Across six prespecified source/filter/trial-selection sensitivities, **none of the 15 primary EF directions reverses in either domain**. Leave-one-animal-out influence is less stable: 5/15 historical and 4/15 voltage primary contrasts have at least one direction reversal. Historical ZT3 DH disease effects range −0.3204 to +0.0458 on the log scale after single-animal omission; historical ZT8 DH ranges −0.1499 to +0.0871. The voltage ZT15 condition×region interaction ranges −0.1310 to +0.3115. Therefore the primary effects cannot collectively be called directionally robust merely because significance is unchanged. Detailed effect ranges and influential animals, including all challenge traits, are in the sensitivity and leave-one-animal-out tables. LOAO tables describe point-estimate influence; no new omission-specific tests or significance selection were performed.

The six case-specific inferential sensitivity runs cover EF and challenge contrasts. Changes in the other scalar measurements are retained in the original metric-sensitivity comparison, and LOAO point influence covers all scalar/challenge contrasts. No case-specific group CI was newly calculated for every other scalar endpoint; stability claims stay within the executed scope.

Variability, biological SD, technical repeatability, ICC and group-center uncertainty remain distinct. Negative ICC and raw negative method-of-moments biological-variance estimates remain available. Variance-label tests assume distribution exchangeability and are qualified, not unrestricted variance-only null tests. Normal-model new-animal PIs are not empirical coverage guarantees; downstream consumers must use the preferred admitted columns.

## Healthy-reference support and uncertainty

| Domain | Supported resilience /352 | Outside healthy load support | Target missing | Vulnerability /88 | Nested distance /88 |
| --- | --- | --- | --- | --- | --- |
| Historical hKU | 170 | 167 | 15 | 38 | 19 |
| Voltage | 157 | 193 | 2 | 31 | 13 |

Control targets are left out of their healthy training fit. Epileptic targets use size-matched healthy leave-one-out ensembles; every required training range must support the target load. Shared healthy-animal bootstrap weights preserve dependence across protocols/regions. The nested three-feature distance excludes the outer animal from inner recovery fits and covariance construction, requires enough independent complete vectors and full empirical rank, and is exploratory. No extrapolated residual or unsupported fold is promoted into a primary result.

This acceptance task checked 2,727 actual recovery folds, 327 reference models, 647 nested outer folds and all six Control bootstrap schedules for matching and self-exclusion. An independent numerical implementation rechecked all 327 supported residuals, all 69 vulnerability estimates, 12 explicit bootstrap-clone predictions and 382 nested covariance folds, without importing production reference/manifold functions. Maximum distance discrepancy was 4.48e-13. Baseline and nonlinear-order review used the exact executed source snapshot and row metadata; it did not independently re-extract every recording's baseline. That bounded verification scope remains explicit.

Of 60 reference group contrasts, **17 have qualified conditional intervals, six have low-valid-refit conditional intervals, 21 are low-n point estimates without population CIs, and 16 are non-estimable**. The six weak interval cases have <80% successful refits; the lowest valid count is 2,460/20,000. This diagnostic flag is not a newly relaxed admission rule. All reference percentile intervals are conditional on estimable refits; ordinary unconditional 95% population coverage is not asserted, and no reference P-value discovery is claimed. The reference quality table and bootstrap draw counts must accompany any use of these effects.

## Outstanding source states and bounded checks

**240325, Control ZT15.** Original PXP plus matching DH/VH DATs establish all 16 source identities. Fixed acquisition-to-PXP checks reproduce 20/20 voltage waves (maximum error 2.38418579e-7 V). History records Smooth60 followed by named even-width box operations. The explicitly specified original-binomial branch fails all 16 final historical waves at unchanged rtol=atol=3e-6; 15 errors range 0.000138–0.001579 hKU, with DH2.5 repeat1 at 0.044586 hKU. Available records do not specify the exact runtime-dependent Smooth60 default kernel. No arbitrary kernel search, gain fit or borrowed Smooth100 operation was used. All 16 historical outputs remain ineligible; supported voltage data and the animal remain included. Four software contracts pass without converting those measurement failures into passes.

**250424 VH, Epileptic ZT15.** The original PXP hash and four selected low-frequency voltage hashes agree with R9. The history lacks corresponding VH5/2.5 sensor assignments and stored calibrated outputs; the actual zero/filter input state is not established. Existing four 10-Hz historical trials and all eight voltage trials remain available. All 28 conditional-candidate metric rows remain outside primary ingress. The archived `MATCHED_FIXED_UNIT_GAIN` diagnostic label is not transfer validation: its raw derivative correlations are 0.0187–0.0686 and the native-filter maximum residual RMSE is 0.000373 V. The candidate's offset-invariance checks were independently rechecked; conditional passes do not establish the missing input state, and strict failures remain failures. No historical load point was invented.

**Other exceptions.** R7's genuine 230925 repeat recovery, separately versioned corrected mixed-input output and repeat1-only sensitivities remain propagated. The original erroneous expressions/outputs remain preserved. The 250127 3.3-prefactor and double-division restrictions remain metric specific; no normalization was silently imposed. R8 Excel disagreements are contextual version/feature questions, not calibration targets. Accepted folder/source/DAT crosswalks (including 240220, 240404, four DH5 import-name corrections, 250415 acquisition3 and 250211's recovered prior voltage) remain traceable. Current rejected states comprise one voltage and 22 historical source states; strict failure criteria were not weakened to increase n.

Five current admitted voltage rows retain stale earlier `SOURCE_UNRESOLVED` decision text (250122 VH10 repeat2 and four 250226 low-frequency rows). Their actual final import tuple/channel/unit/timebase evidence is preserved in `acceptance_review/interfaces/SOURCE_EVIDENCE_CONTEXT_CROSSWALK.csv`, alongside original text. A sixth row, recovered 250211 VH10 repeat1, correctly has false **original final-PXP context** identity while its current DAT source is independently supported. This companion is required to interpret those metadata fields; no field was silently rewritten and no presence flag substitutes for current source evidence.

Actual source/QC checks covered 27,835 admitted trial-metric selections and 7,588 joint trial-model selections, with no demonstrated false admission. A deliberately contradictory synthetic input confirms that the joint helper's presence-derived flags are unsafe if upstream eligibility is forged. This is a future input-contract defect: reusing that helper with new/contradictory input requires a bounded repair and regression test. It does not invalidate the independently verified immutable R9 selections. The conservative 250127 eight voltage invariance passes and tau failure were independently rechecked from preserved numerical comparisons rather than assumed from a flag.

## Exact remaining acquisition questions

1. For 240325: provide historical Igor version/build, original `V_doOrigBinomSmooth` setting and a same-runtime data-independent Smooth60 impulse input/output (or an explicitly identified pre/post numerical pair). If DH2.5 repeat1 still differs, its actual saved input state/unrecorded-edit record is separately needed.
2. For 250424 VH5/2.5: provide the actual zero/reference and processing state before calibration, or preserved correctly identified K output/XY export establishing it.
3. For independent 231003 K1 physical certification: provide the final eight-row XY/solution assignment with total versus added K, tag-before/after convention and common preprocessing/reference. Resolve specifically the 300.5–307.5 s and 359–366 s label conflicts.
4. For that physical transfer: provide the recorded K_raw/K_ref/Kext electrical/reference rule and physical meaning of experimental V=0 after background subtraction, including whether resting concentration was imposed or independently measured.

These questions do not block the accepted qualified V/hKU database. A universal RLT decoder, tissue-peak matching or fitted per-trial gain is not required or authorized. Historical 250127 intent and R8 workbook-export questions remain archived limitations; they are not prerequisites for reproducing the accepted conservative analysis.

## Frozen delivery and reproducibility

The release contains animal-protocol metrics, complete phenotype vectors, metric definitions, biological/technical sample sizes, classified primary/secondary/interaction contrasts, challenge fits, healthy references, sensitivities, accepted figures, limitations and exact source/config/test evidence. The portable `Pipeline2-R9-FrozenRelease-1` contract adds package-relative paths and a source-context companion; the original R9 schema/contract and figure indexes are preserved byte for byte. The release figure crosswalk supplies package-local asset paths with unchanged figure hashes.

`reproducibility/verify_release.py` verifies every packaged byte and database/vector contracts without recordings or scientific dependencies. Six deterministic negative-control tests prove that it rejects changed bytes, vector disagreement, physical-admission promotion, missing required Booleans and stale nonportable database paths while accepting a complete synthetic metadata grid. Numerical reproduction commands are supplied separately from accepted features; they were not executed in this acceptance task. The package includes original commands, versioned source/config snapshots, environment versions, input/raw-source hashes and the original test logs, including the unsuppressed legacy manifold failure. Frozen admitted-feature reproduction and external raw/history re-extraction are explicitly separate operations.

The current Git branch is `codex/pipeline2-finalization-r2`, HEAD `f6cb982c1e89e240dbfece595fd2b0e745a4eb2c`; this committed HEAD alone does not describe the uncommitted R9 source. Exact R9 code/config versions are identified by the preserved source snapshots and hashes. This task adds only acceptance/audit/packaging helpers, their tests and this report. Existing scientific sources remain byte unchanged from task start. Prior uncommitted changes remain untouched. No staging, commit, merge or push was performed; no branch or repository was created. Full status/stat/check and task-scoped new-file diffs are archived with this review.

The R4–R9 delivery manifests are rechecked before the release freeze. The separate release's `MANIFEST_SHA256.json` identifies the frozen copy; package verification and the final preservation evidence accompany the delivery. No result is relabelled physical mM to make the release pass.
'''
release=root/'releases/PIPELINE2_R9_NUMERICAL_RELEASE_20261018'
report=report.replace('## Structured decision',f'[Frozen delivery]({release}/README.md) · [structured verdict]({review}/SCIENTIFIC_ACCEPTANCE_VERDICT.json) · [statistical review]({summary}/STATISTICAL_REVIEW.md).\n\n## Structured decision',1)
(summary/'SCIENTIFIC_ACCEPTANCE.md').write_text(report)
handover=root/'handover/PIPELINE2_R9_SCIENTIFIC_ACCEPTANCE_RELEASE.md'
handover.write_text(report)
print(json.dumps({'Report':str(handover),'Summary':str(summary),'Verdict':str(review/'SCIENTIFIC_ACCEPTANCE_VERDICT.json')},indent=2))
