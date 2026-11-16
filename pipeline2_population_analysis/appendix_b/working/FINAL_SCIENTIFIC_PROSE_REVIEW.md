# Final scientific prose review (independent, author only)

Reviewed the complete `appendix_b.tex`, `main.tex`, `tables/sustained_results.tex`, the final Figure B.1 caption and vector rendering, verified experimental-source notes/bibliography, and active Chapter 2/Appendix A passages. No body/source edits were made by this reviewer.

**Finding:** the scientific narrative is coherent and fits the requested thesis role. There is no numerical, response-unit, causal-attribution or model/future-work blocker found in this prose review. Two small text clarifications should be incorporated before final typesetting approval. Page count and every-page layout acceptance remain dependent on the actual LaTeX compilation; this is not a claim that an uncompiled manuscript fits the page target.

## Specific local corrections

| Location in reviewed body | Finding and evidence | Smallest proposed wording |
|---|---|---|
| Figure B.1 caption, line93 | “baseline/drift convention precedes the accepted noise processing” is overly broad about operation order. The actual frozen `local_trace.py` lines1351–1363 applies Hampel deglitching first, estimates/corrects baseline and drift, and then applies `denoise_signal`. The body correctly treats the operations separately. | Replace that sentence with “The recording-specific baseline and drift corrections are retained.” Alternatively distinguish final denoising explicitly, but no implementation detail is needed in this caption. |
| Reference definition paragraph, line83 | The equal-pulse EF challenge rule is explicit at line75, but the separate vulnerability estimator’s exact three-supported-protocol requirement remains implicit. That distinction matters because unsupported residuals are not extrapolated or filled. | Add “Equal-pulse vulnerability requires supported residuals for all three 100-pulse protocols.” |

Optional small reader-language edit at line101: replace “stored adjusted threshold” with “declared adjusted threshold.” The former sounds like an exported-table/report instruction rather than reader-facing scientific prose. No effect or statistical criterion changes.

## Checks passed

- **Scientific role and existing work:** the opening and model-connection sections state that Chapter 2 already computes potassium responses, EF, absolute recovery, challenge dependence and model-reference recovery. The future task is a quantitative observation mapping, joint response-vector comparison, protocol transfer and coupled-model tests. This agrees with active `extra_results_full.tex`, including Eq2.27, and Appendix A’s outlook/limitations. No completed model calculation is incorrectly presented as unperformed.
- **Different experimental/model endpoints:** experimental-Control and model-Control references stay separate. Control-relative experimental recovery is not equated with return to neuronal rest in Appendix A. The proposed observation operator is expressly future and unvalidated, with no unique tissue-mechanism claim.
- **Acquisition/literature:** citation keys `kiani2026` and `abubakar2026thesis` are verified. The former is the existing active thesis entry; the latter is a minimal title-page-verified addition. Full experimental thesis/manuscript and the publisher’s methods were consulted, not an examiner report or only an abstract. No new mechanistic literature claim or invented DOI appears.
- **Cohort/hierarchy:** current45 animals and6stratum counts are correct;43 potential pairs plus2single-region animals are separate from actual endpoint n. Sham inclusion is pre-barium. Independent condition/ZT cohorts and nested technical repeats are explicit. Neither original-study50/59 totals nor technical trial counts are passed off as the present biological n.
- **Stimulus/drive interpretation:** the three100-pulse patterns and300-pulse sustained train remain distinct. Frequency/duration covariation is explicit. Equal pulse count is not equated with equal charge, recruitment or K release; the absence of demonstrated matched neuronal drive and its causal consequence are stated.
- **Metric conventions:** EF and accumulation-dominance signs are correct. Net accumulation/disappearance are not isolated uptake or astrocytic fluxes. Direct crossings and fitted tau are distinct. Actual local-median peak estimation, exposure-window consequence, metric-specific missingness, one-valid-repeat admissibility and common-repeat requirements are explained without replacing the accepted algorithm.
- **Units and Figure B.1:** u_K is explicitly defined as a reconstructed response unit, neither dimensionless nor peak-normalized and not independently physical mM/resting K. Seconds, rate and exposure units are consistent. Figure labels use the same notation; caption retains onset alignment,0–30s stimulation, animal-first technical averaging, equal-animal arithmetic means, actual regional n, different vertical scales and no CI ribbons. All86animal curves/12means were already independently checked pointwise and the final vector PDF inspected. No EF/tau is calculated from a group curve.
- **Inference/limitations:** the analysis is not misdescribed as a fitted mixed-effects model. Pairing, animal-level inference, exchangeability/symmetry assumptions, separate multiplicity families, pointwise versus prediction intervals and conditional reference uncertainty are distinguished. Non-significant adjusted tests are not called equivalence or improved buffering; the two train-extension flags remain provisional. Reference availability is not used as universal biological n.
- **Reader-facing tone:** no audit-state vocabulary such as pipeline status, ingress, source admission, cache, producer, GO/NO_GO or passing software-test counts is present. The text generally explains what a quantity answers and its limitation. The sole optional “stored” edit above would improve the last remaining report-like phrase.

## Page-budget recommendation

Keep the12pt base and native144mm-width Figure B.1 with7pt labels. Do not shrink the already compact table or figure to force a page count before inspecting the compiled result. A modest8–9page outcome, if required for readable prose/caption/table placement, is preferable to unreadable typography under the author’s stated allowance. Final every-page rendered-PDF checks and citation/reference resolution remain the root authoring task.

## Reviewed file identities

```json
{
  "CreatedUTC": "2026-10-19T23:36:42.924206+00:00",
  "ReviewedBodySHA256": "8bed9e5067b905ebb459e42e680b5d2cc9cd10f2e22e4846c106cccdb32da806",
  "ReviewedMainSHA256": "6f16d8f3b079611b0b88ee9adb37f17f920547d1248f8f48585032f2bb8ccf91",
  "ReviewedTableSHA256": "6aebbe291808be4c323a81ee1691e8780ca838253b687b58bc8dbaeb4ff6052d",
  "ReviewedFigurePDFSHA256": "7837012cb281b8b9076deb64526215a111215075d5ba397825a66f1c8fb42477",
  "BodyEdited": false,
  "ScientificResultBlockerFound": false,
  "LocalTextClarificationsRequested": 2,
  "LayoutCompilationVerifiedByThisReview": false
}
```
