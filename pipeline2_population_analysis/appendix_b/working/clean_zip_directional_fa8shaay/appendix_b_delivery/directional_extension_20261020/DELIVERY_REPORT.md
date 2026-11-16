# Directional Appendix B extension — 2026-10-20

The supported potassium comparisons are complete. This extension preserves the accepted historical response scale, cohort, raw files, calibration decisions, scientific feature producers, previous results, and Figure B.1. It does not certify physical mM or matched neuronal activation.

## Delivered changes

- `../appendix_b.tex`: methods for the added comparisons; explicit direct-t1/e versus fitted-tau distinction; Tables B.3/B.4; descriptive phase decomposition; within-train measurements; independent state comparisons; author-supplied Chapter3 reference.
- `../tables/paired_regional_results.tex` and its builder: requested caption clarification only. The numeric tabular body and CSV are byte-identical to the preceding delivery.
- `../tables/build_directional_tables.py`, `regional_components.csv/.tex`, and `state_contrasts.csv/.tex`: two new tables, formatted without inference by the table builder.
- `scripts/`, `tests/`, `accepted_methods/`, `data/`, `results/`, and `review/` in this directory: separate reproducible extension and evidence. The three accepted-method copies are unchanged copies, not edits to production code.
- `../README.md`, `../source_map.md`, `../build.log`, `../validation.json`, PDF and ZIP: integration, provenance, numerical and build evidence.

## Inference and findings

There are 140 new comparisons in a declared BH family, 240 existing comparisons retained with unchanged numerical fields and adjustments, and210 independent-cohort comparisons with strict superiority and tie probabilities. All new comparisons are estimable; none passes BH0.05. Existing Holm15 and BH3849 families are unchanged. Animal resampling uses20,000 paired or stratified resamples; tests preserve the accepted exact/Monte-Carlo allocation convention. All technical-repeat aggregation remains within animal.

Rising/falling durations use precisely the EF-eligible repeats and geometric technical means. The largest trial/animal log-identity error is4.44e-16; the paired-contrast error is2.78e-16. At ControlZT3, the descriptive EF ratio2.368 is carried chiefly by the shorter VH rise (ratio0.456,0/7 VH>DH), versus fall ratio1.080 (5/7). Peak ratio2.492 has6/7 VH>DH; fitted tau ratio1.333 has3/5. Directt1/e remains+6.403s with7/7 VH>DH. These are distinct measurements with their actual admitted counts, not significance claims.

The original Figure B.1 PDF, PNG, plotting script and input arrays are unchanged. Original Tables B.1/B.2 numerical contents are unchanged. The earlier delivery is preserved locally in `../working/pre_directional_extension_20261020/` with its checksum inventory.

## Verification

- 14 statistical contracts and13 waveform-feature contracts pass, including strict cohort/domain/Boolean admission, exact EF-repeat matching, positivity, pairing, no imputation/extrapolation, unclipped fractions, ties and full64-bit seed serialization.
- Independent calculation reproduces all42 new paired sign-flip P values and20,000-resample intervals, all140 BH adjustments, all210 superiority/tie values, and172 component aggregates.
- Independent typesetting review verifies144 numeric fields in TableB.3 and72 in TableB.4 against the result CSVs. All old labels and supported citation keys remain; new reader text contains none of the prohibited words.
- All170 accepted processed arrays were checked against recorded file/array hashes. No raw recording extraction, calibration or filtering was run.
- Clean temporary statistical replay reproduces all11 outputs byte-for-byte using the included small tables and accepted-method copies.
- Actual12-page LaTeX PDF rendered and reviewed on every page. Clean-ZIP compilation and preservation/Git checks are recorded in `../validation.json` and `../build.log`.

## Explicit limitations

LFP recordings, integrals and historical `PopSpike` calls exist. The artifact-exclusion, baseline and per-pulse integration convention is unresolved because the procedure definition is absent. No artifact-inclusive stimulus-check integral was substituted for neuronal activity, no5-s neuronal profile was invented, and no LFP-adjusted family was executed. The specific remaining evidence is the historical `PopSpike` procedure/version or its numerical artifact-blanking and integration definitions.

The specified twenty-model numerical trajectories were not located. Optional PartD was therefore skipped without simulation. The new Chapter3 labels are author-supplied and absent from the older thesis copy; they must exist in the updated thesis on integration. Standalone readable fallbacks resolve.

Physical calibration uncertainty, metric-specific missingness, small biological groups, pointwise intervals and descriptor dependence remain. Ratios cancel the written response unit but still require comparable reconstructed scales. No cross-ZT interaction is inferred from separate within-ZT tests. No further analysis, staging, commit, merge or push was initiated.
