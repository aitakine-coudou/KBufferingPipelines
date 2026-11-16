# Independent numerical and methodological review

Date: 2026-10-20.

Scope: the bounded Appendix B directional extension, using existing accepted trial/animal numerical tables and the new processed-wave summaries. No recordings, calibration, feature definitions, original scientific modules or old inference were changed or rerun by this review.

The extension correctly distinguishes old arithmetic-scale comparisons from genuinely new mean-log contrasts. The 240 selected existing comparison rows retain their accepted estimates, pointwise intervals, P values, adjusted P values and family sizes exactly as numerical values across 13 checked fields. The original primary Holm family of 15 and secondary scalar BH family of 3,849 are not recalculated or replaced.

The new family contains all 140 planned comparisons: seven descriptors, each with six regional, six condition and eight independent across-ZT contrasts. An independently implemented BH calculation reproduces every adjustment. Unavailable tests are retained in the declared denominator; the synthetic contract verifies p=1 is used only internally for adjustment and unavailable reported P values remain missing. All 140 present new tests are estimable.

For rising and falling intervals, 172 animal-region component aggregates match an independent extraction from the exact EF-eligible trial identities. The geometric technical aggregation preserves log(EF)=log(fall)−log(rise), unlike the previous arithmetic component averages. The maximum trial and animal log-identity discrepancies are 4.44×10^-16; maximum paired aggregate effect discrepancy is 2.78×10^-16. These are floating-point residuals, not scientific discrepancies.

All 42 newly computed paired comparisons were independently reconstructed from their persisted animal arrays. Every directional count and biological pair count agrees. Independent enumeration of all paired signs gives exactly the exported two-sided P value. Independent 20,000-resample percentile calculations using the exact stored integer seed reproduce every new paired interval with maximum absolute discrepancy zero. Positive measurements are logged without an epsilon substitution; raw-scale descriptors are not logged. The accepted bounded tau fit and its fit admission remain unchanged. Tau is not substituted for direct t1/e.

All 210 independent condition/ZT comparisons have independently verified strict P(X>Y) and separate tie probabilities, correct orientation, disjoint animal identities and per-metric biological counts. Their intervals are pointwise independent-stratum animal bootstrap intervals. In particular, strict superiority is not silently replaced by the half-tie statistic derived from Cliff's delta. The code reuses byte-identical accepted animal-label permutation and bootstrap implementations for the new mean/log-mean comparisons.

The authoritative 45-animal inclusion policy is retained; neither excluded animal enters the inspected values. The included Epileptic ZT15 animal 250402 is retained. Unknown and unusable measurements are not filled, and technical repeats never become biological replicates. Original B.1/B.2 numerical CSVs, Figure B.1 PDF and waveform arrays remain byte-identical to their recorded pre-extension values.

A review found that concatenating new rows with old rows lacking seeds converted 64-bit summary seeds to floating-point values. The producer corrected this export to text and added a deterministic regression for the full seed. This affects provenance representation, not calculated estimates. The main comparison table had retained integer seeds throughout. The final independent result check was rerun after this correction and passed; all seven new Control ZT3 summary seeds now match their exact integer representation. The portable rerun also reproduced all eleven statistical result files byte-for-byte, and all fourteen synthetic contracts passed, including later strict ZT-integer and historical-domain guards.

## Control ZT3 paired summary

All brackets below are pointwise 95% intervals. Counts are animals with VH>DH, not technical repeats. No listed comparison passes its declared multiplicity correction.

| Descriptor | VH/DH ratio or VH−DH difference | Adjusted P | VH>DH / n |
|---|---:|---:|---:|
| Peak ratio | 2.492 [1.485, 3.687] | 0.313, new BH140 | 6/7 |
| Rise interval ratio, exact EF repeats | 0.456 [0.308, 0.652] | 0.243, new BH140 | 0/7 |
| Fall interval ratio, exact EF repeats | 1.080 [0.672, 1.678] | 1.000, new BH140 | 5/7 |
| Fitted tau ratio | 1.333 [0.612, 3.329] | 0.860, new BH140 | 3/5 |
| Time of peak difference | −4.429 s [−7.668, −1.228] | 0.404, existing BH3849 | 1/7 |
| Fraction remaining at offset difference | 0.125 [−0.071, 0.295] | 0.669, new BH140 | 4/7 |
| EF ratio, unchanged | 2.368 [1.282, 4.567] | 0.8125, existing Holm15 | 5/7 |
| Direct t1/e difference, unchanged | 6.403 s [2.547, 10.569] | 0.338, existing BH3849 | 7/7 |

The descriptive EF direction is mainly associated with a shorter rising interval in VH. The falling-interval aggregate is only slightly longer. The fitted-tau comparison admits five pairs, whereas the direct crossing comparison admits seven; their directions and denominators should be reported separately. None of these observations establishes a regional/state interaction or a unique cellular mechanism.

## Machine-readable evidence

- `validate_directional_results.py` and `independent_directional_validation.json`: independent checks above.
- `audit_existing.py`, `EXISTING_CONTRAST_AUDIT.md` and `independent_existing_checks.json`: existing comparison scales, cohort check and independently extracted directions/components.
- `preservation_and_input_hashes.json`: golden numerical/figure identities.
- `existing_ControlZT3_paired.csv`: unchanged old regional comparison rows.

This review covers numerical tables and inference contracts. Reader-facing tables, LaTeX cross-references, figure immutability in the final bundle and final PDF layout require the separate typesetting check.
