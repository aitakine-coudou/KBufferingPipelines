# Final bounded Appendix B revision: numerical evidence review

2026-10-20. Read-only extraction and transcription validation of existing accepted results. No raw recordings were read, no calibration or feature was estimated, and no bootstrap, permutation or analysis was rerun. Only files in this evidence directory were created.

## Paired regional results

The direct source is `releases/PIPELINE2_R9_NUMERICAL_RELEASE_20261018/statistics/protocol/contrasts.csv`, filtered to HistoricalAppliedK, 10Hz_30s, PAIRED_REGION, and the EF or direct t1/e metric. Twelve untouched rows are in `paired_regional_10Hz30_exact_source_rows.csv`. The six-row `paired_regional_10Hz30_compact.csv` is a display-ready crosswalk with full precision, both exact animal lists, paired n, effect direction, uncertainty and adjustment family.

| Condition | ZT | Paired n | EF VH/DH [95% interval] | Holm p | Direct t1/e VH−DH, s [95% interval] | BH p |
|---|---:|---:|---:|---:|---:|---:|
| Control | 3 | 7 | 2.368 [1.282, 4.567] | .813 | 6.403 [2.547, 10.569] | .338 |
| Pilocarpine | 3 | 5 | 1.104 [.538, 2.417] | 1.000 | 6.393 [4.991, 7.794] | .420 |
| Control | 8 | 8 | 1.011 [.642, 1.684] | 1.000 | −1.201 [−8.540, 4.425] | .976 |
| Pilocarpine | 8 | 7 | .665 [.407, 1.063] | 1.000 | −1.178 [−5.747, 3.690] | .916 |
| Control | 15 | 5 | .550 [.341, 1.041] | 1.000 | 3.117 [−.726, 9.861] | .928 |
| Pilocarpine | 15 | 10 | .626 [.357, 1.0004] | 1.000 | .486 [−2.406, 3.298] | .941 |

EF is exponentiated mean within-animal log(VH/DH); its ratio is dimensionless. Direct recovery is the mean within-animal VH−DH difference in seconds. Both endpoints use the identical paired-animal set within each row, making one shared n column legitimate. Technical repeats are not paired biological n. Pilocarpine ZT3 marginal VH n=6 does not transfer to the regional comparison: the one-region animal 240516 is not a pair. Pilocarpine ZT8 one-region animal 250128 likewise does not form a pair.

The CIs are the accepted 20,000-resample pointwise percentile animal-bootstrap intervals. EF belongs to the primary 15-contrast Holm family; direct recovery belongs to the separate declared 3,849-comparison secondary BH family. Regional two-sided P values use exact within-animal sign flips under the paired-difference symmetry null. Every displayed adjusted P is greater than .05. These CIs are neither multiplicity-adjusted nor exact inversions of the sign-flip test. For example, Control ZT3 EF has raw paired P=.0625 and Holm P=.8125 despite a percentile interval above one. Pilocarpine ZT3 direct t1/e has raw P=.0625 with five pairs, despite a percentile interval above zero.

The very slightly above-one Pilocarpine ZT15 EF upper interval endpoint is 1.000397390716921 (see full precision CSV); printing 1.0004 prevents a misleading exact-null boundary caused by rounding. Do not infer interaction across ZT from differing signs or separate within-ZT tests. These are uncertain joint regional/state response profiles, useful as simultaneous model-testing targets for balance and absolute recovery, rather than established mechanistic or circadian interactions.

Control ZT15 paired animals are 240222, 240226, 240227, 240326 and 240411; missing from the six-animal cohort for this sustained endpoint is 240325. The accepted missingness/provenance outputs establish why; the endpoint n is not the cohort total.

## Existing numerical entries rechecked

`check_numerical_evidence.py` independently checked the existing twelve-row sustained condition table against the numerical release, retaining the source N_A=Pilocarpine / N_B=Control direction. All effects, CI bounds, adjusted and raw P values, group centers and biological counts match full-precision sources. It also checked all 60 selected group-center/count rows, the four matched-scope absolute-slope examples, reference-coverage counts, and the vulnerability example against the R9a reference contrast output.

All 268 numeric field checks pass. All 31 numerical/method source files in the pre-existing source map retain their recorded SHA256 hashes. `numerical_review.json` records exact field-level checks and hashes, and `existing_source_map_hash_check.csv` records the original manifest comparison.

The six original direct-recovery condition differences, in ZT3 DH/VH, ZT8 DH/VH, ZT15 DH/VH order, remain −4.5782182, −4.3623581, −4.1851268, −3.4400178, −2.5292066 and −5.1599089 seconds. Their saved BH P values remain .5890889, .2848263, .6590362, .6096594, .6590362 and .3464103. No transcription repair is indicated.

The vulnerability example remains the saved ZT3 VH equal100 Pilocarpine−Control difference −.17049988668980481, conditional interval [−.48853433269638830, .08919999137725300], n=4 Control and2 Pilocarpine, with16,781/20,000=83.905% valid refits. The interval conditions on measured target features and successful reference refits; no P value was calculated. Neither the7/6 challenge-slope denominator nor physical-calibration certification is substituted.

ZT3 VH descriptive peaks remain4.305684082278024/3.250636116793858 reconstructed-response units, Control/Pilocarpine n=7/6. Positive exposures remain119.72212498753656/81.30354686251135 reconstructed-response-unit seconds, n=7/5. Mixed versus equal100 mean absolute slopes remain .4225106236153785/.64338826290164297 versus .96264420301244058/.4570211743082796, respectively, in the same seven Control/six Pilocarpine animals.

No numerical replacement or scientific rerun is warranted. Rewriting captions or methods for clarity does not change the accepted measurements or their qualification.
