# Independent existing-results and inference audit

2026-10-20. Read-only inspection and deterministic tabular checks. No bootstrap, permutation, recordings, calibration or scientific producer was executed. `audit_existing.py` writes only this review directory.

## Admission and preserved evidence

The authoritative October ledger and current approved cohort agree on exactly 45 included animals: Control 7/8/6 and pilocarpine 6/8/10 at ZT3/8/15. Forty-three are potential within-animal DH/VH pairs; missing-region animals remain in marginal comparisons. Neither `Control_ZT3_250401` nor `Epileptic_ZT8_240515` occurs in the admitted historical sustained values inspected. `Epileptic_ZT15_250402` remains included. Technical trials are aggregated within the identified animal, and one valid trial suffices.

`preservation_and_input_hashes.json` records the accepted B.1/B.2 CSVs, Figure B.1 PDF and numerical arrays, authoritative cohort/ledger and relevant accepted numerical inputs. It is an immutable-before-change comparison inventory, not an instruction to modify those files.

## Multiplicity and scale

The accepted protocol table already contains paired regional, condition and across-ZT contrasts for all of these twelve metrics: peak, rise duration, fall duration, fitted tau, EF, direct t1/e, time of peak, positive exposure, exposure/peak, undershoot/peak, accumulation rate and clearance rate. For the sustained protocol there are 72 paired regional rows (12 metrics times six cells); `existing_paired_regions.csv` copies them without re-estimation. `existing_requested_contrasts.csv` preserves the requested old paired, condition and across-ZT entries.

Only EF is on a log inference scale. Its sustained within-ZT primary tests belong to the unchanged Holm family of 15. Every other accepted scalar is arithmetically averaged over its own eligible technical trials and compared on its original scale. Those tests belong to the accepted secondary BH family of 3,849 declared comparisons, 3,845 estimable in the historical domain. Missing tests contributed p=1 for adjustment only; missing values were not fabricated.

Consequently, the newly requested geometric regional peak and tau ratios are new mean-log comparisons, even though old raw-scale peak/tau differences exist. The newly requested rise/fall ratios are additionally aggregated geometrically over the exact EF-eligible trial sets, preserving EF decomposition. They are new comparisons too. A raw-scale BH-adjusted P must not be attached to a mean-log ratio as though it tested that ratio. Preserve the old rows and their adjustment; declare the new log tests in a separate family before interpreting them.

Part B time of peak, positive exposure, exposure/peak and peak-normalised undershoot already have the requested arithmetic-difference tests and must retain their old point estimates, intervals, P values and family. New offset fractions, peak-before-offset summaries and terminal response comparisons have no matching accepted scalar test and require explicit new admission and multiplicity declarations.

## Exact accepted inferential procedures

Frozen `population_inference_r9.py` supplies reusable `stable_seed`, `bootstrap_linear_cells`, `signflip`, `label_permutation`, `_ci` and `_adjust` functions. Base seed is 20261017. Per-comparison seeds are SHA-256-derived from base seed, domain, protocol, metric, units, contrast type and sorted context. The exact seed used for each existing contrast is saved in its row; do not reseed old results.

- Paired DH/VH comparisons first reduce to one difference per animal, on the declared scale. Twenty thousand bootstrap draws resample those paired animal differences. Percentile quantiles 0.025 and 0.975 give pointwise intervals; fewer than two animals withhold the interval.
- The two-sided sign-flip test enumerates all `2**n` flips when no more than 100,000, otherwise uses 100,000 Monte Carlo draws and the plus-one correction. All present biological paired cells have at most ten animals and therefore exact enumeration is feasible. The comparison includes an explicit rounding tolerance; use this corrected implementation rather than duplicating a naive strict floating comparison.
- Independent condition/ZT comparisons resample each animal cell separately, retain its size and use independent label permutation. At most 100,000 allocations are enumerated exactly; larger tests use 100,000 Monte Carlo allocations with plus-one correction. Its observed allocation and permutation arithmetic are identically centered and tolerance-protected.
- An existing raw animal-label permutation tests the difference in arithmetic means; a new mean-log test must permute animal log values. Directional superiority is descriptive: user requests strict `P(X>Y)`, so ties contribute zero. `(Cliff's delta+1)/2` instead assigns half to ties and is not the same statistic, especially for binary timing indicators.
- Animal strata are independent across ZT. There is no evidence authorizing pairing animals across ZT. Separate within-ZT regional tests cannot establish a region-by-ZT interaction.

## Independent Control ZT3 deterministic checks

No uncertainty intervals were newly calculated for this review.

| Comparison | Point estimate | VH>DH / n | Technical aggregation |
|---|---:|---:|---|
| EF VH/DH | 2.368186190654404 | 5/7 | Existing geometric EF |
| Direct t1/e VH−DH | 6.403401521472551 s | 7/7 | Existing arithmetic |
| Peak geometric VH/DH | 2.491940233421014 | 6/7 | Existing arithmetic peak, then animal log ratio |
| Fitted tau geometric VH/DH | 1.332688687053217 | 3/5 | Existing admitted arithmetic tau, then animal log ratio |
| Rise geometric VH/DH | 0.4562372198341652 | 0/7 | Geometric, exact EF-eligible technical trials |
| Fall geometric VH/DH | 1.0804546836738274 | 5/7 | Geometric, exact EF-eligible technical trials |
| Time of peak VH−DH | −4.429285714285715 s | 1/7 | Existing arithmetic |
| Positive exposure VH−DH | 63.06513669868151 u_K s | 6/7 | Existing arithmetic |
| Exposure/peak VH−DH | 3.656443055089052 s | 4/7 | Existing arithmetic |
| Undershoot/peak VH−DH | −0.004470877429754 | 1/4 | Existing arithmetic, detected eligible undershoots |

The exact EF-eligible trial identity has maximum absolute log residual `4.440892098500626e-16`. Region-specific geometric component aggregation and paired ratio construction give `1.0804546836738274 / 0.4562372198341652 = 2.368186190654404` to floating precision. Thus the ZT3 Control EF direction is descriptively dominated by the shorter rising interval in VH; the falling interval is only slightly longer on this aggregate. The count is 0/7 for longer VH rise versus 5/7 for longer VH fall. Neither fact independently establishes a family-corrected discovery.

Using old arithmetic component aggregates instead would produce rise ratio 0.4530952276648905 and fall ratio 1.0946416068495992, which do not give the required exact EF decomposition. Those old metrics remain untouched and available for their original tests.

Full animal identities, six-cell counts and deterministic component values are in `existing_directional_counts.csv`, `independent_common_EF_trial_components.csv` and `independent_common_EF_trial_directions.csv`. Exact old P values and intervals are copied in `existing_ControlZT3_paired.csv`.
