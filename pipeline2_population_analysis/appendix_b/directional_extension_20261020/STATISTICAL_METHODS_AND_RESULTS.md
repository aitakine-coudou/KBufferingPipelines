# Directional tissue extension — statistical execution

This addition reads the previously admitted numerical measurements for the
10-Hz, 30-s train. It does not read recordings, alter calibration, repeat the
existing tests, modify the cohort, or change accepted missing-value decisions.
The response unit `hKU` in these tables is the same numerical unit denoted
`u_K` in Appendix B; it is not independently certified physical mM.

## Analysis unit and comparison scales

The independent unit is the animal. DH/VH contrasts retain only identified
within-animal pairs admitted for the particular measurement. A single admitted
technical repeat remains sufficient. Trial counts are never biological n.

Peak and fitted tau retain the accepted arithmetic within-animal aggregates,
then compare the mean paired log values. Exponentiation gives the geometric
VH/DH ratio. These log-scale comparisons are different from the previously
computed raw arithmetic differences, so they receive a new correction rather
than borrowing the old adjusted P values. Positivity is required; zero and
negative values cannot be replaced by an epsilon.

Rising and falling durations use exactly each animal-region's eligible EF
repeats and their geometric means. Every trial and animal preserves
`log(EF) = log(Tdown) - log(Tup)`. The paired contrasts preserve the same
identity. At Control ZT3,
`0.8621243417408915 = 0.0773819559407538 - (-0.7847423858001377)`;
the higher EF is descriptively associated predominantly with the shorter
VH rising interval, with a much smaller falling-interval difference. This
decomposition is an identity, not an independent inferential discovery.
The complete exact values and errors are in
`results/ef_trial_identity_checks.csv` and
`results/paired_ef_component_identity_checks.csv`.

Time of peak, EF, direct recovery, positive exposure, exposure/peak,
undershoot/peak, accumulation rate and undershoot magnitude reuse the existing
accepted comparison rows and existing adjusted P values. The raw peak, fitted
tau and duration comparisons are also retained for audit, without substituting
them for the requested geometric comparisons. Existing rows are copied with
all lexical CSV fields intact to
`results/existing_requested_contrasts_verbatim.csv`.

New waveform measurements are the within-animal proportion of admitted trials
whose peak precedes train offset, the offset/peak fraction restricted to such
trials, and the accepted final-10-s median response. That last measurement
summarises offset+110 through offset+120 s; it is not an instantaneous sample
at the final time. Its admission inherits positive-exposure reliability.
The waveform export documents the exact per-trial gates. These three
measurements aggregate admitted repeats arithmetically.

## Tests and uncertainty

New paired effects use 20,000 animal bootstrap resamples and the accepted
two-sided paired sign-flip test. Independent condition and ZT comparisons use
a bootstrap stratified by the two animal groups and the accepted two-sided
animal-label permutation. Full enumeration is used for at most 100,000
allocations; otherwise 100,000 Monte Carlo allocations use the plus-one
correction. Per-comparison seeds are deterministic SHA-256-derived integers
from base seed 20261020 and the complete comparison identity. Full 64-bit seeds
are exported without conversion through floating point.

All intervals are pointwise percentile 95% confidence intervals. They are not
simultaneous intervals or inversions of the permutation tests. The new BH
family has **140 declared comparisons**: seven measurements, each with six
paired regional, six condition and eight independent ZT8/ZT15-vs-ZT3
comparisons. All 140 were estimable in this execution. Planned unavailable
comparisons would retain their place with P=1 only during adjustment, while
their reported P remains missing. No new comparison passes BH at 0.05. The
primary EF Holm family of 15 and the secondary scalar BH family of 3,849 are
unchanged. See `results/multiplicity_family.json`.

Every independent comparison additionally reports strict `P(X > Y)` and its
20,000-resample stratified animal-bootstrap interval. Ties are exported
separately and contribute zero to strict superiority, not half a success.
X is pilocarpine for condition comparisons and the later ZT for temporal
comparisons. The probability interval does not replace or alter the existing
comparison's P value or correction. Separate within-ZT results are not a
cross-ZT interaction test.

## Control ZT3 paired summary

| Measurement | VH/DH ratio or VH-minus-DH difference | Pointwise 95% CI | Adjusted P | VH > DH |
|---|---:|---:|---:|---:|
| Peak | 2.491940 | [1.484886, 3.686839] | 0.313361, new BH | 6/7 |
| Rising interval | 0.456237 | [0.307616, 0.651803] | 0.243056, new BH | 0/7 |
| Falling interval | 1.080455 | [0.672418, 1.678046] | 1, new BH | 5/7 |
| Fitted tau | 1.332689 | [0.612345, 3.329212] | 0.860215, new BH | 3/5 |
| Time of peak (s) | -4.429286 | [-7.667857, -1.227857] | 0.404458, existing BH 3,849 | 1/7 |
| Fraction remaining at offset | 0.124559 | [-0.070593, 0.295004] | 0.669162, new BH | 4/7 |

For comparison, the accepted EF ratio remains 2.368186
[1.282107, 4.567210], Holm P=0.8125, with VH>DH in 5/7 animals. Direct
recovery remains 6.403402 s [2.546580, 10.569352], existing BH P=0.338076,
with VH>DH in 7/7. Direct recovery is a crossing time, never fitted tau.
The fitted-tau pair count is five because two VH fits fail the unchanged
fit-specific admission rules; it must not be reported as seven.

## Re-execution and checks

Run with Python, NumPy, pandas and SciPy:

```sh
python directional_extension_20261020/tests/test_directional_inference.py
python directional_extension_20261020/scripts/directional_inference.py
```

The executed environment used NumPy 2.5.4, pandas 2.3.3 and SciPy 1.18.1.

The delivered `data/accepted_*.csv`, cohort metadata and the three
byte-identical files in `accepted_methods/kbuffer_full/` are sufficient for
statistical re-execution. No recording or processed full-rate waveform is
required by this statistical script. `scripts/materialize_statistical_inputs.py`
is an optional workspace-only preparation that copies those small inputs from
their original locations; it is not needed to re-execute the delivered inputs.
The manifest records the original and copied checksums and exact operations.

Fourteen synthetic tests pass: exact cohort identity/exclusion; strict Boolean
rejection; duplicate rejection; metric-specific animal pairing; exact
EF-eligible repeat aggregation; failure on inconsistent EF algebra;
strictly positive log admission; strict superiority/ties; independent-group
identity separation; correction denominator with unavailable cells; unchanged
accepted-comparison selection; full 64-bit seed export; rejection of
fractional/nonfinite ZT values before integer conversion; and explicit required
historical-domain admission without relabelling or defaults.

The independent audit in `review/` checks all new paired bootstrap intervals,
sign-flip P values, all strict superiority and tie values, the BH denominator,
and preservation of existing numerical tables and Figure B.1.

A clean temporary copy containing the delivered small inputs and accepted
method copies reproduced all eleven statistical result files byte for byte.
`results/portable_statistical_reexecution.json` records this check; the
synthetic test output is `results/synthetic_contract_tests.log`.

## Limits

The requested comparisons are exploratory and retain the accepted scale and
reliability limitations. Dimensionless ratios do not establish comparability
of different historical calibration scales. No neuronal-drive adjustment is
inferred from potassium alone. Model trajectories and LFP availability are
handled separately by the delivery author; this script does not substitute
potassium measurements for either.
