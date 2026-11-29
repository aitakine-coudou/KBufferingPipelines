# Appendix B 

## What changed

Table B.3 adds paired VH/DH geometric ratios for peak, rising and falling intervals, and fitted decay τ at each ZT in each condition. Table B.4 illustrates independent Control ZT15-versus-ZT3 comparisons; the accompanying CSVs cover both later ZTs, both conditions and the condition comparisons. Direct crossing time t₁/ₑ is explicitly distinguished from fitted τ. All original labels, macros and bibliography keys are retained.

The rising and falling intervals use geometric technical means over exactly the EF-eligible repeats. The log decomposition is preserved to maximum absolute errors of 4.44×10⁻¹⁶ at trial/animal level and 2.78×10⁻¹⁶ for paired contrasts. Peak and τ retain their original arithmetic technical means before log-ratio inference. This change of comparison scale makes their ratios new tests; their old raw-difference BH adjustments were not reused.

There are 140 genuinely new comparisons in one declared BH family. None passes its correction. Another 240 requested comparisons are copied unchanged with their existing intervals, tests and adjustments; the primary EF Holm15 and secondary BH3849 families are unchanged. The independent-cohort export includes 210 comparisons with strict superiority probabilities P(X>Y), bootstrap intervals and tie proportions. Pointwise 95% intervals do not imply corrected significance.

For Control ZT3, effects are VH/DH ratios or VH−DH differences. Direction counts are the number with VH>DH among the admitted pairs:

| Measurement | Effect | Pointwise 95% interval | Adjusted p | VH>DH |
|---|---:|---:|---:|---:|
| Peak ratio | 2.492 | [1.485, 3.687] | 0.313 | 6/7 |
| Rising-interval ratio | 0.456 | [0.308, 0.652] | 0.243 | 0/7 |
| Falling-interval ratio | 1.080 | [0.672, 1.678] | 1.000 | 5/7 |
| Fitted τ ratio | 1.333 | [0.612, 3.329] | 0.860 | 3/5 |
| Peak-time difference (s) | −4.429 | [−7.668, −1.228] | 0.404 | 1/7 |
| Offset-fraction difference | +0.125 | [−0.071, 0.295] | 0.669 | 4/7 |

Peak-time p retains BH3849; the other five use the new BH140 family. The descriptive EF contrast is mainly associated with shorter VH rising intervals, rather than a markedly longer falling interval. The original EF ratio is 2.368 [1.282, 4.567], Holm p=0.8125, VH>DH in5/7; direct t₁/ₑ remains +6.403s [2.547, 10.569], BH p=0.338, VH>DH in7/7. The τ comparison has only five admitted pairs and is not interchangeable with direct recovery.

For the remaining Chapter3 table entries, the unchanged accumulation-rate VH−DH contrast is +1.110 u_K/s [0.316, 2.128], BH p=0.354, VH>DH in6/7. Undershoot magnitude is +0.222 u_K [−0.025, 0.558], BH p=0.769, VH>DH in3/4; this uses four pairs, not seven. Full precision and animal identities are retained in `directional_extension_20261020/results/control_zt3_summary.csv`.

Within-train features reuse 170 verified processed response arrays and accepted feature measurements. Eligibility totals are 170 peak-time and peak-before-offset trials, 164 offset fractions, and133 terminal10-s medians, out of176 possible trial positions. Offset fractions require peaks during the train. The late response uses the existing median over offset+110…120s and its original exposure-admission rules. No new smoothing, calibration, raw-recording processing, missing-value imputation or simulation was performed.

Field-potential recordings and historical integrals **are present**. Their neuronal-response interpretation remains unresolved: the historical `PopSpike` procedure and artifact-exclusion/per-pulse integration windows could not be recovered. The artifact-inclusive stimulus-check integral is not an admissible substitute. Consequently, no LFP-adjusted comparison or 5-s neuronal-activity profile is claimed. The precise remaining request is the `PopSpike` procedure/version, or its artifact-blanking, baseline and per-pulse response-integration definitions. The optional Chapter2 trajectory comparison was skipped because the specified numerical model trajectories were not found; no simulation was run.

Fourteen statistical and thirteen waveform-feature contract tests pass. Independent review reproduced all42 new paired sign-flip P values and bootstrap intervals, all140 BH adjustments, all210 strict superiority/tie probabilities, and all172 EF-matched component aggregates. A clean temporary re-execution from the included small input tables and three accepted-method copies reproduced all11 statistical outputs byte-for-byte. Existing scientific producers, calibrations, cohort decisions, raw files, and original analysis tables are unchanged. No Git staging or commit was performed.


