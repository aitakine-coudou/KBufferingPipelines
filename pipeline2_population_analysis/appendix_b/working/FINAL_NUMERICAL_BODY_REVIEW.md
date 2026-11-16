# Independent final Appendix B numerical-body review

**Decision: ACCEPTED for scientific/numerical content. No critical scientific fix requested.**

This review read the complete `appendix_b.tex` and `tables/sustained_results.tex` against the accepted scalar, challenge and reference tables identified in `NUMERICAL_CLAIMS.md` and the 31-source checksum manifest. It did not rerun scientific analysis, read raw recordings, change source code or evaluate physical calibration. Bibliographic full-text verification, thesis-wide label integration, compilation and page-layout QA are separate tasks.

Reviewed body SHA256: `8bed9e5067b905ebb459e42e680b5d2cc9cd10f2e22e4846c106cccdb32da806`.

Reviewed sustained-table SHA256: `6aebbe291808be4c323a81ee1691e8780ca838253b687b58bc8dbaeb4ff6052d`.

The accompanying `FINAL_NUMERICAL_BODY_REVIEW.json` records all source hashes and the independent twelve-row comparison. A subsequent material numerical or methodological edit would require a focused check of that edit; these hashes identify the exact reviewed version.

## Checks passed

1. **Experimental hierarchy and n.** The 45-animal design, Control 7/8/6 and Pilocarpine 6/8/10, potential 43 pairs/two one-region animals, sham/pre-barium convention, independent condition/ZT cohorts and nested technical repeats agree with policy and accepted measurements. Counts are not promoted to a universal endpoint denominator. Equal100 versus sustained 300-pulse and paired 10-Hz extension designs remain separate; equal pulses are not claimed to match drive, charge or release.

2. **Definitions and scale.** Reconstructed `u_K` retains the numerical `hKU` values without physical-mM promotion. The ideal maximum notation is explicitly separated from the actually used 0.30-s local-median peak. Recording-specific baseline/drift and noise smoothing are distinguished; historical smoothing is not reapplied. R=0.5A/rise, C=0.5A/decay, EF=R/C=decay/rise, logEF and B=(R−C)/(R+C) have the accepted direction and units. They are presented as tissue descriptors, not isolated uptake or established universal health indices. Trial-level identities are not incorrectly asserted for separately averaged group rates.

3. **Other response endpoints.** Direct 1/e and half-peak crossings use the accepted decreasing envelope; fitted tau remains separate. An envelope-crossing failure is not misdescribed as proof that the observed waveform never dipped below a threshold. Exposure uses onset to offset +120 s, giving 150-s versus 130-s windows for the two 10-Hz trains. Undershoot detection and unavailable magnitude remain distinct. The text does not claim a completed alternative10–90%EF analysis.

4. **Technical aggregation and inference.** Geometric technical EF and log EF inference, arithmetic other endpoints, animal-level biological replication, identified within-animal regional pairs and independent cross-ZT cohorts match the executed methods. The regional sign is VH−DH, followed by Pilocarpine−Control. The text does not claim a mixed-effects fit. The 20,000 animal-bootstrap intervals, small exact label/sign enumeration, symmetry/exchangeability qualifications and approximate centered stratified interaction procedures agree with code. Intervals remain pointwise, not simultaneously adjusted or new-animal prediction intervals.

5. **Multiplicity.** Primary Holm 15, secondary BH 3849, original challenge BH 336, equal100 BH 336, train-extension BH 1242 and matched-scope BH 432 are correct for the reconstructed-response family reported. Reference scores do not acquire a fabricated fixed-residual significance test. The two finite-tail train-extension flags remain distinguished as provisional rather than pooled into a blanket identical statistical status.

6. **Essential numerical table.** All 12 rows were independently parsed from the delivered LaTeX table and matched to `essential_sustained_results.csv`: six EF ratios and six direct 1/e differences. All 24 Control/Pilocarpine n fields and all 48 effect/CI-bound/adjusted P entries match the accepted source values at the printed three-decimal precision. The table correctly distinguishes geometric-mean ratios from arithmetic-mean differences in seconds and correctly states no displayed adjusted discovery. The six EF ratio directions are below one; this is not presented as equivalence or improved buffering.

7. **Complementary descriptive results.** ZT3 VH peak 4.306/3.251 with n=7/6 and positive exposure 119.72/81.30 with n=7/5 are correctly rounded arithmetic centers. Their differing eligibility is stated. Mixed versus equal100 absolute-slope means 0.423/0.643 versus 0.963/0.457 use the same seven Control/six Pilocarpine animals, and the changed estimand is explained without a mechanistic reversal claim. No equal100 or matched-scope adjusted discovery is invented.

8. **Reference signs and supported example.** Predicted Control log(t1/e) minus observed log(t1/e), and negative slope for vulnerability, agree with executed experimental sources and thesis label `ch2k:resilience`. Supported counts 170/352, 33/88 and 41/88 match the accepted tables. The fixed ZT3 VH vulnerability contrast −0.170, conditional CI[−0.489,0.089], n=4/2 and 83.9% valid draws are correctly rounded. Sparse references are not extrapolated, filled, equated with the seven/six slope-example denominator or used as a population-wide conclusion.

9. **Figure and scientific role.** The body calls the accepted processed K tableau, specifies animal-first technical aggregation/equal animal mean, actual curve n, differing vertical scales and absent confidence ribbons. It does not estimate EF/tau from group trajectories. Existing model descriptor calculations are distinguished from a future quantitative model-to-measurement mapping and coupled-model comparison. Model and experimental Control references remain separate; tissue net responses do not uniquely identify astrocytic mechanisms.

## Nonblocking precision note

Reference intervals are conditional on **both measured target features and estimable reference refits**. The body explicitly gives successful-refit and physical-scale qualifications. Adding “and the measured target features” to that interval sentence would reproduce the source qualification more completely; it does not change a numerical result or the acceptance above. Ordinary bootstrap, permutation and sparse-reference limitations are already made clear.

No scientific source edit, new calibration, imputation, statistical run or significance-driven selection is needed for this appendix. This review reports scientific/numerical readiness only; a genuinely compiled and visually verified delivered LaTeX/PDF bundle is still required by the author.
