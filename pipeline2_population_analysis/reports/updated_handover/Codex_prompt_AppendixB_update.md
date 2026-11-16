# Task: extend the Appendix B tissue-potassium analysis for a directional model–tissue comparison

## 1. Context

**The thesis.** This is a PhD thesis (Aix-Marseille) on degeneracy in astrocytic K⁺ buffering.

**Appendix B.** Appendix B, *"Tissue potassium dynamics: statistical descriptors of effective buffering and recovery"* (LaTeX label `app:tissue-potassium`), analyses extracellular K⁺ recordings made by K. Abubakar. These recordings are published in part in Kiani et al. 2026, *Glia* 74(9):e70201, doi:10.1002/glia.70201.
- **Regions:** dorsal (DH) and ventral (VH) hippocampus.
- **Conditions:** Control and pilocarpine.
- **Times of day:** ZT3, ZT8 and ZT15.
- **Animals:** 45 in total. Control has 7, 8 and 6 animals at ZT3, ZT8 and ZT15; pilocarpine has 6, 8 and 10. There are 43 potentially paired DH–VH animals.

**The current delivery** is the folder `appendix_b_delivery/`:
- `appendix_b.tex` is an importable body with no preamble.
- It also contains `tables/` (CSV files and `.tex` tables built by script), `figure_source/`, `working/`, `source_map.md` and `README.md`.

The thesis imports this folder **unchanged** through a wrapper. Its macros (`\AppendixBRef`, `\AppendixBPath`, `\AppendixBKunit`), its existing labels and its importable-body structure must therefore be preserved.

**Why this task is needed: Chapter 3.** Chapter 3, §3.4 *"Model and tissue at ZT3: a directional comparison"*, compares the astrocyte model of Chapter 2 with tissue by the **direction (sign) of the regional VH-vs-DH contrasts, not their magnitude**. The comparison is in Table 3.2 (labels `ch3:tissue` and `tab:ch3-tissue`). Its current content is:

| Descriptor | Model (VH-like vs DH-like, medians, common 30-s input, 25 mM) | Kiani et al. 2026 (10 Hz, 30 s, ZT3) | Appendix B (paired Control, ZT3, n = 7) |
|---|---|---|---|
| Peak | larger in VH-like: 10.897 vs 8.625 mM | VH 105% higher [40.5, 200.4] | **—** |
| Accumulation rate | — | 25–75% rise slope 305.5% faster in VH [124.8, 646.3] | **—** |
| Fitted decay τ | shorter in VH-like: 3.032 vs 9.563 s | DH 22.3% slower [−5.9, 50.2] | **—** |
| Direct t₁/ₑ | shorter in VH-like: 3.215 vs 7.229 s | — | VH longer by 6.403 s [2.547, 10.569]; p_BH = 0.338 |
| EF | lower in VH-like: 0.728 vs 1.039 | — | VH/DH 2.368 [1.282, 4.567]; p_H = 0.813 |
| Undershoot | not represented | 239% larger in VH [54, 624] | **—** |

The bold dashes in the Appendix B column are what this task should fill.

**Two problems motivate the task.**
1. **t₁/ₑ is being read as τ.** Table B.2 reports only the EF ratio and the direct t₁/ₑ difference. Readers take direct t₁/ₑ, a crossing time measured without fitting, to be the monoexponential decay constant τ reported by Kiani et al., which is a different quantity.
2. **The EF discrepancy cannot be located.** The tissue EF ratio (VH/DH 2.37) and the model ratio (about 0.70) point in opposite directions. Because EF = T↓/T↑, the source of the discrepancy cannot be found without knowing whether it lies in the rise (T↑), the fall (T↓) or both. Kiani et al. found the regional contrast mainly in the rising phase.

## 2. What to compute

The primary protocol is the **10-Hz, 30-s train**, the protocol of Table B.2 and Figure B.1.

### Part A: required

For every ZT × condition cell, compute **paired VH vs DH** contrasts, exactly as Table B.2 does:
- use identified within-animal pairs only;
- use 20,000 animal-bootstrap resamples and report pointwise 95% intervals;
- use the two-sided paired sign-flip test;
- report the biological n per cell.

The contrasts are:

1. **Fitted decay τ.** Use the existing bounded robust monoexponential-plus-offset fit (§B.2: 90–10% decline, R² ≥ 0.80 and the other admission rules). Report the geometric VH/DH ratio and the admitted n, which may be smaller than for EF. State the fit window in the table caption.
2. **Peak A.** Report the geometric VH/DH ratio; the u_K scale cancels in the ratio.
3. **T↑ and T↓.** T↑ is the 25–75% rising interval and T↓ the 75–25% falling interval (§B.2, Eq. B.2). Report each as a geometric VH/DH ratio.
   - Aggregate them geometrically over the same eligible trials as EF, so that log(EF ratio) = log(T↓ ratio) − log(T↑ ratio) holds exactly.
   - Verify this identity numerically and report the check.
4. **A directional count for every paired contrast.** This includes the existing EF and t₁/ₑ contrasts: the number of animals with VH > DH out of n.

### Part B: strongly recommended

Use the same paired design as Part A.

5. **Time of peak** relative to train onset, and whether it falls before train offset.
6. **Fraction of the peak remaining at train offset**, s(t_offset)/A, only for responses whose peak occurs during the train. This shows whether K⁺ peaks and then declines while stimulation continues.
7. **Positive exposure** and **exposure/peak**, with the existing definitions. Also report the response at the end of the 120-s post-offset window and the peak-normalised undershoot magnitude, if the existing feature set defines them.
8. **Field-potential covariate**, only if the LFP recordings of the same slices are in the dataset:
   - the LFP integral over the train;
   - its time course in 5-s bins, normalised to the first bin;
   - both as paired VH vs DH contrasts.

   If the LFP data are not available, say so. Do not substitute anything else.

### Part C: state changes, for the later state-specific inference

9. For the descriptors of Parts A and B, compute three sets of contrasts:
   - **Within-region across ZT:** ZT8 vs ZT3 and ZT15 vs ZT3, in Control and in pilocarpine.
   - **Control vs pilocarpine:** extend Table B.1 to the new descriptors.
   - **Method:** these cohorts are independent, so use animal-label permutation and a stratified animal bootstrap.
   - **Directional statistic:** the probability of superiority, P(X > Y), with a bootstrap interval.

## 3. Rules

**Keep the existing method.**
- Reuse the existing feature producers, the baseline and drift handling, the peak estimator (0.30-s local median), the reconstructed response unit u_K, and the reliability and missing-value rules of §B.2–§B.3.
- Do not change any existing descriptor or recipe.
- Do not fill missing values.
- Never resample technical repeats as biological replicates.

**Multiplicity.**
- First check whether paired regional contrasts for these descriptors already exist among the 3,849 computed secondary scalar comparisons.
  - If they do, report them with their existing BH-adjusted p, without recomputing them and without creating a new family.
  - Put anything genuinely new into a separately declared BH family, and list that family in the multiplicity footnote of §B.3.
- The primary EF Holm family of 15 contrasts must not change.

**Regression check.** All existing values must be reproduced unchanged. For example:
- Control ZT3 EF VH/DH: 2.368 [1.282, 4.567], p_H = 0.8125.
- Control ZT3 Δt₁/ₑ: 6.403 s [2.547, 10.569], p_BH = 0.338.
- Tables B.1 and B.2 must be identical.

**Figures and terms.**
- Do not modify Figure B.1 or its data.
- Keep direct t₁/ₑ and fitted τ distinct everywhere. Never call t₁/ₑ a time constant or a fit.

**Citations.** Avoid new citations unless they are necessary. The thesis wrapper resolves only these keys: `abubakar2026thesis`, `kiani2026`, `efron1979`, `ernst2004`, `holm1979`, `benjamini1995`. List any new key in the README with its full reference.

**Writing.**
- Use plain scientific English and field language.
- In new text, avoid these words: *source, endpoint, scenario, operator, ray, lane, frozen, saved, archived, hash, ledger, branch, pipeline, token, ruler*.
- Never claim significance unless a contrast passes its declared correction. Call pointwise intervals pointwise.

## 4. Text changes in `appendix_b.tex`

- **§B.4, before Table B.2, and in the Table B.2 caption:** add this sentence. *"Direct t₁/ₑ is a crossing time measured without fitting; it is not the monoexponential decay constant τ reported by Kiani et al. (2026). Fitted τ is reported in Table B.3."*
- **New Table B.3** (label `tab:appB-regional-components`): paired VH/DH ratios for peak, T↑, T↓ and fitted τ, each with its directional count, per ZT × condition. Build it from a CSV by script, in the same style as `tables/paired_regional_results.tex`.
- **Optional Table B.4** (label `tab:appB-state-contrasts`): the Part C contrasts, which may be summarised for ZT3 → ZT15 in Control.
- **After Table B.3:** add one short descriptive paragraph saying whether the ZT3 Control EF contrast is carried by T↑, T↓ or both. Do not claim significance.
- **§B.5:** add one sentence pointing to the thesis comparison:
  `\AppendixBRef{Section~\ref{ch3:tissue} and Table~\ref{tab:ch3-tissue}}{Section~3.4 and Table~3.2 of the thesis}`
- **Labels:** keep every existing label unchanged; only add new ones.

## 5. Deliverables

- **The updated `appendix_b_delivery/` folder**, with the same structure as before:
  - `appendix_b.tex`, still an importable body;
  - the new and updated table `.tex` files, generated from CSVs by script, together with the CSVs;
  - an updated `source_map.md`, mapping each new number to its file and script;
  - a README section headed "What changed";
  - a compile check of the standalone `main.tex`, and the rebuilt `Appendix_B.pdf`.
- **A short summary** for Control ZT3, paired VH vs DH. For each of the following, give the interval, the adjusted p and the directional count:
  - peak ratio;
  - T↑ ratio;
  - T↓ ratio;
  - fitted τ ratio;
  - time-of-peak difference;
  - fraction remaining at offset.

## 6. Optional Part D: model counterparts

Do this only if the Chapter 2 simulation outputs are in the repository. The relevant outputs are those for the twenty whole-cell models (12 DH-like, 8 VH-like) under the common input: 30-s elevation of a 25-mM reservoir, ε = 0.1 s⁻¹, 150 s of observation after the input.

- From the **existing trajectories, without re-running any simulation**, extract T↑, T↓, the time of peak and the fraction of the peak remaining at input offset.
- Report each as a median [IQR] per group.
- State the background conductance used: g_K,a = 0 for the main ensemble (Table 2.9) and g_K,a = 5 for the EF values of Table 2.11.

If these outputs are not available, skip Part D.
