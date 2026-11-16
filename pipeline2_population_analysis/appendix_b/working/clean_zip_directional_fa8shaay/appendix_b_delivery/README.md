# Appendix B delivery

`appendix_b.tex` is the importable appendix body. `main.tex` is its standalone wrapper; **do not import the wrapper into the thesis**. The figure, table and bibliography inputs are included in this directory. This delivery adds the authorized directional comparisons for the 10-Hz, 30-s train while preserving all previously reported numerical results and Figure B.1.

## Build status

**Compiled successfully: twelve pages, including the unchanged figure, four tables and references.** `Appendix_B.pdf` was compiled from the delivered sources with Tectonic 0.17.0 (XeTeX and its BibTeX engine). Every page was rendered and visually checked. Final citations and standalone cross-references resolve; no overfull boxes or clipped assets remain. `build.log` records the actual build and the clean-ZIP reproduction check.

The earlier accepted revision is preserved under `working/pre_directional_extension_20261020/` locally. Its common Figure B.1 limits (−3 to9 reconstructed response units), trajectories and contribution counts are unchanged. The new analysis and review records are in `directional_extension_20261020/`; prior writing checks remain in `working/final_revision_evidence/`.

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

## Standalone build

In Overleaf, select `main.tex` and the **pdfLaTeX** compiler. Its normal build automation runs the necessary bibliography and repeat passes. For a manual build, run from this directory with pdfLaTeX and **BibTeX**, in this order:

```sh
pdflatex -interaction=nonstopmode -halt-on-error main.tex
bibtex main
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
```

The resulting `main.pdf` is the standalone appendix. The delivery copy is named `Appendix_B.pdf`; it must be copied from that successfully compiled PDF rather than generated by another rendering system. Review the final log for undefined citations/references and the PDF for clipping, float placement and legibility.

The wrapper uses a 12-pt, two-sided `report`, A4 geometry, T1/UTF-8, AMS mathematics, graphicx, booktabs/tabularx, caption, csquotes, fancyhdr, hyperref, and author–year **biblatex**. Only the standalone wrapper uses biblatex's **BibTeX compatibility backend**, because Biber was unavailable locally. Both bibliography files are needed for the standalone build. Chapter numbering starts at B. External thesis references appear as verified readable numbering in this standalone version; references within B remain normal LaTeX cross-references.

With pdfLaTeX, the wrapper uses the thesis's `concmath` setup. Under XeTeX/Tectonic it retains Concrete text and uses standard vector Computer Modern mathematics: Tectonic cannot generate the original Concrete bitmap math fonts. This documented font fallback affects only the standalone wrapper. The imported body uses the thesis's existing fonts and Biber configuration. No font files or compiler caches are distributed.

The actual local build used the following portable command, with the engine already installed and its standard resources cached:

```sh
mkdir -p build
SOURCE_DATE_EPOCH=1792454400 tectonic -X compile main.tex \
  --keep-logs --keep-intermediates --outdir build
cp build/main.pdf Appendix_B.pdf
```

`SOURCE_DATE_EPOCH` fixes the build timestamp at 2026-10-20 00:00:00 UTC for the reproducibility check. Local verification added `--only-cached` and selected a private compiler cache; neither is a source dependency. The pdfLaTeX/Overleaf build was not executed locally, so its exact pagination is not certified. Nonblocking local warnings concern the BibTeX compatibility backend, UTF-8 input under XeTeX, Concrete bold-shape substitution, and page-height adjustments. The actual twelve-page PDF has been visually checked.

To rebuild only the displayed tables, run `python3 tables/build_regional_table.py` and `python3 tables/build_directional_tables.py`. To replay the new statistical extension with NumPy, pandas and SciPy installed, run `python3 directional_extension_20261020/scripts/directional_inference.py`. This uses included accepted metadata and feature tables and small method copies, not recordings. Its deterministic contract tests are `python3 directional_extension_20261020/tests/test_directional_inference.py`; waveform contracts are `python3 directional_extension_20261020/scripts/test_directional_feature_contracts.py`. Array-derived features are supplied as CSVs; re-extracting them separately requires the read-only full-rate processed arrays in the original workspace and is unnecessary for this statistical replay.

## Import into the existing thesis

Extract `Appendix_B_LaTeX_bundle.zip` and copy its **entire `appendix_b_delivery/` directory intact** into the thesis root, alongside the existing `main.tex` and `chapters/`. Use the extracted delivery directory rather than the larger local workspace directory containing temporary compiler files. No figure paths need to be rewritten. The two proposed insertions are provided in `integration.patch`; the patch is a reviewable proposal and has not been applied to the original thesis.

1. In the thesis `main.tex`, directly after its existing four `\addbibresource` declarations (last one is `chapters/ch2_presupervisor/chapter2_additional_references.bib`, supplied source line 184), add only:

   ```tex
   \addbibresource{appendix_b_delivery/appendix_b_additions.bib}
   ```

   This registers `abubakar2026thesis`, `holm1979` and `ernst2004`. **Do not add `appendix_b_references.bib` to the thesis:** it supplies the already registered `kiani2026`, `efron1979` and `benjamini1995` entries only for the standalone build, and would duplicate them in the thesis.

2. In `chapters/appendix.tex`, immediately after `\input{chapters/appendixA_neuroglia}` (supplied source line 4), inside the existing `appendices` environment, add:

   ```tex
   \input{appendix_b_delivery/appendix_b}
   ```

   Remove the two obsolete placeholder comments about adding Appendix B. Do not introduce a second `\appendix`, a second `appendices` environment, or a chapter-counter reset. Appendix A remains unchanged and the next chapter becomes B.

Build the thesis using its existing pdfLaTeX/Biber workflow and two final pdfLaTeX passes. The thesis body uses its real labels for Section 1.2.4, Figure 1.6, Chapter 2, Eqs. (2.25)/(2.27), the closing discussion, and Appendix A/Figure A.1. Existing global packages cover the appendix requirements. Existing thesis bibliography placement before the appendices can remain; Biber sees appendix citations on a complete build.

The new Chapter3 cross-reference uses exactly the author-supplied labels `ch3:tissue` and `tab:ch3-tissue`. Those labels were not in the older thesis copy available here and must exist in the updated Chapter3 on integration. The standalone fallback reads “Section3.4 and Table3.2 of the thesis”; it resolves without defining counterfeit thesis labels. No new bibliography key was added: the six supported keys remain `abubakar2026thesis`, `kiani2026`, `efron1979`, `ernst2004`, `holm1979`, and `benjamini1995`.

## Contents and provenance

- `appendix_b.tex`: thesis-ready chapter body, no preamble or document environment.
- `main.tex`: standalone wrapper, with readable external-thesis references.
- `figures/figure_b1.pdf` and `.png`: vector figure and preview.
- `tables/sustained_results.tex` and `paired_regional_results.tex`: original sustained condition and paired regional tables; numerical contents unchanged. Only the latter caption adds the requested t₁/ₑ-versus-τ clarification.
- `tables/regional_components.csv/.tex` and `state_contrasts.csv/.tex`: new TablesB.3/B.4, formatted by `tables/build_directional_tables.py` without re-estimation.
- `directional_extension_20261020/`: new statistical comparisons, trial-feature exports, scripts, small replay inputs, synthetic tests, methods and independent reviews. No raw/full-rate recording arrays or environment are included.
- `appendix_b_additions.bib`: three verified entries absent from the active thesis bibliography.
- `appendix_b_references.bib`: three existing entries copied for standalone use only.
- `source_map.md`: compact author-only map from text, numerical claims and figure to evidence.
- `figure_source/`: copied plot inputs, export/validation scripts and checks; no new feature estimation.
- `Appendix_B.pdf`: actual compiled standalone appendix.
- `build.log` and `validation.json`: build, visual and clean-extraction evidence.
- `working/`: selected compact numerical/source/label notes. These are not reader-facing text and are not imported during compilation. Original thesis excerpts, font files and compiler caches are excluded from the ZIP.

The reader-facing unit `u_K` equals source-table `hKU` exactly, with no numerical rescaling. It denotes a reconstructed potassium-response unit, not independently certified physical mM. Source condition `Epileptic` is written “pilocarpine”; contrast direction and animal identities are retained. The extension does not certify physical concentrations or a final whole-cohort GO.
