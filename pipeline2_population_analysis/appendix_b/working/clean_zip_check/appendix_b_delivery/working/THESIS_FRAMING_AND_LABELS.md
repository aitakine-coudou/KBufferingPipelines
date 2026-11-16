# Thesis framing and integration notes — author only

Prepared 2026-10-20 by read-only inspection of the supplied thesis source and current 348-page PDF. This note supports Appendix B writing; it is not a new scientific analysis, a revision of the thesis originals, or a physical calibration certification. No original source or scientific output was changed.

## Active source and integration mechanics

The active introduction is `chapters/intro_claude_v3.tex`, selected at `main.tex:279`; the active Chapter 2 is `chapters/ch2_presupervisor/chap2_presupervisor_input.tex`, selected at `main.tex:289`. Legacy introduction/Chapter 2 files should not be used as the current text. The Chapter 2 entrypoint groups its local macros and loads the extended potassium results/methods and closing discussion.

`main.tex:13–16` uses the standard `report` class, 12 pt, two-sided. Its A4 geometry (`19–29`) has 30-mm margins and a 6-mm binding offset (approximately 144-mm text width); line spread is 1. The chapter display name is changed to “Section” (`35–37`). Fonts use T1 encoding and `concmath` (`48–52`), not a Times/fontspec setup. `babel` loads English then French (`47`); the appendix names are explicitly French. Existing tools include `amsmath`, `amssymb`, `bm`, `graphicx`, caption/subcaption, booktabs, longtable, tabularx, float, needspace and enumitem. The project uses the older `SIunits` package (`58`), so do not assume `siunitx` commands exist. Chapter 2's `KSection`/figure helpers are locally scoped and are not Appendix B dependencies.

The global bibliography is `biblatex` with **Biber**, author–year style and `natbib=true` (`160–177`). Four active resources appear at `181–184`: `My_Library4_cleaned_active.bib`, `intro_1-4_addendum.bib`, `chapters/article1_references.bib`, and `chapters/ch2_presupervisor/chapter2_additional_references.bib`. `\printbibliography` is at `main.tex:302`, before `\input{chapters/appendix}` (`305`). Appendix citations can still enter that bibliography after a complete LaTeX/Biber build; any new resource must be registered in the preamble, not inside the importable body.

**Exact insertion point:** `chapters/appendix.tex:4` currently inputs Appendix A, inside `\begin{appendices}` (`3`) and `\end{appendices}` (`7`). Add `\input{chapters/appendixB_tissue}` immediately after line 4, replacing the explanatory placeholder at lines 5–6. The importable B body should begin with its own `\chapter`, without another `\appendix`, `appendices` environment or chapter-counter reset. This naturally gives B.1 sections/equations/figures. A standalone wrapper can use `\appendix\setcounter{chapter}{1}` before loading B. External thesis references need readable standalone substitutes or an external-reference mechanism; unresolved `??` are not acceptable.

## Verified anchors, labels and signs

PDF page means the file's one-based page number; printed page is the thesis footer number.

| Anchor | Exact source label | Current PDF | Source location |
|---|---|---|---|
| §1.2.4, functional buffering | `sec:functional-buffering` | PDF 44, printed 15 | `chapters/intro_claude_v3.tex:367` |
| Fig. 1.6, synthetic EF schematic | `fig:effective-buffering` | PDF 45, printed 16 | same file, `379` |
| Extended potassium analysis, §2.7 | `ch2:extra` | Chapter 2 extended analysis | `chapters/ch2_presupervisor/extra_opening.tex:2` |
| EF, Eq. 2.25 | **`ch2k:EF`** (case-sensitive) | PDF 182, printed 153 | `extra_results_full.tex:116` |
| Prescribed input/exchange, Eq. 2.26 | `ch2k:inputeq` | PDF 182–183 | same file, `125` |
| Reference recovery/vulnerability, Eq. 2.27 | `ch2k:resilience` | PDF 189, printed 160 | same file, `175` |
| Closing discussion, §2.8 | `ch2:closing-discussion` | PDF 203–210, printed 174–181 | `chapter2_discussion_conclusion.tex:1` |
| Appendix A | `app:ngu` (legacy alias `ch:ngu`) | PDF 335–348, printed 306–319 | `chapters/appendixA_neuroglia.tex:18–19` |
| A's three-pipeline schematic, Fig. A.1 | `fig:appA-arc` | PDF 336, printed 307 | same file, `42` |
| A's outlook / summary | `appA:outlook` / `appA:summary` | PDF 347–348, printed 318–319 | same file, `278` / `300` |

The verified EF equation is

\[
R=0.5A/T_\uparrow,\qquad C=0.5A/T_\downarrow,\qquad
EF=R/C=T_\downarrow/T_\uparrow,\qquad \phi=\log EF.
\]

The intervals are rising 25–75% and falling 75–25%. High EF means rapid accumulation relative to disappearance; neither the source nor current PDF treats it as energetic efficiency, an intrinsic uptake constant, or a scalar health ranking. The amplitude cancellation does not establish invariance to nonlinear sensor transformations or to input timing.

Eq. 2.27 has the sign

\[
e=\widehat{\log t_{1/e}}_{\rm reference}-\log t_{1/e},\qquad
v=-\operatorname{slope}(e,\log A_{\rm rel}).
\]

Positive `e` means faster recovery than the reference; positive `v` means deteriorating recovery balance as amplitude increases. Chapter 2 fits its reference to **CONTROL models**, holding out the tested model and flagging amplitude extrapolation. The tissue reference is a separate experimental-Control construction; it must not be described as derived from simulated controls.

## What is already computed, and what remains future work

Chapter 2 already computes potassium transients, EF and log(EF), input-timing dependence at fixed model parameters, recruitment-versus-held recruitment, persistent perturbation responses, restoration trajectories, load slopes, model-reference recovery/vulnerability, and time-of-day state comparisons. Its coupling-only mapping from ZT3 to the other states was tested and did not reproduce the required direction; it should not be presented as an untried idea. These are fixed-model/finite-ensemble simulations, not animal-level estimates. The four joint K examples and the 20-model whole-cell panel have distinct selection scopes.

Appendix A already contains a minimal coupled neuron–astrocyte proof of concept, evoked and spontaneous regimes, local-versus-distal exchange examples, and finite-window compensation searches. Its parameter sweeps can choose different recruitment settings across reservoir loads; they do not prove that one fixed configuration is robust across all loads. A resting classification over 150 s is not unlimited stability. Appendix A explicitly remains uncalibrated and is not fitted to neuronal recordings.

Future work is the **quantitative mapping of experimental observations to model predictions**, independently constrained neuronal drive, and tests with coupled neuronal–astrocyte models. Tissue EF similarity alone cannot identify uptake versus redistribution, prove mechanistic degeneracy, or constrain all omitted pumps, transporters, volumes and spatial gradients. The thesis's membrane-response degeneracy argument uses model currents/fluxes and parameter ensembles; do not transfer that proof to similar tissue waveform descriptors.

## Measurement and wording cautions for Appendix B

- Use reader-facing `u_K` as an explicit alias for the accepted historical potassium-output unit, `hKU`. It is neither physical mM nor a dimensionless or peak-normalized quantity. Reproducing an applied transformation does not independently establish physical concentration or absolute resting K.
- The user-proposed shorthand `A=max s(t)` is not the accepted tissue implementation. The accepted peak is a **local median over a 0.30-s window around the argmax**, searched from stimulation onset through offset + 15 s, with a maximum-value fallback if that median is nonpositive. Describe the actual estimator; do not replace it while writing.
- Chapter 2's model baseline is the mean of the final 5 s of preparation; its secondary tau is a log-linear decay fit. The accepted tissue recipe has its own pre-stimulus baseline/drift handling and nonlinear tau fit. The common phenotype definitions do not mean that an identical cross-scale observation operator has already been validated. Keep direct `t_{1/e}` crossing separate from fitted tau.
- Chapter 2's methods list all five recorded stimulation protocols, including 100 Hz. That recording inventory does not make 100 Hz a primary Appendix B protocol. Equal-100-pulse analysis is 2.5 Hz/40 s, 5 Hz/20 s and 10 Hz/10 s; 10 Hz/30 s is a separate sustained, 300-pulse challenge. Prescribed model reservoir amplitudes are not experimentally matched pulse counts or neuronal K loads.
- Introduction §1.2.4 says tissue descriptors are computed from K **and field-potential** recordings; its drive discussion states what comparable neural responses would require. The accepted population analysis does not establish matched neuronal drive. Avoid wording that turns this planned/conditional comparison into an executed control.

## Source/PDF agreement and existing nonblocking issues

The requested introduction, Eq. 2.25, Eq. 2.27, Chapter 2 discussion and Appendix A passages agree between active source and the supplied current PDF; no material formula/sign discrepancy was found. PDF pages 44–47, 182–183, 189–190, 203–210 and 335–348 were inspected as text. The PDF metadata reports pdfTeX/TeX Live 2026 and creation/modification at 2026-10-19 19:28:43 UTC.

Two original-thesis issues should remain author notes rather than silently patched dependencies of B:

1. Appendix A's additional bibliography file `chapters/appendixA_references.bib` is not in the four active resources. The current PDF visibly prints unresolved raw keys, including `oleary2014`, `alonso2020`, `alonso2019`, `oleary2016`, `rabuffo2026`, `sanzleon2013`, `jirsa2017` and `hengen2024`. B must use verified registered entries or a self-contained supplied resource and compile without inheriting undefined citations.
2. The Chapter 2 closing discussion refers to a “Chapter 3,” while no Chapter 3 is active in `main.tex`. Appendix B should refer to the actual Appendix A coupled-model extension or the stated future work rather than affirming an active Chapter 3. Existing duplicate aliases for the Kiani paper also merit care: do not introduce a second citation identity for the same work.

## Evidence identity

SHA-256 of inspected originals (all preserved):

| File | SHA-256 |
|---|---|
| `context/THESIS_OVERLEAF_UNDER_50MB.pdf` | `3632cd5d887558e47e1d35f0151868e5c78bc405b9a73049ee5ab9893b9db3b8` |
| `main.tex` | `0430e5e6e5a98f39bd7c0d27be02330c87b604d94394828032bec8c4f0f019bf` |
| `chapters/appendix.tex` | `8e2120958c3e8b152f3bb211b1c083d60d3ca002fdd2180e83e6565e690b061f` |
| `chapters/intro_claude_v3.tex` | `444bb6e3c2d6fbef476738480fdccf23903f7f167ee76d97892a1d743bc77917` |
| `chapters/ch2_presupervisor/extra_results_full.tex` | `fd94272929178928f1af1177b4f3806c41400c071979cf34a15e9e45adb22685` |
| `chapters/ch2_presupervisor/extra_methods_full.tex` | `e463501a1699cd68c6bbf73cbe0d247c8a0ff7d385479c1d483bcef8b1ce1077` |
| `chapters/ch2_presupervisor/chapter2_discussion_conclusion.tex` | `0278b908b5ebd788778f7a01673536130beb21f38659c4f97142ed92e1a5c267` |
| `chapters/appendixA_neuroglia.tex` | `e3d0617b5966b531c71db689b4a6d8af50791aae29abc09f5497154d3c9eb880` |

Paths in this table other than the PDF are relative to `appendix_b_delivery/working/thesis_source_reference/`.
