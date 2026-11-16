# Introduction audit: what changed and what is left to check

## 00. This round (14 October): your argument written into the introduction

**Edits in `intro.tex`:**
- **Effective buffering = balance.** Preamble, 1.2.4, Summary and Fig. 1.1 now use your definition: effective buffering is the degree to which clearance keeps pace with accumulation for a given load. The earlier wording "capture and clearance both adequate" is gone everywhere.
- **1.2.4 Capture** = local containment supported by the network: electrical support (Ma 2016) and metabolic support (Rouach 2008), with redistribution by coupled astrocytes away from the source. Herreras & Makarova 2020 is cited for the rim geometry in spreading depolarization; its extension to physiological loads is stated as a working hypothesis.
- **1.3.5 "Physiological reference: activity patterns as outcomes"** (rewritten).
  - Bursts and oscillations are treated as functional readouts.
  - Two kinds of control are distinguished:
    - set point: Cui 2018, Wang 2012 Bergmann glia, Wang 2012 Sci Signal;
    - kinetics: Tyurikova 2025, Oudart 2023 (new bib entry), Barbay 2023, Bellot-Saez 2018.
  - "Allosteric" is replaced by "state-dependent gain control".
  - Network mechanisms are covered by Chever 2016, Dossi 2024 (incl. in vivo delta–theta) and Amzica 2002.
  - Pathology is defined as the failure to sustain a physiological pattern when an astrocytic mechanism is altered.
- **1.4.2 and Objective 1.** The model is described as a single-site mean-field (effective-medium) reduction of a coupled network, and its correspondence with the Ma 2016 network model is examined in Chapter 2. The recruitment function is read as a closure for the extent of the network a load engages. Table 1.5 is updated to match.
- **1.4.4 causal chain (new paragraph + new Fig. 1.9 `fig:causal-chain`).** The chain runs configuration → membrane response (link 1) → K⁺ transient (link 2) → firing pattern (link 3) → distance to transitions (link 4), and the text says where each link is tested. Degeneracy concerns links 1–2.
- **Objective 5:** [K⁺]o was recorded at population level (CA1 stratum radiatum, Schaffer-collateral stimulation), not at the patched astrocytes. Model descriptors are therefore predictions; the comparison needs a neuronal-release input and is left to a later article.
- **Provenance:** pilocarpine data credited to K. Abubakar (unpublished); the Chapter 2 recordings (N. Kiani) are left for the Chapter 2 Methods. Bojovic 2025 is described as ex vivo. Kiani 2026 is cited as Glia.
- **Sufficiency wording:** "which share of the transformation an astrocytic change can account for when the neuronal input is held fixed". "Subtract" is no longer used.

**Your decisions recorded:** length kept; §1.2.4 kept in full; the "conflicting concepts" point withdrawn.

**Written pieces for other chapters:** `synthesis_pieces.pdf`/`.tex` contains 10 pieces, each with a target location. Points checked against full texts while writing them:
- **Ma 2016:**
  - about 11 nearest neighbours;
  - s sets the rate of the [K⁺]e return and n the level reached;
  - saturation beyond about 11 neighbours;
  - K⁺ puff: about 4 mV measured vs 43 mV GHK.
- **Equal-dose EF values** come from the input-timing report.
- **12-window design** follows your description.

The open [CHECK] items are listed at the top of that file.

## 0. Final read (this version): what was fixed, what is still open

An independent read of the whole introduction was done against the supervisor's comments and the claim-discipline rules, with the most important papers checked in full text (your Drive, bioRxiv, publisher pages). The full report is `intro_independent_review.md`; its line numbers refer to the version before these fixes.

**Fixed in `intro.tex`:**
- **Dossi 2024** was cited as astroglial networks "stabilizing" activity; the paper shows they *strengthen* population bursts (connexin-deficient mice: shorter, more frequent bursts, milder evoked seizures). Text rewritten; the .bib entry (wrong title, authors, issue) replaced.
- **Kiani 2026** contains no pilocarpine animals; the pilocarpine recordings are now described as unpublished data from the same lab. The DH/VH description now gives what the paper reports: Ba²⁺-sensitive current lower in VH at all ZTs; coupling higher in VH at ZT3 only; [K⁺]o transients ~2× larger and peaking earlier in VH, decay not robustly different; LFP integral matched.
- **Wallraff 2006**: decay slowed at all stimulation intensities; peak larger only at maximal stimulation. Corrected in 1.2.2, Table 1.3, 1.3.4, 1.3.5 and Requirement 2 (load dependence holds for the peak effect, not the decay effect).
- **Bojovic 2025** is a cortical-slice study (was placed under "in vivo"); now also cited for partial compensation after genetic uncoupling. Full author list added to the .bib.
- **Small [K⁺]o rises**: no longer said to be cleared by neuronal pumps and diffusion alone (contradicted Chever 2010).
- **Larsen 2014** (stimulus-evoked, not "K⁺ delivery"; "dominated" removed), **D'Ambrosio 2002** (3-Hz antidromic stimulation, not "high-frequency"; pumps not separated), **Sibille 2015** (model result no longer used as tissue evidence), **Stoica 2017** (culture artefact removed as evidence of variability), **Rue 2022** (seasonal covariation), **Bellot-Saez 2021** ("pump activity" removed).
- **Effective buffering** now has one definition everywhere: *superseded on 14 October by your balance definition (see Section 00)*. EF is "the effective-buffering metric of Appendix B".
- **Hypothesis** no longer names the NKA as a varied mechanism (the model cannot vary it); preamble questions now match what the thesis answers.
- **Classical vs. thesis partition**: one sentence now states how "local uptake / spatial buffering" differs from the classical "net uptake / spatial buffering" split.
- **MFA** off-target action stated (KCNQ2/3 opener; Peretz 2005, added to addendum); Objective 2 says the three conditions are independent groups of cells.
- Bibliography: `olypher2006` → `olypher2010` (Olypher & Prinz 2010, J Comput Neurosci — the old entry had the wrong journal and an extra author), `ezzati2025` now includes Depannemaecker, `rue2021` duplicate dropped (cite `alonso2023`), `somjen1979` journal, `bedner2023` Steinhäuser.
- Repetitions removed (continuum paragraph in 1.2.3, Bergmann/metabolic duplicates, 1.3 opener, survey restatement); agentive wording fixed; paragraph headings unified; editorial comments removed from the .tex.

**Still open — your decision (supervisor risk):** *(items 1–2 decided on 14 October: kept as they are)*
1. **Length**: main text ≈ 10,700 words (+ captions/tables). The reviewer suggests 5,000–6,000. Biggest savings: §1.3.5 (pathology/therapy, ~1,100 words; Bernard C40), §1.4 survey prose (~1,200 words duplicating Table 1.5; C49), §1.2.3 (C22/C26), §1.1.1 textbook material.
2. **§1.2.4 still presents your own framework** (EF, robustness/resilience/vulnerability, matching criteria). You asked to keep it; Bernard's C31/C47 say framework = result. It is now explicitly labelled a proposal; the alternative is a ~150-word version with the metrics moved to Appendix B.
3. **Gap → question → hypothesis → objectives** are spread over 1.3.4, 1.4.4 and the preamble; a final short section "1.5 Gap, hypothesis and objectives" would sharpen the funnel.

**Facts you supplied (14 October) — done:**
- Chapter 2 recordings: by N. Kiani. The details (species, sublayer, temperature, ZT, n) belong in the Chapter 2 Methods.
- Pilocarpine data: by K. Abubakar.
- [K⁺]o was a population recording, so Objective 5 now says that the model descriptors are predictions.

**Still open:**
- `beckner2020` entry is incomplete ("and others", no volume/pages) — re-import from DOI.

## 1. Supervisor comments and how the revision answers them

| Comment (first draft) | Where | What the revision does |
|---|---|---|
| "already said / repetition / merge" (C0, C7, C9, C10, C15–C17, C20, C23, C24, C30, C33, C48) | 1.1–1.3 | Each fact now appears once; later sections refer back (e.g. Breithausen 2020 detailed only in 1.2.2, Chever 2010 only in 1.2.1, Bergmann glia only in 1.2.3). |
| "activate implies a will" (C1) | 1.1.2 | Non-agentive wording ("NKA activity increases as Na+ accumulates"). |
| "[K+]o is a shared variable does not mean anything" (C2) | 1.1.2 | Replaced by a concrete statement: K+ released by one neuron changes [K+]o around its neighbours. |
| "which are?" (C8) | 1.2 intro | The molecular machinery of each mode is named. |
| "too much detail you do not use later" (C11, C12) | 1.2.1 | NKA isoform detail moved into Table 1.2; the dose-by-dose DcB/ouabain text is removed. |
| "references on ECS geometry?" (C18) | 1.2.2 | Dietzel 1980; Larsen & MacAulay 2017; Walch 2020. |
| "does not mean anything" (C19) | 1.2.2 | Sentence on swelling "impeding gap junctions" removed. |
| "move and fuse up" (C21) | 1.2 intro | The local/spatial distinction and the continuum view are stated once, at the start of 1.2. |
| "way too long and detailed since you are not working on this" (C22, C26) | 1.2.3 | Gap-junction regulation and neuromodulation reduced to one paragraph each; the text says why they matter for the model's effective parameters. |
| GABA-B paper (C25) | 1.2.3 | The unsupported GABA-B/Kir claim is removed. |
| "circadian and sleep are different processes" (C27) | 1.2.3 | Separate paragraphs, plus a note that time-of-day sampling does not by itself separate them. |
| "universal declaration on astrocyte rights?" (C28) | 1.2.3 | Heading is now "Regional astrocyte phenotypes". |
| "Nari's paper!" (C29) | 1.2.3, 1.3.4 | Kiani et al. 2026 cited for DH/VH and day–night differences. |
| "heuristic framework is a result, not intro" (C31) | 1.2.4 | Capture, clearance and effective buffering are kept as a *conceptual proposal of the thesis*, without equations. The text says explicitly that they are a proposal, not an established classification. Tissue values are in Appendix B; model values are in the extended results of Chapter 2. |
| "no separation, it is a continuum" (C32) | 1.2, 1.2.3 | Local uptake and spatial buffering presented as a continuum coupled through the membrane potential. |
| "degeneracy too long, not related" (C34, C40, C44) | 1.3 | Organized around one question: whether astrocytes show degeneracy comparable to neurons. |
| "manifold appears from nowhere" (C42) | 1.3.3 | "Solution space", defined on first use. |
| "computational section too long" (C49) | 1.4 | One section; the models are classified in Table 1.5; model details are left to Chapter 2. |

## 2. Effective buffering (Section 1.2.4) and where it connects

How it is set up: three layers, with only the first two in the thesis.

1. **Tissue level (Appendix B).** Your population analysis of the K+ and LFP recordings: EF, robustness, resilience, vulnerability; DH/VH × Control/Pilocarpine × ZT3/ZT8/ZT15.
2. **Cell level (Chapter 2 extension).** The model computes the same descriptors for its predicted [K+]o, with the non-astrocytic factors held fixed.
3. **Tissue-prediction test (second article).** The quantitative comparison of 1 and 2. The intro says this is "the subject of a subsequent article".

What 1.2.4 defines (conceptually, no equations):

- **Capture**: removal that limits the rise. It shows in the rising phase, the peak, and any decline during the load.
- **Clearance and release**: decay (1/e), residual offset, undershoot. Release from an astrocyte is not removal from the recorded ECS.
- **Effective buffering**: the conjunctive outcome. It is a property of the tissue, not of astrocytes alone (neuronal NKA and ECS diffusion count too).
- **EF**: the ratio of the accumulation rate (rise) to the clearance rate (decay); equal to DecayTime/RiseTime over the same amplitude band. It is a **balance metric, not a quality score**: high EF = accumulation fast relative to clearance. Do **not** use the sentence I suggested earlier ("a larger EF means less efficient buffering").
- **Robustness**: stability of EF with load. **Resilience**: recovery faster or slower than the healthy reference predicts for the same K+ burden. **Vulnerability**: deterioration of resilience with load.
- **Baseline phenotype** (descriptors at one load) vs **reserve phenotype** (their load dependence).
- **Limits**: input dependence (Chapter 2 timing report); net decline is not uptake; EF is invariant to time rescaling (read with absolute recovery times); within-region state comparisons need a matched evoked response (LFP integral, PS, PSP, power spectrum); ECS volume changes with state (Sriram 2024).

Where it is linked:

- **Preamble**: capture, clearance, "their balance, which we call effective buffering".
- **1.2.5 bridge**: the shared function is "the same membrane response, or the same effective buffering".
- **1.3.1**: the specified function can be the membrane response or the effective-buffering descriptors.
- **1.3.4**: the hypothesis is tested first on the membrane response. Configurations equivalent there "may nevertheless differ in their effective buffering, either at baseline or in their reserve".
- **1.3.5**: capture-limited vs clearance-limited bottlenecks. Pathology may keep the baseline phenotype but lose reserve. The "loss of function" reading is stated in the same terms.
- **1.4**: requirement 6 (compare parameterizations by the effective buffering of their predicted [K+]o). Objective 5 (EF, peak, clearance rate, recovery time and their load dependence; Appendix B; subsequent article). Structure paragraph (Appendix A = neuron–glia model; Appendix B = population analysis).
- **Summary**: points 1 and 4.

Suggested outline for the Chapter 2 extension (so it matches 1.2.4):

1. Compute the Appendix B descriptors on model-predicted [K+]o for the retained configurations: EF, peak, clearance rate, t(1/e), cumulative exposure, undershoot.
2. Sweep the load (amplitude/duration) to get robustness, resilience and vulnerability, i.e. the reserve phenotype. Report the input-timing dependence (timing report) as a caveat, not a result about tissue.
3. Degeneracy test: configurations equivalent in membrane response, and in baseline EF, may differ in reserve. This is the "same baseline phenotype, different reserve" result.
4. DH vs VH, and MFA / MFA+Ba2+: which descriptors move, and in which direction, when coupling or Kir is reduced at a fixed input.
5. State in one line that these are model predictions to be tested against the Appendix B phenotypes in the second article (trap T9: model output is not evidence about tissue).

## 2b. Figures (new in this version)

All figure files are in `figures/intro/` (PDF/PNG), with editable sources in `figures/intro/src/` (TikZ `.tex` and Python `.py`; run `python3 fig_*.py` or `pdflatex fig_*.tex` from `src/`). In the thesis preamble you need `graphicx`, plus `url` or `hyperref` for the license links in three captions. Each figure has a short caption for the list of figures.

| Fig. | Label | Section | Source | What to check |
|---|---|---|---|---|
| 1.1 | `fig:intro-overview` | Preamble | Original (TikZ) | Matches your final chapter/appendix plan |
| 1.2 | `fig:k-excitability` | 1.1.2 | Original, computed (Nernst + GHK; illustrative permeabilities); B = order of regimes in Depannemaecker 2022 | Ranges: ceiling ≈10–12 mM (Somjen 1979), spreading depolarization higher |
| 1.3 | `fig:buffering-modes` | 1.2 | **Ohno et al. 2021, Int J Mol Sci 22:10236, Fig. 1A — CC BY 4.0** (panel B and label removed) | Fine for a thesis with the credit line; it shows only Kir channels, which the caption says |
| 1.4 | `fig:syncytium` | 1.2.2 | Original (TikZ/circuitikz), concept after Ma et al. 2016 | — |
| 1.5 | `fig:load-dependence` | 1.2.2 | **Breithausen et al. 2020, Glia 68:918, Fig. 6c,d — CC BY 4.0** | Rat CA1 stratum radiatum, CBX, iontophoretic K⁺, <15 µm |
| 1.6 | `fig:effective-buffering` | 1.2.4 | Original (synthetic traces from a toy model; labelled "not data") | Definitions match Appendix B (EF = T_decay(75→25)/T_rise(25→75); robustness = log–log slope; resilience vs healthy reference) |
| 1.7 | `fig:degeneracy` | 1.3.1 | A: original (TikZ); **B: Stöber et al. 2023, Commun Biol 6:479, Fig. 1b — CC BY 4.0** (title removed) | — |
| 1.8 | `fig:solution-space` | 1.3.4 | Original (illustrative, not simulations); axes = Chapter 2 effective parameters (NKA not explicit) | If you prefer, replace B–D by real model traces from Chapter 2 |
| 1.9 | `fig:causal-chain` | 1.4.4 | Original (TikZ), new on 14 October | Where-tested boxes match your chapter/appendix plan |
| 1.10 | `fig:workflow` | 1.4.4 | Original (TikZ), from Chapter 2 pipeline | Objective numbers match 1.4.4 |

Not used: Kofuji & Newman 2004, Fig. 2 (classic two-mode diagram) — Elsevier copyright, itself reproduced from Orkand 1986; permission would be needed. Whitacre 2010, Fig. 3 (redundancy vs degeneracy) — the relevant panels are third-party material reproduced with permission from Whitacre & Bender 2010, so not covered by the CC BY license.

New bib entries (addendum): `ohno2021`, `hodgkin1949`.

## 3. NKCC1 and astrocytic swelling — what the sources support

- **Supported (cultured astrocytes, pathologically high [K+]o):**
  - furosemide-sensitive K+ accumulation (Walz & Hertz 1984, `walz1984b`);
  - NKCC1-mediated KCl uptake with swelling (Walz & Hertz 1988; Walz 1992);
  - Hertz et al. 2013 propose NKCC1-mediated uptake and swelling at elevated [K+]o (`hertz2013`, added to the addendum. Your `Hertz2012` entry has authors and a title that do not match this paper. Check the wording against the full text).
- **Not supported (acute hippocampal slices):**
  - activity-evoked swelling did not require NKCC1 (Larsen et al. 2014, as stated in Larsen & MacAulay 2017) or AQP4 (Toft-Bertelsen 2021);
  - swelling in elevated bath K+ depended on the NKA, not NKCC1 (Walch 2020).
- **Dossi 2024** concerns astroglial networks, KCNQ channels and the afterhyperpolarization. It contains no NKCC1 or swelling evidence, and neither does any other Dossi entry in the library.
- **Result in the text.** 1.2.1 and 1.2.2 now present both: NKCC1-linked swelling under large loads and in culture, and no NKCC1 requirement for activity-evoked swelling in slices.

## 4. Claims corrected because the cited source says something different

- **Kir4.1 "shapes the peak and fast early phase"** was stated as a general rule. D'Ambrosio 2002 (rat hippocampal slices) found that Ba2+ did **not** change the recovery rate; it raised baseline [K+]o and increased the undershoot. The revision reports each study with its preparation and protocol (1.2.1, Table 1.3).
- **The timescale table** (local uptake 10–200 ms, spatial buffering 0.5–5 s, …) had no condition-matched source and contradicted the continuum view. It is replaced by Table 1.3, which reports the phase of the transient and the condition under which each mechanism's contribution was detected.
- **NKCC1-driven swelling.** The old text stated NKCC1-driven swelling generally. It is now restricted to the conditions where it is documented (see Section 3 above).
- **paulson1978** (blood–brain barrier in neonatal seizures) was cited for K+ siphoning. It is replaced by paulson1987 (Paulson & Newman, *Science*).
- **baker2005** (TTX-resistant Na+ current in sensory neurons) was cited for resting potential and depolarization block. It is removed.
- **halassa2007** (a review of gliotransmission) was cited for "synaptic islands". It is removed.
- **larsen2014a** (Channels review) had been cited for the bumetanide/ouabain experiments, which are in **larsen2014** (*Glia*). Citations corrected.
- **larsen2016b** (isoform review) had been cited for glutamate-driven NKA activity, which is in **larsen2016** (*J Physiol*). Citations corrected.
- **"ephaptic"** wrongly described concentration-mediated coupling and is no longer used.
- **Seizures.** Elevated [K+]o is no longer described as sufficient for seizures (Bazzigaluppi 2017, in 1.3.5).

## 5. Bibliography entries that look auto-generated — NOT used in the revised intro

These entries have placeholder authors ("and others", "et al."), no venue, and/or titles that do not match the published papers. Some correspond to real papers with different titles; at least one (nguyen2023) I could not identify at all. Check them before citing them anywhere in the thesis:

gabriel1998, kivi2000, langer2009, karus2015, nielsen2025, ransom2000, jauch2002, pasler2007, vaillend2002, haglund1990, untiet2024, murakami2015, su2002, jayakumar2010, loescher2022, nguyen2023, hochman1995, hochman1999, margineanu2006, haj-Yasein2015, chen2023, wang2012b, siciliano2018, hastings2020, clinton2021, tan2017, wotton2020, kiyoshi2020, Hertz2012, lenart2004.

Missing keys that the old text cited: albantakis2024, duffy2004, rouach2000, szabó2017, takeda2014, kiani, wang2012bergmann (now in the addendum).

## 6. Files

- `intro.tex`: the full revised introduction. It needs `\usepackage{array}`, uses `\parencite`/`\textcite`, and adds `\label{sec:degeneracy}`.
- `intro_1-4_addendum.bib`: peretz2005, ohno2021, hodgkin1949, chen2000spatial, raue2009, gutenkunst2007, wang2012bergmann, wang2012signal, hertz2013, oudart2023.
- `synthesis_pieces.tex` / `.pdf`: the written pieces (arguments and clarifications) with target locations.
- `My_Library4_cleaned.bib`: your library with these fixes:
  - `{N/A}` fields removed;
  - placeholder authors rewritten as BibTeX `and others`;
  - the incorrect duplicate `powell2021` removed (Powell, Marder & Nusbaum 2021 kept);
  - `higashi2001` and `ezzati2025` given their published metadata;
  - journal added to `hodgkin1952` and `johnstone2010`.

  `lee2025` still has two conflicting entries; it is no longer cited in the introduction.

## 7. Still to verify by hand (also marked in comments in intro.tex)

1. ~~Rue et al. 2022, Fig. 6~~ — verified (full text); seasonal covariation now mentioned.
2. ~~Wallraff 2006 threshold~~ — verified; also corrected: decay was slower at all intensities, peak larger only at maximal stimulation.
3. ~~Halnes 2013~~ — verified (abstract lists exactly the four effects).
4. ~~Crambert 2000~~ — verified (apparent Na⁺ affinity α1 > α2 > α3).
5. **New metadata:** the higashi2001 and ezzati2025 entries (author list on bioRxiv), and the four DOIs in the addendum.
6. **Chapter 2 dataset:** species, CA1 sublayer and temperature now belong in the Chapter 2 Methods (your decision).
7. ~~Hertz et al. 2013~~ — verified and reworded: NKCC1 aids uptake above ~10 mM; NKCC1-mediated regulatory volume increase contributes to the undershoot.
8. **EF definition:** check that 1.2.4 (rise rate / clearance rate = DecayTime(75–25) / RiseTime(25–75)) matches the definition and name used in Appendix B and the Chapter 2 extension.
9. ~~Pilocarpine data (1.2.4)~~: credited to K. Abubakar (unpublished). Check the spelling of the surname against the bib (`Abubakar`).
10. **Appendix letters:** the intro assumes Appendix A = neuron–glia model (old Chapter 3) and Appendix B = K+ population analysis. Change the letters if the order is different.
