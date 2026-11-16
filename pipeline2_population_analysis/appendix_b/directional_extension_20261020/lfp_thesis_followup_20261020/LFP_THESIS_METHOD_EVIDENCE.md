# Read-only follow-up: LFP integration in Kabeer Abubakar's thesis

## Finding

The thesis **does describe the main historical LFP integration method**. The previous availability note was too broad if interpreted as saying that the integration procedure itself was unknown. The remaining gaps concern the exact numerical windows, component-detection rules and their correspondence to each `PopSpike` call, rather than the existence or scientific purpose of the method.

The supplied thesis was searched in full (262 PDF pages), and the complete relevant methods/results pages were read. PDF page 91, printed page 72, was also visually inspected. No recording, waveform analysis, statistical analysis or existing delivery file was changed.

## Exact locations and operational information

| Location | What the thesis establishes | What it does not establish |
|---|---|---|
| PDF 80 / printed 61, Section 3.5.1 | LFPs were recorded simultaneously with the K-dependent potential using PatchMaster. The recording electrode is described as CA1 stratum oriens toward stratum pyramidale. Amplification is described as 1,000, low-pass 3 kHz, DC mode. Stimulation was set to 60–70% of maximal single-pulse amplitude, two trials per protocol, with intertrain stability monitoring and discard after a decrease exceeding 20%. | Per-pulse integration boundaries, `PopSpike` parameter meanings and explicit five-second adaptation bins. These stated acquisition details must not automatically be substituted for recording-specific headers. |
| PDF 81–82 / printed 62–63, Figure 3.1 | The single-pulse response contains a field postsynaptic potential, termed PSP, and a superimposed population spike, PS. Insets compare onset, middle and termination of the 30-s train. | Insets are illustrative; they are not a defined five-second-bin estimator. |
| PDF 87 / printed 68, Section 3.8 | Igor Pro was used for electrophysiology processing and LFP integrals; Excel was used to relate potassium dynamics and network activity before statistical evaluation. | No numerical integration/blanking limits or custom-function definition appears here. |
| PDF 89 / printed 70, Section 4.1.1 | PSP represents synaptic input; PS represents neuronal output. One DH and one VH slice per animal are described. | These component amplitudes do not define the train integral. |
| **PDF 91 / printed 72, Section 4.1.1** | **Each evoked response is isolated, its baseline is shifted to zero, PSP and PS components are identified, and the negative-going PS component is inverted about its onset point. The resulting response is integrated per pulse and those integrals are summed over the train. The method cites Ivanov et al. (2011).** | Exact baseline duration, beginning/end of integration, PS onset/end detection, treatment of multiple spikes and all `PopSpike` arguments are not supplied numerically. No first-five-second normalization is defined. |
| PDF 109 / printed 90, Table 4.1 | Historical Control regional train-integral comparisons are tabulated in (10^{-3}\mathrm{V\,s}), using estimation statistics plus Mann–Whitney tests. | The table does not recover per-trial values, biological identities or the current paired 45-animal analysis. It cannot establish numerical equivalence from a nonsignificant comparison. |
| PDF 172–175 / printed 95–98, Section 4.4.1 and Figures 4.10–4.11 | The pilocarpine results distinguish PSP and PS amplitudes from train LFP integrals. PDF 174 / printed 97 refers to 10-Hz, 30-s train integrals. | No additional per-pulse numerical recipe is given. |
| PDF 205 / printed 128, Table 4.5 | Historical pilocarpine regional train-integral comparisons are tabulated. | They are not current animal-paired contrasts or five-second-bin adaptation estimates. |
| PDF 218 / printed 141, Section 5.5 | The discussion reiterates intensity adjustment to 60–70% of maximal response. | Standardized relative stimulation and nonsignificance do not by themselves prove equal physical potassium release. |

Short verified quotations from printed page 72 identify the critical distinction: the PS was “inverted about its onset point (rather than about the baseline)” and “The sum of all integrals gave us the total integral”. This is **not** the integral of the raw absolute voltage over the entire train.

The full-text search found no `PopSpike` definition or call, explicit stimulation-artifact blanking interval, five-second LFP binning/normalization method, or operational fEPSP-slope definition. The reported single-pulse comparisons use **PSP amplitude** and **PS amplitude**; neither is a substitute for the train integral. No inference is made that a fEPSP-slope analysis was absent from every original experimental file—only that it is not the method defined by these relevant thesis passages.

## Clarification from the cited primary method

Ivanov, A., Mukhtarov, M., Bregestovski, P., and Zilberter, Y. (2011). *Lactate Effectively Covers Energy Demands during Neuronal Network Activity in Neonatal Hippocampal Slices*. Frontiers in Neuroenergetics 3:2. DOI: [10.3389/fnene.2011.00002](https://www.frontiersin.org/journals/neuroenergetics/articles/10.3389/fnene.2011.00002/full).

The publisher's full article was checked. Its “Calculating LFP integrals” subsection and Figure 1 caption confirm pulse separation, baseline zeroing, selection of the integrated response and inversion of the population-spike portions. The caption states that “the stimulation artifact and antidromic response were excluded”. Thus artifact and antidromic exclusion are supported methodological requirements. The text does not provide numerical cutoffs or identify the `PopSpike` arguments, and that study's experimental preparation must not be treated as the present acquisition configuration.

## Comparison with the existing experimental records

The already exported `lfp_zt3_integral_history_calls.csv` contains 62 10-Hz/30-s `PopSpike` calls, including alternative stimulation strengths and other candidates, not 62 independent accepted trials. For Control 231003, the primary VH repeats appear at history lines 180–181 and DH repeats at lines 192–193 as:

```text
PopSpike("VH_10Hz30_1_lfp",300025,300,450,10,1)
PopSpike("VH_10Hz30_2_lfp",300025,300,450,10,1)
PopSpike("DH_10Hz30_1_lfp",300025,300,450,10,1)
PopSpike("DH_10Hz30_2_lfp",300025,300,450,10,1)
```

Across the existing call inventory there are 14 distinct numeric-argument tuples. Values such as 280, 350, 400, 450, 500 and 550 occur in the third numeric argument, while the first numeric argument also changes. Their biological or temporal meanings must not be assigned by guessing from these values. Neither the thesis nor the cited paper defines the custom-function signature.

The 118 integral-wave candidates previously located include both `PSP integral` and full `integral` arrays. The thesis now identifies the intended overall measure as combined PSP/PS activity, but selecting an individual historical array still requires matching its actual processing and pulse identity. The raw-DAT `LFPTrainAbsoluteIntegral_Vs` remains a different calculation: it integrates absolute baseline-centered voltage without the component inversion and artifact/antidromic exclusion defined above.

## Concrete next check before any external question

The local inventory already contains **eight standard Control 231003 arrays**: one 300-element `PSP integral` array and one 300-element full `integral` array for each DH/VH repeat 1/2. Their exact names and dimensions are copied to `231003_existing_standard_integral_candidates.csv`. Their data-unit field is blank in the existing inventory, so the physical unit still needs to be traced rather than fabricated. The standard-call history lines above identify the intended four recordings. The 50A/210A VH and 100A/320A DH variants are different stimulation strengths and must remain separate.

The smallest next validation is to read these existing standard arrays and their axis/notes/history, establish that their 300 ordered values correspond to the 300 known stimulus pulses, identify which array carries the combined PSP/inverted-PS measurement, and recover its units. Their sums can be checked against the corresponding historical displayed totals or matched experimental workbook measurements without fitting gains. Where preserved transformed responses or intermediate boundaries exist, a few matched pulses near the start, middle and end of each train can check the documented baseline, artifact/antidromic exclusion and inversion procedure. This is a targeted validation of existing measurements, not a requirement to rebuild the full electrophysiology analysis.

**The missing procedure is not an absolute prerequisite if these local measurements and their meaning can be established from the existing records.** An external question is needed only for a specific ambiguity that remains after that check: for example, the actual `PopSpike` argument meaning or integration/PS boundary for an identified pulse. At that point the function/version, exact implemented boundary rule, or an export of the already transformed response could resolve it. There is no need to ask again for the conceptual recipe: combined PSP plus inverted PS is now documented.

Once the historical per-pulse measurements and their order are established, the requested five-second summaries can be transparently defined from the 50 pulses in each 10-Hz bin and normalized to the first bin, without recalibrating potassium or treating it as the historical thesis's already performed analysis. The supplied thesis does not itself specify that adaptation summary. No new per-pulse extraction, validation or inference was executed in this read-only follow-up.

The previous PDF, ZIP, feature outputs and availability report remain unmodified. This note narrows and corrects the evidence assessment; it does not introduce new LFP measurements.
