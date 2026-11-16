PIPELINE 1 / READING NOTE 01

# From plausible fits to falsifiable predictions

**A pedagogic map of Stages 3–3.3.8.** The aim is not to find a single “best astrocyte.” It is to ask whether different CONTROL-compatible model mechanisms can, under constrained interventions, reproduce the membrane-kinetic responses associated with DH and VH.

**Status of this report.** Stages 3–3.2 are documented completed analyses; the uploaded Stage-3.3.7 tables verify the realized 20-source panel and subsequent rescoring. You reported completing targeted time-series replays. Stage 3.3.8 is described here as the supplied final-search workflow: its new reachability/heavy-search results have not yet been provided.

## The central scientific question

Can one mechanistically meaningful intervention—or a declared, limited regional sensitivity variant—act on distinct baseline mechanisms and generate acceptable DH/VH perturbation responses across all six loading levels? This is stronger than independently fitting one CONTROL trace and one drug trace. [1, §§1, 2.10–2.16]

## What Stages 1–2 already supplied

The historical optimization supplied candidate parameters, not final acceptance evidence. Complete-data rescoring and structural auditing then established the admissible ensemble: 5,400 candidates were assessed; 3,077 were structurally robust/resolved, including 1,323 CONTROL configurations. The observation layer contains 37 recording files treated as cells and 222 traces at six pump-current levels, represented by seven kinetic features. [1, §§2.1–2.5] CONTROL pooling is a working reference, not proof that regions or ages are equivalent; drug targets remain region- and current-specific.

**Stage 3 sits after this admissibility layer.** It asks what accepted fits mean mechanistically, whether the required baseline phenotypes are represented, and whether a constrained transformation can predict their perturbation responses.

## Three objects that must not be confused

| Object | Meaning |
| --- | --- |
| Source θₛ | One fixed intrinsic model parameter vector: a candidate model cell. |
| Stimulation u(s,c) | Its calibrated external input at a pump-current level; frozen before drug testing. |
| Operator T(r,q) | A restricted parameter transformation, shared across sources/currents within its declared phenotype rule. |

predicted features = extract[ODE(T(r,q)[θₛ], u(s,c))]

Here r denotes phenotype, q condition and c current. K-pump membrane kinetics constrain this prediction. Recruitment, flux partitioning and Kₒ(t) explain model behavior; they are not additional independent observations. Kiani-inspired regional directions motivate the source hypotheses, but cannot independently validate labels constructed from those same directions. DH-like/VH-like denote mechanistic hypotheses, not established biological identities. [1, §§1, 4; 2, §§1–3]


---

PIPELINE 1 / READING NOTE 02

# The deductive flow

Each stage answers a question left unresolved by the previous one. The dashed section is a conditional workflow, not a claimed completed result.

```mermaid
flowchart TD
  EXP[Experimental observation layer: seven features and uncertainty] --> BASE[Stages 1-2: rescore candidates; physical and structural checks]
  BASE --> S3[Stage 3: identifiability, parameter-distinct mechanisms and source stress test]
  S3 --> S31[Stage 3.1: complete missing CONTROL-compatible phenotype space]
  S31 --> S32[Stage 3.2: one shared operator; partial current-dependent MFA map]
  S32 --> S33[Stage 3.3 to 3.3.5: gate-aware whole-cell qualification; freeze 12 DH plus 8 VH]
  S33 --> S336[Stage 3.3.6: shared action versus regional sensitivity; H0-H3]
  S336 --> S337[Stage 3.3.7: acceptance plus six-current coverage plus peak transformation]
  S337 --> R{Stage 3.3.8: sampled reachability supports more search?}
  R -->|No| STOP[Stop and diagnose; qualified sources remain valid]
  R -->|Yes| SEARCH[Conditional screen, refinement, exact rays and basin audit]
  SEARCH --> LOCK[Lock MFA; test incremental Kir suppression; score total CONTROL-to-MFA+Ba]
  STOP --> HAND[Evidence-labelled source and operator handoff]
  LOCK --> HAND
  HAND --> P2[Pipeline 2: external population-level validation of latent potassium predictions]
```

The external experimental criteria persist throughout. A later success does not waive an earlier source-validity test; a later negative operator result does not retroactively invalidate a qualified CONTROL source. [1–5]


---

PIPELINE 1 / READING NOTE 03

# Stage 3 → 3.2: diversity, coverage, transfer

## Stage 3 — Are distinct fits informative mechanisms or parameter redundancy?

Mechanisms are summarized by two continuous balances: D_{F} (local uptake versus spatial export) and D_{I} (Kir versus gap-current contribution). Their five mode labels are local, spatial, two mixed modes and balanced/weak—not five proven biological identities. [1, §2.5]

**Algorithm.** Compare local voltage sensitivities and Fisher-information matrices in raw and effective parameter coordinates; separately measure sensitivity of latent mechanisms. Add effective-parameter distance to the existing voltage/mechanism/hidden-Kₒ pair comparisons. A broader, 300-source stress panel then tests whether naturally occurring CONTROL diversity supports regional perturbation inference. [1, §§2.7–2.10]

**What this adds.** It separates “many parameter vectors fit” from “parameter-distinct mechanisms survive the same observable constraints.” Effective coordinates lowered the reported median condition number from 2.35 × 10^{10} to 1.40 × 10^{4}, but did not create missing information: the reported effective six-coordinate FIM still had median local rank three. Weak voltage sensitivity of a gate can coexist with substantial latent recruitment sensitivity. These are local diagnostics, not a proof of global identifiability. [1, §2.9]

**Why another stage was needed.** The larger stress panel still lacked the required clearly spatial mechanisms. More sources alone did not resolve the VH mapping problem. An exploratory source-dependent regression operator also asked a less restrictive question than a shared intervention. [1, §2.10]

## Stage 3.1 — Does the model support the missing baseline phenotype?

**Algorithm.** Audit baseline mechanisms, try MFA-origin parameters under CONTROL, and synthesize candidates along effective coupling/recruitment directions. Retain only CONTROL-compatible, physically acceptable and structurally audited candidates. This created a 266-configuration library: 86 DH-like and 180 VH-like/VH-proximal. [1, §§2.11–2.14]

**What this adds.** The model can support spatially recruited, CONTROL-compatible sources that the original search undersampled. This is a source-coverage result, not independent validation of their anatomical identities. MFA-origin cross-fits retain their discovery provenance; they cannot be counted as drug-naïve validation. [2, §6]

## Stage 3.2 — Can the same intervention act on both source groups?

**Algorithm.** Apply the same numerical operator point to both groups. Search declared families, then refine; balance success using the weaker regional pass fraction so the larger/easier group cannot dominate.

**Result.** The preferred shared MFA map accepted 35/86 DH and 46/180 VH configurations: a genuine *partial, current-dependent* transfer result. MFA+Ba accepted only 9/86 and 8/180 under its then-tested operator catalogue. Those are origin/current-based evaluations, not 266 verified six-current cells. Fractions from different source panels and success rules are not directly comparable. [1, §§2.15–2.16; 2, §§7–10]

**The next logical gap:** a collection of successful current-specific configurations does not establish that the *same intrinsic cell* works across the complete stimulation profile.


---

PIPELINE 1 / READING NOTE 04

# Stage 3.3 → 3.3.6: define the cell, then the drug rule

## Stage 3.3 — Qualify whole-cell mechanisms before pharmacology

CONTROL-only DH enrichment and VH recruitment checks expand the source candidates without fitting them to the drug endpoint. The difficult loading ends are explicit: DH candidates are challenged at 150/175 nA for excessive recruitment; VH candidates at 50/75 nA for insufficient recruitment. Gate activity and current/flux balance qualify the phenotype beyond a simple voltage fit. [2, §§18–20]

For each fixed intrinsic source, a two-coordinate stimulation grid explores bath loading and effective delivery/exchange. Independent best fits at each current are only an optimistic upper bound. Dynamic programming selects a near-nominal six-current path, penalizing poor CONTROL fit and rough changes between adjacent inputs. The selected path is then frozen; it cannot be retuned after the drug is applied. [2, §§21–26]

**Core qualification** combines six-current CONTROL acceptance, physical validity, the declared gate/mechanism policy and six-current structural checks. Six successful rows stitched from different intrinsic vectors do not make a Core cell.

## Stage 3.3.5 — Use the realized Core, not an artificial quota

The intended 30+30 source quota was not reached. The revised analysis retained the actual **12 DH + 8 VH unique strict Core sources**, giving 120 frozen source-current profiles. Removing hard parent quotas preserved otherwise admissible model candidates; it did not relax CONTROL, gate or structural criteria. Equal-source analysis is primary; lineage is retained as provenance/sensitivity rather than biological identity. [3; current project decisions]

The continuous mechanism coordinates and source-manifold audit ask whether admissible intermediate configurations connect the endpoint phenotypes. The five mechanism classes summarize regions of this space; they do not imply five disconnected biological populations. Connectivity is an audit, not a demand that every source lie on one connected manifold. Replicated Sobol checks then assess sensitivity to operator-search coverage. [2, §31; current Stage-3.3.5 record]

## Stage 3.3.6 — How much shared drug action is necessary?

| Hypothesis | Constraint |
| --- | --- |
| H0 | Same family and identical numerical point in DH and VH. |
| H1 | Same family and direction, different regional magnitudes; ordered MFA variant allows weaker VH action. |
| H2 | Same family, independently selected DH/VH points. |
| H3 | Different families and points; the least restrictive comparison. |

The later catalogue uses MFA spatial/gate changes and adds Kir suppression for Ba; it does not retain the earlier rectification search. Each regional rule still acts across multiple sources and all currents. H1/H2 are tests of differential effective sensitivity—not a return to one bespoke operator per cell. The diagnostic also exposed a key distinction: a response can be accepted by VH data while not being uniquely classified as VH. [4; current decisions]

Versions 3.3.1–3.3.4 chiefly repaired implementation and quotas. The intended 60-source independent-confirmation split is not an achieved property of the realized 20-source design.


---

PIPELINE 1 / READING NOTE 05

# Stage 3.3.7: a plausible endpoint is not the right transformation

## First question: is the expected-region response acceptable?

The unchanged seven-feature Mahalanobis metric tests each source at each current. The original fixed radius and empirical leave-one-cell-out predictive radius are reported in parallel; their covariance geometry is not reweighted. These acceptance lanes are not assumed to be nested at every current. Passing the expected region is success, including DH/VH overlap. Wrong-region-only acceptance is not success. [3, acceptance tables; current decisions]

Whole-cell coverage counts accepted currents for the *same source*: 6/6 is a complete profile; 5/6 and 4/6 remain partial. Regional success is a fraction of fixed sources, and the weaker fraction summarizes balanced performance. Neither a mean current score nor a visually plausible trace can conceal a failed current.

## Second question: did perturbation produce the observed profile change?

Here “peak slope” means the slope of **peak depolarization across the six loading levels**, in mV per sweep—not the rise slope dV/dt within one voltage trace. Let β be that current-profile slope. Then:

δᵣ = βᵣ,drug − βᵣ,CONTROL     and     ΔΔ = δDH − δVH

Experimental CONTROL and drug cells are independent groups. Their contrasts describe population differences, not paired treatment effects in recorded cells. The model can be paired within a fixed source; its regional *ensemble-mean* change is compared with the experimental population contrast. Cell-level bootstrap resampling preserves all six sweeps. An individual simulated cell is not judged against a confidence interval for a population mean. [3, experimental targets; current experimental-design clarification]

All three peak contrasts—δDH, δVH and ΔΔ—must be compatible. Otherwise two incorrect regional changes could cancel to the right difference. Peak alone is now the primary transformation signature; the separate plateau/stimulation-end/multivariate signature machinery is no longer pursued.

## A concrete result that explains why this layer matters

The full-panel predictive H2 pilot accepts **11/12 DH and 2/8 VH sources at 6/6 currents**; all 20 reach at least 5/6. Yet its mean peak changes are only +0.0165 mV/sweep in DH and −0.0201 in VH. The experimental targets are approximately +1.1679 and +0.0463, giving ΔΔ ≈ +1.1216. Good endpoint coverage therefore coexists with an inadequate DH transformation. [3, candidate 508fb6a7f7001ddcb86f6ea8]

**Primary success = expected-region compatibility + whole-cell coverage + correct cohort peak transformation.** Classifier support can strengthen the result but cannot reject acceptable overlap. Voltage-trace overlays are human QC, not a replacement for those quantities.


---

PIPELINE 1 / READING NOTE 06

# Stage 3.3.8: test reachability before spending the final budget

The next workflow audits *all* saved points, checks numerical replay, and challenges the full 20-source panel at permitted MFA boundary transformations. In the existing convergence summaries (four diagnostic DH sources), the maximum DH peak change is only **0.04479 mV/sweep**, versus the frozen experimental lower limit **0.58179**. This is a sampled-range warning, not merely a bad choice of winner. [3; 5]

If the reachability check supports proceeding, the declared sequence is: **nested multi-scramble screen → local refinement → exact sensitivity rays → local basin/replay audit → MFA lock → sequential Kir reduction → evidence-labelled handoff**. Sobol distributes points inside investigator-defined bounds; it does not learn the bounds or know which points work. Prior results may guide proposals, but more samples cannot by themselves resolve a badly chosen family or a weakly responsive source regime. [5]

The sequential test composes the fixed MFA parameter change with incremental Kir suppression, including exact zero. It tests final MFA+Ba against **CONTROL→MFA+Ba**; the incremental MFA→MFA+Ba contrast is descriptive. This is parameter-operator composition with separate endpoint simulations, not proof of a continuous-time drug-application sequence.

Boundary points do not mathematically bound a nonlinear interior, and separate regional range overlap does not establish one feasible shared mapping. A red gate therefore means “stop and review this search,” not “the model is disproved.” A software PASS likewise does not establish biological success.

## What has been achieved—and what has not

**Achieved:** an experimental observation layer; parameter-distinct, structurally audited mechanisms; an expanded phenotype source space; 20 whole-cell Core candidates; a partial historical shared MFA map; and a quantitative separation between endpoint compatibility and perturbation-profile fidelity.

**Not yet established:** a broadly successful, robust all-current MFA-plus-barium mapping on the realized Core, independent regional identity of the model sources, or validated population-level Kₒ predictions. Stage 3.3.8 implementation instructions do not supply those missing results.

## The evidence boundary to carry into the eventual report

Your age disclosure makes the baseline a **pooled, mixed-age CONTROL reference**. The two-file DH sensitivity preserves the peak estimate approximately (1.122 → 1.166), conditional on correct age IDs, but is not independent confirmation. Additional feature effects can be described without turning them into new gates. The original young-CONTROL/VH-drug optimization also remains a proposal-population bias. [6]

The logic is deductive *within each declared test*, but development has been iterative and data-informed. Mechanistic labels motivated by prior biology cannot validate themselves; simulated cells, sweeps and bootstrap draws do not create additional animals. Pipeline 2 is the place to confront transferred Kₒ predictions with an appropriate external population-level experiment. [1–2]

**Source key.** [1] Integrated Results and Methods through Stage 3.2, uploaded PDF, especially §§1, 2.1–2.16 and 4. [2] State of the Project, 30 Aug 2026: historical stage definitions and mechanisms; later decisions supersede its quotas. [3] Uploaded stage337_acceptance_signature.zip: sources_frozen, baseline_canonical, hypothesis_summary, candidate_registry, experimental_signature_targets, and point-region summaries. [4] Stage-3.3.6 diagnostic terminal record. [5] Latest Stage-3.3.8 workflow supplied in this conversation; execution results not supplied. [6] Your experimental-age clarification and subsequent sensitivity discussion; older-file identities remain conditional. No new ODE simulations were run for this report.
