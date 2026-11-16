<!-- Faithful text conversion from the original uploaded DOCX. The source DOCX is retained under handover/ORIGINAL_POPULATION_HANDOFF.docx. No code, outputs, or source datasets were supplied with the DOCX, so this document alone cannot certify execution. -->

# K-BUFFERING POPULATION / HOMEOSTATIC DYNAMICS ANALYSIS PIPELINE

## PURPOSE

This pipeline analyzes extracellular K⁺ recordings from dorsal (DH) and ventral (VH) hippocampus across Control vs Pilocarpine epilepsy and ZT3, ZT8, and ZT15. Its role is to define population-level astrocytic K⁺ homeostatic phenotypes that can be handed to a separate cell-level astrocyte model and degeneracy-analysis pipeline.

## DATA STRUCTURE

Condition → ZT → Animal → DH/VH → stimulation protocol → technical trials.

Primary sources are Igor Pro PXP files, historical K-electrode calibration information, ABF/RLT calibration files where needed, notebooks for QC/provenance, and DAT files as validation/fallback. The animal is the biological replicate; technical repetitions are not treated as independent n.

Two analysis domains are retained:

- VoltagePXP: original K-electrode voltage-domain analysis.

- ExactHistoricalK: concentration-domain analysis using Kabeer’s recovered historical calibration.

## CORE KINETIC METRICS

For each usable K⁺ transient the pipeline measures K_peak, RiseTime_25_75, DecayTime_75_25, RiseRate, ClearanceRate, t1/e, decay tau, K⁺ exposure/AUC, and undershoot.

The main effective-buffering metric is:

EF = RiseRate / ClearanceRate = DecayTime_75–25 / RiseTime_25–75.

High EF means accumulation is fast relative to clearance; low EF means clearance is fast relative to accumulation. EF is therefore a balance metric, not simply a measure of “buffering quality.” Statistical analysis generally uses log(EF).

## AMPLITUDE-DEPENDENT AND SCALING ANALYSES

The pipeline includes:

- Wallraff-type analysis: recovery time is modeled as a function of K⁺ amplitude so clearance is compared at equivalent K⁺ burden.

- Buskila-type analysis: absolute clearance velocity is quantified and its scaling with K⁺ amplitude is tested.

- Accumulation–clearance scaling: Clearance = κ × RiseRate^β, testing whether accumulation and recovery remain proportionally coordinated across loads, regions, circadian states, and disease.

## HOMEOSTATIC RESERVE METRICS

Robustness:

|d log(EF) / d log(Load)|.

Smaller values indicate greater robustness because EF remains more stable as challenge increases.

Resilience:

Defined from amplitude-conditioned recovery relative to the healthy reference. Positive values indicate faster-than-expected recovery for the imposed K⁺ burden; negative values indicate slower recovery.

Vulnerability:

Describes deterioration of resilience as challenge increases, i.e. whether a system that appears adequate at low/moderate load leaves the healthy homeostatic regime under stronger challenge.

## VARIABILITY AND STATISTICS

The pipeline separates technical trial-to-trial variability from animal-to-animal biological variability. Outputs include technical SD, biological SD, repeatability/ICC, geometric means, medians/IQRs, bootstrap confidence intervals, prediction intervals, and leave-one-animal-out sensitivity.

DH and VH are paired only within the same animal. Control and Pilocarpine are independent animal cohorts. Across the full dataset the analysis evaluates Condition, Region, ZT, and their interactions using small-N appropriate animal-level bootstrap/permutation inference.

## CALIBRATION SENSITIVITY

Major phenotypes are compared between VoltagePXP and ExactHistoricalK. Voltage-domain EF provides a calibration-robust waveform descriptor, whereas ExactHistoricalK enables physiological quantities such as K⁺ amplitude in mM, clearance in mM/s, and exposure in mM·s.

## PRIMARY HANDOFF TO THE CELL-LEVEL MODEL

For each Condition × ZT × Region, the preferred experimental phenotype vector is:

[EF, K_peak, RiseRate, ClearanceRate, t1/e, Tau, K_exposure, Undershoot, Robustness, Resilience, Vulnerability]

with group centers, biological SD, bootstrap confidence intervals, prediction intervals, and animal-level observations.

## DEGENERACY-RELEVANT HANDOFF

Baseline phenotype:

EF, K_peak, RiseRate, ClearanceRate, t1/e, Tau, exposure, and undershoot.

Perturbational / reserve phenotype:

EF-vs-load slope, clearance-vs-load slope, Wallraff recovery slope, accumulation–clearance scaling exponent, robustness, resilience, and vulnerability.

Central question:

Can different astrocytic buffering mechanisms reproduce the same baseline K⁺ phenotype while having different homeostatic reserve, resilience, or vulnerability?

## MAIN OUTPUT TABLES FOR THE DOWNSTREAM PIPELINE

- 02_primary_animal_phenotypes.csv

- 03_primary_reference_distributions_frequentist.csv

- 03b_primary_reference_distributions_bayesian.csv

- 05_biological_variability_comparison.csv

- 06_animal_robustness_slopes.csv

- 07_protocol_resilience_residuals.csv

- 08_animal_vulnerability_slopes.csv

- 10_integrated_animal_phenotype_vectors.csv

- 12b_component_region_condition_interactions.csv

- 14_multiZT_condition_region_model.csv

## CONCEPTUAL ROLE

Pipeline 1 defines what the real tissue does at the population level. Pipeline 2 uses those experimental targets to determine which astrocytic mechanisms can reproduce the phenotype, how mechanistically degenerate those solutions are, and whether apparently equivalent baseline solutions differ in robustness, resilience, or vulnerability.
