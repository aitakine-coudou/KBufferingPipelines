# PIPELINE IDENTITY

**Name:** K-buffering population / homeostatic dynamics analysis pipeline

**Purpose:**  
Analyze extracellular K⁺ recordings from dorsal hippocampus (DH) and ventral hippocampus (VH), across Control vs Pilocarpine epilepsy and ZT3 / ZT8 / ZT15, in order to characterize astrocytic K⁺ buffering at the **population/tissue level**.

The pipeline is intended to generate experimentally constrained population-level phenotypes that can be handed to a separate **cell-level astrocyte model / degeneracy pipeline**.

---

# INPUT DATA

Hierarchical structure:

```text
Condition
  └── ZT
       └── Animal
            ├── DH
            ├── VH
            ├── stimulation protocols
            └── technical trial 1 / trial 2
```

Primary data sources:

```text
Igor Pro .pxp files
K-electrode calibration information
ABF / RLT calibration files where needed
experimental notebooks for QC/provenance
DAT files as validation/fallback
```

Two signal domains are retained:

```text
VoltagePXP
    = original K-electrode voltage-domain analysis

ExactHistoricalK
    = concentration-domain analysis using Kabeer's historical calibration
      reconstructed/recovered from the PXP/RLT files
```

The **animal is the biological replicate**.  
Technical repetitions are not counted as independent n.

---

# MAIN ANALYSIS OBJECTIVE

The pipeline asks:

```text
How is extracellular K⁺ accumulation and recovery organized as a function of:

region
circadian state
disease state
K⁺ load / stimulation challenge
individual-animal variability
```

and specifically whether healthy astrocytic buffering maintains a characteristic homeostatic relationship that is reorganized or destabilized in epilepsy.

---

# CORE KINETIC VARIABLES

For every usable K⁺ transient:

```text
K_peak
RiseTime_25_75
DecayTime_75_25
RiseRate
ClearanceRate
t1e
Tau_decay
K_exposure_AUC
Undershoot
```

where approximately:

\[
RiseRate =
\frac{0.5\,K_{peak}}
{t_{75,\uparrow}-t_{25,\uparrow}}
\]

\[
ClearanceRate =
\frac{0.5\,K_{peak}}
{t_{25,\downarrow}-t_{75,\downarrow}}
\]

---

# PRIMARY EFFECTIVE BUFFERING METRIC

The main EF definition is:

\[
\boxed{
EF =
\frac{RiseRate}{ClearanceRate}
=
\frac{DecayTime_{75-25}}
{RiseTime_{25-75}}
}
\]

Interpretation:

```text
high EF
    = accumulation is fast relative to clearance

low EF
    = clearance is fast relative to accumulation
```

EF is therefore a **balance metric**, not simply "buffering quality."

Analysis is generally performed on:

\[
\log(EF)
\]

because EF is a positive ratio.

A bounded equivalent can also be retained:

\[
EBF =
\frac{RiseRate-ClearanceRate}
{RiseRate+ClearanceRate}
\]

---

# WALLRAFF / AMPLITUDE-CONDITIONED ANALYSIS

Raw decay kinetics cannot be compared without considering K⁺ amplitude.

The pipeline therefore evaluates relationships such as:

\[
\log(t_{1/e})
=
\alpha+\beta\log(K_{peak})
\]

and derives animal-specific amplitude-conditioned recovery behavior.

Purpose:

```text
distinguish slow clearance caused merely by a smaller K⁺ transient
from genuinely abnormal recovery for that K⁺ load
```

Where possible, concentration-domain analysis also enables comparison over identical absolute K⁺ intervals.

---

# BUSKILA-TYPE CLEARANCE ANALYSIS

Absolute clearance velocities are calculated, e.g.:

\[
Clearance_{90-10}
=
\frac{0.8\,K_{peak}}
{t_{90-10}}
\]

and related quantities.

The pipeline tests:

\[
Clearance \propto K_{peak}^{\beta}
\]

to determine how strongly clearance machinery is recruited as extracellular K⁺ burden increases.

---

# ACCUMULATION–CLEARANCE SCALING

The pipeline tests:

\[
Clearance=\kappa\,RiseRate^\beta
\]

or:

\[
\log Clearance
=
\log\kappa+\beta\log RiseRate
\]

This evaluates whether accumulation and clearance remain proportionally coordinated across loads, regions and states.

---

# ROBUSTNESS

Robustness is defined from how strongly EF changes as K⁺ challenge changes.

Current operational metric:

\[
\boxed{
R_i =
\left|
\frac{d\log EF}
{d\log Load}
\right|
}
\]

Interpretation:

```text
R ≈ 0
    = EF remains stable as challenge changes
    = high homeostatic robustness

large R
    = EF strongly changes with challenge
    = low robustness / low homeostatic reserve
```

NOTE:

```text
smaller RobustnessSlope = MORE robust
```

This metric is particularly important for the downstream degeneracy analysis.

---

# RESILIENCE

Resilience measures whether recovery is faster or slower than expected for the imposed K⁺ burden.

First construct the healthy amplitude–recovery relationship:

\[
E_H[
\log(t_{1/e})
\mid K_{peak},region,ZT
]
\]

Then:

\[
RecoveryResidual
=
\log(t_{1/e}^{obs})
-
E_H[\log(t_{1/e})]
\]

and define:

\[
\boxed{
Resilience=-RecoveryResidual
}
\]

Interpretation:

```text
positive
    = faster recovery than expected for this K⁺ burden

0
    = healthy-reference recovery

negative
    = slower recovery than expected
```

---

# VULNERABILITY

Vulnerability characterizes loss of resilience as challenge increases.

Conceptually:

\[
\boxed{
Vulnerability
=
-
\frac{d\,Resilience}
{d\log Load}
}
\]

The biological question is:

```text
Does the system appear adequate at low/moderate load
but leave the healthy homeostatic regime when challenge increases?
```

---

# BIOLOGICAL VARIABILITY / DEGENERACY-RELEVANT ANALYSIS

The pipeline explicitly separates:

```text
technical trial-to-trial variability
from
animal-to-animal biological variability
```

Outputs include:

```text
technical SD
biological SD
ICC / repeatability
geometric mean EF
median
IQR
bootstrap confidence interval
prediction interval for a new animal
leave-one-animal-out sensitivity
```

Prediction intervals are important because the project is interested in the **range of valid healthy phenotypes**, not only the mean.

---

# REGIONAL / DISEASE / CIRCADIAN STATISTICS

Within each animal:

\[
D_i=
\log\left(
\frac{EF_{VH}}{EF_{DH}}
\right)
\]

DH and VH are therefore paired within an animal.

Control and Pilocarpine are independent animal cohorts.

Primary disease-region interaction:

\[
\boxed{
RoR=
\frac{
(EF_{VH}/EF_{DH})_{Pilo}
}{
(EF_{VH}/EF_{DH})_{Control}
}
}
\]

Across the complete dataset the pipeline additionally evaluates:

```text
Condition
Region
ZT
Condition × Region
Condition × ZT
Region × ZT
Condition × Region × ZT
```

with small-N appropriate animal-level permutation/bootstrap inference.

---

# CALIBRATION SENSITIVITY

Every major phenotype can be compared between:

```text
VoltagePXP
and
ExactHistoricalK
```

This identifies metrics that are calibration invariant versus metrics affected by the nonlinear K-electrode transformation.

Important distinction:

```text
Voltage-domain EF
    = robust waveform descriptor

ExactHistoricalK EF
    = physiologically calibrated descriptor

absolute K amplitude / mM·s exposure / mM/s clearance
    = requires valid calibration
```

---

# PRIMARY OUTPUT / HANDOFF TO CELL-LEVEL MODEL PIPELINE

The downstream astrocyte-model pipeline should NOT receive only EF.

The preferred experimental target for each:

```text
Condition × ZT × Region
```

is a multidimensional phenotype vector:

\[
\boxed{
\mathbf Y =
[
EF,
K_{peak},
RiseRate,
ClearanceRate,
t_{1/e},
Tau,
K_{exposure},
Undershoot,
Robustness,
Resilience,
Vulnerability
]
}
\]

plus uncertainty information:

```text
group center
biological SD
bootstrap CI
prediction interval
animal-level observations
```

---

# MOST IMPORTANT HANDOFF FOR DEGENERACY ANALYSIS

The model pipeline should distinguish:

## Baseline phenotype

```text
EF
K_peak
RiseRate
ClearanceRate
t1e
Tau
Exposure
Undershoot
```

from:

## Perturbational / reserve phenotype

```text
EF_vs_load slope
Clearance_vs_load slope
Wallraff recovery slope
Accumulation–clearance scaling exponent
Robustness
Resilience
Vulnerability
```

The central degeneracy test should therefore be:

\[
\mathbf M_1\neq\mathbf M_2
\]

while:

\[
\mathbf Y_{baseline}^{(1)}
\approx
\mathbf Y_{baseline}^{(2)}
\]

but potentially:

\[
\mathbf Y_{reserve}^{(1)}
\neq
\mathbf Y_{reserve}^{(2)}.
\]

Interpretation:

**Different astrocytic buffering mechanisms can generate the same baseline K⁺ phenotype but possess different homeostatic reserve / resilience / vulnerability.**

This is the key experimental-model handoff.

---

# OUTPUT TABLES MOST USEFUL TO THE OTHER PIPELINE

The downstream GPT/model pipeline should preferentially ingest:

```text
02_primary_animal_phenotypes.csv
03_primary_reference_distributions_frequentist.csv
03b_primary_reference_distributions_bayesian.csv
04_primary_exact_contrasts.csv
05_biological_variability_comparison.csv
06_animal_robustness_slopes.csv
07_protocol_resilience_residuals.csv
08_animal_vulnerability_slopes.csv
10_integrated_animal_phenotype_vectors.csv
12b_component_region_condition_interactions.csv
14_multiZT_condition_region_model.csv
```

Calibration-validation outputs:

```text
calibration_effect_all_protocols.csv
calibration_effect_primary_EF.csv
calibration_effect_robustness.csv
```

---

# CONCEPTUAL ROLE OF THIS PIPELINE

This pipeline is the **population-level experimental phenotype layer**.

Its role is:

```text
experimental K⁺ recordings
        ↓
population-level homeostatic phenotype
        ↓
robustness / resilience / vulnerability constraints
        ↓
HANDOFF
        ↓
cell-level astrocyte mechanistic model
        ↓
degeneracy analysis
        ↓
identify different mechanism configurations
that reproduce the same phenotype but have
different reserve / vulnerability
```

In short:

**Pipeline 1 defines what the real tissue does.  
Pipeline 2 should determine which astrocytic mechanisms can produce it, how degenerate those mechanisms are, and whether equivalent baseline solutions differ in robustness/resilience/vulnerability.**