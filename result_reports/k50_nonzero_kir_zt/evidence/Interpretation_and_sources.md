# Source binding and model mapping

## Primary experimental article

Kiani N, Abubakar K, Petanjek TL, Esclapez M, Ivanov A, Bernard C.
Dorso-Ventral and Night-Day Regulation of Extracellular K+ Dynamics in Mouse Hippocampal Astrocytes.
Glia. 2026;74:e70201. DOI:10.1002/glia.70201.

Read in the supplied19-page article and checked against the author-deposited data. Figure2 and
section3.2.1 report time-associated tracer coupling. Figure3G/section3.2.2.3 report lower ventral
Ba-sensitive current with no detected time effect. Figure4D/section3.2.3 report a27.4% VH normalized
Kir4.1 protein increase fromZT3 toZT15, with relatively stable DH values.

The paper's posterior contrasts and the raw descriptive geometric-mean ratios are different
estimands. This analysis uses the latter as explicitly stated counterfactual multipliers.
No claim is made that the raw ratios reproduce the published credible intervals.

## Exact deposited data

Repository: https://github.com/Nari-KIANI/Glia_3740732_Data
File: Coupling.csv
Git blob SHA:0ef7f3bfe8f96d344ee103b59d014e3a939c6386
SHA256:fb0e6aa102e6df3271b065817188a92c27968761cddcf2c0875358e7a60deb85
69rows; fields Date,M,Region,Time,Count. Bytes transferred by connector base64 and hash verified.
The experiment's animal clustering is not recovered from these columns by assumption.

## Mapping, not measurement

For a region r and Zeitgeber state z:
  c(r,z)=exp(mean(log Count[r,z]))/exp(mean(log Count[r,ZT3])).

Primary: Pgap_i(z)=Pgap_i(ZT3)*c(r,z).
Sensitivity1: Pgap_i(z)=Pgap_i(ZT3)*sqrt(c(r,z)).
Sensitivity2: alpha_s_i(z)=alpha_s_i(ZT3)*c(r,z), Pgap unchanged.
All keep gate midpoint/slope, volume geometry, local conversion and Kir fixed.
No anatomical d/Pk separation is inferred from a product-only coupling coefficient.

Protein sensitivity atZT15: VH gKir×1.274; DH unchanged. This is a hypothetical functional translation,
not the primary current-based mapping. The exact ZT8 protein multiplier is [TO VERIFY]. Fetching the
README-mentioned Microscopy.csv returned404, so it was not reconstructed from a plotted curve.

K baseline is simulated under an unchanged4.8-mM reservoir with finite preparation, not an observed
ZT-specific resting concentration. The20s/300s initialization comparison quantifies that distinction.

## Passive potassium conductance

A positive native gK=5 was previously used in the project's separate model-demonstration analysis.
It is reused as a labelled sensitivity setting here, not as a Kiani-derived conductance. Original
CONTROL-qualified models have gK=0. The positive-current descendants have not been refitted/revalidated.
No other original intrinsic parameter or label is changed except the declared experiment factors.

## Potassium phenotype contract

The detailed pipline2_handoff_for_pipline1.md defines EF=R/C and the signed healthy-reference resilience
and vulnerability. We preserve the definitions and distinguish the unavailable healthy-animal reference
from CONTROL-model leave-one-model-out predictions. The five heterogeneous tissue protocols are not
identified with the six model bath levels.
