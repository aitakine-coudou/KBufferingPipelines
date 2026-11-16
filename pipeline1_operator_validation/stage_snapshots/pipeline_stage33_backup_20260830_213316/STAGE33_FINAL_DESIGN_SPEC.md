# Stage 3.3 final design specification

## Status and scope

Stage 3.3 is an additive, read-only extension of the validated Stage 2, Stage 3,
Stage 3.1, and Stage 3.2 workflow. It must never relabel or overwrite upstream
evidence products. Its purpose is to test whether a fixed model configuration and
a shared perturbation operator generalize across mechanistically distinct
DH-like and VH-like baseline states.

The direct experimental target remains the seven-dimensional membrane-kinetic
feature vector. Predicted extracellular potassium, recruitment, flux
decomposition, and the Kiani-inspired phenotype directions remain latent or
external-validation quantities.

## Locked inferential order

1. **Preflight and provenance lock.** Validate upstream sentinels, configuration,
   package imports, table schemas, and hashes before simulation.
2. **CONTROL-only source completion.** Enrich a deficient phenotype stratum only
   from CONTROL-valid parents. Perturbation covariances are prohibited at this
   step.
3. **Multi-current source qualification.** A source is one fixed parameter
   vector. It is simulated at all six pump currents; source-current rows may not
   be stitched together and interpreted as one cell.
4. **Structural revalidation.** Every newly generated source and every
   multi-current profile must pass the existing physical and five-part
   structural gates.
5. **Source freeze.** Freeze source identity, origin, parent lineage,
   current coverage, mechanism class, and sustained-state class before using
   perturbation data.
6. **Experimental classifier calibration.** Calibrate DH/VH/abstain decisions
   using independent cells, preserving repeated sweeps within a cell.
7. **Source-manifold audit.** Test whether DH-like and VH-like endpoints are
   connected through CONTROL-valid, structurally robust paths. Multiple
   disconnected pathways are allowed; a single continuum is not imposed.
8. **Operator discovery.** Use only discovery parent lineages. The previous
   Stage-3.2 screen may define a proposal distribution but never removes
   full-range global coverage.
9. **Sobol convergence.** Use independently scrambled, base-2 Sobol designs at
   nested budgets. Search sufficiency is judged from convergence and replicate
   stability, not from the raw number of simulations.
10. **Locked confirmation.** Freeze operator points before evaluating held-out
    parent lineages, origins, and currents.
11. **Operator-basin robustness.** A mechanistic result requires a connected
    local basin with stable performance, not a single numerical optimum.
12. **Sequential barium.** Test the composition CONTROL → MFA → MFA+Ba using the
    same source and a frozen MFA transform before an incremental barium
    transform.
13. **Forward registry.** Emit source-level DH-like, VH-like, or abstain records
    with per-current outcomes, uncertainty, provenance, and stability flags.

## Source-panel policy

The code must not manufacture an exact 360-source panel. Two declared modes are
valid:

- `publication_exact`: 30 DH-like and 30 VH-like eligible sources at every
  current. A shortage is a hard gate and is reported.
- `diagnostic_weighted`: no duplication, borrowing, or relaxation. All eligible
  sources are retained and fixed inverse-stratum/lineage weights are used. This
  mode is a sensitivity/negative-result analysis and may not be silently
  presented as the exact balanced experiment.

Selection is grouped by parent lineage. Multiple synthetic children of one
parent do not count as independent model implementations.

## Classifier policy

The binary Mahalanobis boundary remains a final acceptance gate. Discovery and
ranking use a continuous expected-versus-other regional likelihood margin.
Experimental uncertainty is propagated by cell-level resampling. Joint-envelope
cases are retained as overlap; low-margin cases are abstentions. No model latent
variable is allowed to redefine the experimental DH/VH target.

## Operator policy

- The same numerical point is applied to both source phenotypes.
- Factors are sampled in log coordinates where appropriate; bounded fractions
  use a stable bounded transform; shifts remain linear.
- Identity and prespecified biological anchors are always included.
- Full-range global points remain in every family even when an old screen
  supplies focused bounds.
- Discovery and confirmation are separated by parent lineage.
- Ranking is current- and phenotype-balanced and penalizes wrong-region-only,
  numerical, physical, and instability outcomes.
- Binary expected-region pass fractions are reported, but are not the only
  discovery objective.
- Clipping is prohibited unless explicitly recorded; a clipped transform is not
  treated as an identical operator across sources.

## Interpretation boundary

A positive Stage-3.3 result supports DH-like and VH-like forward-predictive
model configurations. It does not establish that the configurations are direct
molecular identities of individual dorsal or ventral astrocytes. A weak or
unstable barium result remains a falsification/model-boundary result.
