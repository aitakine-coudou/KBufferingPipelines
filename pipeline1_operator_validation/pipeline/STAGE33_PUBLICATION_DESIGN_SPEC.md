# Stage 3.3.3 publication design specification

## Scientific role

Stage 3.3 is the final confirmatory cell-level layer before Pipeline 2. It does
not replace or recompute Stage 2, Stage 3, Stage 3.1, or Stage 3.2. It asks a
stricter forward-inference question using those completed analyses as read-only
inputs.

The primary unit is one fixed intrinsic model configuration. Current is an
external challenge, not part of source identity. A final source therefore has
one intrinsic parameter hash and six frozen current-specific stimulation
vectors.

## A. Source completion and difficult-end gate challenges

DH enrichment remains current-stratified for search coverage, but every
synthesized DH candidate is also challenged at 150 and 175 nA. Cross-current
challenge simulations use one common nominal current-specific stimulation
vector rather than silently inheriting the source's origin-current K-bath or
effective-epsilon forcing.

Existing VH-like/VH-proximal Stage-3.1 sources are audited at 50 and 75 nA. If
the strict low-current recruitment pool is short, a CONTROL-only VH completion
branch is run. Pharmacological covariance is not used to create baseline source
phenotypes.

## B. Complete six-current source construction

Origin-current DH cohorts are candidate-generation pools, not complete cells.
After intrinsic-parameter deduplication, every unique source is scanned over:

- six currents;
- five K-bath points per current;
- up to five effective-epsilon points per current.

The independent-best current-wise fit is retained only as an optimistic upper
bound. Primary source qualification uses a dynamic-programming path that
maximizes CONTROL acceptance while penalizing deviation from nominal forcing and
rough cross-current changes.

Core status requires all six currents accepted on that regularized path, the
phenotype-specific gate/mechanism policy, physical sanity, and six-current
structural robustness.

## C. Frozen source panel and holdout

The publication target is 30 unique DH Core sources and 30 unique VH Core
sources. Each contributes six frozen current profiles, yielding 360
source-current rows.

The frozen sources are split by parent lineage:

- discovery: 20 DH + 20 VH = 40 unique sources / 240 source-current rows;
- confirmation: 10 DH + 10 VH = 20 unique sources / 120 source-current rows.

No parent lineage may appear in both panels. Intrinsic parameters and
stimulation profiles are frozen before pharmacological discovery.

## D. Experimental regional classifier

The experimental classifier is calibrated from experimental cells, not model
labels. Primary classification uses shrinkage LDA; separate-covariance
shrinkage QDA-like classification is retained as sensitivity analysis.
Leave-one-cell-out margins calibrate an abstention threshold and publication
configuration uses 1,000 cell-level bootstrap replicates.

Binary covariance acceptance remains the primary observable gate. Classifier
margins/probabilities quantify regional uncertainty and do not redefine the
experimental data.

## E. Source-manifold audit

The pre-discovery manifold uses discovery sources plus unlabeled robust
ambiguous CONTROL challenge nodes. Confirmation sources are excluded.
Interpolation is restricted to the six declared intrinsic effective
coordinates. Interpolation points are re-simulated at current-specific nominal
forcing and CONTROL-accepted points undergo the established five-part structural
audit.

The manifold is diagnostic. Failure to find a continuous corridor does not
invalidate the frozen endpoint sources.

## F. Operator catalogue and previous-screen proposal prior

The final catalogue has 12 shared families:

- 6 MFA spatial/gate families;
- 6 nested MFA-plus-gKir families for BARIUM.

Kir-rectification parameters are excluded from Stage 3.3. The completed
Stage-3.2 heavy screen is used only to focus part of the new Sobol proposal. It
does not eliminate global coverage.

The prior uses current/phenotype-balanced Jeffreys-smoothed pass estimates.
Every family still receives 64 full-range scrambled Sobol points, 128
prior-focused points, identity, and a biological anchor.

## G. Sobol convergence and discovery

Before the full screen, each family is tested on eight discovery sources using
four independently scrambled nested Sobol sequences at budgets 64, 128, 256,
and 512. Review products report performance gain with budget, cross-scramble
winner dispersion, current coverage, and boundary proximity.

The full publication discovery screen uses only the 40 discovery sources:

40 sources x 6 currents x 12 families x 194 points = 558,720 predictions.

The full refinement uses:

40 x 6 x 12 x 32 = 92,160 predictions.

The older 838,080 / 138,240 arithmetic corresponds to applying discovery
operators to all 60 frozen sources and is incompatible with the intended
20-source untouched confirmation holdout.

## H. Refinement seed diversity

Four role-specific refinement seeds are selected per family. A normalized
active-coordinate distance of 0.20 is required when the candidate pool contains
such separated points. A real single-basin family may show an explicit diversity
shortfall; duplicate roles are not silently treated as four distinct basins.

## I. Operator basin gate

The final discovery point is not automatically eligible for confirmation.
Leading centers are locally jittered. A jitter point is robust only when it:

- retains balanced expected-region performance >= 0.10;
- loses no more than one current of coverage relative to its center;
- retains at least 80% of the center's current-balanced mean;
- completes simulation successfully.

A center requires basin robust fraction >= 0.50 to enter the confirmatory
operator registry. If no center for a target is basin-supported, that target is
recorded as `NO_BASIN_SUPPORTED_OPERATOR` and no isolated optimum is silently
promoted to confirmation.

## J. Locked confirmation

Only the basin-supported operator registry is permitted to enter the held-out
confirmation panel. Controls include:

- frozen operator;
- identity;
- operator reversal;
- deterministic row-level phenotype-label swap;
- repeated parent-lineage-level phenotype permutation, preserving all children
  of a parent as one lineage.

The confirmation panel is not used to change operator families, bounds,
classifier thresholds, Sobol budgets, or the source split.

## K. FIM weak/null robustness

For confirmation sources, Stage-3 effective-six FIM weak/null eigenspaces are
used to generate local intrinsic alternatives. Alternatives must remain
six-current CONTROL-compatible and structurally robust before the frozen
operator is tested.

## L. Sequential Barium

The primary combined-perturbation test freezes the basin-supported MFA operator
first. From that same post-MFA source, only incremental gKir reduction is varied.
The stimulation profile is never retuned after pharmacology.

If no basin-supported MFA operator exists, the sequential branch is explicitly
skipped rather than using an isolated discovery optimum.

## M. Human review gates

The publication orchestrator stops at two scientific boundaries:

1. before the full discovery screen, after Sobol convergence and the operator
   pilot;
2. before held-out confirmation, after the operator-basin registry is built.

These are deliberate scientific review points rather than software failures.

## N. Evidence boundary

Even a successful Stage 3.3 produces DH-like and VH-like forward-predictive
model sources. Predicted extracellular K, recruitment, flux decomposition, and
external regional phenotype directions remain model-level or population-level
quantities until independently tested in Pipeline 2.
