# Stage 3.1/3.2 implementation test report

## Build tested

The overlay was compiled and tested against the supplied:

- Stage-1 top-300 raw results;
- corrected Stage-2 results;
- completed Stage-3 tables;
- existing `astrodeg` and `stage3` modules.

## Compilation

The following completed without syntax errors:

```text
stage31/*.py
stage32/*.py
all Stage-3.1/3.2 CLI scripts
tests/test_stage31_32.py
```

## Unit tests

New Stage-3.1/3.2 tests:

```text
11 passed
```

Combined Stage-3 plus Stage-3.1/3.2 tests:

```text
20 passed
```

The tests verify:

1. default variant simulation reproduces the core model;
2. Kir rectification changes current while nominal `gki` remains fixed;
3. strict-spatial mode classification;
4. baseline regional phenotype is calculated before perturbation;
5. rectification synthesis keeps `gki` fixed;
6. joint acceptance is retained and expected-region closeness is classified;
7. rectification operator keeps `gki` fixed;
8. shared-point scoring requires success in both source groups;
9. post-operator direction scoring is separate from baseline identity;
10. configuration serialization/roundtrip;
11. heterogeneous operator checkpoint frames are combined with a union column schema.

The older complete core test suite was not fully runnable in the container because three core tests reference hard-coded local Optuna database paths under the user’s workstation. This is an environment/input-path limitation, not a Stage-3.1/3.2 code failure. The Stage-3 and Stage-3.1/3.2 tests passed together.

## Integration test

A reduced integration configuration was executed against the supplied real result tables.

### Stage 3.1 prepare

```text
1323 robust CONTROL configurations loaded
1323 unique configuration IDs
```

Baseline source-phenotype inventory:

```text
AMBIGUOUS            1093
VH_PROXIMAL           107
DH_LIKE                85
VH_LIKE_RECRUITED      38
```

### MFA-to-CONTROL cross-fit

```text
6 rows simulated
6 pooled-CONTROL accepted
0 simulation failures
```

### Mechanism-directed synthesis

```text
10 synthesized rows
10 pooled-CONTROL accepted
1 structural shortlist row
0 simulation failures
```

The quick run included:

```text
primary spatial/gate synthesis
rectification synthesis with gki fixed
gki-reduction sensitivity branch
```

### Structural validation

```text
1 candidate evaluated
1 passed all five structural tests
0 structural errors
stable nonzero-flux NESS classification
```

### Source library

```text
12 total sources
6 DH-like
6 VH-like
0 shortage groups
```

### Stage 3.2 shared-operator screen

```text
2 pilot sources
20 operator families
120 prediction rows
0 simulation failures
```

### Stage 3.2 refinement

```text
40 prediction rows
0 simulation failures
```

### Final postprocessing

```text
2 overall target-preferred operators
4 hypothesis-level preferred points
4 preferred-operator source rows
1 expected-region-accepted Pipeline-2 handoff row
```

### Figures

```text
7 Stage-3.1 diagnostic figures
6 Stage-3.2 diagnostic figures
```

## Important robustness fix

Different operator families emit different audit fields. For example, BARIUM families can emit Kir delta fields that MFA or spatial-only null families do not have. The checkpoint combiner now builds an ordered union of all checkpoint columns and reindexes every frame before writing the combined compressed CSV. A dedicated unit test verifies this behavior.

## Publication-scale status

The publication-scale Stage-3.1 source completion and full Stage-3.2 operator search were not executed in the container. Expected maximum computational scale with the supplied publication configuration is approximately:

```text
Stage-3.1 cross-fit:       up to 1,800 simulations
Stage-3.1 enrichment:     approximately 34,920 simulations
Stage-3.2 full screen:    up to 1,396,800 simulations for 360 sources
Stage-3.2 refinement:     up to 230,400 simulations for 360 sources
```

The implementation is checkpointed and resumable.
