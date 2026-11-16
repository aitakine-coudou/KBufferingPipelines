# Stage 3.3 final implementation test report

## Static validation

- All `stage33/` modules and entry-point scripts compiled with `python -m compileall -q`.
- The operator registry contains exactly 12 families: six MFA and six nested MFA×`gki` BARIUM families.
- No family modifies Kir rectification.
- DH gate challenge currents are 150 and 175 nA.
- VH low-current audit currents are 50 and 75 nA.

## Unit tests

Command:

```bash
python -m pytest -q tests/test_stage33.py
```

Result:

```text
12 passed
```

Tests cover configuration hashing, DH high-current gate retention, VH low-current recruitment, large positive gate-midpoint synthesis, source tiers, stimulation dynamic programming, current-aware gate-policy summaries, nested operator catalogue, logarithmic `gki` resolution, weaker-phenotype operator scoring, intrinsic hashes, and experimental classifier calibration.

## Combined extension tests

Command:

```bash
python -m pytest -q tests/test_stage3.py tests/test_stage31_32.py tests/test_stage33.py
```

Result in the assembled pipeline overlay:

```text
35 passed
```

## Real-table integration checks

Using the supplied Stage-2 and Stage-3.1/3.2 result archives and the assembled pipeline code, the following completed without exceptions:

1. Stage-3.3 preparation and input hashing.
2. Gate-aware DH enrichment using one parent per current and one Sobol point per family.
3. VH low-current gate audit using real Stage-3.1 sources.
4. One-candidate structural analysis.
5. Diagnostic origin-current seed selection.
6. One-source, six-current, 25-point/current stimulation scan (150 simulations) and regularized path construction.
7. Experimental leave-one-cell-out classifier and bootstrap-registry construction.

These are implementation/integration checks, not publication-scale scientific results.

## Not run in the packaging environment

The publication-scale enrichment, six-current structural qualification, replicated 512-point Sobol convergence, full discovery screen, basin analysis, locked confirmation, and sequential Barium analysis were not run. They are checkpointed and must be executed on the user's completed result tree.
