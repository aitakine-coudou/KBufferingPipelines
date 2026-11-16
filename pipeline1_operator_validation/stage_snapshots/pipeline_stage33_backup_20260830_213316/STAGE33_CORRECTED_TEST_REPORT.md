# Stage 3.3 corrected package — validation report

**Package version:** `3.3.2-empty-safe`

## Clean-install validation

The final overlay was installed into a fresh copy of the pre-Stage-3.3 pipeline, after applying the previously validated Stage-3 and Stage-3.1/3.2 overlays. Validation was then performed from that clean installation.

### Static / import / command validation

- `python -m compileall`: PASS
- `verify_stage33_corrections.py`: PASS
- Stage-3.3 package modules imported: **19/19 PASS**
- Stage-3.3 command-line entry points `--help`: PASS
- ZIP integrity (`unzip -t`): PASS
- design signature changes when configuration changes: PASS

### Automated tests

```text
pytest -q tests/test_stage33.py
20 passed
```

```text
pytest -q tests/test_stage3.py tests/test_stage31_32.py tests/test_stage33.py
40 passed
```

The full reconstructed repository contains 49 tests:

```text
tests/test_core.py:       9
tests/test_stage3.py:     9
tests/test_stage31_32.py: 11
tests/test_stage33.py:    20
```

Running the complete repository suite in the packaging environment produced **46 passes and 3 failures**. All three failures are legacy `tests/test_core.py` tests that attempt to open absolute macOS Optuna database paths under `/Users/tng/...`; those local SQLite files are not available in the packaging container. No Stage-3, Stage-3.1/3.2, or Stage-3.3 test failed.

## Real-result integration validation

The corrected package was tested against the supplied completed result archives.

Preparation found:

```text
1323 robust CONTROL configurations
266 Stage-3.1 source configurations
86 existing DH-like sources
180 existing VH-like sources
```

### Gate-aware DH enrichment micro-run

```text
72 synthesized candidates
0 simulation failures
68 origin-current accepted in the final clean-install run
10 candidates entered the gate-aware structural shortlist
```

Every candidate entering that shortlist satisfied the configured high-current gate-retention count.

### VH low-current recruitment audit

```text
180 VH sources audited
13 passed the strict 50/75-nA low-current recruitment rule
17-source shortage relative to a 30-source target
```

This is a scientific result of the quick audit, not an implementation failure; the package therefore correctly recommends the optional CONTROL-only VH-completion branch.

### Structural pilot

```text
2 candidates tested
2 structurally robust
0 structural-analysis errors
```

The corrected structural wrapper forced the requested current, passed the seven-feature registry, and retained the synthesized Stage-3.3 configuration IDs.

### Six-current stimulation integration test

One source was scanned over:

```text
6 currents × 5 Kbath points × 5 epsilon-effective points = 150 rows
0 simulation failures
```

The integration audit confirmed independently that:

- changing `Kbath_middle_mM` at fixed `epsilon_effective_stim` changed the simulated voltage output;
- changing `epsilon_effective_stim` at fixed `Kbath_middle_mM` changed the simulated voltage output.

This verifies that the corrected two-dimensional stimulation operator reaches the ODE rather than silently reverting to nominal bath forcing.

### Experimental classifier integration test

With only five bootstrap repetitions for the packaging audit:

```text
444 leave-one-cell-out classifier rows
LDA accuracy ≈ 0.739
QDA accuracy ≈ 0.761
```

These values are implementation diagnostics only; the publication configuration uses the declared full bootstrap count.

## Specific regression coverage added after the defect report

The Stage-3.3 test suite now explicitly checks:

1. stimulation `Kbath`/`epsilon_effective` overrides are forwarded to `ModelOptions`;
2. `rho_alpha` transformation preserves the geometric mean of `gs` and `gt`;
3. `alpha_s` acts on the effective coordinate rather than raw `gs` semantics;
4. the final Stage-3.1 phenotype schema is recognized;
5. intrinsic hashing includes baseline `eps` and gate-family identity while excluding stimulation coordinates;
6. structural analysis forces the requested target current and preserves a Stage-3.3 source ID;
7. maximin source selection works without an optional regularized-path cost column;
8. the FIM-null implementation constructs a weak/null subspace from effective-6 FIM modes;
9. all earlier Stage-3.3 gate, coverage, stimulation-path, operator-catalogue, Sobol, scoring, hash and classifier tests continue to pass.

## What was not run

The publication-scale Stage-3.3 source-completion, source-freezing, Sobol-convergence, operator-discovery, basin, confirmation and sequential pharmacology calculations were **not** run in the packaging environment. Those are the scientific calculations to be executed on the user's workstation after the quick-check sequence passes.

## 3.3.2 regression tests

The empty-branch hotfix adds explicit regression tests for:

- an existing but empty VH structural shortlist;
- an empty DH structural shortlist;
- an empty pre-structural Core multi-current source set.

After this hotfix, the integrated extension suite passes 46/46 tests (Stage 3 + Stage 3.1/3.2 + Stage 3.3), including 23/23 Stage-3.3 tests.
