# Stage 3.3.5 realized-Core continuation — validation report

**Version:** `3.3.5-realized-core-crossvalidated`  
**Base release:** `3.3.4-publication-seed-feasibility`  
**Date:** 2026-08-31

## Validation performed

The continuation patch was applied transactionally to a fresh reconstructed pre-Stage-3.3 pipeline after installing the tested Stage-3.3.3 publication release and Stage-3.3.4 seed-feasibility hotfix.

### Transactional installer

- base-version recognition: PASS;
- dry-run: PASS;
- backup of replaced Stage-3.3 files: PASS;
- upstream `astrodeg/`, `stage3/`, `stage31/`, `stage32/` before/after hash equality: PASS;
- result directories not moved or deleted: PASS.

### Compilation

`python -m compileall -q` passed for the Stage-3.3 package and all new realized-Core entrypoints.

### Stage-3.3 tests

The following test files passed together:

```text
tests/test_stage33.py                    23
tests/test_stage33_final_contract.py      6
tests/test_stage33_publication.py        10
tests/test_stage33_realized_core.py       7
------------------------------------------------
TOTAL                                    46
```

Result: **46/46 passed**.

### Combined extension tests

The Stage-3 and Stage-3.1/3.2 test files were added to the same run.

Result: **69/69 passed** on the reconstructed repository snapshot.

### Import and command-interface checks

Imported successfully:

```text
stage33.realized_core
stage33.crossvalidation
stage33.realized_confirmation
stage33.realized_plots
```

The following new entrypoints executed `--help` successfully:

```text
adopt_stage33_realized_core.py
configure_stage33_realized_core.py
run_stage33_realized_core.py
plot_stage33_realized_core.py
validate_stage33_realized_core.py
```

## Regression/design checks added

The v3.3.5 tests explicitly verify:

1. strict source eligibility depends on multi-current phenotype/structural criteria rather than parent lineage;
2. Coverage-Core backups are retained with explicit exclusion reasons;
3. source-equal weighting is the primary operator score while lineage-weighted scoring is sensitivity metadata;
4. several strict sources sharing one parent are not removed by a parent cap;
5. family + point selection occurs inside leave-one-source-out folds;
6. fine-search defaults and dimension-specific Sobol budgets are declared;
7. the user-observed funnel `17 DH Core → 12 strict` and `38 VH Core → 8 strict` maps to `12 DH + 8 VH primary` and `5 DH + 30 VH backup` under the declared rules.

## What was not run in the build environment

The full workstation scientific calculations were not repeated:

- 1000-replicate publication classifier bootstrap;
- full source-manifold interpolation audit over the current result tree;
- 4-scramble 1024-budget Sobol convergence experiment;
- approximately 924,480-prediction dimension-dependent operator screen;
- 92,160-prediction refinement;
- operator-basin jitter calculations;
- full FIM weak/null robustness;
- backup structural audit;
- sequential Barium.

Those are the scientific experiments to be executed on the existing Phase-A result tree. The package validation establishes implementation integrity, not their biological outcome.
