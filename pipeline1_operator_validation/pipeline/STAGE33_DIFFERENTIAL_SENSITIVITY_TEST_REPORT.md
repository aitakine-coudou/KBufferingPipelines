# Stage 3.3.6 build and validation report

## Release

- Version: `3.3.6-differential-sensitivity-profile-audit`
- Date: 2026-09-03
- Required base: `3.3.5-realized-core-crossvalidated`
- Installation type: additive, transactional Stage-3.3 overlay

## Static validation

The packaged modules and entry points passed:

- Python byte-code compilation;
- import of `stage33.differential_sensitivity`;
- import of `stage33.differential_sensitivity_plots`;
- import of `stage33.differential_sensitivity_validate`;
- import of the patched Stage-3.3 provenance module;
- `--help` loading for all three new command-line entry points.

## Automated tests

The new test file contains 10 tests covering:

1. separation of strict chi-square acceptance from empirical predictive compatibility;
2. six-current profile aggregation without a 42-dimensional covariance;
3. H0/H1/H2/H3 hypothesis construction;
4. logarithmic identity-to-endpoint ray interpolation;
5. exact Stage-3.2 MFA point recovery;
6. synchronized whole-cell-profile bootstrap resampling;
7. convergence-checkpoint inventory completeness;
8. source-level MFA ray behavior with no source/current-specific tuning;
9. exact-zero Barium metadata and output integrity;
10. plotting against the emitted sampled-H1 schema.

Results on a clean reconstructed pipeline:

```text
10/10 Stage-3.3.6 tests passed
79/79 combined Stage-3 through Stage-3.3.6 tests passed
```

## Transactional installation test

The exact installer was run on a clean reconstruction consisting of the trusted base pipeline plus the Stage-3.3.5 overlay.

The test confirmed:

- required base-version detection;
- payload-manifest verification;
- dry-run behavior;
- backup of the existing `stage33/provenance.py`;
- installation of all payload files;
- destination hash verification;
- preservation of `astrodeg/`, `stage3/`, `stage31/`, and `stage32/` hashes;
- installation-manifest creation;
- successful post-install compilation and test execution.

## Synthetic end-to-end no-new-ODE integration

A synthetic integration fixture exercised:

- 4 strict sources with six currents each;
- all 12 operator families;
- four Sobol scrambles;
- 48 checkpoint files;
- 5,760 saved prediction rows;
- 240 unique operator points;
- strict and empirical-radius rescoring;
- H0-H3 table construction;
- synchronized whole-cell bootstrap;
- bootstrap scoring of 24 selected candidate points;
- review-packet generation;
- 13 generated diagnostic figures.

All stages completed successfully after the final plotting/schema audit.

## Targeted simulation-path tests

The exact old-MFA, identity-to-endpoint ray, and exact-zero/near-zero Barium code paths were exercised with deterministic mocked simulator output. These tests verify source/current accounting, checkpoint signatures, no per-source/current tuning, metadata propagation, H1 ordering, and output schemas.

## What was not run in the build environment

The following are scientific calculations that remain to be executed on the user's completed workstation result tree:

- rescoring the full approximately 2.36-million-row convergence checkpoint set;
- the 1,000-replicate whole-cell bootstrap on the real experimental dataset;
- the exact saved Stage-3.2 MFA point on the 20 real strict-Core sources;
- the 21-point real MFA sensitivity ray;
- the real exact-zero/near-zero Barium sweep;
- any final heavy operator search.

Passing implementation tests does not predetermine whether H0, H1, H2, H3, or the Barium hypothesis succeeds scientifically.
