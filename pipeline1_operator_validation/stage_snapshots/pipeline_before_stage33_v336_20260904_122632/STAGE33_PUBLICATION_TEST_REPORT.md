# Stage 3.3.3 publication orchestration — build and validation report

**Release:** `3.3.3-publication-orchestrated`  
**Build date:** 2026-08-30

## Scope of validation

This report validates the Stage-3.3 implementation and installation layer. It
does not claim publication-scale Stage-3.3 scientific results; those simulations
have not been run in this build environment.

The upstream pipeline was reconstructed from the supplied
`astrocyte_complete_data_operator_validation 2.zip`. Stage-3.3 was then
installed transactionally into a fresh copy.

## Clean-install results

- transactional installer dry-run: PASS;
- transactional installer apply: PASS;
- upstream `astrodeg/`, `stage3/`, `stage31/`, and `stage32/` hash preservation: PASS;
- stale Stage-3.3 file purge test: PASS;
- Python compilation: PASS;
- publication correction verifier: PASS;
- publication design verifier: PASS;
- static final preflight: PASS.

## Automated tests

Current Stage-3.3 test files contain **36 tests** across:

- `tests/test_stage33.py`;
- `tests/test_stage33_final_contract.py`;
- `tests/test_stage33_publication.py`.

Result:

```text
36/36 Stage-3.3 tests passed
```

Combined Stage-3, Stage-3.1/3.2, and current Stage-3.3 selected extension suite:

```text
59/59 tests passed
```

The final preflight additionally reported:

```text
21 Stage-3.3 package modules imported
24 Stage-3.3 command interfaces checked
upstream Stage 2–3.2 code unchanged
```

## Publication-critical regression checks

The current regression suite or correction verifier explicitly checks:

1. `current_mechanism` canonical import location;
2. two-dimensional stimulation override propagation;
3. effective `rho_alpha` and `alpha_s` transformations;
4. intrinsic source hashing versus stimulation coordinates;
5. requested-current structural propagation and seven-feature structural scoring;
6. empty optional structural branches;
7. cross-current DH/VH gate challenges using current-specific nominal external forcing rather than origin-current forcing;
8. discovery-only source-manifold nodes, excluding confirmation sources;
9. structural auditing of CONTROL-accepted manifold interpolation points;
10. Jeffreys-smoothed previous-screen proposal prior;
11. minimum-distance refinement-seed selection when separated candidates exist;
12. basin-supported confirmatory operator registry;
13. refusal to promote an isolated discovery optimum when no qualifying basin exists;
14. parent-lineage phenotype permutation control;
15. actual effective-FIM weak/null eigenspace use with structural prequalification;
16. sequential Barium use of the basin-supported frozen MFA operator;
17. correct publication discovery workload based on 40 discovery sources rather than all 60 frozen sources;
18. separate quickcheck and publication output configuration generation.

## Publication orchestrator checks

`run_stage33_publication.py` was compiled, imported, exercised through its
`--help` interface, and run in `--dry-run` mode. The dry run correctly resolves
Phase A as:

```text
prepare
DH pilot
DH full enrichment
VH audit
conditional VH completion
structural validation
origin-current seed selection
stimulation scan
stimulation postprocessing
six-current structural validation
source freeze
```

The publication contract reports:

```text
60 final intrinsic sources
40 discovery sources
20 confirmation sources
360 frozen source-current profiles
558720 full discovery-screen predictions
92160 full discovery-refinement predictions
120 held-out confirmation source-current rows
```

## What was not run here

The current runtime does not contain the user's complete Stage-3 / Stage-3.1 /
Stage-3.2 publication result trees at their workstation paths. Therefore this
build did **not** rerun the new v3.3.3 cross-current enrichment challenge,
source-manifold structural audit, full Sobol convergence, operator discovery,
basin analysis, or confirmation on the real result tables.

The prior v3.3.2 handoff documented small real-data integration tests, and the
user independently completed the source/stimulation/profile-structural/classifier
quick checks on their workstation. Because v3.3.3 changes publication-critical
logic (especially cross-current challenge forcing and confirmation safeguards),
the v3.3.3 quickcheck must be rerun after installation before publication-scale
simulation.

## Release decision

The package is suitable for installation and the declared v3.3.3 quickcheck.
The publication-scale source search should begin only after that quickcheck
passes on the user's actual result trees. The full operator screen must not be
started until the orchestrator's Sobol/pilot review gate is explicitly approved.
