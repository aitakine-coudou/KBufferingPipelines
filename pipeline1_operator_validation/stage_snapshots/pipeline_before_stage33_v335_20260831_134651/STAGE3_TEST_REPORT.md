# Stage-3 extension test report

Test date: 2026-08-16

## Static and unit tests

- Python used in the build container: 3.13.5.
- `python -m compileall -q` passed for every Stage-3 module, wrapper and test.
- `python -m pytest -q tests/test_stage3.py` passed: **9/9 tests**.
- Tested coordinate round-trips, gate-family midpoint/slope conversion, operator registry, operator application, FIM rank, consensus subset size, greedy parameter-space cover, Pareto selection, configurable distance quantiles, augmented degeneracy labels and separation of Kiani-inspired versus model-internal recruitment phenotype rules.

## Integration tests against the supplied final Stage-2 archive

The following stages were executed against `complete_data_top300_stage2`:

- Stage-3 preparation: 3,077 robust/resolved configurations, 1,323 CONTROL configurations and 4,610 scope rows.
- Full corrected pairwise augmentation: 577,633 rows; 13,723 configuration-category membership rows; 3,869 CONTROL membership rows.
- Hierarchical source selection: 300 unique CONTROL sources; 50 per current; 10 per mechanism neighbourhood; 261 sources with a stable sustained equilibrium/NESS classification.
- Identifiability pilot: one completed configuration, 119 observable-sensitivity rows, 340 mechanistic-sensitivity rows and one scope-specific full-11 FIM.
- Operator pilot: five sources from the five 100-nA neighbourhoods, one operator family, 30 screen predictions and 20 refinement predictions, with zero simulation failures.
- Pilot postprocessing: shared, anchor, Pareto, generalized-state and Pipeline-2 handoff tables were generated and validated.

Every available assertion in `validate_stage3.py` passed for preparation, pairwise augmentation, identifiability pilot, source selection, pilot screen, pilot refinement and final pilot postprocessing.

## Deliberately not executed in the build environment

The publication-scale full identifiability run and the approximately 1.04-million-simulation full operator search were not executed. They are checkpointed and resumable, but must be run on the user's machine or compute environment. No claim is made that the full publication run has already completed.

The original non-Stage-3 tests were not portable in the build container because they reference the user's local SQLite database paths. The new Stage-3 test file is self-contained. On the user's machine, the complete existing test suite should be rerun after installation.
