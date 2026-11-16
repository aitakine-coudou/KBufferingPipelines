# Install Stage 3.3.6 differential-sensitivity diagnostics

## Scope

This is an additive overlay for an installed **Stage 3.3.5 realized-Core** pipeline. It does not rebuild Stage 2, Stage 3, Stage 3.1, Stage 3.2, the realized-Core source atlas, the classifier, the source manifold, or the completed replicated Sobol convergence run.

The installer changes Stage-3.3 code only. Existing results are left in place.

## Required base

The pipeline must contain:

- `STAGE33_REALIZED_CORE_VERSION.txt` with `3.3.5-realized-core-crossvalidated`;
- `stage33/operators.py`, `stage33/runtime.py`, and `stage33/classifier.py`;
- `run_stage33_realized_core.py`;
- the existing realized-Core output tree and convergence checkpoints.

## Installation

Set the project root, which is the directory containing `pipeline/`:

```bash
PROJECT="/Users/tng/Documents/GPT_iNTRO_REVISIONS/1st_article_review/Results_figures/final_pipeline/test_pipline/astrocyte_complete_data_operator_validation"
```

From the extracted release directory, run a dry run:

```bash
python install_stage33_differential_sensitivity_v336.py \
  --project-root "$PROJECT"
```

Then install:

```bash
python install_stage33_differential_sensitivity_v336.py \
  --project-root "$PROJECT" \
  --apply
```

The installer:

- verifies every payload hash;
- backs up each destination that already exists;
- writes `STAGE33_DIFFERENTIAL_SENSITIVITY_INSTALL_MANIFEST.json`;
- hashes `astrodeg/`, `stage3/`, `stage31/`, and `stage32/` before and after installation;
- rolls back copied files if installation fails;
- does not move or remove any result directory.

## Compilation and tests

Enter the pipeline:

```bash
cd "$PROJECT/pipeline"
```

Compile:

```bash
python -m compileall -q \
  stage33 \
  run_stage33_differential_sensitivity.py \
  plot_stage33_differential_sensitivity.py \
  validate_stage33_differential_sensitivity.py
```

Run the new tests:

```bash
python -m pytest -q \
  tests/test_stage33_differential_sensitivity.py
```

Run the complete extension regression set:

```bash
python -m pytest -q \
  tests/test_stage3.py \
  tests/test_stage31_32.py \
  tests/test_stage33.py \
  tests/test_stage33_final_contract.py \
  tests/test_stage33_publication.py \
  tests/test_stage33_realized_core.py \
  tests/test_stage33_differential_sensitivity.py
```

Only after these pass should provenance be refreshed and the analysis started. The full execution sequence is in `README_STAGE33_DIFFERENTIAL_SENSITIVITY.md`.
