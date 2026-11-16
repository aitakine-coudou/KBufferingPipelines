# Install Stage 3.3.5 realized-Core continuation

This release is a continuation patch for an existing **Stage 3.3.4-publication-seed-feasibility** installation after Phase-A source generation has already been run. It does **not** rerun or overwrite Stage 2, Stage 3, Stage 3.1, Stage 3.2, or the expensive Stage-3.3A/B result tables.

## 1. Back up the current code

```bash
PROJECT="/Users/tng/Documents/GPT_iNTRO_REVISIONS/1st_article_review/Results_figures/final_pipeline/test_pipline/astrocyte_complete_data_operator_validation"
cd "$PROJECT"
STAMP="$(date +%Y%m%d_%H%M%S)"
cp -R pipeline "pipeline_before_stage33_v335_${STAMP}"
```

Do not move the existing Stage-3.3 result directory. Stage 3.3.5 intentionally reuses the completed Phase-A tables.

## 2. Unpack the release outside the project

```bash
cd ~/Downloads
rm -rf stage33_realized_core_release_v335
unzip -q stage33_realized_core_operator_v335.zip
cd stage33_realized_core_release_v335
```

## 3. Dry-run the transactional installer

```bash
python install_stage33_realized_core_v335.py \
  --project-root "$PROJECT"
```

It should recognize `3.3.4-publication-seed-feasibility` as the installed base and report that result directories will not be touched.

## 4. Install

```bash
python install_stage33_realized_core_v335.py \
  --project-root "$PROJECT" \
  --apply
```

Then:

```bash
cd "$PROJECT/pipeline"
cat STAGE33_REALIZED_CORE_VERSION.txt
```

Expected:

```text
Version: 3.3.5-realized-core-crossvalidated
```

## 5. Compile and test

```bash
python -m compileall -q \
  stage33 \
  adopt_stage33_realized_core.py \
  configure_stage33_realized_core.py \
  run_stage33_realized_core.py \
  plot_stage33_realized_core.py \
  validate_stage33_realized_core.py
```

Run Stage-3.3 tests:

```bash
python -m pytest -q \
  tests/test_stage33.py \
  tests/test_stage33_final_contract.py \
  tests/test_stage33_publication.py \
  tests/test_stage33_realized_core.py
```

Expected for this release: **46 passed**.

Run the combined Stage-3 through Stage-3.3 extension tests:

```bash
python -m pytest -q \
  tests/test_stage3.py \
  tests/test_stage31_32.py \
  tests/test_stage33.py \
  tests/test_stage33_final_contract.py \
  tests/test_stage33_publication.py \
  tests/test_stage33_realized_core.py
```

Expected for the tested repository snapshot: **69 passed**.

Continue with `README_STAGE33_REALIZED_CORE.md`.
