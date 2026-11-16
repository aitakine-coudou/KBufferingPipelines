# Stage 3.3 final installation and execution runbook

## 1. Preserve the current project

Do not install over the only copy of the pipeline. The installer backs up all
existing Stage-3.3 files, but maintain a full project backup as well.

```bash
cd "/Users/tng/Documents/GPT_iNTRO_REVISIONS/1st_article_review/Results_figures/final_pipeline/test_pipline"
STAMP="$(date +%Y%m%d_%H%M%S)"
cp -R \
  astrocyte_complete_data_operator_validation \
  "astrocyte_complete_data_operator_validation_before_stage33_final_${STAMP}"
```

## 2. Unpack the installer bundle outside the project

```bash
cd ~/Downloads
unzip -q astrocyte_stage33_final_verified_bundle.zip \
  -d astrocyte_stage33_final_verified_bundle
cd astrocyte_stage33_final_verified_bundle
```

## 3. Dry-run the installation

```bash
python install_stage33_final.py \
  --project-root \
  "/Users/tng/Documents/GPT_iNTRO_REVISIONS/1st_article_review/Results_figures/final_pipeline/test_pipline/astrocyte_complete_data_operator_validation"
```

The dry run must identify the intended `pipeline` directory and state that
`astrodeg/`, `stage3/`, `stage31/`, and `stage32/` are upstream and immutable.

## 4. Install

```bash
python install_stage33_final.py \
  --project-root \
  "/Users/tng/Documents/GPT_iNTRO_REVISIONS/1st_article_review/Results_figures/final_pipeline/test_pipline/astrocyte_complete_data_operator_validation" \
  --apply
```

The installer creates a timestamped Stage-3.3 backup and writes
`STAGE33_FINAL_INSTALL_MANIFEST.json`. It verifies that Stage 2–3.2 hashes are
unchanged.

## 5. Enter the pipeline and install dependencies

```bash
cd "/Users/tng/Documents/GPT_iNTRO_REVISIONS/1st_article_review/Results_figures/final_pipeline/test_pipline/astrocyte_complete_data_operator_validation/pipeline"

python -m pip install -r requirements_stage33.txt
```

Use the same Python environment for installation, tests, and all simulations.

## 6. Static preflight — no simulations

```bash
python run_stage33_final_preflight.py \
  --pipeline-root .
```

This compiles all Stage-3.3 modules and entry points, imports every package
module, runs Stage-3.3 and combined extension tests, checks the scientific
contract, checks every `--help` interface, and verifies that upstream hashes did
not change.

Do not continue unless it prints:

```text
STAGE 3.3 FINAL PREFLIGHT: PASS
```

## 7. Generate local configurations

Use explicit result roots. Do not edit the packaged templates in place.

```bash
python configure_stage33_final.py \
  --pipeline-root . \
  --stage2-results "/ABSOLUTE/PATH/TO/STAGE2_RESULTS" \
  --stage3-results "/ABSOLUTE/PATH/TO/STAGE3_RESULTS" \
  --stage31-32-results "/ABSOLUTE/PATH/TO/COMPLETE_STAGE31_32_RESULTS" \
  --heavy-screen "/ABSOLUTE/PATH/TO/stage32_shared_operator_predictions_full_screen.csv.gz" \
  --output-dir "/ABSOLUTE/PATH/TO/complete_data_top300_stage33_final"
```

This creates:

```text
configs/stage33_local_quickcheck.json
configs/stage33_local_publication.json
```

Inspect both files and verify all paths before running code.

## 8. Reproduce the former Step-6C region safely

Run the pilot only through structural validation:

```bash
python run_stage33_final_preflight.py \
  --pipeline-root . \
  --config configs/stage33_local_quickcheck.json \
  --smoke-through structural \
  --report STAGE33_FINAL_STRUCTURAL_SMOKE_REPORT.json
```

This executes, in order:

1. preparation;
2. DH enrichment pilot;
3. VH low-current audit;
4. conditional VH enrichment pilot;
5. structural pilot.

It stops on the first failure and prints the complete failing command and
traceback. Upstream Stage 2–3.2 hashes are compared before and after.

Do not proceed if this command fails.

## 9. Run the remaining isolated quickcheck stages

The following commands remain pilot-scale. Run them one at a time and validate
after each output boundary.

```bash
QCONFIG="configs/stage33_local_quickcheck.json"

python -u select_stage33_origin_seeds.py --config "$QCONFIG" --profile pilot
python -u run_stage33_stimulation_profiles.py --config "$QCONFIG" --profile pilot
python -u run_stage33_profile_structural.py --config "$QCONFIG" --profile pilot
python -u freeze_stage33_sources.py --config "$QCONFIG" --profile pilot
python -u calibrate_stage33_classifier.py --config "$QCONFIG" --profile pilot
python -u build_stage33_source_manifold.py --config "$QCONFIG" --profile pilot
python -u build_stage33_prior.py --config "$QCONFIG" --profile pilot
python -u run_stage33_sobol_convergence.py --config "$QCONFIG" --profile pilot
```

Before operator simulation, run:

```bash
python verify_stage33_design.py \
  --config "$QCONFIG"
```

The design verifier must report the source-panel mode, unique source count,
lineage count, discovery/confirmation split, operator families, Sobol budgets
and scrambles, and immutable input hashes.

## 10. Pilot operator and confirmation sequence

Use the exact CLI exposed by `--help`; the standard sequence is:

```bash
python -u run_stage33_operators.py \
  --config "$QCONFIG" \
  --profile pilot \
  --phase screen

python -u run_stage33_operators.py \
  --config "$QCONFIG" \
  --profile pilot \
  --phase refine

python -u run_stage33_operator_basins.py \
  --config "$QCONFIG" \
  --profile pilot

python -u run_stage33_confirmation.py \
  --config "$QCONFIG" \
  --profile pilot

python -u run_stage33_sequential_barium.py \
  --config "$QCONFIG" \
  --profile pilot

python -u plot_stage33.py \
  --config "$QCONFIG" \
  --profile pilot \
  --phase final
```

Run `validate_stage33.py --help` and apply the validators declared for each
boundary. No publication-scale screen should begin until every pilot validator
passes.


A single fail-fast pilot runner is also supplied. After the structural smoke test, the complete pilot can be executed as:

```bash
python run_stage33_final_quickcheck.py \
  --pipeline-root . \
  --config configs/stage33_local_quickcheck.json \
  --start-at origin-seeds \
  --through figures
```

This runner applies incomplete-library allowances only when a pilot entry point explicitly exposes such a flag. It writes one log per stage and stops on the first failure.

## 11. Publication run

Set:

```bash
CONFIG="configs/stage33_local_publication.json"
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
```

Run each stage independently, retain its log, and validate its output before
the next stage. Use `caffeinate -i` on macOS for long jobs. Use `--resume` only
when the checkpoint signature exactly matches the frozen configuration,
source-library hash, operator catalogue, point design, and implementation
manifest.

Never reuse checkpoints from an earlier Stage-3.3 overlay.

## 12. Mandatory decision points

Stop rather than weakening the design when:

- a source stratum is short in `publication_exact` mode;
- source identity cannot be resolved across all currents;
- parent lineage is missing;
- the experimental classifier cannot establish a stable margin;
- an operator winner changes materially across Sobol scrambles;
- a winner is isolated rather than basin-supported;
- confirmation performance collapses on held-out lineages;
- sequential barium remains dependent on extreme boundary values.

Those are scientific outcomes, not implementation failures.
