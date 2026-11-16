# Clarified V2 terminal runbook

## 1. Put the package next to the earlier pipeline

```bash
cd /path/to/kbuffer_project
unzip K_BUFFERING_FULL_DATASET_CLARIFIED_V2.zip
```

Keep the existing directory:

```text
K_BUFFERING_FULL_DATASET_PIPELINE/
```

## 2. Activate the existing environment

```bash
conda activate kbuffer
# or: source K_BUFFERING_FULL_DATASET_PIPELINE/.venv/bin/activate
```

## 3. Compile and test the upgrade

```bash
cd K_BUFFERING_FULL_DATASET_CLARIFIED_V2
python -m compileall -q scripts engine tests
python -m unittest discover -s tests -v
bash -n run_clarified_full_dataset.sh
```

Six unit tests should pass.

## 4. Set paths

```bash
export BASE_PIPELINE="/absolute/path/to/K_BUFFERING_FULL_DATASET_PIPELINE"
export DATA_ROOT="/absolute/path/to/Kabeer_data"
export FINAL_RUN="$BASE_PIPELINE/runs/full_dataset_clarified_v2_$(date +%Y%m%d_%H%M%S)"
```

`DATA_ROOT` must directly contain:

```text
Control Experiment/
Epileptic Experiment/
```

## 5. Run

```bash
./run_clarified_full_dataset.sh \
  --base-pipeline "$BASE_PIPELINE" \
  --data-root "$DATA_ROOT" \
  --run-root "$FINAL_RUN" \
  --bootstrap 20000 \
  --seed 20260902
```

The script performs:

1. fresh scan of the updated 47 candidate date folders;
2. application of the clarified 46-animal cohort;
3. reviewed PXP overrides;
4. PXP extraction for calibration/history and fallback;
5. DAT extraction of the four primary K protocols;
6. ABF source/calibration inventory;
7. PXP calibration-equation and zeroing recovery;
8. historical calibration applied to DAT;
9. source reconciliation and one-trial aggregation;
10. fail-closed final preflight;
11. 500-bootstrap smoke analysis;
12. 20,000-bootstrap final analysis;
13. enhanced non-100-Hz robustness analysis.

## 6. Required GO signal

```bash
cat "$FINAL_RUN/01_final_preflight/FINAL_PREFLIGHT_STATUS.json"
```

Required:

```json
{"Status": "GO"}
```

When status is `NO_GO`, inspect:

```bash
column -s, -t < "$FINAL_RUN/01_final_preflight/FINAL_PREFLIGHT_CHECKS.csv"
column -s, -t < "$FINAL_RUN/01_final_preflight/AUTOMATED_GATE_FAILURES.csv"
```

The likely gates are:

- 240515 late-DH K1 fallback;
- 250424 VH calibrated fallback;
- smoothing stability for 230925/250505/250506;
- newly added 240430/240502 extraction.

These are processing checks, not unresolved Kabeer questions.

## 7. Main outputs

```text
00_preflight/cohort_manifest.csv
01_pxp_extracted/
01_dat_raw/
01_abf_audit/
01_calibration_provenance/
01_dat_calibrated/
01_extracted_clarified/
01_final_preflight/
02_analysis/
03_robustness_clarified/
provenance/
```

For robustness, use:

```text
03_robustness_clarified/animal_region_robustness_non100hz.csv
03_robustness_clarified/robustness_condition_region_interactions_non100hz.csv
```

## 8. Preserve the old run

Do not overwrite `full_dataset_20260822_172504`. It is the pre-clarification baseline and is useful for a formal before/after sensitivity comparison.
