# Complete K-pump regional covariance and operator-validation package

This package extends—rather than replaces—the preceding astrocyte-degeneracy validation pipeline.

## Contents

- `pipeline/`: executable Python package and validation/full configs.
- `results_validation/`: completed validation-scale run on the complete K-pump dataset.
- `base_results_v1/`: all outputs from the preceding structural/degeneracy/identifiability pipeline.
- `source_scripts/`: the three supplied original analysis scripts, retained for auditability.

Raw ATF recordings and the 18 SQLite databases are not duplicated in the downloadable package. Point the config file to the user-supplied copies.

## Completed validation run

- 35 independent cells; 210 current-level traces.
- CONTROL: 5 DH, 4 VH cells.
- MFA: 6 DH, 7 VH cells.
- MFA+Ba: 6 DH, 7 VH cells.
- 101 previous model configurations re-scored.
- 360 MFA operator simulations.
- 1,200 simultaneous MFA+Ba operator simulations.
- 324 stimulation-vector simulations.
- 9 software tests passed; all grid simulations completed with positive extracellular potassium.

Read `results_validation/report/COMPLETE_DATA_OPERATOR_REPORT.md` before interpreting the grids. In-sample best points, shared operators, biological anchors, and leave-one-configuration-out results are reported separately.

## Run

```bash
cd pipeline
python run_complete_data_pipeline.py \
  --config configs/complete_data_validation.json \
  --resume
```

For a larger run, edit `configs/complete_data_full.json`.
