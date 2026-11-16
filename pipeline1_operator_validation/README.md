# Pipeline 1 — regional K-pump covariance and operator validation

Structural, degeneracy and identifiability analysis of the astrocytic K⁺-buffering
model, extended into operator validation against the complete K-pump dataset.
This pipeline is the longest-running of the three: it evolved through numbered
stages (3 → 3.1/3.2 → 3.3 → 3.3.7 → 3.3.8 → 3.3.9) and its reports are the
`pipeline1_*` packages under `../result_reports/`.

## Layout

| Path | What it is |
|---|---|
| `pipeline/` | The canonical executable package (`astrodeg/`), run scripts, and `configs/`. This is the version to use. |
| `results_validation/` | The completed validation-scale run on the complete K-pump dataset. |
| `base_results_v1/` | Outputs of the preceding structural / degeneracy / identifiability pipeline. |
| `data/` | The experimental basis of this pipeline: 18 Optuna simulated-fit databases (`1_Initial_xp_fit/`) and 37 raw K-pump ATF recordings (`2_K+ Pumps Data/`). 1.1 GB. |
| `source_scripts/` | The three original analysis scripts, retained for auditability. |
| `stage_snapshots/` | 14 timestamped copies of `pipeline/` taken before each stage change. Historical provenance — not entry points. |
| `README_PACKAGE_AS_DELIVERED.md` | The package README exactly as it shipped. |
| `MANIFEST.csv`, `PATCH_FILE_SHA256.txt` | File-level manifests and patch checksums. |

`pipeline/` carries its own dense set of stage documents — `README_STAGE*.md`,
`STAGE*_DESIGN_SPEC.md`, `STAGE*_TEST_REPORT.md`, `STAGE*_INSTALL_MANIFEST.json`.
Read the highest-numbered stage README for the current behaviour and the earlier
ones for how it got there.

## Running it

This package shipped without its raw inputs. They are now in `data/`, and the
filenames are the ones this code expects (`CONTROL_100nA.db`, `MFA_50nA.db`, …).
The config still carries absolute `/mnt/data/...` paths from the original
environment, which will not resolve, so set these four keys in
`pipeline/configs/complete_data_validation.json` first — relative to the
`pipeline/` directory the command below runs from:

| Config key | Point it at |
|---|---|
| `db_dir` | `../data/1_Initial_xp_fit` |
| `atf_root` | `../data/2_K+ Pumps Data` |
| `base_results` | `../base_results_v1` |
| `output_dir` | `../results_validation` |

Then:

```bash
cd pipeline
python run_complete_data_pipeline.py \
  --config configs/complete_data_validation.json \
  --resume
```

`configs/complete_data_full.json` is the larger run.

## Scale of the completed validation run

35 independent cells and 210 current-level traces — CONTROL 5 DH / 4 VH, MFA
6 DH / 7 VH, MFA+Ba 6 DH / 7 VH. 101 previous model configurations re-scored,
360 MFA operator simulations, 1 200 simultaneous MFA+Ba operator simulations and
324 stimulation-vector simulations. All grid simulations completed with positive
extracellular potassium; 9 software tests passed.

Read `results_validation/report/COMPLETE_DATA_OPERATOR_REPORT.md` before
interpreting the grids. In-sample best points, shared operators, biological
anchors and leave-one-configuration-out results are reported separately there.
