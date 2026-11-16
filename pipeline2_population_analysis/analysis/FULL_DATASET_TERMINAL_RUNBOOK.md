# Terminal runbook — full Kabeer K⁺ dataset

Pipeline version: `2026.08.21`

This runbook assumes the pipeline package and the local dataset are already present on the same machine. The dataset root is the directory that directly contains `Control Experiment` and `Epileptic Experiment`.

## 1. Unpack the pipeline

```bash
mkdir -p "$HOME/kbuffer_project"
cd "$HOME/kbuffer_project"
unzip /path/to/K_BUFFERING_FULL_DATASET_PIPELINE.zip
cd K_BUFFERING_FULL_DATASET_PIPELINE
```

Confirm the package tree:

```bash
find . -maxdepth 2 -type f | sort
```

## 2. Create the Python environment

Ubuntu 24.04:

```bash
sudo apt update
sudo apt install -y python3 python3-venv
./bootstrap_environment.sh
source .venv/bin/activate
```

macOS:

```bash
brew install python@3.12   # only when python3 is unavailable
./bootstrap_environment.sh
source .venv/bin/activate
```

No C/C++ compilation is required. The bootstrap script creates a virtual environment, installs Python dependencies, validates syntax, and tests the local command wrapper.

Set the command path:

```bash
export PIPELINE_ROOT="$PWD"
export KBUFFER="$PIPELINE_ROOT/bin/kbuffer"
"$KBUFFER" --help
```

Run the included tests:

```bash
python -m compileall -q src
python -m unittest discover -s tests -v
```

Expected result: all tests pass.

## 3. Point the runner at the local database

Replace the example with the actual absolute path on your computer:

```bash
export DATA_ROOT="/absolute/path/to/Kabeer full Data"
export RUN_ROOT="$PIPELINE_ROOT/runs/full_dataset_$(date +%Y%m%d_%H%M%S)"
```

Check the root explicitly:

```bash
ls -ld "$DATA_ROOT"
ls -ld "$DATA_ROOT/Control Experiment" "$DATA_ROOT/Epileptic Experiment"
find "$DATA_ROOT" -maxdepth 2 -type d | sort | sed -n '1,80p'
```

The correct root has this form:

```text
Kabeer full Data/
├── Control Experiment/
│   ├── ZT3/
│   ├── ZT8/
│   └── ZT15/
└── Epileptic Experiment/
    ├── ZT3/
    ├── ZT8/
    └── ZT15/
```

## 4. Run the environment/data doctor

```bash
"$KBUFFER" doctor --data-root "$DATA_ROOT" | tee doctor.json
```

Do not continue unless these fields are `true`:

```text
DataRootExists
ControlDirExists
EpilepticDirExists
```

The command also reports free disk space. Keep the results outside the source dataset.

## 5. Generate the preflight inventory and cohort manifest

```bash
"$KBUFFER" scan \
  --data-root "$DATA_ROOT" \
  --output "$RUN_ROOT/00_preflight"
```

This creates:

```text
00_preflight/dataset_inventory.csv
00_preflight/cohort_manifest.csv
00_preflight/preflight_issues.csv
00_preflight/notebook_qc_flags.csv
00_preflight/SCAN_SUMMARY.json
```

Print compact summaries in the terminal:

```bash
python - <<'PY'
import os, pandas as pd
root=os.environ['RUN_ROOT'] + '/00_preflight'
for name in ['dataset_inventory.csv','preflight_issues.csv','notebook_qc_flags.csv']:
    path=f'{root}/{name}'
    d=pd.read_csv(path)
    print('\n###',name,'rows=',len(d))
    print(d.to_string(index=False, max_rows=120))
PY
```

## 6. Review the biological cohort manifest

Open the manifest in a spreadsheet editor:

```bash
libreoffice "$RUN_ROOT/00_preflight/cohort_manifest.csv" &
```

Or edit it in a terminal editor:

```bash
nano "$RUN_ROOT/00_preflight/cohort_manifest.csv"
```

Review these columns:

- `Include`: the explicit biological inclusion decision.
- `Condition`, `ZT`, `DateCode`, `AnimalID`: animal identity.
- `SelectedPXP`: automatically selected file when unambiguous.
- `PXPSelectionStatus`: selection status.
- `PXPOverride`: manually selected relative filename for ambiguous folders.
- `NotebookQCFlags`: notebook terms requiring review.
- `FilenameRegions`: regions inferred from DAT filenames; missing regions are allowed.

Do **not** reduce every cell to six animals merely to balance the design. The pipeline handles unequal groups and reports actual sample sizes.

### Known structure-specific decisions

1. `Control/ZT8/240213` contains multiple scientifically distinct PXPs. Probe before selecting:

```bash
"$KBUFFER" probe-pxp \
  --folder "$DATA_ROOT/Control Experiment/ZT8/240213" \
  --output "$RUN_ROOT/00_preflight/240213_pxp_candidates.csv"

cat "$RUN_ROOT/00_preflight/240213_pxp_candidates.csv"
```

Enter the reviewed relative filename in the manifest's `PXPOverride` column.

2. `Epileptic/ZT3/240516` has no DH. Keep the valid VH unless there is an independent exclusion reason.

3. `Epileptic/ZT8/250128` appears DH-only. It contributes to DH marginal summaries but not paired DH–VH contrasts.

4. `Epileptic/ZT15/250402` contains a PXP whose filename starts with `250401`; the folder/manifest date remains the animal identity.

5. Non-animal folders such as `231019_Taining`, `231009_SLE`, and `250225_Calibration` are excluded automatically because they are not exact six-digit direct children of a ZT folder.

## 7. Review notebook-derived QC prompts

```bash
python - <<'PY'
import os, pandas as pd
p=os.environ['RUN_ROOT']+'/00_preflight/notebook_qc_flags.csv'
d=pd.read_csv(p)
print(d.to_string(index=False, max_rows=300))
PY
```

These flags never exclude data automatically. For a confirmed exclusion or inclusion override, add a row to:

```text
config/manual_qc.csv
```

Format:

```text
Condition,ZT,DateCode,Region,ProtocolID,Repeat,Action,Reason
```

Wildcards are supported. Example:

```text
Control,3,230925,VH,10Hz_30s,*,EXCLUDE,Notebook documents K-sensor oscillation
```

The supplied file already contains the known `230925` primary-VH exclusion.

## 8. Review timing overrides

The supplied file:

```text
config/timing_overrides.csv
```

contains the known earlier stimulation onset for `Control/ZT3/230925`. Add a row only when a recording's protocol timing is genuinely different.

Format:

```text
Condition,ZT,DateCode,Region,ProtocolID,StimOnset_s,Reason
```

## 9. Extract all PXP features

```bash
"$KBUFFER" extract \
  --data-root "$DATA_ROOT" \
  --manifest "$RUN_ROOT/00_preflight/cohort_manifest.csv" \
  --timing "$PIPELINE_ROOT/config/timing_overrides.csv" \
  --qc "$PIPELINE_ROOT/config/manual_qc.csv" \
  --output "$RUN_ROOT/01_extracted"
```

The extraction is resumable. Each animal is cached separately under:

```text
01_extracted/cache/<Condition>/ZT<ZT>/<DateCode>/
```

Re-running the same command skips unchanged animals. Do not add `--force` unless extraction logic, timing, QC, or source files changed deliberately.

## 10. Validate extraction before doing statistics

Show the status table:

```bash
python - <<'PY'
import os, pandas as pd
p=os.environ['RUN_ROOT']+'/01_extracted/extraction_status.csv'
d=pd.read_csv(p)
print(d[['AnimalID','Status','PXP'] + ([c for c in ['Error'] if c in d.columns])].to_string(index=False))
print('\nStatus counts:')
print(d['Status'].value_counts(dropna=False))
PY
```

Read the summary:

```bash
cat "$RUN_ROOT/01_extracted/EXTRACTION_SUMMARY.json"
```

List failures only:

```bash
python - <<'PY'
import os, pandas as pd
p=os.environ['RUN_ROOT']+'/01_extracted/extraction_status.csv'
d=pd.read_csv(p)
f=d[d.Status=='FAILED']
print(f.to_string(index=False) if len(f) else 'No failed animals.')
PY
```

Do not start the confirmatory analysis with unexplained `FAILED` animals. A missing DH or VH region is not an extraction failure.

Inspect duplicate/parse audits when present:

```bash
find "$RUN_ROOT/01_extracted/cache" \
  \( -name duplicate_wave_candidates.csv -o -name pxp_parse_errors.csv -o -name audit.json \) \
  -print | sort
```

## 11. Check extracted domain/sample sizes

```bash
python - <<'PY'
import os, pandas as pd
p=os.environ['RUN_ROOT']+'/01_extracted/all_protocol_features.csv'
d=pd.read_csv(p)
print('\nAnimal counts by domain/cell/region:')
print(d.groupby(['Domain','Condition','ZT','Region'])['AnimalID'].nunique().to_string())
print('\nPrimary 10-Hz/30-s counts:')
q=d[(d.ProtocolID=='10Hz_30s') & d.ExtensionUsable.fillna(False)]
print(q.groupby(['Domain','Condition','ZT','Region'])['AnimalID'].nunique().to_string())
print('\nProtocol coverage:')
print(d.groupby(['Domain','Condition','ZT','Region'])['ProtocolID'].nunique().to_string())
PY
```

Expect two domains where stored historical calibrated waves exist:

```text
VoltagePXP
ExactHistoricalK
```

Absence of `ExactHistoricalK` for a particular animal is reported as missing concentration-domain data; it is not silently reconstructed with a guessed global calibration.

## 12. Run a fast smoke analysis

```bash
"$KBUFFER" analyze \
  --input "$RUN_ROOT/01_extracted" \
  --output "$RUN_ROOT/02_analysis_smoke" \
  --bootstrap 500 \
  --seed 20260821
```

Confirm completion:

```bash
find "$RUN_ROOT/02_analysis_smoke" -name SUCCESS.txt -print -exec cat {} \;
cat "$RUN_ROOT/02_analysis_smoke/ANALYSIS_SUMMARY.json"
```

Open several plots and tables before launching the long run:

```bash
find "$RUN_ROOT/02_analysis_smoke" -type f \
  \( -name '*.png' -o -name '04_primary_exact_contrasts.csv' -o -name '06_animal_robustness_slopes.csv' \) \
  -print | sort
```

## 13. Run the final analysis

```bash
"$KBUFFER" analyze \
  --input "$RUN_ROOT/01_extracted" \
  --output "$RUN_ROOT/02_analysis" \
  --bootstrap 20000 \
  --seed 20260821
```

The seed makes the bootstrap output reproducible.

## 14. Confirm final completion

```bash
find "$RUN_ROOT/02_analysis" -name SUCCESS.txt -print -exec cat {} \;
cat "$RUN_ROOT/02_analysis/ANALYSIS_SUMMARY.json"
```

Key outputs per domain:

```text
02_analysis/<Domain>/SMALLN_20LAYER_REPORT.md
02_analysis/<Domain>/tables/02_primary_animal_phenotypes.csv
02_analysis/<Domain>/tables/03_primary_reference_distributions_frequentist.csv
02_analysis/<Domain>/tables/03b_primary_reference_distributions_bayesian.csv
02_analysis/<Domain>/tables/04_primary_exact_contrasts.csv
02_analysis/<Domain>/tables/05_biological_variability_comparison.csv
02_analysis/<Domain>/tables/06_animal_robustness_slopes.csv
02_analysis/<Domain>/tables/07_protocol_resilience_residuals.csv
02_analysis/<Domain>/tables/08_animal_vulnerability_slopes.csv
02_analysis/<Domain>/tables/10_integrated_animal_phenotype_vectors.csv
02_analysis/<Domain>/tables/12b_component_region_condition_interactions.csv
02_analysis/<Domain>/tables/14_multiZT_condition_region_model.csv
```

Calibration-sensitivity outputs:

```text
02_analysis/cross_domain/tables/calibration_effect_all_protocols.csv
02_analysis/cross_domain/tables/calibration_effect_primary_EF.csv
02_analysis/cross_domain/tables/calibration_effect_robustness.csv
02_analysis/cross_domain/plots/primary_EF_voltage_vs_exactK.png
```

## 15. Interpretation order

Use this order when interpreting results:

1. Technical-repeat reliability.
2. Primary EF group distributions and new-animal prediction intervals.
3. Paired DH–VH contrasts within animals.
4. Independent control-versus-pilocarpine comparison of those paired contrasts.
5. Condition × ZT effects on the animal-level DH–VH contrast.
6. Wallraff amplitude-conditioned recovery.
7. Buskila-type absolute clearance scaling.
8. EF load-sensitivity/robustness.
9. Resilience and vulnerability.
10. Integrated phenotype vectors for degeneracy and model validation.

`RobustnessAbsSlope` is:

```text
|d log(EF) / d log(relative K peak)|
```

Smaller means more load-invariant accumulation/clearance balance. It is not the same quantity as resilience.

## 16. Resume or rerun safely

After an interruption, rerun the extraction command unchanged. Valid caches are reused.

Use `--force` only after a deliberate extraction change:

```bash
"$KBUFFER" extract \
  --data-root "$DATA_ROOT" \
  --manifest "$RUN_ROOT/00_preflight/cohort_manifest.csv" \
  --timing "$PIPELINE_ROOT/config/timing_overrides.csv" \
  --qc "$PIPELINE_ROOT/config/manual_qc.csv" \
  --output "$RUN_ROOT/01_extracted" \
  --force
```

The statistical stage can be rerun independently without re-extracting PXPs.

## 17. Freeze the reproducibility record

```bash
cd "$PIPELINE_ROOT"
tar -czf "$RUN_ROOT/kbuffer_full_run_reproducibility.tar.gz" \
  pyproject.toml requirements.txt README_FULL_DATASET.md FULL_DATASET_TERMINAL_RUNBOOK.md \
  bin config src tests docs \
  "$RUN_ROOT/00_preflight/cohort_manifest.csv" \
  "$RUN_ROOT/00_preflight/preflight_issues.csv" \
  "$RUN_ROOT/00_preflight/notebook_qc_flags.csv" \
  "$RUN_ROOT/01_extracted/EXTRACTION_SUMMARY.json" \
  "$RUN_ROOT/02_analysis"
```

The source database remains unchanged and outside this reproducibility archive.
