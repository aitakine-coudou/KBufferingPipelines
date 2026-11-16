# Complete fixed Reviewer 2 threshold pipeline

This package replaces the earlier prototype. It implements the corrections requested after comparing the generated code with the original notebooks.

## Fixes implemented

1. **ATF column indexing audit**
   - Parses `SignalsExported` and `Signals` header rows.
   - Maps `Ipatch_R` as membrane response.
   - Uses `IP_curr` as the command signal when present; falls back to `IP_volt` when `IP_curr` is absent.
   - Writes `stimulus_detection_and_column_audit.csv`.

2. **Sign-agnostic stimulus detection**
   - Detects `abs(command - baseline)`.
   - Chooses the longest valid run that differs from pre-step baseline.
   - Records onset, offset, polarity, command signal, and quality flag.

3. **Detected windows in plots**
   - Diagnostic plots shade the window actually used for feature extraction.
   - No hard-coded 20--40 s shading in experimental plots.

4. **One shared feature extractor**
   - Experimental and model traces both use `scripts/shared_trace_features.py`.
   - Crossings are interpolated.

5. **Model simulation resolution**
   - `02_filter_old_ensemble_fixed.py` defaults to `--sim-dt-ms 5`.

6. **Phenotype bin scope**
   - Default `--bin-scope experiment_current_window`.
   - Invalid `experiment_current` is not allowed.

7. **Mechanistic plot columns**
   - Uses the core script's actual names:
     - `D_F_log10_local_load_over_spatial_export`
     - `D_I_elec_log10_local_current_over_gap_current`

8. **Threshold schema compatibility**
   - `01` writes `thresholds_fixed_unified_schema.csv` with:
     - `condition`, `experiment`, `group`, `sweep`, `current_na`, `feature`
     - min/max, q05/q95, q1/q3, CI95 bands.
   - `02` validates this schema before filtering.

9. **No silent objective fallback**
   - `02` accepts only by threshold.
   - If no configurations pass, it exits unless `--allow-empty` is explicitly supplied.

## Main scripts

- `scripts/shared_trace_features.py`
- `scripts/atf_io.py`
- `scripts/01_experimental_thresholds_fixed.py`
- `scripts/02_filter_old_ensemble_fixed.py`
- `scripts/03_reviewer_mapping_fixed.py`
- `scripts/buffering_core.py`

## Included smoke run

The package includes a completed smoke run:

- 37 ATF files parsed
- 222 experimental sweep rows
- 0 fallback stimulus windows
- 216 command windows detected from `IP_curr`
- 6 command windows detected from `IP_volt`
- 18 old model configurations screened at 5 ms resolution
- 10 threshold-accepted configurations under q05--q95 bands with 75% pass criterion

The smoke run used `TOP_N=1` per database. Increase `TOP_N` in `run_all_fixed_pipeline.sh` for full screening.

## Recommended final validation run

```bash
NEW_ATF_DIR="/path/to/K+ Pumps Data" \
OLD_DATA_DIR="/path/to/old/data" \
TOP_N=50 SIM_DT_MS=5 MAP_DT_MS=20 GRID_SIZE=7 MAX_DYN=40 \
bash run_all_fixed_pipeline.sh
```

No new Optuna optimization is performed.
