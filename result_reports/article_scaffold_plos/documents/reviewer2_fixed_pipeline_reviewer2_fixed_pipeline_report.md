# Fixed Reviewer 2 threshold pipeline report

## Summary

Experimental ATF files parsed: 37
Experimental sweep rows: 222
Fallback stimulus windows: 0
Command signal counts: {'IP_curr': 216, 'IP_volt': 6}

Old model configurations simulated in smoke run: 9000
Threshold-accepted configurations: 1968
Simulation dt: 5.0 ms
Threshold mode: q05_q95
Acceptance policy: threshold-only; no objective fallback

## Validity fixes implemented

1. Header-aware ATF column mapping.
2. Sign-agnostic command detection by `abs(command - baseline)` and longest active run.
3. Detected windows used in diagnostic plots.
4. One shared interpolating feature extractor for experimental and model traces.
5. 5 ms default model simulation resolution.
6. Fixed phenotype bin scope: `experiment_current_window`.
7. Correct mechanistic score column names.
8. Fixed threshold schema compatibility.
9. No silent objective-rank fallback in validation mode.

## Outputs to inspect first

- `outputs/01_experimental_thresholds_fixed/stimulus_detection_and_column_audit.csv`
- `outputs/01_experimental_thresholds_fixed/figures/diagnostic_*.png`
- `outputs/01_experimental_thresholds_fixed/thresholds_fixed_unified_schema.csv`
- `outputs/02_model_threshold_fixed_smoke/tables/model_features_threshold_passfail_FIXED.csv`
- `outputs/02_model_threshold_fixed_smoke/tables/accepted_mechanistic_scores_with_phenotypes_FIXED.csv`
- `reviewer2_fixed_pipeline_mapping.csv`

The included run is a smoke run using top_n=500 per DB. Increase TOP_N for full old-ensemble screening.
